"""
check_dng.py: the DNGs the C# wrote (RawTests, into written/), read by LibRaw and tifffile, independently of the C#.

  python3 check_dng.py [written folder]        (default: written/ beside this script)

For each DNG: its structure (tifffile: IFD 0 an 8-bit RGB thumbnail with the DNG tags, the SubIFD 16-bit LinearRaw in
256 x 256 lossless JPEG tiles, or one strip if narrower); LibRaw's decoding of the samples against lj92.py's (on a few tiles for the large ones);
and the colour of LibRaw's rendering against what the apps render:
  syn-*.dng   the samples against the expected developed picture (syn-*-developed.png, in linear 16-bit steps), and
              LibRaw's sRGB rendering against syn-*-srgb.png
  DSC*.dng    LibRaw's rendering of the DNG against its rendering of the ARW in real/ (AHD), over the same area
Needs LibRaw (libraw_ref.py) and tifffile.
"""
import os, sys, zlib, struct
import numpy as np
import tifffile
import lj92
from libraw_ref import LibRawRef
import make_raw_tests as mk
import develop as dv

HERE = os.path.dirname(os.path.abspath(__file__))
LINEAR16 = np.round(mk.srgb_decode(np.arange(65536) / 65535.0) * 65535).astype(np.int64)


def read_png16(p):
    d = open(p, "rb").read(); pos = 8; idat = b""
    while pos < len(d):
        n = struct.unpack(">I", d[pos:pos + 4])[0]; typ = d[pos + 4:pos + 8]; body = d[pos + 8:pos + 8 + n]; pos += 12 + n
        if typ == b"IHDR": w, h, bd, ct = struct.unpack(">IIBB", body[:10]); c = {0: 1, 4: 2, 2: 3, 6: 4}[ct]
        elif typ == b"IDAT": idat += body
    raw = zlib.decompress(idat); stride = w * c * 2 + 1
    return np.stack([np.frombuffer(raw[y * stride + 1:(y + 1) * stride], ">u2").reshape(w, c) for y in range(h)]).astype(np.int64)


def structure(path):
    problems = []
    with tifffile.TiffFile(path) as t:
        p0 = t.pages[0]; tags = p0.tags
        if 50706 not in tags: problems.append("no DNGVersion")
        if p0.tags[254].value != 1: problems.append("IFD 0 isn't marked as a thumbnail")
        sub = p0.pages[0] if p0.pages else None
        if sub is None: return ["no SubIFD"], None
        if sub.photometric.value != 34892 or sub.compression.value != 7 or sub.bitspersample != 16 or sub.samplesperpixel != 3:
            problems.append("SubIFD photometric %s, compression %s, %d bits x %d" % (sub.photometric.value, sub.compression.value, sub.bitspersample, sub.samplesperpixel))
        if sub.imagewidth < 256:                     # narrower than a tile: one strip
            if sub.tilewidth or len(sub.dataoffsets) != 1: problems.append("a narrow picture not in one strip")
        elif (sub.tilewidth, sub.tilelength) != (256, 256): problems.append("tiles %s x %s" % (sub.tilewidth, sub.tilelength))
        info = dict(size=(sub.imagewidth, sub.imagelength), thumb=p0.shape, model=tags[50708].value if 50708 in tags else None,
                    offsets=sub.dataoffsets, counts=sub.databytecounts, matrix=tags[50721].value if 50721 in tags else None)
    return problems, info


def tiles_by_lj92(path, info, which):
    """lj92.py's decoding of the listed tiles, as {index: array (256, 256, 3)}."""
    data = open(path, "rb").read()
    return {i: lj92.decode(data[info["offsets"][i]:info["offsets"][i] + info["counts"][i]]) for i in which}


def check(path):
    name = os.path.basename(path)
    problems, info = structure(path)
    if info is None: print(name, "FAIL", problems); return False
    w, h = info["size"]
    ref = LibRawRef(path)
    ref.mosaic(); lr = ref._raw4[:, :, :3].astype(np.int64); ref.close()
    if lr.shape[:2] != (h, w): problems.append("LibRaw reads %s, the file says %d x %d" % (lr.shape, w, h))
    bw, bh = (w, h) if w < 256 else (256, 256)       # one strip, or 256 x 256 tiles
    across = (w + bw - 1) // bw; n = across * ((h + bh - 1) // bh)
    which = range(n) if n <= 4 else sorted({0, across - 1, n - across, n - 1, n // 2})
    mine = tiles_by_lj92(path, info, which)
    same = all(np.array_equal(mine[i][:min(bh, h - (i // across) * bh), :min(bw, w - (i % across) * bw)],
                              lr[(i // across) * bh:(i // across) * bh + bh, (i % across) * bw:(i % across) * bw + bw]) for i in which)
    if not same: problems.append("LibRaw's and lj92.py's decodings differ")
    line = "%s: %d x %d, thumbnail %s, %s; LibRaw and lj92.py decode %d tile%s alike" % (
        name, w, h, "x".join(map(str, info["thumb"])), info["model"], len(which), "s" if len(which) > 1 else "")
    stem = os.path.splitext(name)[0]
    expected = os.path.join(HERE, stem + "-developed.png")
    if os.path.exists(expected):
        e = LINEAR16[read_png16(expected)]
        d = np.abs(lr - e)
        line += "; samples vs develop.py's: %.3f%% identical, max %d linear steps" % (100 * (d == 0).mean(), d.max())
        if d.max() > 8: problems.append("the samples are far from develop.py's")
        # LibRaw's rendering, with the as-shot white balance: against the apps' sRGB rendering
        r = LibRawRef(path)
        cam = [r.cam_mul[0] / r.cam_mul[1], 1, r.cam_mul[2] / r.cam_mul[1], 1]
        out = r.process(demosaic=0, wb=cam, gamma=(1 / 2.4, 12.92), color=1, highlight=0).astype(np.float64); r.close()
        s = read_png16(os.path.join(HERE, stem + "-srgb.png")).astype(np.float64)
        dd = np.abs(out - s) / 65535
        line += "; LibRaw's sRGB vs the apps': mean |diff| %.4f, 99th percentile %.4f" % (dd.mean(), np.percentile(dd, 99))
        if dd.mean() > 0.01: problems.append("LibRaw renders it differently")
    real = os.path.join(HERE, "real", stem + ".ARW")
    if os.path.exists(real):
        r = LibRawRef(path); cam = [r.cam_mul[0] / r.cam_mul[1], 1, r.cam_mul[2] / r.cam_mul[1], 1]
        out = r.process(demosaic=0, wb=cam, gamma=(1 / 2.4, 12.92), color=1).astype(np.float64) / 65535; r.close()
        r = LibRawRef(real)
        arw = r.process(demosaic=3, wb=cam, gamma=(1 / 2.4, 12.92), color=1).astype(np.float64) / 65535; r.close()
        x, y, cw, ch = dv.CROP
        arw = arw[y:y + ch, x:x + cw]
        if arw.shape != out.shape: problems.append("LibRaw renders the DNG %s, the ARW's crop %s" % (out.shape, arw.shape))
        else:
            dd = np.abs(out - arw)
            ratio = out.reshape(-1, 3).mean(0) / arw.reshape(-1, 3).mean(0)
            line += "; LibRaw's rendering of the DNG vs of the ARW (AHD): mean |diff| %.4f, 99th percentile %.4f, channel means ratio %s" % (
                dd.mean(), np.percentile(dd, 99), np.round(ratio, 4))
            if dd.mean() > 0.01 or np.abs(ratio - 1).max() > 0.01: problems.append("the colour differs from the ARW's")
    print(("PASS  " if not problems else "FAIL  ") + line + ("" if not problems else ": " + "; ".join(problems)))
    return not problems


if __name__ == "__main__":
    folder = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "written")
    files = sorted(f for f in os.listdir(folder) if f.lower().endswith(".dng"))
    ok = [check(os.path.join(folder, f)) for f in files]
    print("%d of %d DNGs pass" % (sum(ok), len(ok)))
