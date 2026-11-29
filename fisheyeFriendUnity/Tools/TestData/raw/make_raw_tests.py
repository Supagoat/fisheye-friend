"""
make_raw_tests.py: the RAW test files in this folder and what the apps must make of them (checked by RawConformance,
run by the EditMode test RawTests).

  python3 make_raw_tests.py SOURCE.ARW [folder]          (folder: this script's)

  syn-uncompressed.arw, syn-compressed.arw   small ILCE-7RM2 ARWs: 256 x 160 of SOURCE's mosaic, with an SR2 block
                                             encrypted as Sony does (black, white balance, white)
  syn-*-mosaic.png                           the sensor values the decoder must give (16-bit grey; LibRaw gives the same)
  syn-*-developed.png                        the developed picture (develop.py): camera RGB, sRGB curve, 16 bits
  lj92-*.ljpg, lj92-*.png                    lossless JPEG streams (lj92.py) and their samples
  py-linear.dng, py-linear.png               a linear DNG (dng.py) and the picture the DNG reader must give
  syn-portrait.arw                           the first, with orientation 6 (the developed picture is upright)
  syn-*-srgb.png                             the developed picture rendered to sRGB (RawDevelop.RenderSrgb)
  reject-mosaic.dng                          a mosaic DNG, which must be refused with a message
  manifest.txt                               the cases, with the levels, white balance, crop and colour matrices
  real-DSC01424.txt, real-DSC01425.txt       for the real files in real/ (not kept here: 86 and 43 MB): mosaic sums per
                                             pattern position and developed values at 4000 places

  python3 make_raw_tests.py --real real/DSC01424.ARW real/DSC01425.ARW   writes the real-*.txt references
"""
import os, struct, sys, zlib
import numpy as np
import arw, lj92, dng, develop as dv
import demosaic as dm

HERE = os.path.dirname(os.path.abspath(__file__))


# ------------------------------------------------------------------------------------------------ PNG (16-bit) writer

def png16(path, a):
    a = np.asarray(a, dtype=np.uint16)
    if a.ndim == 2: a = a[:, :, None]
    h, w, c = a.shape
    ctype = {1: 0, 2: 4, 3: 2, 4: 6}[c]
    raw = b"".join(b"\0" + a[y].astype(">u2").tobytes() for y in range(h))
    def chunk(t, d): return struct.pack(">I", len(d)) + t + d + struct.pack(">I", zlib.crc32(t + d) & 0xFFFFFFFF)
    data = b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", struct.pack(">IIBBBBB", w, h, 16, ctype, 0, 0, 0)) + \
        chunk(b"IDAT", zlib.compress(raw, 9)) + chunk(b"IEND", b"")
    with open(path, "wb") as f: f.write(data)


# ------------------------------------------------------------------------------------------------ ARW writer

def sony_encode_block(codes):
    """16 11-bit codes -> 16 bytes, as Sony's compressed raw stores them (the decoder's inverse; lossy where the range is large)."""
    mx, mn = int(codes.max()), int(codes.min())
    imax = int(np.argmax(codes)); imin = int(np.argmin(codes))
    if imin == imax: imin = (imax + 1) % 16
    sh = 0
    while sh < 4 and (0x80 << sh) <= mx - mn: sh += 1
    bits = mx | (mn << 11) | (imax << 22) | (imin << 26)
    pos = 30
    for i in range(16):
        if i in (imax, imin): continue
        d = min(127, max(0, int(round((int(codes[i]) - mn) / (1 << sh)))))
        bits |= d << pos; pos += 7
    return bits.to_bytes(16, "little")


def inverse_curve(curve):
    """For each 16-bit value, the 11-bit code whose curve value is nearest."""
    vals = curve[0::2]                                   # code k -> curve[2k]
    out = np.zeros(1 << 16, np.int64)
    k = 0
    for v in range(1 << 16):
        while k + 1 < len(vals) and abs(vals[k + 1] - v) <= abs(vals[k] - v): k += 1
        out[v] = k
    return out


def ifd_bytes(entries, at):
    """A little-endian TIFF directory. entries: (tag, type, values); at: where it will sit (offsets are absolute)."""
    entries = sorted(entries)
    n = len(entries)
    head = struct.pack("<H", n); data = b""
    data_at = at + 2 + 12 * n + 4
    for tag, typ, vals in entries:
        fmt = {1: "B", 2: "B", 3: "H", 4: "I", 7: "B", 8: "h"}[typ]
        b = struct.pack("<" + fmt * len(vals), *vals)
        if len(b) <= 4: head += struct.pack("<HHI", tag, typ, len(vals)) + b.ljust(4, b"\0")
        else:
            head += struct.pack("<HHII", tag, typ, len(vals), data_at + len(data)); data += b + (b"\0" if len(b) & 1 else b"")
    return head + struct.pack("<I", 0) + data


def write_arw(path, mosaic, compressed, black=512, wb=(2516, 1024, 1024, 1620), white=(15360, 15360, 15360), key=0x44332211,
              orientation=1):
    h, w = mosaic.shape
    knots = [8000, 10400, 12900, 14100]
    if compressed:
        curve = arw.sony_curve(knots); inv = inverse_curve(curve)
        codes = inv[np.clip(mosaic, 0, 65535)]
        rows = []
        for y in range(h):
            b = bytearray()
            for g in range(w // 32):
                b += sony_encode_block(codes[y, 32 * g:32 * g + 32:2]); b += sony_encode_block(codes[y, 32 * g + 1:32 * g + 32:2])
            rows.append(bytes(b))
        pixels = b"".join(rows)
    else:
        pixels = mosaic.astype("<u2").tobytes()

    sr2_entries = [(0x7310, 3, [black] * 4), (0x7313, 8, list(wb)), (0x787F, 3, list(white))]
    asc = lambda s: list(s.encode("latin-1") + b"\0")

    # file layout: header | IFD0 | raw IFD | EXIF IFD | SR2Private IFD | SR2SubIFD (encrypted) | pixels
    def build(offsets):
        ifd0_at, raw_at, exif_at, priv_at, sr2_at, pix_at = offsets
        sr2 = ifd_bytes(sr2_entries, sr2_at); sr2 += b"\0" * (-len(sr2) % 4)
        enc = arw.sony_decrypt(sr2, key)                 # the cipher is its own inverse
        ifd0 = ifd_bytes([(254, 4, [1]), (271, 2, asc("SONY")), (272, 2, asc("ILCE-7RM2")), (274, 3, [orientation]),
                          (305, 2, asc("ILCE-7RM2 v4.01")), (306, 2, asc("2026:11:27 12:06:33")),
                          (330, 4, [raw_at]), (34665, 4, [exif_at]), (50740, 1, list(struct.pack("<I", priv_at)))], ifd0_at)
        raw = ifd_bytes([(254, 4, [0]), (256, 3, [w]), (257, 3, [h]), (258, 3, [14]), (259, 3, [32767 if compressed else 1]),
                         (262, 3, [32803]), (277, 3, [1]), (284, 3, [1]), (33421, 3, [2, 2]), (33422, 1, [0, 1, 1, 2]),
                         (0x7000, 3, [2 if compressed else 0]), (0x7010, 3, knots), (273, 4, [pix_at]), (278, 3, [h]),
                         (279, 4, [len(pixels)])], raw_at)
        exif = ifd_bytes([(33434, 4, [1, 30]), (34855, 3, [200]), (36864, 7, list(b"0230"))], exif_at)
        priv = ifd_bytes([(0x7200, 4, [sr2_at]), (0x7201, 4, [len(enc)]), (0x7221, 7, list(struct.pack("<I", key)))], priv_at)
        return ifd0, raw, exif, priv, enc
    offs = [8, 0, 0, 0, 0, 0]
    for _ in range(3):                                   # settle the offsets
        parts = build(offs)
        pos = 8; new = []
        for p in parts:
            new.append(pos); pos += len(p) + (len(p) & 1)
        new.append(pos)
        offs = new
    parts = build(offs)
    out = bytearray(b"II*\0" + struct.pack("<I", offs[0]))
    for p in parts: out += p + (b"\0" if len(p) & 1 else b"")
    assert len(out) == offs[5]
    out += pixels
    with open(path, "wb") as f: f.write(bytes(out))


# ------------------------------------------------------------------------------------------------ development, as the C#

def crop_of(raw):
    if raw["width"] == 8000 and raw["height"] == 5320: return dv.CROP
    return (0, 0, raw["width"], raw["height"])


def linear_rgb(raw, region):
    """As develop.linear_camera_rgb, but with the C#'s geometry: the visible area for the ILCE-7RM2's size, else the whole
    raw; whole rows demosaiced, 16 rows of margin."""
    vw, vh = (7968, 5320) if (raw["width"], raw["height"]) == (8000, 5320) else (raw["width"], raw["height"])
    black = raw["black"][0]; white = dv.white_for(raw)
    x, y, w, h = region
    y0 = max(0, y - 16); y0 -= y0 % 2; y1 = min(vh, y + h + 16)
    m = np.clip((raw["mosaic"][y0:y1, :vw].astype(np.float64) - black) / (white - black), 0, 1)
    wb = dv.wb_of(raw)
    rm, gm, bm = dm.masks(m.shape)
    m = np.minimum(m * np.where(rm, wb[0], np.where(bm, wb[2], 1.0)), 1.0)   # saturated in every channel after the white balance (as dcraw)
    rgb = dm.menon(m, True) / wb
    return np.clip(rgb[y - y0:y - y0 + h, x:x + w], 0, 1)


def develop_full(raw, strip=512):
    """The whole crop, in strips (each exactly the whole-image result)."""
    x, y, w, h = crop_of(raw)
    out = np.zeros((h, w, 3))
    for s in range(0, h, strip):
        hh = min(strip, h - s)
        out[s:s + hh] = linear_rgb(raw, (x, y + s, w, hh))
    return out


def encode16(lin):
    step = np.floor(np.clip(lin, 0, 1) * 65535 + 0.5).astype(np.int64)
    table = np.round(dv.srgb_encode(np.arange(65536) / 65535.0) * 65535).astype(np.int64)
    return table[step]


def srgb_decode(v):
    v = np.clip(v, 0, 1)
    return np.where(v <= 0.04045, v / 12.92, np.power((v + 0.055) / 1.055, 2.4))


ENCODE16 = np.round(dv.srgb_encode(np.arange(65536) / 65535.0) * 65535).astype(np.int64)
DECODE16 = srgb_decode(np.arange(65536) / 65535.0).astype(np.float32)


def camera_to_srgb(raw):
    return dv.rgb_cam(dv.ILCE7RM2_XYZ) * dv.wb_of(raw)[None, :]


def render_srgb16(enc, m):
    """RawDevelop.RenderSrgb, in float32 as the C#: decode, the 3 x 3 matrix, the step, the sRGB curve."""
    lin = DECODE16[enc]
    m = m.astype(np.float32)
    out = np.empty(enc.shape, np.int64)
    for c in range(3):
        v = (m[c, 0] * lin[..., 0] + m[c, 1] * lin[..., 1]) + m[c, 2] * lin[..., 2]
        step = np.where(v > 0, np.where(v >= 1, 65535, (v * np.float32(65535) + np.float32(0.5)).astype(np.int64)), 0)
        out[..., c] = ENCODE16[step]
    return out


def nums(v):
    return ",".join(repr(float(x)) if not float(x).is_integer() else str(int(x)) for x in np.ravel(v))


def arw_fields(raw):
    return [nums(raw["black"]), str(dv.white_for(raw)), nums(dv.wb_of(raw)), nums(crop_of(raw)), nums(camera_to_srgb(raw)),
            "Sony ARW, " + ("compressed" if raw["compression"] == 32767 else "uncompressed")]


MANIFEST_HEAD = """# RAW test cases (make_raw_tests.py; read by RawConformance). Tab-separated; lists are comma-separated.
# lj92    name  stream  samples.png
# arw     name  file.arw  mosaic.png  developed.png  srgb.png  orientation  black(4)  white  wb(3)  crop(4)  camera_to_srgb(9)  source
#         (developed.png is upright, as the apps open the file; srgb.png is developed.png rendered by RenderSrgb)
# dng     name  file.dng  picture.png  wb(3)  color_matrix(9)  crop(4)  source
# reject  name  file
# real    file (in real/)  reference.txt
"""


def main(src, folder):
    raw = arw.read_arw(src)
    piece = raw["mosaic"][4560:4720, 2944:3200]          # 256 x 160 with detail and highlights; even origin (the pattern stays)
    lines = []
    for kind, comp, orient in (("uncompressed", False, 1), ("compressed", True, 1), ("portrait", False, 6)):
        name = "syn-" + kind
        write_arw(os.path.join(folder, name + ".arw"), piece, comp, orientation=orient)
        r = arw.read_arw(os.path.join(folder, name + ".arw"))
        dev = encode16(develop_full(r))
        if orient == 6: dev = np.rot90(dev, k=-1)        # orientation 6: turned a quarter clockwise to stand upright
        files = [name + ".arw", name + "-mosaic.png", name + "-developed.png", name + "-srgb.png"]
        png16(os.path.join(folder, files[1]), r["mosaic"])
        png16(os.path.join(folder, files[2]), dev)
        png16(os.path.join(folder, files[3]), render_srgb16(dev, camera_to_srgb(r)))
        lines.append("\t".join(["arw", name] + files + [str(orient)] + arw_fields(r)))
        print("wrote", name, r["mosaic"].shape, "mosaic range", r["mosaic"].min(), r["mosaic"].max(), "developed", dev.shape)

    rng = np.random.default_rng(7)
    devel = encode16(develop_full(arw.read_arw(os.path.join(folder, "syn-uncompressed.arw"))))
    cases = {"random-37x23x3": rng.integers(0, 65536, (23, 37, 3)), "smooth-64x48x1": (np.add.outer(np.arange(48), np.arange(64)) * 517 % 65536)[:, :, None],
             "noise-40x30x2": rng.integers(0, 4096, (30, 40, 2)), "picture-256x160x3": devel}
    for name, a in cases.items():
        a = a.astype(np.uint16)
        with open(os.path.join(folder, "lj92-%s.ljpg" % name), "wb") as f: f.write(lj92.encode(a))
        png16(os.path.join(folder, "lj92-%s.png" % name), a)
        lines.append("\t".join(["lj92", name, "lj92-%s.ljpg" % name, "lj92-%s.png" % name]))

    # a linear DNG the reader must read back: 256 x 160 of a developed picture, with a default crop (2 pixels off each side)
    linear = np.round(np.clip(develop_full(arw.read_arw(os.path.join(folder, "syn-compressed.arw"))), 0, 1) * 65535).astype(np.uint16)
    wb = dv.wb_of(raw)
    info = dict(make="SONY", model="ILCE-7RM2", unique_model="Sony ILCE-7RM2", color_matrix=dv.ILCE7RM2_XYZ, as_shot_neutral=list(1 / wb),
                software="make_raw_tests.py", datetime="2026:11:27 12:06:33", thumbnail=np.zeros((10, 16, 3), np.uint8),
                exif=[(33434, 5, [1, 30]), (34855, 3, [200]), (36864, 7, list(b"0230"))], crop=(2, 2, 252, 156))
    data = dng.write_linear_dng(linear, info)
    with open(os.path.join(folder, "py-linear.dng"), "wb") as f: f.write(data)
    png16(os.path.join(folder, "py-linear.png"), ENCODE16[linear[2:158, 2:254]])
    lines.append("\t".join(["dng", "py-linear", "py-linear.dng", "py-linear.png", nums(wb), nums(dv.ILCE7RM2_XYZ), "2,2,252,156", "DNG, linear"]))

    # the same DNG marked as a mosaic (a camera's or Adobe DNG Converter's DNG), which isn't read yet
    entry = struct.pack("<HHII", 262, 3, 1, 34892)
    assert data.count(entry) == 1
    with open(os.path.join(folder, "reject-mosaic.dng"), "wb") as f: f.write(data.replace(entry, struct.pack("<HHII", 262, 3, 1, 32803)))
    lines.append("\t".join(["reject", "a mosaic DNG", "reject-mosaic.dng"]))
    for p in ("DSC01424.ARW", "DSC01425.ARW"):
        lines.append("\t".join(["real", p, "real-%s.txt" % os.path.splitext(p)[0]]))
    with open(os.path.join(folder, "manifest.txt"), "w") as f: f.write(MANIFEST_HEAD + "\n".join(lines) + "\n")
    print("wrote the LJ92 cases, py-linear.dng, reject-mosaic.dng and manifest.txt (%d cases)" % len(lines))


def real(paths, folder):
    """real-<name>.txt: what a real ARW must give (RawConformance checks it when the file is in real/)."""
    for p in paths:
        raw = arw.read_arw(p)
        vis = raw["mosaic"][:5320, :7968].astype(np.int64)
        sums = [int(vis[dy::2, dx::2].sum()) for dy, dx in ((0, 0), (0, 1), (1, 0), (1, 1))]
        lin = develop_full(raw)
        h, w, _ = lin.shape
        rng = np.random.default_rng(11)
        ys = rng.integers(0, h, 4000); xs = rng.integers(0, w, 4000)
        out = ["# %s: develop.py's result. size, mosaic sums per pattern position (visible area), the levels, then linear samples x y r g b" % os.path.basename(p),
               "size\t%d\t%d" % (w, h), "mosaic_sums\t" + "\t".join(map(str, sums)), "fields\t" + "\t".join(arw_fields(raw))]
        out += ["sample\t%d\t%d\t%.7f\t%.7f\t%.7f" % ((x, y) + tuple(lin[y, x])) for x, y in zip(xs, ys)]
        name = "real-%s.txt" % os.path.splitext(os.path.basename(p))[0]
        with open(os.path.join(folder, name), "w") as f: f.write("\n".join(out) + "\n")
        print("wrote", name, "mosaic sums", sums, "developed", w, "x", h)


if __name__ == "__main__":
    if sys.argv[1] == "--real": real(sys.argv[2:], HERE)
    else: main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else HERE)
