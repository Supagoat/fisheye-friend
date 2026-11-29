"""
arw.py: a Sony ARW reader, written as the mirror of the C# one (Core/Codecs/Raw). numpy for speed, but the same
steps: TIFF directories, the raw SubIFD, Sony's encrypted SR2 block (black level, white balance, white level),
and the two encodings the ILCE-7RM2 writes:

  uncompressed   14-bit samples in 16-bit little-endian words
  compressed     Sony's lossy blocks: 16 same-colour pixels in 16 bytes (an 11-bit max and min, their positions,
                 and 14 7-bit deltas scaled by a shift), then the tone curve of tag 0x7010 to 14 bits

  raw = read_arw(path)    -> dict: mosaic (uint16, the raw SubIFD's full width), cfa, black, white, wb, crop, meta
"""
import struct
import numpy as np


class Tiff:
    def __init__(self, data):
        self.d = data
        bo = data[:2]
        if bo == b"II": self.e = "<"
        elif bo == b"MM": self.e = ">"
        else: raise ValueError("Not a TIFF-based file.")
        if struct.unpack(self.e + "H", data[2:4])[0] != 42: raise ValueError("Not a TIFF-based file.")

    def u16(self, o): return struct.unpack_from(self.e + "H", self.d, o)[0]
    def u32(self, o): return struct.unpack_from(self.e + "I", self.d, o)[0]

    SIZES = {1: 1, 2: 1, 3: 2, 4: 4, 5: 8, 6: 1, 7: 1, 8: 2, 9: 4, 10: 8, 11: 4, 12: 8, 13: 4}

    def ifd(self, off, base=0, data=None):
        """{tag: (type, count, value offset in data)} of the directory at off; next directory's offset."""
        d = data if data is not None else self.d
        u16 = lambda o: struct.unpack_from(self.e + "H", d, o)[0]
        u32 = lambda o: struct.unpack_from(self.e + "I", d, o)[0]
        n = u16(off)
        tags = {}
        for i in range(n):
            p = off + 2 + 12 * i
            tag, typ, cnt = u16(p), u16(p + 2), u32(p + 4)
            size = self.SIZES.get(typ, 1) * cnt
            vo = p + 8 if size <= 4 else u32(p + 8) - base
            tags[tag] = (typ, cnt, vo)
        nxt = u32(off + 2 + 12 * n)
        return tags, nxt

    def values(self, entry, data=None):
        d = data if data is not None else self.d
        typ, cnt, vo = entry
        fmt = {1: "B", 3: "H", 4: "I", 6: "b", 8: "h", 9: "i", 7: "B"}.get(typ)
        if typ == 2: return d[vo:vo + cnt].split(b"\0")[0].decode("latin-1")
        if typ in (5, 10):
            f = "I" if typ == 5 else "i"
            v = struct.unpack_from(self.e + f * (2 * cnt), d, vo)
            return [v[2 * i] / v[2 * i + 1] if v[2 * i + 1] else 0 for i in range(cnt)]
        return list(struct.unpack_from(self.e + fmt * cnt, d, vo))


def sony_decrypt(buf, key):
    """Sony's SR2 cipher (as LibRaw's sony_decrypt): a 127-word lagged generator seeded from the key; the words go
    out big-endian and are XORed over the data, 4 bytes at a time."""
    M = 0xFFFFFFFF
    pad = [0] * 128
    for p in range(4):
        key = (key * 48828125 + 1) & M
        pad[p] = key
    pad[3] = ((pad[3] << 1) | ((pad[0] ^ pad[2]) >> 31)) & M
    for p in range(4, 127):
        pad[p] = (((pad[p - 4] ^ pad[p - 2]) << 1) | ((pad[p - 3] ^ pad[p - 1]) >> 31)) & M
    out = bytearray(buf)
    p = 127
    n = len(buf) // 4
    for i in range(n):
        pad[p & 127] = pad[(p + 1) & 127] ^ pad[(p + 65) & 127]
        w = pad[p & 127]
        out[4 * i] ^= w >> 24
        out[4 * i + 1] ^= (w >> 16) & 0xFF
        out[4 * i + 2] ^= (w >> 8) & 0xFF
        out[4 * i + 3] ^= w & 0xFF
        p += 1
    return bytes(out)


def sony_curve(knots):
    """Tag 0x7010: four knots (14-bit scale). The curve maps 12-bit codes: slope 1 up to the first knot, then 2, 4, 8, 16."""
    sc = [0] + [(k >> 2) & 0xFFF for k in knots] + [4095]
    curve = list(range(0x10000))
    for i in range(5):
        for j in range(sc[i] + 1, sc[i + 1] + 1):
            curve[j] = curve[j - 1] + (1 << i)
    return np.array(curve[:4096], dtype=np.int64)


def decode_sony_compressed(strip, width, height, curve):
    """The ILCE-7RM2's compressed raw: each row is width bytes, blocks of 16 bytes holding 16 pixels of one colour
    (even columns, then the odd ones, 32 columns per pair)."""
    rows = np.frombuffer(strip, dtype=np.uint8, count=width * height).reshape(height, width)
    nb = width // 16
    pad = np.zeros((height, width + 2), dtype=np.uint8)
    pad[:, :width] = rows
    blk = rows[:, :nb * 16].reshape(height, nb, 16).astype(np.int64)
    val = blk[:, :, 0] | (blk[:, :, 1] << 8) | (blk[:, :, 2] << 16) | (blk[:, :, 3] << 24)
    mx = val & 0x7FF
    mn = (val >> 11) & 0x7FF
    imax = (val >> 22) & 0xF
    imin = (val >> 26) & 0xF
    rng = mx - mn
    sh = np.zeros_like(mx)
    for s in range(4):
        sh += ((0x80 << s) <= rng) & (sh == s)
    # the 15 possible 7-bit fields at bits 30, 37, ... (the 15th only if imax == imin)
    base = (np.arange(nb) * 16)[None, :]
    deltas = []
    for k in range(15):
        bit = 30 + 7 * k
        b0 = base + (bit >> 3)
        lo = np.take_along_axis(pad.astype(np.int64), b0 + np.zeros((height, 1), dtype=np.int64), axis=1)
        hi = np.take_along_axis(pad.astype(np.int64), b0 + 1 + np.zeros((height, 1), dtype=np.int64), axis=1)
        deltas.append((((lo | (hi << 8)) >> (bit & 7)) & 0x7F))
    deltas = np.stack(deltas, axis=2)
    pix = np.zeros((height, nb, 16), dtype=np.int64)
    k = np.zeros((height, nb), dtype=np.int64)
    for i in range(16):
        is_max = imax == i
        is_min = (imin == i) & ~is_max
        d = np.take_along_axis(deltas, np.minimum(k, 14)[:, :, None], axis=2)[:, :, 0]
        v = np.minimum((d << sh) + mn, 0x7FF)
        pix[:, :, i] = np.where(is_max, mx, np.where(is_min, mn, v))
        k += ~(is_max | is_min)
    out_codes = curve[pix << 1]
    mosaic = np.zeros((height, width), dtype=np.int64)
    # block pair j covers columns 32j..32j+31: block 2j the even ones, block 2j+1 the odd ones
    for j in range(nb // 2):
        mosaic[:, 32 * j:32 * j + 32:2] = out_codes[:, 2 * j, :]
        mosaic[:, 32 * j + 1:32 * j + 32:2] = out_codes[:, 2 * j + 1, :]
    return mosaic


def read_arw(path, curve_shift=0):
    data = open(path, "rb").read()
    t = Tiff(data)
    ifd0, _ = t.ifd(t.u32(4))
    meta = {"make": t.values(ifd0[271]), "model": t.values(ifd0[272]),
            "orientation": t.values(ifd0[274])[0] if 274 in ifd0 else 1}
    sub = t.values(ifd0[330])[0]
    raw, _ = t.ifd(sub)
    w, h = t.values(raw[256])[0], t.values(raw[257])[0]
    bps = t.values(raw[258])[0]
    comp = t.values(raw[259])[0]
    cfa_dim = t.values(raw[33421]); cfa = t.values(raw[33422])
    off = t.values(raw[273])[0]; cnt = t.values(raw[279])[0]
    strip = data[off:off + cnt]
    if comp == 1:
        mosaic = np.frombuffer(strip, dtype="<u2", count=w * h).reshape(h, w).astype(np.int64)
    elif comp == 32767:
        curve = sony_curve(t.values(raw[0x7010]))
        if cnt < w * h: raise ValueError("compressed raw shorter than expected")
        mosaic = decode_sony_compressed(strip, w, h, curve)
    else:
        raise ValueError("ARW compression %d isn't supported" % comp)

    # SR2Private (DNGPrivateData in IFD0) -> encrypted SR2SubIFD
    sr2 = {}
    if 50740 in ifd0:
        po = t.u32(ifd0[50740][2]) if ifd0[50740][1] == 4 else None
        priv, _ = t.ifd(po)
        so = t.values(priv[0x7200])[0]; sl = t.values(priv[0x7201])[0]; key = t.u32(priv[0x7221][2])   # 4 bytes, file byte order
        dec = sony_decrypt(data[so:so + sl], key)
        sub2, _ = t.ifd(0, base=so, data=dec)
        for tag, e in sub2.items():
            try: sr2[tag] = t.values(e, data=dec)
            except Exception: sr2[tag] = None
    black = sr2.get(0x7310) or sr2.get(0x7300)
    wb = sr2.get(0x7313)
    white = sr2.get(0x787F)
    return dict(mosaic=mosaic, width=w, height=h, bps=bps, compression=comp, cfa_dim=cfa_dim, cfa=cfa,
                black=black, wb_rggb=wb, white=white, sr2=sr2, meta=meta, tiff=t, ifd0=ifd0, raw_ifd=raw)
