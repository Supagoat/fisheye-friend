"""
dng.py: a linear DNG writer, the mirror of the C# DngWriter.

  write_linear_dng(rgb16, info) -> bytes

rgb16: uint16 (h, w, 3), linear camera-native RGB, black 0, white 65535 (demosaiced, not white-balanced).
info: make, model, unique_model, color_matrix (3x3, XYZ -> camera, D65), as_shot_neutral (3), software, datetime,
      exif (list of (tag, type, values)), thumbnail (uint8 (h', w', 3), sRGB), crop (x, y, w, h; default the whole)

Layout (little-endian TIFF):
  IFD0     the thumbnail (NewSubFileType 1, 8-bit RGB, one strip) and the DNG tags for the whole file
  SubIFD   the image: LinearRaw (34892), 3 x 16 bits, lossless JPEG (7) tiles of 256 x 256 (one strip if narrower)
  EXIF     the camera's EXIF tags
"""
import struct
import numpy as np
import lj92

BYTE, ASCII, SHORT, LONG, RATIONAL, UNDEFINED, SRATIONAL = 1, 2, 3, 4, 5, 7, 10
TILE = 256


def rationals(vals, signed=False, den=10000):
    out = []
    for v in vals:
        out += [int(round(v * den)), den]
    return out


def pack(typ, vals):
    if typ == ASCII:
        b = vals.encode("latin-1") + b"\0"; return b, len(b)
    if typ in (BYTE, UNDEFINED):
        b = bytes(vals); return b, len(b)
    fmt = {SHORT: "H", LONG: "I", RATIONAL: "I", SRATIONAL: "i"}[typ]
    b = struct.pack("<" + fmt * len(vals), *vals)
    return b, len(vals) // (2 if typ in (RATIONAL, SRATIONAL) else 1)


class Ifd:
    def __init__(self): self.entries = {}
    def add(self, tag, typ, vals): self.entries[tag] = (typ, vals)


def layout(ifds, blobs):
    """ifds: list of Ifd in file order; values may be ('offset', key) placeholders resolved after layout.
    blobs: {key: bytes} placed after the directories. Returns the file."""
    # first pass: sizes
    pos = 8
    ifd_pos = []
    for ifd in ifds:
        ifd_pos.append(pos)
        n = len(ifd.entries)
        pos += 2 + 12 * n + 4
        for tag, (typ, vals) in sorted(ifd.entries.items()):
            size = len(pack(typ, [0] * len(vals) if isinstance(vals, list) and vals and isinstance(vals[0], tuple) else vals)[0]) \
                if not (isinstance(vals, list) and vals and isinstance(vals[0], tuple)) else 4 * len(vals)
            if size > 4: pos += size + (size & 1)
    blob_pos = {}
    for key, b in blobs.items():
        blob_pos[key] = pos; pos += len(b) + (len(b) & 1)
    resolve = lambda v: blob_pos[v[1]] if isinstance(v, tuple) and v[0] == "blob" else (ifd_pos[v[1]] if isinstance(v, tuple) else v)
    out = bytearray(b"II*\0" + struct.pack("<I", ifd_pos[0]))
    for i, ifd in enumerate(ifds):
        items = sorted(ifd.entries.items())
        dirb = bytearray(struct.pack("<H", len(items)))
        data = bytearray()
        data_start = ifd_pos[i] + 2 + 12 * len(items) + 4
        for tag, (typ, vals) in items:
            if isinstance(vals, list) and vals and isinstance(vals[0], tuple): vals = [resolve(v) for v in vals]
            b, count = pack(typ, vals)
            if len(b) <= 4:
                dirb += struct.pack("<HHI", tag, typ, count) + b.ljust(4, b"\0")
            else:
                dirb += struct.pack("<HHII", tag, typ, count, data_start + len(data))
                data += b + (b"\0" if len(b) & 1 else b"")
        dirb += struct.pack("<I", 0)
        assert len(out) == ifd_pos[i], (len(out), ifd_pos[i])
        out += dirb + data
    for key, b in blobs.items():
        assert len(out) == blob_pos[key]
        out += b + (b"\0" if len(b) & 1 else b"")
    return bytes(out)


def write_linear_dng(rgb16, info):
    h, w, _ = rgb16.shape
    th = info["thumbnail"]; tth, ttw, _ = th.shape
    # 256 x 256 tiles, edges padded by repeating the last row / column; a picture narrower than a tile is one strip
    # (LibRaw and dcraw misplace the samples of a tile wider than the picture)
    striped = w < TILE
    bw, bh = (w, h) if striped else (TILE, TILE)
    ty, tx = (h + bh - 1) // bh, (w + bw - 1) // bw
    padded = np.pad(rgb16, ((0, ty * bh - h), (0, tx * bw - w), (0, 0)), mode="edge")
    blobs = {"thumb": th.astype(np.uint8).tobytes()}
    tiles = []
    for j in range(ty):
        for i in range(tx):
            key = "tile%d_%d" % (j, i)
            blobs[key] = lj92.encode(padded[j * bh:(j + 1) * bh, i * bw:(i + 1) * bw])
            tiles.append(key)
    ifd0, sub, exif = Ifd(), Ifd(), Ifd()
    ifd0.add(254, LONG, [1]); ifd0.add(256, LONG, [ttw]); ifd0.add(257, LONG, [tth])
    ifd0.add(258, SHORT, [8, 8, 8]); ifd0.add(259, SHORT, [1]); ifd0.add(262, SHORT, [2])
    ifd0.add(271, ASCII, info["make"]); ifd0.add(272, ASCII, info["model"])
    ifd0.add(273, LONG, [("blob", "thumb")]); ifd0.add(274, SHORT, [1]); ifd0.add(277, SHORT, [3])
    ifd0.add(278, LONG, [tth]); ifd0.add(279, LONG, [len(blobs["thumb"])]); ifd0.add(284, SHORT, [1])
    ifd0.add(305, ASCII, info["software"]); ifd0.add(306, ASCII, info["datetime"])
    ifd0.add(330, LONG, [("ifd", 1)]); ifd0.add(34665, LONG, [("ifd", 2)])
    ifd0.add(50706, BYTE, [1, 4, 0, 0]); ifd0.add(50707, BYTE, [1, 1, 0, 0])
    ifd0.add(50708, ASCII, info["unique_model"])
    ifd0.add(50721, SRATIONAL, rationals(np.asarray(info["color_matrix"]).ravel()))
    ifd0.add(50728, RATIONAL, rationals(info["as_shot_neutral"], den=1000000))
    ifd0.add(50778, SHORT, [21])
    sub.add(254, LONG, [0]); sub.add(256, LONG, [w]); sub.add(257, LONG, [h])
    sub.add(258, SHORT, [16, 16, 16]); sub.add(259, SHORT, [7]); sub.add(262, SHORT, [34892])
    sub.add(277, SHORT, [3]); sub.add(284, SHORT, [1])
    if striped:
        sub.add(273, LONG, [("blob", k) for k in tiles]); sub.add(278, LONG, [h]); sub.add(279, LONG, [len(blobs[k]) for k in tiles])
    else:
        sub.add(322, LONG, [TILE]); sub.add(323, LONG, [TILE])
        sub.add(324, LONG, [("blob", k) for k in tiles]); sub.add(325, LONG, [len(blobs[k]) for k in tiles])
    sub.add(50714, SHORT, [0, 0, 0]); sub.add(50717, SHORT, [65535, 65535, 65535])
    crop = info.get("crop", (0, 0, w, h))
    sub.add(50718, RATIONAL, [1, 1, 1, 1]); sub.add(50719, LONG, list(crop[:2])); sub.add(50720, LONG, list(crop[2:]))
    for tag, typ, vals in info.get("exif", []): exif.add(tag, typ, vals)
    return layout([ifd0, sub, exif], blobs)
