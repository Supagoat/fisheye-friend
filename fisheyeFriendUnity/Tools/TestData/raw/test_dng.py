"""test_dng.py: dng.py's linear DNG of a region of a real photo, read back by tifffile and LibRaw, and its colour against
LibRaw's rendering of the ARW.   python3 test_dng.py [real/DSC01424.ARW]   (writes test-linear.dng here)"""
import time, numpy as np, tifffile
from arw import read_arw
import develop as dv, dng
from libraw_ref import LibRawRef
import os, sys
src = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "real", "DSC01424.ARW")
raw = read_arw(src)
region = (3000, 2000, 1024, 768)                  # x, y, w, h in the visible area (even)
cam = dv.linear_camera_rgb(raw, region)
rgb16 = np.round(cam * 65535).astype(np.uint16)
wb = dv.wb_of(raw)
srgb = dv.render_srgb(cam, wb, dv.ILCE7RM2_XYZ)
thumb = (srgb.reshape(96, 8, 128, 8, 3).mean(axis=(1, 3)) * 255 + 0.5).astype(np.uint8)
info = dict(make="SONY", model="ILCE-7RM2", unique_model="Sony ILCE-7RM2", color_matrix=dv.ILCE7RM2_XYZ,
            as_shot_neutral=list(1 / wb), software="Cinemaphot (test)", datetime="2026:11:27 12:06:33", thumbnail=thumb,
            exif=[(33434, 5, [1, 30]), (34855, 3, [200]), (36864, 7, list(b"0230")), (36867, 2, "2026:11:27 12:06:33")])
t0 = time.time(); data = dng.write_linear_dng(rgb16, info); print("DNG %d bytes, written in %.1f s" % (len(data), time.time() - t0))
open("test-linear.dng", "wb").write(data)

# tifffile: structure and the image as tifffile sees it (it can't decode lossless JPEG tiles itself)
with tifffile.TiffFile("test-linear.dng") as t:
    p0 = t.pages[0]; s = p0.pages[0]
    print("tifffile: IFD0", p0.shape, p0.dtype, "| SubIFD", s.shape, s.dtype, "compression", s.compression.value, "photometric", s.photometric.value, "tiles", s.tilewidth, s.tilelength)
    print("  DNG tags:", {k: p0.tags[k].value for k in (50706, 50707, 50708, 50778) if k in p0.tags})

# LibRaw reads it back
ref = LibRawRef("test-linear.dng")
print("LibRaw:", ref.decoder, "| size", ref.sizes["width"], "x", ref.sizes["height"], "| cam_mul", [round(v, 4) for v in ref.cam_mul[:3]], "(as-shot neutral inverted:", [round(v, 4) for v in wb], ")")
m = ref.mosaic()                                   # raw2image: for LinearRaw all 3 channels
img = ref._raw4[:, :, :3].astype(np.int64)
print("  decoded samples vs written: identical %d of %d, max |diff| %d" % ((img == rgb16).sum(), img.size, np.abs(img - rgb16).max()))
ref.close()

# colour: LibRaw rendering of our DNG vs LibRaw rendering of the ARW, same crop, same white balance, linear sRGB
mul = [wb[0], 1, wb[2], 1]
r1 = LibRawRef("test-linear.dng"); out_dng = r1.process(demosaic=0, wb=mul, color=1).astype(np.float64) / 65535; r1.close()
r2 = LibRawRef(src); out_arw = r2.process(demosaic=3, wb=mul, color=1).astype(np.float64) / 65535; r2.close()
x, y, w, h = region
arw_crop = out_arw[y:y + h, x:x + w]
mine = dv.render_linear_srgb(cam, wb, dv.ILCE7RM2_XYZ)
for name, a in (("LibRaw(our DNG)", out_dng), ("our own rendering", mine)):
    ratio = a.reshape(-1, 3).mean(0) / arw_crop.reshape(-1, 3).mean(0)
    err = np.abs(np.clip(a, 0, 1) ** (1 / 2.2) - np.clip(arw_crop, 0, 1) ** (1 / 2.2))
    print("  %-18s vs LibRaw(ARW, AHD): channel means ratio %s | mean |diff| (gamma) %.4f, 99th pct %.4f" % (name, np.round(ratio, 4), err.mean(), np.percentile(err, 99)))
