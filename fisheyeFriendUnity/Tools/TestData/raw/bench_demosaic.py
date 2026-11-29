"""Demosaic benchmark on ground truth binned from DSC01424 (see demosaic.py), with LibRaw's own demosaics as yardsticks."""
import ctypes, os, sys, time
import numpy as np
import demosaic as dm
from arw import read_arw
from libraw_ref import lib

path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "real", "DSC01424.ARW")
r = read_arw(path)
mos = r["mosaic"][8:8 + 5304, 8:8 + 7952]
wb = np.array([2516 / 1024, 1.0, 1620 / 1024])
white = 16383 if r["compression"] == 1 else 16250
full = dm.bilinear(np.clip((mos.astype(np.float64) - 512) / (white - 512), 0, 1))
# co-sited truth: full-resolution (bilinear) colour, averaged over 4 x 4 blocks
truth = full.reshape(5304 // 4, 4, 7952 // 4, 4, 3).mean(axis=(1, 3)); del full
truth = truth * wb                                       # demosaic on white-balanced data, as raw converters do
cfa = dm.mosaic(truth)
H, W = cfa.shape

# detailed tiles: the 12 of 128 x 128 with the most gradient energy in the truth's (gamma) green, no clipping
tg = np.clip(truth[:, :, 1], 0, 1) ** (1 / 2.2)
grad = np.abs(np.diff(tg, axis=0))[:, :-1] + np.abs(np.diff(tg, axis=1))[:-1, :]
tiles = []
for y in range(16, H - 144, 128):
    for x in range(16, W - 144, 128):
        if (truth[y:y + 128, x:x + 128] / wb).max() < 0.98: tiles.append((grad[y:y + 128, x:x + 128].mean(), y, x))
tiles = sorted(tiles, reverse=True)[:12]

def report(name, est, secs):
    one = np.ones(3)
    whole = dm.score(est, truth, one)
    det = np.mean([dm.score(est[y - 8:y + 136, x - 8:x + 136], truth[y - 8:y + 136, x - 8:x + 136], one)[3] for _, y, x in tiles])
    print("  %-26s whole %.2f dB (R %.2f G %.2f B %.2f) | detailed tiles %.2f dB | %.1f s" % (name, whole[3], whole[0], whole[1], whole[2], det, secs))

print("truth %dx%d (4x4 blocks of %s), 12 detailed tiles of 128 x 128" % (W, H, path.split("/")[-1]))
for name, fn in [("bilinear", dm.bilinear), ("Malvar-He-Cutler", dm.malvar),
                 ("Menon 2007, no refining", lambda c: dm.menon(c, False)), ("Menon 2007 + refining", dm.menon)]:
    t0 = time.time(); est = fn(cfa); report(name, est, time.time() - t0)

# LibRaw's demosaics on the same mosaic (open_bayer, raw colour, linear, no white balance)
lib.libraw_open_bayer.argtypes = [ctypes.c_void_p, ctypes.c_char_p, ctypes.c_uint, ctypes.c_ushort, ctypes.c_ushort,
                                  ctypes.c_ushort, ctypes.c_ushort, ctypes.c_ushort, ctypes.c_ushort,
                                  ctypes.c_ubyte, ctypes.c_ubyte, ctypes.c_uint, ctypes.c_uint, ctypes.c_uint]
data16 = np.round(np.clip(dm.mosaic(truth / wb) / 2.5, 0, 1) * 65535).astype("<u2").tobytes()   # LibRaw white-balances itself; /2.5 so nothing clips
from libraw_ref import LibRawRef
for q, name in [(0, "LibRaw linear"), (1, "LibRaw VNG"), (2, "LibRaw PPG"), (3, "LibRaw AHD"), (4, "LibRaw DCB"),
                (11, "LibRaw DHT"), (12, "LibRaw AAHD")]:
    try:
        lr = lib.libraw_init(0)
        rc = lib.libraw_open_bayer(lr, data16, len(data16), W, H, 0, 0, 0, 0, 0, 0x94, 0, 0, 0)
        if rc != 0: print("  %s: open_bayer failed (%d)" % (name, rc)); continue
        lib.libraw_unpack(lr)
        ref = LibRawRef.__new__(LibRawRef); ref.lr = lr
        t0 = time.time()
        out = ref.process(demosaic=q, wb=[wb[0], 1, wb[2], 1], color=0, gamma=(1.0, 1.0)).astype(np.float64) / 65535
        secs = time.time() - t0
        if out.shape[:2] != (H, W): print("  %s: size %s" % (name, out.shape)); continue
        # LibRaw scales to its own maximum: fit one gain per channel on the truth
        g = [(out[:, :, c] * truth[:, :, c]).sum() / (out[:, :, c] ** 2).sum() for c in range(3)]
        report(name + " (gains %.3f %.3f %.3f)" % tuple(g), out * np.array(g), secs)
        lib.libraw_close(lr)
    except Exception as e:
        print("  %s: %s" % (name, e))
