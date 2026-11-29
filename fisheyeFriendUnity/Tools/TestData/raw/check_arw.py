import sys, time, numpy as np
from arw import read_arw
from libraw_ref import LibRawRef
for path in sys.argv[1:]:
    t0 = time.time(); r = read_arw(path); t1 = time.time()
    print(path, "decoded in %.1f s" % (t1 - t0), "| compression", r["compression"], "| cfa", r["cfa_dim"], r["cfa"])
    print("  SR2 tags:", sorted(hex(k) for k in r["sr2"]))
    print("  black", r["black"], "| white", r["white"], "| WB RGGB", r["wb_rggb"])
    ref = LibRawRef(path); m = ref.mosaic(); h, w = m.shape
    mine = r["mosaic"][:h, :w]
    d = np.abs(mine - m.astype(np.int64))
    print("  vs LibRaw (%dx%d visible): identical %d of %d, max |diff| %d" % (w, h, int((d == 0).sum()), d.size, int(d.max())))
    if d.max():
        ys, xs = np.nonzero(d); print("  first differences at", list(zip(ys[:5], xs[:5])), "mine", mine[ys[:5], xs[:5]], "libraw", m[ys[:5], xs[:5]])
        print("  ratio mine/libraw at a few points", (mine[ys[:5], xs[:5]] / np.maximum(1, m[ys[:5], xs[:5]])))
    ref.close()
