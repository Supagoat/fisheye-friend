"""
demosaic.py: candidate demosaics for RGGB raw data (linear, float), and the benchmark that picks one.

  bilinear(cfa)                  the baseline
  malvar(cfa)                    Malvar, He & Cutler 2004: 5x5 gradient-corrected linear filters
  menon(cfa, refine)             Menon, Andriani & Calvagno 2007 (DDFAPD): directional green, a posteriori decision
                                 per pixel (horizontal or vertical), colour differences along that direction;
                                 optionally the paper's refining step

The benchmark: ground truth = the raw's own 2x2 cells binned to full RGB (R, mean G, B), half resolution, linear;
mosaic it again, demosaic, compare (white-balanced, gamma 1/2.2) inside a border.
"""
import numpy as np
from scipy.ndimage import convolve, convolve1d


def masks(shape):
    r = np.zeros(shape, bool); g = np.zeros(shape, bool); b = np.zeros(shape, bool)
    r[0::2, 0::2] = True; g[0::2, 1::2] = True; g[1::2, 0::2] = True; b[1::2, 1::2] = True
    return r, g, b


def mosaic(rgb):
    r, g, b = masks(rgb.shape[:2])
    return np.where(r, rgb[:, :, 0], np.where(g, rgb[:, :, 1], rgb[:, :, 2]))


def cv(x, k): return convolve(x, np.asarray(k, float), mode="mirror")
def ch(x, k): return convolve1d(x, np.asarray(k, float), axis=1, mode="mirror")
def cvv(x, k): return convolve1d(x, np.asarray(k, float), axis=0, mode="mirror")


def bilinear(cfa):
    r, g, b = masks(cfa.shape)
    kg = np.array([[0, 1, 0], [1, 4, 1], [0, 1, 0]]) / 4
    krb = np.array([[1, 2, 1], [2, 4, 2], [1, 2, 1]]) / 4
    return np.dstack([cv(cfa * r, krb), cv(cfa * g, kg), cv(cfa * b, krb)])


def malvar(cfa):
    r, g, b = masks(cfa.shape)
    GR = np.array([[0, 0, -1, 0, 0], [0, 0, 2, 0, 0], [-1, 2, 4, 2, -1], [0, 0, 2, 0, 0], [0, 0, -1, 0, 0]]) / 8
    Rg_rrow = np.array([[0, 0, .5, 0, 0], [0, -1, 0, -1, 0], [-1, 4, 5, 4, -1], [0, -1, 0, -1, 0], [0, 0, .5, 0, 0]]) / 8
    Rg_brow = Rg_rrow.T
    Rb = np.array([[0, 0, -1.5, 0, 0], [0, 2, 0, 2, 0], [-1.5, 0, 6, 0, -1.5], [0, 2, 0, 2, 0], [0, 0, -1.5, 0, 0]]) / 8
    G = np.where(g, cfa, cv(cfa, GR))
    rrow = np.zeros(cfa.shape, bool); rrow[0::2, :] = True
    brow = ~rrow
    a, c, d = cv(cfa, Rg_rrow), cv(cfa, Rg_brow), cv(cfa, Rb)
    R = np.where(r, cfa, np.where(g & rrow, a, np.where(g & brow, c, d)))
    B = np.where(b, cfa, np.where(g & brow, a, np.where(g & rrow, c, d)))
    return np.dstack([R, G, B])


def menon(cfa, refine=True):
    rm, gm, bm = masks(cfa.shape)
    h0 = [0, .5, 0, .5, 0]; h1 = [-.25, 0, .5, 0, -.25]
    R, G, B = cfa * rm, cfa * gm, cfa * bm
    GH = np.where(gm, cfa, ch(cfa, h0) + ch(cfa, h1))
    GV = np.where(gm, cfa, cvv(cfa, h0) + cvv(cfa, h1))
    CH = np.where(rm, R - GH, np.where(bm, B - GH, 0))
    CV = np.where(rm, R - GV, np.where(bm, B - GV, 0))
    DH = np.abs(CH - np.pad(CH, ((0, 0), (0, 2)), mode="reflect")[:, 2:])
    DV = np.abs(CV - np.pad(CV, ((0, 2), (0, 0)), mode="reflect")[2:, :])
    k = np.array([[0, 0, 1, 0, 1], [0, 0, 0, 1, 0], [0, 0, 3, 0, 3], [0, 0, 0, 1, 0], [0, 0, 1, 0, 1]], float)
    dH = convolve(DH, k, mode="constant"); dV = convolve(DV, k.T, mode="constant")
    M = dV >= dH                                   # True: horizontal
    G = np.where(M, GH, GV)
    rrow = np.zeros(cfa.shape, bool); rrow[0::2, :] = True
    brow = ~rrow
    kb = [.5, 0, .5]
    R = np.where(gm & rrow, G + ch(R, kb) - ch(G, kb), R)
    R = np.where(gm & brow, G + cvv(R, kb) - cvv(G, kb), R)
    B = np.where(gm & brow, G + ch(B, kb) - ch(G, kb), B)
    B = np.where(gm & rrow, G + cvv(B, kb) - cvv(G, kb), B)
    R = np.where(bm, np.where(M, B + ch(R, kb) - ch(B, kb), B + cvv(R, kb) - cvv(B, kb)), R)
    B = np.where(rm, np.where(M, R + ch(B, kb) - ch(R, kb), R + cvv(B, kb) - cvv(R, kb)), B)
    if refine:
        R, G, B = menon_refine(R, G, B, rm, gm, bm, M)
    return np.dstack([R, G, B])


def menon_refine(R, G, B, rm, gm, bm, M):
    fir = [1 / 3, 1 / 3, 1 / 3]
    d = lambda x: np.where(M, ch(x, fir), cvv(x, fir))
    # green at red and blue pixels, from the colour difference smoothed along the chosen direction
    G = np.where(rm, R - d(R - G), np.where(bm, B - d(B - G), G))
    # red and blue at green pixels: the colour difference of the two neighbours across
    rrow = np.zeros(R.shape, bool); rrow[0::2, :] = True
    rcol = np.zeros(R.shape, bool); rcol[:, 0::2] = True
    kb = [.5, 0, .5]
    RG, BG = R - G, B - G
    R = np.where(gm & ~rrow, G + cvv(RG, kb), np.where(gm & rrow, G + ch(RG, kb), R))
    B = np.where(gm & rrow, G + cvv(BG, kb), np.where(gm & ~rrow, G + ch(BG, kb), B))
    # red at blue and blue at red, from R - B along the chosen direction
    RB = R - B
    R = np.where(bm, B + d(RB), R)
    B = np.where(rm, R - d(RB), B)
    return R, G, B


def binned_truth(mosaic16, black, white, wb):
    m = np.clip((mosaic16.astype(np.float64) - black) / (white - black), 0, 1)
    R = m[0::2, 0::2]; G = (m[0::2, 1::2] + m[1::2, 0::2]) / 2; B = m[1::2, 1::2]
    return np.dstack([R, G, B])


def score(est, truth, wb, border=8):
    """PSNR (dB) per channel and overall, white-balanced and gamma-encoded (1/2.2), clipped to [0, 1]."""
    e = np.clip(est * wb, 0, 1) ** (1 / 2.2); t = np.clip(truth * wb, 0, 1) ** (1 / 2.2)
    e = e[border:-border, border:-border]; t = t[border:-border, border:-border]
    mse = ((e - t) ** 2).mean(axis=(0, 1))
    return [10 * np.log10(1 / m) for m in mse] + [10 * np.log10(1 / mse.mean())]
