"""
develop.py: ARW -> linear camera RGB (the mirror of the C# RawDevelop), and the sRGB rendering used for display,
thumbnails and JPEG/PNG/TIFF output.

  linear_camera_rgb(raw, region=None)  -> float (h, w, 3) in [0, 1]: normalised, white-balanced and clipped at 1, demosaiced (Menon),
                                          the white balance divided out again, clipped; the camera's crop or a region
  render_srgb(cam, wb, cam_xyz)        -> float sRGB-encoded in [0, 1]
"""
import numpy as np
import demosaic as dm

XYZ_RGB = np.array([[0.412453, 0.357580, 0.180423], [0.212671, 0.715160, 0.072169], [0.019334, 0.119193, 0.950227]])
ILCE7RM2_XYZ = np.array([6629, -1900, -483, -4618, 12349, 2550, -622, 1381, 6514]).reshape(3, 3) / 10000.0
CROP = (8, 8, 7952, 5304)          # x, y, width, height within the visible 7968 x 5320


def white_for(raw):
    return 16383 if raw["compression"] == 1 else 16250


def wb_of(raw):
    r, g1, g2, b = raw["wb_rggb"]
    return np.array([r / g1, 1.0, b / g1])


def linear_camera_rgb(raw, region=None, margin=16):
    black = raw["black"][0]; white = white_for(raw)
    vis = raw["mosaic"][:5320, :7968]
    x, y, w, h = region if region else CROP
    # demosaic a margin around the region (even, to keep the CFA phase), clipped to the visible area
    y0, x0 = max(0, y - margin), max(0, x - margin)
    y1, x1 = min(vis.shape[0], y + h + margin), min(vis.shape[1], x + w + margin)
    assert y0 % 2 == 0 and x0 % 2 == 0
    m = np.clip((vis[y0:y1, x0:x1].astype(np.float64) - black) / (white - black), 0, 1)
    wb = wb_of(raw)
    rm, gm, bm = dm.masks(m.shape)
    m = np.minimum(m * np.where(rm, wb[0], np.where(bm, wb[2], 1.0)), 1.0)   # saturated in every channel after the white balance (as dcraw)
    rgb = dm.menon(m, True) / wb
    return np.clip(rgb[y - y0:y - y0 + h, x - x0:x - x0 + w], 0, 1)


def rgb_cam(cam_xyz):
    cam_rgb = cam_xyz @ XYZ_RGB
    cam_rgb = cam_rgb / cam_rgb.sum(axis=1, keepdims=True)
    return np.linalg.inv(cam_rgb)


def srgb_encode(v):
    v = np.clip(v, 0, 1)
    return np.where(v <= 0.0031308, 12.92 * v, 1.055 * np.power(v, 1 / 2.4) - 0.055)


def render_linear_srgb(cam, wb, cam_xyz):
    return np.clip((cam * wb) @ rgb_cam(cam_xyz).T, 0, 1)


def render_srgb(cam, wb, cam_xyz):
    return srgb_encode(render_linear_srgb(cam, wb, cam_xyz))
