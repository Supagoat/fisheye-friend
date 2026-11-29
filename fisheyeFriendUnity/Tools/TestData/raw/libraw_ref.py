"""
libraw_ref.py: LibRaw (the system's libraw) driven through ctypes, as the reference for the ARW decoder.

  ref = LibRawRef(path)       opens and unpacks
  ref.sizes                   raw/visible sizes and margins
  ref.mosaic()                the visible area's raw values (uint16, height x width), black not subtracted
  ref.black()                 black level per CFA colour, measured with libraw_subtract_black
  ref.cam_mul, ref.pre_mul, ref.rgb_cam, ref.maximum, ref.filters
  ref.process(...)            LibRaw's own rendering (uint16 RGB)
"""
import ctypes, ctypes.util
import numpy as np

def _load():
    """The system's LibRaw: libraw.so.23 (Linux), or a Homebrew or system libraw on macOS."""
    names = ["libraw.so.23", ctypes.util.find_library("raw"), "/opt/homebrew/lib/libraw.dylib", "/usr/local/lib/libraw.dylib"]
    for n in names:
        if not n: continue
        try: return ctypes.CDLL(n)
        except OSError: pass
    raise OSError("LibRaw isn't installed (looked for %s)" % ", ".join(n for n in names if n))


lib = _load()
lib.libraw_init.restype = ctypes.c_void_p
lib.libraw_init.argtypes = [ctypes.c_uint]
for name in ("libraw_open_file",):
    getattr(lib, name).argtypes = [ctypes.c_void_p, ctypes.c_char_p]
for name in ("libraw_unpack", "libraw_raw2image", "libraw_subtract_black", "libraw_dcraw_process",
             "libraw_get_raw_height", "libraw_get_raw_width", "libraw_get_iheight", "libraw_get_iwidth",
             "libraw_get_color_maximum"):
    getattr(lib, name).argtypes = [ctypes.c_void_p]
    getattr(lib, name).restype = ctypes.c_int
lib.libraw_close.argtypes = [ctypes.c_void_p]
lib.libraw_get_cam_mul.argtypes = [ctypes.c_void_p, ctypes.c_int]
lib.libraw_get_cam_mul.restype = ctypes.c_float
lib.libraw_get_pre_mul.argtypes = [ctypes.c_void_p, ctypes.c_int]
lib.libraw_get_pre_mul.restype = ctypes.c_float
lib.libraw_get_rgb_cam.argtypes = [ctypes.c_void_p, ctypes.c_int, ctypes.c_int]
lib.libraw_get_rgb_cam.restype = ctypes.c_float
lib.libraw_version.restype = ctypes.c_char_p
lib.libraw_unpack_function_name.argtypes = [ctypes.c_void_p]
lib.libraw_unpack_function_name.restype = ctypes.c_char_p
lib.libraw_COLOR.argtypes = [ctypes.c_void_p, ctypes.c_int, ctypes.c_int]
lib.libraw_COLOR.restype = ctypes.c_int
for name in ("libraw_set_output_bps", "libraw_set_no_auto_bright", "libraw_set_output_color", "libraw_set_demosaic",
             "libraw_set_highlight"):
    getattr(lib, name).argtypes = [ctypes.c_void_p, ctypes.c_int]
lib.libraw_set_gamma.argtypes = [ctypes.c_void_p, ctypes.c_int, ctypes.c_float]
lib.libraw_set_user_mul.argtypes = [ctypes.c_void_p, ctypes.c_int, ctypes.c_float]
lib.libraw_dcraw_make_mem_image.restype = ctypes.c_void_p
lib.libraw_dcraw_make_mem_image.argtypes = [ctypes.c_void_p, ctypes.POINTER(ctypes.c_int)]
lib.libraw_dcraw_clear_mem.argtypes = [ctypes.c_void_p]


class LibRawRef:
    def __init__(self, path):
        self.lr = lib.libraw_init(0)
        if lib.libraw_open_file(self.lr, path.encode()) != 0: raise IOError("libraw_open_file failed")
        if lib.libraw_unpack(self.lr) != 0: raise IOError("libraw_unpack failed")
        base = self.lr
        u16 = lambda off: ctypes.c_ushort.from_address(base + off).value
        # libraw_data_t starts with ushort (*image)[4], then libraw_image_sizes_t
        self.sizes = dict(raw_height=u16(8), raw_width=u16(10), height=u16(12), width=u16(14),
                          top_margin=u16(16), left_margin=u16(18), iheight=u16(20), iwidth=u16(22))
        assert self.sizes["raw_height"] == lib.libraw_get_raw_height(self.lr), "struct layout assumption"
        assert self.sizes["raw_width"] == lib.libraw_get_raw_width(self.lr), "struct layout assumption"
        self.cam_mul = [lib.libraw_get_cam_mul(self.lr, i) for i in range(4)]
        self.pre_mul = [lib.libraw_get_pre_mul(self.lr, i) for i in range(4)]
        self.rgb_cam = [[lib.libraw_get_rgb_cam(self.lr, i, j) for j in range(4)] for i in range(3)]
        self.maximum = lib.libraw_get_color_maximum(self.lr)
        self.decoder = lib.libraw_unpack_function_name(self.lr).decode()
        self.cfa = [[lib.libraw_COLOR(self.lr, r, c) for c in range(2)] for r in range(2)]

    def _image(self):
        h, w = lib.libraw_get_iheight(self.lr), lib.libraw_get_iwidth(self.lr)
        ptr = ctypes.c_void_p.from_address(self.lr).value
        buf = (ctypes.c_ushort * (h * w * 4)).from_address(ptr)
        return np.ctypeslib.as_array(buf).reshape(h, w, 4).copy()

    def mosaic(self):
        """The visible area's raw values: each pixel's own colour channel after raw2image."""
        if lib.libraw_raw2image(self.lr) != 0: raise IOError("raw2image failed")
        img = self._image()
        self._raw4 = img
        return img.max(axis=2)          # raw2image fills only the pixel's own channel (others 0)

    def black(self):
        """Black per CFA colour: the drop subtract_black makes on pixels well above black."""
        before = self._raw4 if hasattr(self, "_raw4") else (self.mosaic(), self._raw4)[1]
        lib.libraw_subtract_black(self.lr)
        after = self._image()
        out = {}
        for ch in range(4):
            b, a = before[:, :, ch], after[:, :, ch]
            m = b > 4000
            if m.any():
                d = (b[m].astype(np.int64) - a[m].astype(np.int64))
                out[ch] = (int(d.min()), int(d.max()))
        return out

    def process(self, demosaic=0, wb=None, gamma=(1.0, 1.0), color=1, bps=16, highlight=0):
        lib.libraw_set_output_bps(self.lr, bps)
        lib.libraw_set_no_auto_bright(self.lr, 1)
        lib.libraw_set_output_color(self.lr, color)
        lib.libraw_set_demosaic(self.lr, demosaic)
        lib.libraw_set_highlight(self.lr, highlight)
        lib.libraw_set_gamma(self.lr, 0, gamma[0]); lib.libraw_set_gamma(self.lr, 1, gamma[1])
        if wb is not None:
            for i, v in enumerate(wb): lib.libraw_set_user_mul(self.lr, i, v)
        if lib.libraw_dcraw_process(self.lr) != 0: raise IOError("dcraw_process failed")
        err = ctypes.c_int(0)
        p = lib.libraw_dcraw_make_mem_image(self.lr, ctypes.byref(err))
        # libraw_processed_image_t: int type; ushort height, width, colors, bits; unsigned data_size; uchar data[]
        h = ctypes.c_ushort.from_address(p + 4).value; w = ctypes.c_ushort.from_address(p + 6).value
        colors = ctypes.c_ushort.from_address(p + 8).value; bits = ctypes.c_ushort.from_address(p + 10).value
        size = ctypes.c_uint.from_address(p + 12).value
        data = (ctypes.c_ubyte * size).from_address(p + 16)
        arr = np.frombuffer(bytes(data), dtype=np.uint16 if bits == 16 else np.uint8).reshape(h, w, colors).copy()
        lib.libraw_dcraw_clear_mem(ctypes.c_void_p(p))
        return arr

    def close(self):
        lib.libraw_close(self.lr)


if __name__ == "__main__":
    import sys
    print("LibRaw", lib.libraw_version().decode())
    for path in sys.argv[1:]:
        r = LibRawRef(path)
        print(path)
        print("  decoder", r.decoder, "| sizes", r.sizes)
        print("  cfa (colour index per 2x2)", r.cfa, "| maximum", r.maximum)
        print("  cam_mul", [round(v, 3) for v in r.cam_mul], "| pre_mul", [round(v, 5) for v in r.pre_mul])
        print("  rgb_cam", [[round(v, 4) for v in row[:3]] for row in r.rgb_cam])
        m = r.mosaic()
        print("  mosaic", m.shape, m.dtype, "min", m.min(), "max", m.max(), "mean", round(float(m.mean()), 2))
        print("  black per channel (min, max of the drop):", r.black())
        r.close()
