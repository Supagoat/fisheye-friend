using System;

namespace FisheyeFriend.Core.Raw
{
    /// <summary>
    /// Bayer demosaicing: Menon, Andriani and Calvagno 2007, "Demosaicing with directional filtering and a posteriori
    /// decision" (IEEE Trans. Image Processing 16(1)), with the paper's refining step. Green is interpolated along rows and
    /// along columns (with a Laplacian correction from the pixel's own colour); each pixel takes the direction whose colour
    /// difference varies least around it; red and blue follow from the colour differences along that direction; the
    /// refining step then smooths the colour differences along the chosen direction once more.
    ///
    /// It works on white-balanced linear data (a neutral grey has equal channels, which the colour differences rely on).
    /// Measured on ground truth made from the apps' test raws (Tools/TestData/raw/bench_demosaic.py) it is as good as
    /// LibRaw's best (DHT, AAHD) and 2-3 dB ahead of AHD. The same, step for step, as demosaic.py's menon(): every step
    /// computes a new plane from the previous ones, as numpy does.
    ///
    /// <see cref="Run"/> demosaics a strip of whole rows; the strip's edges are mirrored as numpy's "mirror" mode does
    /// (which keeps the colour pattern), so a strip that starts at the image's first row (or ends at its last) gives
    /// exactly that edge. Each row depends on at most 8 rows above and below it (checked), so strips that overlap by a
    /// margin of 8 or more rows join without a seam.
    /// </summary>
    internal sealed class Demosaic
    {
        private int _w, _h, _cap;
        // inputs and outputs, and the working planes
        public float[] C, R, G, B;
        private float[] _gh, _gv, _t1, _t2, _t3, _t4, _r2, _b2;
        private bool[] _horizontal;
        private int[] _cfa;
        private int _redRowParity;

        /// <summary>Makes sure the planes hold <paramref name="w"/> x <paramref name="h"/>; C is the mosaic to fill.</summary>
        public void Prepare(int w, int h)
        {
            if (w < 3 || h < 3) throw new ArgumentException("A raw image smaller than 3 x 3 can't be demosaiced.");
            _w = w;
            _h = h;
            int n = w * h;
            if (n <= _cap) return;
            _cap = n;
            C = new float[n];
            R = new float[n];
            G = new float[n];
            B = new float[n];
            _gh = new float[n];
            _gv = new float[n];
            _t1 = new float[n];
            _t2 = new float[n];
            _t3 = new float[n];
            _t4 = new float[n];
            _r2 = new float[n];
            _b2 = new float[n];
            _horizontal = new bool[n];
        }

        private int Mx(int x)
        {
            if (x < 0) x = -x;
            if (x >= _w) x = 2 * _w - 2 - x;
            return x;
        }

        private int My(int y)
        {
            if (y < 0) y = -y;
            if (y >= _h) y = 2 * _h - 2 - y;
            return y;
        }

        /// <summary>The colour at (x, y): 0 red, 1 green, 2 blue.</summary>
        private int Kind(int y, int x)
        {
            return _cfa[((y & 1) << 1) | (x & 1)];
        }

        private bool RedRow(int y)
        {
            return (y & 1) == _redRowParity;
        }

        // the two-tap means, along a row and along a column
        private float Kh(float[] a, int y, int x)
        {
            int r = y * _w;
            return 0.5f * a[r + Mx(x - 1)] + 0.5f * a[r + Mx(x + 1)];
        }

        private float Kv(float[] a, int y, int x)
        {
            return 0.5f * a[My(y - 1) * _w + x] + 0.5f * a[My(y + 1) * _w + x];
        }

        // the three-tap means, along the direction chosen for the pixel
        private float D3(float[] a, int y, int x)
        {
            const float third = 1f / 3f;
            if (_horizontal[y * _w + x])
            {
                int r = y * _w;
                return third * a[r + Mx(x - 1)] + third * a[r + x] + third * a[r + Mx(x + 1)];
            }
            return third * a[My(y - 1) * _w + x] + third * a[y * _w + x] + third * a[My(y + 1) * _w + x];
        }

        /// <summary>
        /// Demosaics C (w x h, white-balanced, as <see cref="Prepare"/> sized it) into R, G and B. <paramref name="cfa"/> is
        /// the colour at (0,0), (0,1), (1,0) and (1,1) of the strip (0 red, 1 green, 2 blue): a Bayer pattern.
        /// </summary>
        public void Run(int[] cfa)
        {
            _cfa = cfa;
            _redRowParity = Array.IndexOf(cfa, 0) >> 1;
            int w = _w, h = _h;
            var c = C;

            // 1. green along rows and columns: the neighbours' mean plus a Laplacian of the pixel's own colour
            for (int y = 0; y < h; y++)
            {
                int r = y * w;
                for (int x = 0; x < w; x++)
                {
                    int i = r + x;
                    if (Kind(y, x) == 1)
                    {
                        _gh[i] = _gv[i] = c[i];
                        continue;
                    }
                    float left2 = c[r + Mx(x - 2)], left1 = c[r + Mx(x - 1)], right1 = c[r + Mx(x + 1)], right2 = c[r + Mx(x + 2)];
                    _gh[i] = (0.5f * left1 + 0.5f * right1) + (-0.25f * left2 + 0.5f * c[i] - 0.25f * right2);
                    float up2 = c[My(y - 2) * w + x], up1 = c[My(y - 1) * w + x], down1 = c[My(y + 1) * w + x], down2 = c[My(y + 2) * w + x];
                    _gv[i] = (0.5f * up1 + 0.5f * down1) + (-0.25f * up2 + 0.5f * c[i] - 0.25f * down2);
                }
            }

            // 2. colour differences (red or blue minus green) along each direction; zero on green pixels
            var ch = _t1;
            var cv = _t2;
            for (int i = 0, y = 0; y < h; y++)
                for (int x = 0; x < w; x++, i++)
                {
                    bool green = Kind(y, x) == 1;
                    ch[i] = green ? 0f : c[i] - _gh[i];
                    cv[i] = green ? 0f : c[i] - _gv[i];
                }

            // 3. how much the difference changes two pixels along
            var dh = _t3;
            var dv = _t4;
            for (int y = 0; y < h; y++)
            {
                int r = y * w, rd = My(y + 2) * w;
                for (int x = 0; x < w; x++)
                {
                    dh[r + x] = Math.Abs(ch[r + x] - ch[r + Mx(x + 2)]);
                    dv[r + x] = Math.Abs(cv[r + x] - cv[rd + x]);
                }
            }

            // 4. summed over a 5 x 5 neighbourhood (zero outside the strip); the smoother direction wins
            for (int y = 0; y < h; y++)
                for (int x = 0; x < w; x++)
                {
                    float sh = At(dh, y - 2, x - 2) + At(dh, y - 2, x) + At(dh, y - 1, x - 1) + 3f * At(dh, y, x - 2) + 3f * At(dh, y, x)
                               + At(dh, y + 1, x - 1) + At(dh, y + 2, x - 2) + At(dh, y + 2, x);
                    float sv = At(dv, y - 2, x - 2) + 3f * At(dv, y - 2, x) + At(dv, y - 2, x + 2) + At(dv, y - 1, x - 1) + At(dv, y - 1, x + 1)
                               + At(dv, y, x - 2) + 3f * At(dv, y, x) + At(dv, y, x + 2);
                    _horizontal[y * w + x] = sv >= sh;
                }

            // 5. green along the chosen direction; red and blue start as the mosaic's own samples
            var g = G;
            var r0 = _t1;
            var b0 = _t2;
            for (int i = 0, y = 0; y < h; y++)
                for (int x = 0; x < w; x++, i++)
                {
                    g[i] = _horizontal[i] ? _gh[i] : _gv[i];
                    int k = Kind(y, x);
                    r0[i] = k == 0 ? c[i] : 0f;
                    b0[i] = k == 2 ? c[i] : 0f;
                }

            // 6. red and blue on the green pixels: their row's (or column's) neighbours, as colour differences
            var r1 = _t3;
            var b1 = _t4;
            for (int i = 0, y = 0; y < h; y++)
            {
                bool redRow = RedRow(y);
                for (int x = 0; x < w; x++, i++)
                {
                    bool green = Kind(y, x) == 1;
                    r1[i] = green && redRow ? g[i] + Kh(r0, y, x) - Kh(g, y, x) : r0[i];
                    b1[i] = green && !redRow ? g[i] + Kh(b0, y, x) - Kh(g, y, x) : b0[i];
                }
            }
            var r2 = _r2;
            var b2 = _b2;
            for (int i = 0, y = 0; y < h; y++)
            {
                bool redRow = RedRow(y);
                for (int x = 0; x < w; x++, i++)
                {
                    bool green = Kind(y, x) == 1;
                    r2[i] = green && !redRow ? g[i] + Kv(r1, y, x) - Kv(g, y, x) : r1[i];
                    b2[i] = green && redRow ? g[i] + Kv(b1, y, x) - Kv(g, y, x) : b1[i];
                }
            }

            // 7. red on blue pixels and blue on red ones, along the chosen direction
            var r3 = _t1;
            for (int i = 0, y = 0; y < h; y++)
                for (int x = 0; x < w; x++, i++)
                {
                    if (Kind(y, x) != 2)
                    {
                        r3[i] = r2[i];
                        continue;
                    }
                    r3[i] = _horizontal[i] ? b2[i] + Kh(r2, y, x) - Kh(b2, y, x) : b2[i] + Kv(r2, y, x) - Kv(b2, y, x);
                }
            var b3 = _t2;
            for (int i = 0, y = 0; y < h; y++)
                for (int x = 0; x < w; x++, i++)
                {
                    if (Kind(y, x) != 0)
                    {
                        b3[i] = b2[i];
                        continue;
                    }
                    b3[i] = _horizontal[i] ? r3[i] + Kh(b2, y, x) - Kh(r3, y, x) : r3[i] + Kv(b2, y, x) - Kv(r3, y, x);
                }

            // 8. refining: green on red and blue pixels from the colour difference smoothed along the direction
            var rg = _t3;
            var bg = _t4;
            for (int i = 0; i < w * h; i++)
            {
                rg[i] = r3[i] - g[i];
                bg[i] = b3[i] - g[i];
            }
            var g2 = _gh;
            for (int i = 0, y = 0; y < h; y++)
                for (int x = 0; x < w; x++, i++)
                {
                    int k = Kind(y, x);
                    g2[i] = k == 0 ? r3[i] - D3(rg, y, x) : k == 2 ? b3[i] - D3(bg, y, x) : g[i];
                }
            //    red and blue on green pixels, from the new colour differences across them
            for (int i = 0; i < w * h; i++)
            {
                rg[i] = r3[i] - g2[i];
                bg[i] = b3[i] - g2[i];
            }
            var r4 = _r2;
            var b4 = _b2;
            for (int i = 0, y = 0; y < h; y++)
            {
                bool redRow = RedRow(y);
                for (int x = 0; x < w; x++, i++)
                {
                    if (Kind(y, x) != 1)
                    {
                        r4[i] = r3[i];
                        b4[i] = b3[i];
                        continue;
                    }
                    r4[i] = redRow ? g2[i] + Kh(rg, y, x) : g2[i] + Kv(rg, y, x);
                    b4[i] = redRow ? g2[i] + Kv(bg, y, x) : g2[i] + Kh(bg, y, x);
                }
            }
            //    red on blue pixels and blue on red ones, from red minus blue along the direction
            var rb = _t3;
            for (int i = 0; i < w * h; i++) rb[i] = r4[i] - b4[i];
            var r5 = R;
            var b5 = B;
            for (int i = 0, y = 0; y < h; y++)
                for (int x = 0; x < w; x++, i++)
                    r5[i] = Kind(y, x) == 2 ? b4[i] + D3(rb, y, x) : r4[i];
            for (int i = 0, y = 0; y < h; y++)
                for (int x = 0; x < w; x++, i++)
                    b5[i] = Kind(y, x) == 0 ? r5[i] - D3(rb, y, x) : b4[i];
            Array.Copy(g2, G, w * h);
        }

        private float At(float[] a, int y, int x)
        {
            if (y < 0 || y >= _h || x < 0 || x >= _w) return 0f;
            return a[y * _w + x];
        }
    }
}
