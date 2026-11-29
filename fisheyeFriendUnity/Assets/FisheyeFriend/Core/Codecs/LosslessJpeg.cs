using System;
using System.Collections.Generic;
using System.IO;

namespace FisheyeFriend.Core.Codecs
{
    /// <summary>
    /// Lossless JPEG (ITU T.81 process 14: predictive, Huffman-coded), the compression DNG uses for integer raw data.
    ///
    /// Encoding: 16-bit samples, any number of interleaved components, predictor 1 (the sample to the left; the first row
    /// predicts from the left and the first column from above, the very first sample from 2^15), one Huffman table for all
    /// components, made for the data (Annex K.2, code lengths limited to 16, no code of all ones). The same, step for step,
    /// as Tools/TestData/raw/lj92.py, so the two write the same bytes.
    ///
    /// Decoding: 2-16 bits, predictors 1-7, point transform, any number of components each with its own table, no
    /// restart intervals.
    /// </summary>
    public static class LosslessJpeg
    {
        // ============================================================================ encoding

        /// <summary>
        /// Encodes <paramref name="w"/> x <paramref name="h"/> pixels of <paramref name="c"/> interleaved 16-bit samples:
        /// sample k of pixel (x, y) is src[offset + (y * stride + x) * c + k].
        /// </summary>
        public static byte[] Encode(ushort[] src, int offset, int stride, int w, int h, int c)
        {
            if (w < 1 || h < 1 || c < 1 || c > 4 || w > 65535 || h > 65535) throw new ArgumentException("Lossless JPEG: unsupported size.");
            int n = w * h * c;
            var diff = new int[n];
            var cat = new byte[n];
            var freq = new long[17];
            int i = 0;
            for (int y = 0; y < h; y++)
            {
                int row = offset + y * stride * c, above = offset + (y - 1) * stride * c;
                for (int x = 0; x < w; x++)
                    for (int k = 0; k < c; k++, i++)
                    {
                        int v = src[row + x * c + k];
                        int pred;
                        if (x > 0) pred = src[row + (x - 1) * c + k];
                        else if (y > 0) pred = src[above + k];
                        else pred = 32768;
                        int d = (v - pred) & 0xFFFF;
                        if (d >= 32768) d -= 65536;
                        diff[i] = d;
                        int a = d < 0 ? -d : d, s = 0;
                        while (a > 0)
                        {
                            s++;
                            a >>= 1;
                        }
                        cat[i] = (byte)s;
                        freq[s]++;
                    }
            }

            byte[] bits, huffval;
            HuffmanTable(freq, out bits, out huffval);
            var code = new int[17];
            var size = new int[17];
            CanonicalCodes(bits, huffval, code, size);

            var ms = new MemoryStream(n + 256);
            ms.WriteByte(0xFF);
            ms.WriteByte(0xD8);
            // DHT: table class 0, id 0
            WriteMarker(ms, 0xC4, 1 + 16 + huffval.Length);
            ms.WriteByte(0x00);
            ms.Write(bits, 0, 16);
            ms.Write(huffval, 0, huffval.Length);
            // SOF3: 16 bits, h, w, components 1..c sampled 1x1
            WriteMarker(ms, 0xC3, 6 + 3 * c);
            ms.WriteByte(16);
            ms.WriteByte((byte)(h >> 8));
            ms.WriteByte((byte)h);
            ms.WriteByte((byte)(w >> 8));
            ms.WriteByte((byte)w);
            ms.WriteByte((byte)c);
            for (int k = 0; k < c; k++)
            {
                ms.WriteByte((byte)(k + 1));
                ms.WriteByte(0x11);
                ms.WriteByte(0);
            }
            // SOS: every component with table 0; predictor 1, Se 0, Ah Al 0
            WriteMarker(ms, 0xDA, 1 + 2 * c + 3);
            ms.WriteByte((byte)c);
            for (int k = 0; k < c; k++)
            {
                ms.WriteByte((byte)(k + 1));
                ms.WriteByte(0x00);
            }
            ms.WriteByte(1);
            ms.WriteByte(0);
            ms.WriteByte(0);

            ulong acc = 0;
            int nacc = 0;
            for (i = 0; i < n; i++)
            {
                int s = cat[i];
                Put(ms, ref acc, ref nacc, code[s], size[s]);
                int extra = s == 16 ? 0 : s;
                if (extra > 0)
                {
                    int d = diff[i];
                    Put(ms, ref acc, ref nacc, (d < 0 ? d - 1 : d) & ((1 << extra) - 1), extra);
                }
            }
            if (nacc > 0)
            {
                int b = (int)(((acc << (8 - nacc)) | ((1UL << (8 - nacc)) - 1)) & 0xFF);     // padded with ones
                ms.WriteByte((byte)b);
                if (b == 0xFF) ms.WriteByte(0);
            }
            ms.WriteByte(0xFF);
            ms.WriteByte(0xD9);
            return ms.ToArray();
        }

        private static void WriteMarker(MemoryStream ms, int marker, int payload)
        {
            ms.WriteByte(0xFF);
            ms.WriteByte((byte)marker);
            int len = payload + 2;
            ms.WriteByte((byte)(len >> 8));
            ms.WriteByte((byte)len);
        }

        private static void Put(MemoryStream ms, ref ulong acc, ref int nacc, int value, int length)
        {
            if (length == 0) return;
            acc = (acc << length) | (uint)value;
            nacc += length;
            while (nacc >= 8)
            {
                nacc -= 8;
                int b = (int)((acc >> nacc) & 0xFF);
                ms.WriteByte((byte)b);
                if (b == 0xFF) ms.WriteByte(0);
            }
            acc &= (1UL << nacc) - 1;
        }

        /// <summary>
        /// Annex K.2: code sizes for the 17 difference categories from their frequencies, with a reserved code point (so no
        /// code is all ones), limited to 16 bits; BITS (counts per length 1..16) and HUFFVAL (symbols by length, then value).
        /// </summary>
        internal static void HuffmanTable(long[] frequencies, out byte[] bits, out byte[] huffval)
        {
            const int n = 18;                                   // 0..16 and the reserved point 17
            var f = new long[n];
            for (int s = 0; s < 17; s++) f[s] = frequencies[s] > 0 ? frequencies[s] : 0;
            f[17] = 1;
            var codesize = new int[n];
            var others = new int[n];
            for (int s = 0; s < n; s++) others[s] = -1;
            while (true)
            {
                int v1 = -1;
                for (int s = 0; s < n; s++)
                    if (f[s] > 0 && (v1 < 0 || f[s] <= f[v1])) v1 = s;
                int v2 = -1;
                for (int s = 0; s < n; s++)
                    if (s != v1 && f[s] > 0 && (v2 < 0 || f[s] <= f[v2])) v2 = s;
                if (v2 < 0) break;
                f[v1] += f[v2];
                f[v2] = 0;
                codesize[v1]++;
                while (others[v1] >= 0)
                {
                    v1 = others[v1];
                    codesize[v1]++;
                }
                others[v1] = v2;
                codesize[v2]++;
                while (others[v2] >= 0)
                {
                    v2 = others[v2];
                    codesize[v2]++;
                }
            }
            var b = new int[33];
            for (int s = 0; s < n; s++)
                if (codesize[s] > 0) b[codesize[s]]++;
            for (int i = 32; i > 16; i--)
                while (b[i] > 0)
                {
                    int j = i - 2;
                    while (b[j] == 0) j--;
                    b[i] -= 2;
                    b[i - 1]++;
                    b[j + 1] += 2;
                    b[j]--;
                }
            int top = 16;
            while (b[top] == 0) top--;
            b[top]--;                                           // the reserved code point
            bits = new byte[16];
            for (int l = 1; l <= 16; l++) bits[l - 1] = (byte)b[l];
            var order = new List<int>();
            for (int l = 1; l <= 32; l++)
                for (int s = 0; s < 17; s++)
                    if (codesize[s] == l) order.Add(s);
            huffval = new byte[order.Count];
            for (int k = 0; k < order.Count; k++) huffval[k] = (byte)order[k];
        }

        private static void CanonicalCodes(byte[] bits, byte[] huffval, int[] code, int[] size)
        {
            int cd = 0, k = 0;
            for (int l = 1; l <= 16; l++)
            {
                for (int m = 0; m < bits[l - 1]; m++, k++)
                {
                    code[huffval[k]] = cd++;
                    size[huffval[k]] = l;
                }
                cd <<= 1;
            }
        }

        // ============================================================================ decoding

        /// <summary>A decoded image: width x height pixels of Components interleaved samples.</summary>
        public sealed class Image
        {
            public int Width, Height, Components, Precision;
            public ushort[] Samples;
        }

        private sealed class Table
        {
            /// <summary>For each 16-bit window, the symbol (low 8 bits) and code length (high bits); 0 = no code.</summary>
            public readonly ushort[] Lookup = new ushort[65536];
        }

        public static Image Decode(byte[] data, int offset, int length)
        {
            try
            {
                return DecodeData(data, offset, length);
            }
            catch (Exception e) when (e is IndexOutOfRangeException || e is ArgumentException || e is OverflowException)
            {
                throw new InvalidDataException("The lossless JPEG data is damaged.", e);
            }
        }

        private static Image DecodeData(byte[] d, int offset, int length)
        {
            int end = offset + length;
            if (length < 4 || d[offset] != 0xFF || d[offset + 1] != 0xD8) throw new InvalidDataException("Not lossless JPEG data.");
            int p = offset + 2;
            var tables = new Table[4];
            int precision = 0, w = 0, h = 0, nc = 0;
            var ids = new int[4];
            var tableOf = new int[4];
            int predictor = 1, pt = 0;
            while (true)
            {
                if (p + 4 > end || d[p] != 0xFF) throw new InvalidDataException("The lossless JPEG data is damaged.");
                int marker = d[p + 1];
                if (marker == 0xFF)
                {
                    p++;
                    continue;
                }
                int len = (d[p + 2] << 8) | d[p + 3];
                int seg = p + 4, segEnd = p + 2 + len;
                if (segEnd > end) throw new InvalidDataException("The lossless JPEG data is truncated.");
                if (marker == 0xC4)
                {
                    int q = seg;
                    while (q < segEnd)
                    {
                        int th = d[q] & 0x0F;
                        var counts = new int[16];
                        int total = 0;
                        for (int l = 0; l < 16; l++) total += counts[l] = d[q + 1 + l];
                        if (th > 3 || q + 17 + total > segEnd) throw new InvalidDataException("A lossless JPEG Huffman table is damaged.");
                        tables[th] = BuildTable(counts, d, q + 17);
                        q += 17 + total;
                    }
                }
                else if (marker == 0xC3)
                {
                    precision = d[seg];
                    h = (d[seg + 1] << 8) | d[seg + 2];
                    w = (d[seg + 3] << 8) | d[seg + 4];
                    nc = d[seg + 5];
                    if (precision < 2 || precision > 16 || nc < 1 || nc > 4 || w < 1 || h < 1)
                        throw new InvalidDataException("This lossless JPEG's frame isn't supported.");
                    for (int k = 0; k < nc; k++) ids[k] = d[seg + 6 + 3 * k];
                }
                else if (marker == 0xDD)
                {
                    if (((d[seg] << 8) | d[seg + 1]) != 0) throw new NotSupportedException("Lossless JPEG with restart intervals isn't supported.");
                }
                else if (marker == 0xDA)
                {
                    int ns = d[seg];
                    if (ns != nc) throw new NotSupportedException("Lossless JPEG with more than one scan isn't supported.");
                    for (int k = 0; k < ns; k++)
                    {
                        int id = d[seg + 1 + 2 * k], t = d[seg + 2 + 2 * k] >> 4;
                        int ci = Array.IndexOf(ids, id, 0, nc);
                        if (ci < 0 || t > 3 || tables[t] == null) throw new InvalidDataException("A lossless JPEG scan refers to a missing table.");
                        tableOf[ci] = t;
                    }
                    predictor = d[seg + 1 + 2 * ns];
                    pt = d[seg + 3 + 2 * ns] & 0x0F;
                    p = segEnd;
                    break;
                }
                else if (marker == 0xC0 || marker == 0xC1 || marker == 0xC2)
                {
                    throw new NotSupportedException("This is lossy JPEG data, not lossless.");
                }
                p = segEnd;
            }
            if (precision == 0) throw new InvalidDataException("The lossless JPEG has no frame header.");
            if (predictor < 1 || predictor > 7) throw new NotSupportedException("Lossless JPEG predictor " + predictor + " isn't supported.");

            // every sample takes at least a bit, so a damaged header can't ask for more samples than the data could hold
            if ((long)w * h * nc > 8L * (end - p)) throw new InvalidDataException("The lossless JPEG data is truncated.");
            var img = new Image { Width = w, Height = h, Components = nc, Precision = precision, Samples = new ushort[w * h * nc] };
            var o = img.Samples;
            int mask = (1 << precision) - 1;
            var br = new BitReader(d, p, end);
            int rowLen = w * nc;
            for (int y = 0; y < h; y++)
            {
                int row = y * rowLen, up = row - rowLen;
                for (int x = 0; x < w; x++)
                    for (int k = 0; k < nc; k++)
                    {
                        int s = br.Symbol(tables[tableOf[k]]);
                        int diff;
                        if (s == 0) diff = 0;
                        else if (s == 16) diff = 32768;
                        else
                        {
                            int v = br.Bits(s);
                            diff = v >= 1 << (s - 1) ? v : v - (1 << s) + 1;
                        }
                        int i = row + x * nc + k, pred;
                        if (y == 0 && x == 0) pred = 1 << (precision - pt - 1);
                        else if (y == 0) pred = o[i - nc];
                        else if (x == 0) pred = o[up + k];
                        else
                        {
                            int ra = o[i - nc], rb = o[up + x * nc + k], rc = o[up + (x - 1) * nc + k];
                            switch (predictor)
                            {
                                case 1: pred = ra; break;
                                case 2: pred = rb; break;
                                case 3: pred = rc; break;
                                case 4: pred = ra + rb - rc; break;
                                case 5: pred = ra + ((rb - rc) >> 1); break;
                                case 6: pred = rb + ((ra - rc) >> 1); break;
                                default: pred = (ra + rb) >> 1; break;
                            }
                        }
                        o[i] = (ushort)((pred + diff) & mask);
                    }
            }
            if (pt > 0)
                for (int i = 0; i < o.Length; i++) o[i] = (ushort)((o[i] << pt) & 0xFFFF);
            return img;
        }

        private static Table BuildTable(int[] counts, byte[] d, int valuesAt)
        {
            var t = new Table();
            int code = 0, k = 0;
            for (int l = 1; l <= 16; l++)
            {
                for (int m = 0; m < counts[l - 1]; m++, k++)
                {
                    int sym = d[valuesAt + k];
                    if (sym > 16) throw new InvalidDataException("A lossless JPEG Huffman table is damaged.");
                    int first = code << (16 - l), count = 1 << (16 - l);
                    if (first + count > 65536) throw new InvalidDataException("A lossless JPEG Huffman table is damaged.");
                    for (int j = 0; j < count; j++) t.Lookup[first + j] = (ushort)((l << 8) | sym);
                    code++;
                }
                code <<= 1;
            }
            return t;
        }

        /// <summary>Reads the entropy-coded data, dropping the stuffed zero after each 0xFF; past a marker it reads zeros.</summary>
        private sealed class BitReader
        {
            private readonly byte[] _d;
            private int _p;
            private readonly int _end;
            private ulong _acc;
            private int _n;
            private bool _done;

            public BitReader(byte[] d, int p, int end)
            {
                _d = d;
                _p = p;
                _end = end;
            }

            private void Fill()
            {
                while (_n <= 56)
                {
                    int b = 0;
                    if (!_done && _p < _end)
                    {
                        b = _d[_p];
                        if (b == 0xFF)
                        {
                            int next = _p + 1 < _end ? _d[_p + 1] : 0xD9;
                            if (next == 0)
                                _p += 2;
                            else
                            {
                                _done = true;
                                b = 0;
                            }
                        }
                        else _p++;
                    }
                    _acc = (_acc << 8) | (uint)b;
                    _n += 8;
                }
            }

            public int Symbol(Table t)
            {
                if (_n < 16) Fill();
                int window = (int)((_acc >> (_n - 16)) & 0xFFFF);
                int e = t.Lookup[window];
                if (e == 0) throw new InvalidDataException("The lossless JPEG data is damaged (no such code).");
                _n -= e >> 8;
                return e & 0xFF;
            }

            public int Bits(int count)
            {
                if (_n < count) Fill();
                _n -= count;
                return (int)((_acc >> _n) & ((1UL << count) - 1));
            }
        }
    }
}
