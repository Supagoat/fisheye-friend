using System;
using System.IO;
using System.Threading.Tasks;

namespace FisheyeFriend.Core.Raw
{
    /// <summary>
    /// What's particular to Sony's ARW: the cipher of its private SR2 block (black level, white balance), the tone curve of
    /// its compressed raw, and the two ways the ILCE-7RM2 stores the sensor's values. The same as LibRaw does (checked value
    /// for value on both kinds of file, Tools/TestData/raw/arw.py).
    /// </summary>
    internal static class SonyArw
    {
        /// <summary>
        /// The SR2 cipher: a 127-word lagged generator seeded from the key, its words XORed big-endian over the data, 4 bytes
        /// at a time. It is its own inverse. Returns a decrypted copy of data[offset, offset + length).
        /// </summary>
        public static byte[] Decrypt(byte[] data, long offset, int length, uint key)
        {
            if (offset < 0 || length < 0 || offset + length > data.Length) throw new InvalidDataException("The ARW's private data is outside the file.");
            var o = new byte[length];
            Buffer.BlockCopy(data, (int)offset, o, 0, length);
            unchecked
            {
                var pad = new uint[128];
                for (int p = 0; p < 4; p++)
                {
                    key = key * 48828125u + 1u;
                    pad[p] = key;
                }
                pad[3] = (pad[3] << 1) | ((pad[0] ^ pad[2]) >> 31);
                for (int p = 4; p < 127; p++) pad[p] = ((pad[p - 4] ^ pad[p - 2]) << 1) | ((pad[p - 3] ^ pad[p - 1]) >> 31);
                int q = 127;
                for (int i = 0; i + 4 <= length; i += 4, q++)
                {
                    uint w = pad[(q + 1) & 127] ^ pad[(q + 65) & 127];
                    pad[q & 127] = w;
                    o[i] ^= (byte)(w >> 24);
                    o[i + 1] ^= (byte)(w >> 16);
                    o[i + 2] ^= (byte)(w >> 8);
                    o[i + 3] ^= (byte)w;
                }
            }
            return o;
        }

        /// <summary>
        /// The tone curve of the compressed raw, from tag 0x7010's four knots (14-bit scale): it maps 12-bit codes (twice the
        /// stored 11-bit values) to 14-bit sensor values, with slope 1 up to the first knot, then 2, 4, 8 and 16.
        /// </summary>
        public static int[] Curve(long[] knots)
        {
            var sc = new int[6];
            for (int i = 0; i < 4; i++) sc[i + 1] = knots != null && i < knots.Length ? (int)((knots[i] >> 2) & 0xFFF) : 4095;
            sc[5] = 4095;
            var curve = new int[4096];
            for (int i = 0; i < curve.Length; i++) curve[i] = i;
            for (int i = 0; i < 5; i++)
                for (int j = sc[i] + 1; j <= sc[i + 1] && j < curve.Length; j++)
                    curve[j] = curve[j - 1] + (1 << i);
            return curve;
        }

        /// <summary>
        /// The compressed raw: each row is <paramref name="width"/> bytes; blocks of 16 bytes hold 16 pixels of one colour
        /// (32 columns: a block for the even ones, then one for the odd ones). A block is an 11-bit maximum and minimum, the
        /// positions of the two, and 14 7-bit offsets from the minimum, scaled by a shift chosen from the block's range;
        /// then the tone curve.
        /// </summary>
        public static void DecodeCompressed(byte[] d, long offset, int width, int height, int[] curve, ushort[] dst)
        {
            if (offset < 0 || offset + (long)width * height > d.Length) throw new InvalidDataException("The ARW's raw data is truncated.");
            Parallel.For(0, height, row =>
            {
                long rp = offset + (long)row * width, rowEnd = rp + width;
                var pix = new int[16];
                int o = row * width;
                for (int b = 0, col = 0; col < width - 30; b += 16)
                {
                    long p = rp + b;
                    uint val = (uint)(d[p] | (d[p + 1] << 8) | (d[p + 2] << 16) | (d[p + 3] << 24));
                    int max = (int)(val & 0x7FF), min = (int)((val >> 11) & 0x7FF);
                    int imax = (int)((val >> 22) & 0xF), imin = (int)((val >> 26) & 0xF);
                    int sh = 0;
                    while (sh < 4 && (0x80 << sh) <= max - min) sh++;
                    for (int bit = 30, i = 0; i < 16; i++)
                    {
                        if (i == imax) pix[i] = max;
                        else if (i == imin) pix[i] = min;
                        else
                        {
                            long q = p + (bit >> 3);
                            int lo = q < rowEnd ? d[q] : 0, hi = q + 1 < rowEnd ? d[q + 1] : 0;
                            int v = ((((lo | (hi << 8)) >> (bit & 7)) & 0x7F) << sh) + min;
                            pix[i] = v > 0x7FF ? 0x7FF : v;
                            bit += 7;
                        }
                    }
                    for (int i = 0; i < 16; i++, col += 2) dst[o + col] = (ushort)curve[pix[i] << 1];
                    col -= (col & 1) != 0 ? 1 : 31;
                }
            });
        }

        /// <summary>The uncompressed raw: one 16-bit word per pixel (14 bits used), in the file's byte order.</summary>
        public static void DecodeUncompressed(byte[] d, long offset, int width, int height, bool littleEndian, ushort[] dst)
        {
            if (offset < 0 || offset + 2L * width * height > d.Length) throw new InvalidDataException("The ARW's raw data is truncated.");
            Parallel.For(0, height, row =>
            {
                long p = offset + 2L * row * width;
                int o = row * width;
                if (littleEndian)
                    for (int x = 0; x < width; x++, p += 2) dst[o + x] = (ushort)(d[p] | (d[p + 1] << 8));
                else
                    for (int x = 0; x < width; x++, p += 2) dst[o + x] = (ushort)((d[p] << 8) | d[p + 1]);
            });
        }
    }
}
