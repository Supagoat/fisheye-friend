using System;
using System.IO;
using System.Threading.Tasks;
using FisheyeFriend.Core.Codecs;
using FisheyeFriend.Core.Imaging;

namespace FisheyeFriend.Core.Raw
{
    /// <summary>A camera's raw geometry and colour, as the apps need them (more cameras are added here).</summary>
    internal sealed class CameraModel
    {
        public string Make, Model, UniqueName, Nickname;
        /// <summary>XYZ to camera colour for D65 (Adobe's matrix, as LibRaw and dcraw use it).</summary>
        public double[] ColorMatrix;
        /// <summary>The raw size this geometry is for; other sizes (crop modes) use the whole raw.</summary>
        public int RawWidth, RawHeight;
        /// <summary>The part of the raw with picture (from the top-left), and within it the camera's own framing.</summary>
        public int VisibleWidth, VisibleHeight, CropX, CropY, CropWidth, CropHeight;
        /// <summary>The value the sensor saturates at, uncompressed and compressed (where the lossy coding scatters it).</summary>
        public int WhiteUncompressed, WhiteCompressed;
    }

    internal static class CameraTable
    {
        public static readonly CameraModel[] Models =
        {
            new CameraModel
            {
                Make = "SONY", Model = "ILCE-7RM2", UniqueName = "Sony ILCE-7RM2", Nickname = "Sony A7R II",
                ColorMatrix = new[] { 0.6629, -0.1900, -0.0483, -0.4618, 1.2349, 0.2550, -0.0622, 0.1381, 0.6514 },
                RawWidth = 8000, RawHeight = 5320,
                // LibRaw's visible area (the last 32 columns hold no picture); the camera's JPEG framing, centred
                VisibleWidth = 7968, VisibleHeight = 5320, CropX = 8, CropY = 8, CropWidth = 7952, CropHeight = 5304,
                // uncompressed: the converter's top value, where saturated pixels pile up; compressed: below 99% of the
                // saturated pixels, which the lossy coding scatters between about 16276 and 16436
                WhiteUncompressed = 16383, WhiteCompressed = 16250,
            },
        };

        public static CameraModel Find(string make, string model)
        {
            foreach (var m in Models)
                if (string.Equals(m.Make, (make ?? "").Trim(), StringComparison.OrdinalIgnoreCase) &&
                    string.Equals(m.Model, (model ?? "").Trim(), StringComparison.OrdinalIgnoreCase))
                    return m;
            return null;
        }

        public static string Supported()
        {
            var names = new string[Models.Length];
            for (int i = 0; i < Models.Length; i++) names[i] = Models[i].Nickname + " (" + Models[i].Model + ")";
            return string.Join(", ", names);
        }
    }

    /// <summary>A raw file's sensor data and what is needed to develop it.</summary>
    internal sealed class RawPhoto
    {
        /// <summary>The mosaic: Stride x (at least) Height values; the picture is the first Width x Height of it.</summary>
        public ushort[] Mosaic;
        public int Stride, Width, Height;
        /// <summary>The colour at (0,0), (0,1), (1,0), (1,1): 0 red, 1 green, 2 blue.</summary>
        public int[] Cfa = { 0, 1, 1, 2 };
        /// <summary>Black level per pattern position, and the sensor's white.</summary>
        public double[] Black = { 0, 0, 0, 0 };
        public double White = 65535;
        /// <summary>The as-shot white balance multipliers for red, green and blue (green 1).</summary>
        public double[] WhiteBalance = { 1, 1, 1 };
        /// <summary>The picture's area within the mosaic (even origin, so the colour pattern stays).</summary>
        public int CropX, CropY, CropWidth, CropHeight;
        public RawInfo Info;
        public byte[] Exif;
        public ImageFileFormat Format = ImageFileFormat.Arw;
    }

    /// <summary>
    /// Develops camera raw files into the pictures the apps work on (see <see cref="RawInfo"/>), and renders those to sRGB
    /// for JPEG, PNG and TIFF output. Developing: the sensor values less black, over the white (clipped to 0..1),
    /// white-balanced and clipped at 1 (as dcraw and LibRaw do, so a highlight that saturated the sensor stays white
    /// rather than turning pink), demosaiced (<see cref="Demosaic"/>), the white balance divided out again (the picture keeps the
    /// camera's colours), cropped to the camera's framing, and encoded with the sRGB curve in 16 bits. The same as
    /// Tools/TestData/raw/develop.py.
    /// </summary>
    public static class RawDevelop
    {
        /// <summary>Rows per strip; each strip is demosaiced with <see cref="Margin"/> more rows above and below.</summary>
        private const int StripRows = 64;
        private const int Margin = 16;

        /// <summary>Develops an ARW, or reads a linear DNG. The picture isn't turned upright yet (see ImageIO.MakeUpright).</summary>
        public static PixelImage Decode(byte[] data)
        {
            var kind = TiffCodec.RawKind(data);
            if (kind == ImageFileFormat.Arw) return Develop(TiffCodec.ReadArw(data));
            if (kind == ImageFileFormat.Dng) return TiffCodec.DecodeDng(data);
            throw new InvalidDataException("Not a camera raw file.");
        }

        internal static PixelImage Develop(RawPhoto raw)
        {
            int W = raw.Width, H = raw.Height, cx = raw.CropX, cy = raw.CropY, cw = raw.CropWidth, chh = raw.CropHeight;
            if (cx < 0 || cy < 0 || cw < 1 || chh < 1 || cx + cw > W || cy + chh > H || (cx & 1) != 0 || (cy & 1) != 0)
                throw new InvalidDataException("The raw's picture area doesn't fit its sensor data.");
            var img = new PixelImage(cw, chh, 3, 16) { SourceFormat = raw.Format };
            img.Metadata.Exif = raw.Exif;
            img.Metadata.Raw = raw.Info;

            var wbColour = raw.WhiteBalance;
            var scale = new float[4];
            var black = new float[4];
            for (int p = 0; p < 4; p++)
            {
                black[p] = (float)raw.Black[p];
                double range = raw.White - raw.Black[p];
                scale[p] = range > 0 ? (float)(1 / range) : 1f;
            }
            var wbPos = new float[4];
            for (int p = 0; p < 4; p++) wbPos[p] = (float)wbColour[raw.Cfa[p]];
            float invR = (float)(1 / wbColour[0]), invG = (float)(1 / wbColour[1]), invB = (float)(1 / wbColour[2]);
            var enc = RawColor.Encode16;
            var mosaic = raw.Mosaic;
            int stride = raw.Stride;
            var dst = img.Data16;
            int strips = (chh + StripRows - 1) / StripRows;

            Parallel.For(0, strips, () => new Demosaic(), (s, state, dm) =>
            {
                int ry0 = cy + s * StripRows, ry1 = Math.Min(cy + chh, ry0 + StripRows);
                int a = Math.Max(0, ry0 - Margin);
                a -= a & 1;                                           // keep the colour pattern's phase
                int b = Math.Min(H, ry1 + Margin);
                int hs = b - a;
                dm.Prepare(W, hs);
                var c = dm.C;
                for (int y = a; y < b; y++)
                {
                    int src = y * stride, o = (y - a) * W, py = (y & 1) << 1;
                    for (int x = 0; x < W; x++)
                    {
                        int p = py | (x & 1);
                        float v = (mosaic[src + x] - black[p]) * scale[p];
                        if (!(v > 0f)) v = 0f;
                        else if (v > 1f) v = 1f;
                        v *= wbPos[p];
                        c[o + x] = v > 1f ? 1f : v;                  // clipped after the white balance, so saturated highlights stay white
                    }
                }
                dm.Run(raw.Cfa);
                for (int y = ry0; y < ry1; y++)
                {
                    int o = (y - a) * W, d = ((y - cy) * cw) * 3;
                    for (int x = cx; x < cx + cw; x++, d += 3)
                    {
                        int i = o + x;
                        dst[d] = enc[RawColor.Step(dm.R[i] * invR)];
                        dst[d + 1] = enc[RawColor.Step(dm.G[i] * invG)];
                        dst[d + 2] = enc[RawColor.Step(dm.B[i] * invB)];
                    }
                }
                return dm;
            }, dm => { });
            return img;
        }

        /// <summary>
        /// A picture developed from a raw, rendered to sRGB (the white balance and the camera's colour matrix applied, then
        /// the sRGB curve), at the picture's bit depth, for formats that hold finished pictures. Any other picture is returned
        /// as it is.
        /// </summary>
        public static PixelImage RenderSrgb(PixelImage img)
        {
            var raw = img != null && img.Metadata != null ? img.Metadata.Raw : null;
            if (raw == null || img.Channels < 3) return img;
            var md = raw.CameraToSrgb();
            float m0 = (float)md[0], m1 = (float)md[1], m2 = (float)md[2], m3 = (float)md[3], m4 = (float)md[4],
                m5 = (float)md[5], m6 = (float)md[6], m7 = (float)md[7], m8 = (float)md[8];
            int w = img.Width, h = img.Height, ch = img.Channels;
            var outImg = new PixelImage(w, h, ch, img.BitDepth) { SourceFormat = img.SourceFormat };
            outImg.Metadata = img.Metadata.Clone();
            outImg.Metadata.Raw = null;
            outImg.Metadata.IccProfile = null;                       // sRGB
            if (img.BitDepth == 16)
            {
                var dec = RawColor.Decode16;
                var enc = RawColor.Encode16;
                var s = img.Data16;
                var o = outImg.Data16;
                Parallel.For(0, h, y =>
                {
                    for (int i = y * w * ch, e = i + w * ch; i < e; i += ch)
                    {
                        float r = dec[s[i]], g = dec[s[i + 1]], b = dec[s[i + 2]];
                        o[i] = enc[RawColor.Step(m0 * r + m1 * g + m2 * b)];
                        o[i + 1] = enc[RawColor.Step(m3 * r + m4 * g + m5 * b)];
                        o[i + 2] = enc[RawColor.Step(m6 * r + m7 * g + m8 * b)];
                        if (ch == 4) o[i + 3] = s[i + 3];
                    }
                });
            }
            else
            {
                var dec = RawColor.Decode8;
                var enc = RawColor.Encode8;
                var s = img.Data8;
                var o = outImg.Data8;
                Parallel.For(0, h, y =>
                {
                    for (int i = y * w * ch, e = i + w * ch; i < e; i += ch)
                    {
                        float r = dec[s[i]], g = dec[s[i + 1]], b = dec[s[i + 2]];
                        o[i] = enc[RawColor.Step(m0 * r + m1 * g + m2 * b)];
                        o[i + 1] = enc[RawColor.Step(m3 * r + m4 * g + m5 * b)];
                        o[i + 2] = enc[RawColor.Step(m6 * r + m7 * g + m8 * b)];
                        if (ch == 4) o[i + 3] = s[i + 3];
                    }
                });
            }
            return outImg;
        }
    }
}
