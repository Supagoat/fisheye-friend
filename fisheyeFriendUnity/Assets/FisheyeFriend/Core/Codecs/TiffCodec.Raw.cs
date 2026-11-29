using System;
using System.Collections.Generic;
using System.IO;
using System.Text;
using System.Threading.Tasks;
using FisheyeFriend.Core.Imaging;
using FisheyeFriend.Core.Raw;

namespace FisheyeFriend.Core.Codecs
{
    /// <summary>
    /// The TIFF-based raw formats: telling them from plain TIFF, reading Sony's ARW (its container, the encrypted SR2 block
    /// with the black level and white balance; the sensor data itself is decoded by SonyArw), and writing and reading
    /// linear DNG.
    ///
    /// The DNG written: IFD 0 holds a 256-pixel sRGB thumbnail and the DNG tags (version 1.4, readable by 1.1 readers;
    /// the camera's name, its XYZ-to-camera matrix for D65, the as-shot neutral) and the camera's EXIF; its SubIFD holds
    /// the picture: LinearRaw, three 16-bit channels of camera-native linear light (black 0, white 65535), in 256 x 256
    /// lossless JPEG tiles. Checked with LibRaw, which reads every sample back and renders it as it renders the camera's
    /// own raw (Tools/TestData/raw/check_dng.py).
    /// </summary>
    public static partial class TiffCodec
    {
        private const int TagSubIfds = 330;
        private const int TagCfaRepeatDim = 33421;
        private const int TagCfaPattern = 33422;
        private const int TagDngVersion = 50706;
        private const int TagDngBackwardVersion = 50707;
        private const int TagUniqueCameraModel = 50708;
        private const int TagBlackLevel = 50714;
        private const int TagWhiteLevel = 50717;
        private const int TagDefaultScale = 50718;
        private const int TagDefaultCropOrigin = 50719;
        private const int TagDefaultCropSize = 50720;
        private const int TagColorMatrix1 = 50721;
        private const int TagColorMatrix2 = 50722;
        private const int TagAsShotNeutral = 50728;
        private const int TagBaselineExposure = 50730;
        private const int TagDngPrivateData = 50740;
        private const int TagCalibrationIlluminant1 = 50778;
        private const int TagCalibrationIlluminant2 = 50779;
        private const int PhotometricCfa = 32803, PhotometricLinearRaw = 34892;
        private const int CompressionSony = 32767, CompressionJpeg = 7;
        private const int DngTile = 256;

        // ============================================================================ telling them apart

        /// <summary>Arw or Dng for those raw files, Tiff for any other TIFF (also when it can't be read), else Unknown.</summary>
        public static ImageFileFormat RawKind(byte[] d)
        {
            if (!IsTiff(d)) return ImageFileFormat.Unknown;
            try
            {
                bool le = d[0] == 'I';
                if (U16(d, 2, le) != 42) return ImageFileFormat.Tiff;
                var ifd0 = ReadIfd(d, U32(d, 4, le), le);
                if (ifd0.Entries.ContainsKey(TagDngVersion)) return ImageFileFormat.Dng;
                if (Ascii(ifd0, 271).StartsWith("SONY", StringComparison.OrdinalIgnoreCase))
                {
                    var subs = Ints(ifd0, TagSubIfds);
                    if (subs != null && subs.Length > 0)
                    {
                        var sub = ReadIfd(d, subs[0], le);
                        if (Int(sub, TagPhotometric, 0) == PhotometricCfa || Int(sub, TagCompression, 1) == CompressionSony)
                            return ImageFileFormat.Arw;
                    }
                }
            }
            catch (Exception)
            {
                // not readable as a raw: let the TIFF reader say what's wrong
            }
            return ImageFileFormat.Tiff;
        }

        private static string Ascii(Ifd ifd, int tag)
        {
            Entry e;
            if (!ifd.Entries.TryGetValue(tag, out e) || e.Value.Length == 0) return "";
            return Encoding.ASCII.GetString(e.Value).TrimEnd('\0', ' ');
        }

        /// <summary>The values of a numeric entry (integers, rationals or floating point) as doubles; null if it's missing.</summary>
        private static double[] Reals(Ifd ifd, int tag)
        {
            Entry e;
            if (!ifd.Entries.TryGetValue(tag, out e) || e.Count <= 0) return null;
            var r = new double[e.Count];
            for (int i = 0; i < r.Length; i++)
            {
                switch (e.Type)
                {
                    case TypeRational:
                    {
                        double den = U32(e.Value, 8 * i + 4, e.Le);
                        r[i] = den == 0 ? 0 : U32(e.Value, 8 * i, e.Le) / den;
                        break;
                    }
                    case TypeSRational:
                    {
                        double den = (int)U32(e.Value, 8 * i + 4, e.Le);
                        r[i] = den == 0 ? 0 : (int)U32(e.Value, 8 * i, e.Le) / den;
                        break;
                    }
                    case TypeFloat:
                    {
                        var b = new byte[4];
                        Buffer.BlockCopy(e.Value, 4 * i, b, 0, 4);
                        if (e.Le != BitConverter.IsLittleEndian) Array.Reverse(b);
                        r[i] = BitConverter.ToSingle(b, 0);
                        break;
                    }
                    case TypeDouble:
                    {
                        var b = new byte[8];
                        Buffer.BlockCopy(e.Value, 8 * i, b, 0, 8);
                        if (e.Le != BitConverter.IsLittleEndian) Array.Reverse(b);
                        r[i] = BitConverter.ToDouble(b, 0);
                        break;
                    }
                    default:
                        r[i] = Int(e, i);
                        break;
                }
            }
            return r;
        }

        // ============================================================================ ARW

        internal static RawPhoto ReadArw(byte[] data)
        {
            try
            {
                return ReadArwFile(data);
            }
            catch (Exception e) when (e is IndexOutOfRangeException || e is ArgumentException || e is OverflowException || e is NullReferenceException)
            {
                throw new InvalidDataException("The ARW file is damaged or incomplete.", e);
            }
        }

        private static RawPhoto ReadArwFile(byte[] data)
        {
            bool le = data[0] == 'I';
            var ifd0 = ReadIfd(data, U32(data, 4, le), le);
            string make = Ascii(ifd0, 271), model = Ascii(ifd0, 272);
            var subs = Ints(ifd0, TagSubIfds);
            if (subs == null || subs.Length == 0) throw new InvalidDataException("The ARW has no raw image.");
            var raw = ReadIfd(data, subs[0], le);
            var cam = CameraTable.Find(make, model);
            if (cam == null)
                throw new NotSupportedException("Raw files from the " + (make + " " + model).Trim() + " aren't supported yet. Supported: " +
                                                CameraTable.Supported() + ".");

            int w = (int)Required(raw, TagImageWidth, "width"), h = (int)Required(raw, TagImageLength, "height");
            if (w < 16 || h < 16 || w > 1 << 15 || h > 1 << 15) throw new InvalidDataException("The ARW's raw size (" + w + " x " + h + ") isn't valid.");
            int compression = (int)Int(raw, TagCompression, 1);
            var offsets = Ints(raw, TagStripOffsets);
            var counts = Ints(raw, TagStripByteCounts);
            if (offsets == null || offsets.Length != 1 || counts == null || counts.Length != 1)
                throw new NotSupportedException("This ARW's raw data layout isn't supported.");
            long off = offsets[0], count = counts[0];

            // the colour pattern
            var dim = Ints(raw, TagCfaRepeatDim);
            var pat = Ints(raw, TagCfaPattern);
            if (dim == null || dim.Length != 2 || dim[0] != 2 || dim[1] != 2 || pat == null || pat.Length != 4)
                throw new NotSupportedException("This ARW's colour pattern isn't a Bayer pattern.");
            var cfa = new int[4];
            int reds = 0, greens = 0, blues = 0;
            for (int i = 0; i < 4; i++)
            {
                cfa[i] = (int)pat[i];
                if (cfa[i] == 0) reds++;
                else if (cfa[i] == 1) greens++;
                else if (cfa[i] == 2) blues++;
            }
            if (reds != 1 || greens != 2 || blues != 1 || cfa[0] == cfa[3]) throw new NotSupportedException("This ARW's colour pattern isn't a Bayer pattern.");

            // the data must be in the file before anything the size of the picture is made
            long needed = compression == 1 ? 2L * w * h : (long)w * h;
            if (compression == 1 || compression == CompressionSony)
            {
                if (compression == CompressionSony && (w & 31) != 0) throw new NotSupportedException("This compressed ARW's layout isn't supported.");
                if (off < 8 || count < needed || off + needed > data.Length) throw new InvalidDataException("The ARW's raw data is truncated.");
            }
            var mosaic = compression == 1 || compression == CompressionSony ? new ushort[(long)w * h] : null;
            string kind;
            int white;
            if (compression == 1)
            {
                SonyArw.DecodeUncompressed(data, off, w, h, le, mosaic);
                kind = "uncompressed";
                white = cam.WhiteUncompressed;
            }
            else if (compression == CompressionSony)
            {
                SonyArw.DecodeCompressed(data, off, w, h, SonyArw.Curve(Ints(raw, 0x7010)), mosaic);
                kind = "compressed";
                white = cam.WhiteCompressed;
            }
            else
            {
                throw new NotSupportedException("This ARW's compression (" + compression + ") isn't supported yet.");
            }

            // black level and white balance from the encrypted SR2 block (DNGPrivateData -> SR2Private -> SR2SubIFD)
            double[] blackFile = null, wbFile = null;
            Ifd sr2 = ReadSr2(data, le, ifd0);
            if (sr2 != null)
            {
                blackFile = Reals(sr2, 0x7310) ?? Reals(sr2, 0x7300);
                wbFile = Reals(sr2, 0x7313);                                   // R, G, G, B
                if (wbFile == null)
                {
                    var grbg = Reals(sr2, 0x7303);                             // G, R, B, G
                    if (grbg != null && grbg.Length >= 4) wbFile = new[] { grbg[1], grbg[0], grbg[3], grbg[2] };
                }
            }
            var photo = new RawPhoto
            {
                Mosaic = mosaic,
                Stride = w,
                Cfa = cfa,
                White = white,
                Format = ImageFileFormat.Arw,
            };
            // black: the file lists R, G, G, B; the greens go to the pattern's two green positions in order
            var black = new double[4];
            for (int p = 0, gi = 0; p < 4; p++)
            {
                double v = 512;
                if (blackFile != null && blackFile.Length >= 4)
                    v = cfa[p] == 0 ? blackFile[0] : cfa[p] == 2 ? blackFile[3] : blackFile[1 + gi++];
                black[p] = v;
            }
            photo.Black = black;
            if (wbFile != null && wbFile.Length >= 4 && wbFile[1] > 0)
                photo.WhiteBalance = new[] { wbFile[0] / wbFile[1], 1.0, wbFile[3] / wbFile[1] };

            if (w == cam.RawWidth && h == cam.RawHeight)
            {
                photo.Width = cam.VisibleWidth;
                photo.Height = cam.VisibleHeight;
                photo.CropX = cam.CropX;
                photo.CropY = cam.CropY;
                photo.CropWidth = cam.CropWidth;
                photo.CropHeight = cam.CropHeight;
            }
            else
            {
                photo.Width = w;
                photo.Height = h;
                photo.CropX = 0;
                photo.CropY = 0;
                photo.CropWidth = w;
                photo.CropHeight = h;
            }
            var wb = photo.WhiteBalance;
            photo.Info = new RawInfo
            {
                Make = make,
                Model = model,
                UniqueCameraModel = cam.UniqueName,
                ColorMatrix = (double[])cam.ColorMatrix.Clone(),
                CalibrationIlluminant = 21,
                AsShotNeutral = new[] { 1 / wb[0], 1.0, 1 / wb[2] },
                Source = "Sony ARW, " + kind,
            };
            try
            {
                photo.Exif = BuildExif(data, le, ifd0);
            }
            catch (Exception)
            {
                photo.Exif = null;
            }
            return photo;
        }

        /// <summary>Sony's SR2SubIFD, decrypted (null if the file has none or it can't be read).</summary>
        private static Ifd ReadSr2(byte[] data, bool le, Ifd ifd0)
        {
            try
            {
                Entry e;
                if (!ifd0.Entries.TryGetValue(TagDngPrivateData, out e) || e.Value.Length < 4) return null;
                var priv = ReadIfd(data, U32(e.Value, 0, le), le);
                long so = Int(priv, 0x7200, 0), sl = Int(priv, 0x7201, 0);
                Entry keyEntry;
                if (so <= 8 || sl <= 0 || so + sl > data.Length || !priv.Entries.TryGetValue(0x7221, out keyEntry) || keyEntry.Value.Length < 4)
                    return null;
                uint key = (uint)U32(keyEntry.Value, 0, le);
                byte[] dec = SonyArw.Decrypt(data, so, (int)sl, key);
                // the block's offsets are the file's: put it where it was, so they point into it
                var buf = new byte[so + sl];
                Buffer.BlockCopy(dec, 0, buf, (int)so, (int)sl);
                return ReadIfd(buf, so, le);
            }
            catch (Exception)
            {
                return null;
            }
        }

        // ============================================================================ DNG writing

        /// <summary>
        /// Writes a picture developed from a raw (<see cref="ImageMetadata.Raw"/>) as a linear DNG: its camera colours in linear
        /// light, 16 bits, with the camera's colour data and EXIF, so raw editors develop it as they would the camera's raw.
        /// </summary>
        public static byte[] EncodeDng(PixelImage img)
        {
            if (img == null) throw new ArgumentNullException(nameof(img));
            var meta = img.Metadata;
            var raw = meta != null ? meta.Raw : null;
            if (raw == null) throw new NotSupportedException("DNG is written only for photos opened from a camera raw file.");
            if (img.Channels < 3) throw new NotSupportedException("DNG is written only for colour pictures.");
            int w = img.Width, h = img.Height, ch = img.Channels;
            var lin16 = RawColor.Linear16;
            var dec8 = RawColor.Decode8;
            bool deep = img.BitDepth == 16;
            var s16 = img.Data16;
            var s8 = img.Data8;

            // 256 x 256 tiles; a picture narrower than a tile is one strip (LibRaw and dcraw misplace the samples of a tile
            // wider than the picture)
            bool striped = w < DngTile;
            int bw = striped ? w : DngTile, bh = striped ? h : DngTile;
            int tilesX = (w + bw - 1) / bw, tilesY = (h + bh - 1) / bh;
            var tiles = new byte[tilesX * tilesY][];
            Parallel.For(0L, tiles.Length, tl =>
            {
                int t = (int)tl, tx = t % tilesX, ty = t / tilesX;
                var buf = new ushort[bw * bh * 3];
                for (int y = 0; y < bh; y++)
                {
                    int sy = Math.Min(h - 1, ty * bh + y);              // past the edge: the last row and column repeated
                    for (int x = 0; x < bw; x++)
                    {
                        int sx = Math.Min(w - 1, tx * bw + x);
                        int si = (sy * w + sx) * ch, di = (y * bw + x) * 3;
                        for (int c = 0; c < 3; c++)
                            buf[di + c] = deep ? lin16[s16[si + c]] : (ushort)RawColor.Step(dec8[s8[si + c]]);
                    }
                }
                tiles[t] = LosslessJpeg.Encode(buf, 0, bw, bw, bh, 3);
            }, "Writing the DNG");

            int thumbW, thumbH;
            byte[] thumb = Thumbnail(img, out thumbW, out thumbH);

            long total = 1 << 16;
            foreach (var t in tiles) total += t.Length + 1;
            total += thumb.Length;
            if (total > int.MaxValue - (1 << 20)) throw new NotSupportedException("This picture is too large to save as DNG (over 2 GB).");
            using (var ms = new MemoryStream((int)total))
            {
                ms.Write(new byte[] { (byte)'I', (byte)'I', 42, 0, 0, 0, 0, 0 }, 0, 8);
                long thumbAt = ms.Position;
                ms.Write(thumb, 0, thumb.Length);
                var tileOffsets = new long[tiles.Length];
                var tileCounts = new long[tiles.Length];
                for (int t = 0; t < tiles.Length; t++)
                {
                    if ((ms.Position & 1) != 0) ms.WriteByte(0);
                    tileOffsets[t] = ms.Position;
                    tileCounts[t] = tiles[t].Length;
                    ms.Write(tiles[t], 0, tiles[t].Length);
                    tiles[t] = null;
                }

                // IFD 0: the description and EXIF from the metadata, the thumbnail's layout and the DNG tags
                var root = FromExif(meta.Exif) ?? new OutIfd();
                if (!root.Entries.ContainsKey(271)) root.Entries[271] = AsciiEntry(raw.Make);
                if (!root.Entries.ContainsKey(272)) root.Entries[272] = AsciiEntry(raw.Model);
                root.Entries[TagNewSubfileType] = Longs(1);
                root.Entries[TagImageWidth] = Longs(thumbW);
                root.Entries[TagImageLength] = Longs(thumbH);
                root.Entries[TagBitsPerSample] = Shorts(8, 8, 8);
                root.Entries[TagCompression] = Shorts(1);
                root.Entries[TagPhotometric] = Shorts(2);
                root.Entries[TagStripOffsets] = Longs(thumbAt);
                root.Entries[TagOrientation] = Shorts(1);
                root.Entries[TagSamplesPerPixel] = Shorts(3);
                root.Entries[TagRowsPerStrip] = Longs(thumbH);
                root.Entries[TagStripByteCounts] = Longs(thumb.Length);
                root.Entries[TagPlanarConfig] = Shorts(1);
                root.Entries.Remove(TagPredictor);
                root.Entries.Remove(TagIccProfile);
                root.Entries[TagDngVersion] = new Entry { Type = TypeByte, Count = 4, Value = new byte[] { 1, 4, 0, 0 }, Le = true };
                root.Entries[TagDngBackwardVersion] = new Entry { Type = TypeByte, Count = 4, Value = new byte[] { 1, 1, 0, 0 }, Le = true };
                root.Entries[TagUniqueCameraModel] = AsciiEntry(string.IsNullOrEmpty(raw.UniqueCameraModel) ? (raw.Make + " " + raw.Model).Trim() : raw.UniqueCameraModel);
                root.Entries[TagColorMatrix1] = SRationals(raw.ColorMatrix, 10000);
                root.Entries[TagCalibrationIlluminant1] = Shorts(raw.CalibrationIlluminant);
                root.Entries[TagAsShotNeutral] = URationals(raw.AsShotNeutral, 1000000);
                if (Math.Abs(raw.BaselineExposure) > 1e-9) root.Entries[TagBaselineExposure] = SRationals(new[] { raw.BaselineExposure }, 1000000);

                // the picture
                var main = new OutIfd();
                main.Entries[TagNewSubfileType] = Longs(0);
                main.Entries[TagImageWidth] = Longs(w);
                main.Entries[TagImageLength] = Longs(h);
                main.Entries[TagBitsPerSample] = Shorts(16, 16, 16);
                main.Entries[TagCompression] = Shorts(CompressionJpeg);
                main.Entries[TagPhotometric] = Shorts(PhotometricLinearRaw);
                main.Entries[TagSamplesPerPixel] = Shorts(3);
                main.Entries[TagPlanarConfig] = Shorts(1);
                if (striped)
                {
                    main.Entries[TagStripOffsets] = Longs(tileOffsets);
                    main.Entries[TagRowsPerStrip] = Longs(h);
                    main.Entries[TagStripByteCounts] = Longs(tileCounts);
                }
                else
                {
                    main.Entries[TagTileWidth] = Longs(DngTile);
                    main.Entries[TagTileLength] = Longs(DngTile);
                    main.Entries[TagTileOffsets] = Longs(tileOffsets);
                    main.Entries[TagTileByteCounts] = Longs(tileCounts);
                }
                main.Entries[TagBlackLevel] = Shorts(0, 0, 0);
                main.Entries[TagWhiteLevel] = Shorts(65535, 65535, 65535);
                main.Entries[TagDefaultScale] = URationals(new[] { 1.0, 1.0 }, 1);
                main.Entries[TagDefaultCropOrigin] = Longs(0, 0);
                main.Entries[TagDefaultCropSize] = Longs(w, h);
                root.Children[TagSubIfds] = main;

                long ifd = WriteIfd(ms, root);
                ms.Position = 4;
                var p = new byte[4];
                W32(p, 0, (uint)ifd);
                ms.Write(p, 0, 4);
                return ms.ToArray();
            }
        }

        /// <summary>The DNG's thumbnail: at most 256 pixels across, 8-bit sRGB (block means in linear light, then rendered).</summary>
        private static byte[] Thumbnail(PixelImage img, out int tw, out int th)
        {
            int w = img.Width, h = img.Height, ch = img.Channels;
            double k = Math.Min(1.0, 256.0 / Math.Max(w, h));
            tw = Math.Max(1, (int)Math.Round(w * k));
            th = Math.Max(1, (int)Math.Round(h * k));
            var dec = img.BitDepth == 16 ? RawColor.Decode16 : RawColor.Decode8;
            var md = img.Metadata.Raw.CameraToSrgb();
            var enc = RawColor.Encode8;
            var o = new byte[tw * th * 3];
            int ttw = tw, tth = th;
            Parallel.For(0L, th, tyl =>
            {
                int ty = (int)tyl;
                int y0 = (int)((long)ty * h / tth), y1 = Math.Max(y0 + 1, (int)((long)(ty + 1) * h / tth));
                for (int tx = 0; tx < ttw; tx++)
                {
                    int x0 = (int)((long)tx * w / ttw), x1 = Math.Max(x0 + 1, (int)((long)(tx + 1) * w / ttw));
                    double r = 0, g = 0, b = 0;
                    for (int y = y0; y < y1; y++)
                        for (int x = x0; x < x1; x++)
                        {
                            int i = (y * w + x) * ch;
                            if (img.BitDepth == 16)
                            {
                                r += dec[img.Data16[i]];
                                g += dec[img.Data16[i + 1]];
                                b += dec[img.Data16[i + 2]];
                            }
                            else
                            {
                                r += dec[img.Data8[i]];
                                g += dec[img.Data8[i + 1]];
                                b += dec[img.Data8[i + 2]];
                            }
                        }
                    double n = (double)(y1 - y0) * (x1 - x0);
                    r /= n;
                    g /= n;
                    b /= n;
                    int d = (ty * ttw + tx) * 3;
                    o[d] = enc[RawColor.Step((float)(md[0] * r + md[1] * g + md[2] * b))];
                    o[d + 1] = enc[RawColor.Step((float)(md[3] * r + md[4] * g + md[5] * b))];
                    o[d + 2] = enc[RawColor.Step((float)(md[6] * r + md[7] * g + md[8] * b))];
                }
            }, "Writing the DNG's thumbnail");
            return o;
        }

        private static Entry AsciiEntry(string s)
        {
            var b = Encoding.ASCII.GetBytes((s ?? "") + "\0");
            return new Entry { Type = TypeAscii, Count = b.Length, Value = b, Le = true };
        }

        private static Entry SRationals(double[] v, int den)
        {
            var b = new byte[8 * v.Length];
            for (int i = 0; i < v.Length; i++)
            {
                W32(b, 8 * i, unchecked((uint)(int)Math.Round(v[i] * den)));
                W32(b, 8 * i + 4, (uint)den);
            }
            return new Entry { Type = TypeSRational, Count = v.Length, Value = b, Le = true };
        }

        private static Entry URationals(double[] v, int den)
        {
            var b = new byte[8 * v.Length];
            for (int i = 0; i < v.Length; i++)
            {
                W32(b, 8 * i, (uint)Math.Max(0, Math.Round(v[i] * den)));
                W32(b, 8 * i + 4, (uint)den);
            }
            return new Entry { Type = TypeRational, Count = v.Length, Value = b, Le = true };
        }

        // ============================================================================ DNG reading

        /// <summary>
        /// Reads a linear DNG (LinearRaw, three channels: what the apps write, and what Lightroom's own merges and
        /// enhancements write) into a picture like a developed raw. Mosaic DNGs aren't read yet.
        /// </summary>
        internal static PixelImage DecodeDng(byte[] data)
        {
            try
            {
                return DecodeDngFile(data);
            }
            catch (Exception e) when (e is IndexOutOfRangeException || e is ArgumentException || e is OverflowException || e is NullReferenceException)
            {
                throw new InvalidDataException("The DNG file is damaged or incomplete.", e);
            }
        }

        private static PixelImage DecodeDngFile(byte[] data)
        {
            bool le = data[0] == 'I';
            var ifd0 = ReadIfd(data, U32(data, 4, le), le);

            // the full-size picture: IFD 0 itself, or one of its SubIFDs
            Ifd main = null;
            if ((Int(ifd0, TagNewSubfileType, 0) & 1) == 0) main = ifd0;
            var subs = Ints(ifd0, TagSubIfds);
            if (main == null && subs != null)
                foreach (var so in subs)
                {
                    var s = ReadIfd(data, so, le);
                    if ((Int(s, TagNewSubfileType, 0) & 1) == 0)
                    {
                        main = s;
                        break;
                    }
                }
            if (main == null) throw new InvalidDataException("The DNG has no full-size picture.");

            int photometric = (int)Int(main, TagPhotometric, 0);
            if (photometric == PhotometricCfa)
                throw new NotSupportedException("Mosaic DNGs (from cameras or Adobe DNG Converter) aren't supported yet; linear DNGs are.");
            if (photometric != PhotometricLinearRaw) throw new NotSupportedException("This DNG's colour layout (" + photometric + ") isn't supported.");
            long wl = Required(main, TagImageWidth, "width"), hl = Required(main, TagImageLength, "height");
            // lossless JPEG needs at least a bit per sample, so a file can't hold more than 8 samples per byte
            if (wl < 1 || hl < 1 || wl > 65535 || hl > 65535 || wl * hl * 3 > 8L * data.Length)
                throw new InvalidDataException("The DNG's picture size (" + wl + " x " + hl + ") doesn't fit the file.");
            int w = (int)wl, h = (int)hl;
            int spp = (int)Int(main, TagSamplesPerPixel, 1);
            var bpsAll = Ints(main, TagBitsPerSample);
            int bps = bpsAll != null && bpsAll.Length > 0 ? (int)bpsAll[0] : 1;
            if (spp != 3 || bps < 8 || bps > 16) throw new NotSupportedException("Only linear DNGs with three channels of 8-16 bits are supported.");
            if (Int(main, TagSampleFormat, 1) != 1) throw new NotSupportedException("Floating-point DNGs (such as HDR merges) aren't supported yet.");
            if (Int(main, TagPlanarConfig, 1) != 1) throw new NotSupportedException("Planar DNGs aren't supported.");
            int compression = (int)Int(main, TagCompression, 1);
            if (compression != 1 && compression != CompressionJpeg) throw new NotSupportedException("This DNG's compression (" + compression + ") isn't supported yet.");

            // blocks: tiles or strips
            bool tiled = main.Entries.ContainsKey(TagTileOffsets);
            int bw = tiled ? (int)Required(main, TagTileWidth, "tile width") : w;
            int bh = tiled ? (int)Required(main, TagTileLength, "tile length") : (int)Math.Min(h, Int(main, TagRowsPerStrip, h));
            var offs = Ints(main, tiled ? TagTileOffsets : TagStripOffsets);
            var lens = Ints(main, tiled ? TagTileByteCounts : TagStripByteCounts);
            if (bw < 1 || bh < 1 || offs == null || lens == null || offs.Length != lens.Length) throw new InvalidDataException("The DNG's picture data is incomplete.");
            int across = (w + bw - 1) / bw, down = (h + bh - 1) / bh;
            if (offs.Length < across * down) throw new InvalidDataException("The DNG lists fewer tiles than its picture needs.");

            var lin = new ushort[(long)w * h * 3];
            Parallel.For(0L, (long)across * down, bl =>
            {
                int b = (int)bl, bx = b % across, by = b / across;
                long at = offs[b], len = lens[b];
                if (at < 0 || len < 0 || at + len > data.Length) throw new InvalidDataException("A DNG tile is outside the file.");
                ushort[] samples;
                int rowSamples;
                if (compression == CompressionJpeg)
                {
                    var j = LosslessJpeg.Decode(data, (int)at, (int)len);
                    rowSamples = j.Width * j.Components;
                    if (rowSamples != bw * 3 || j.Height < Math.Min(bh, h - by * bh)) throw new InvalidDataException("A DNG tile's size doesn't match the picture.");
                    samples = j.Samples;
                }
                else
                {
                    rowSamples = bw * 3;
                    int rows = Math.Min(bh, h - by * bh);
                    samples = new ushort[rowSamples * rows];
                    int bytes = (bps + 7) / 8;
                    if (bytes != 2 && bytes != 1) throw new NotSupportedException("This DNG's sample size isn't supported.");
                    if (len < (long)samples.Length * bytes) throw new InvalidDataException("A DNG tile is truncated.");
                    for (int i = 0; i < samples.Length; i++)
                        samples[i] = bytes == 2 ? (ushort)U16(data, (int)at + 2 * i, le) : data[at + i];
                }
                for (int y = 0; y < bh; y++)
                {
                    int iy = by * bh + y;
                    if (iy >= h) break;
                    for (int x = 0; x < bw; x++)
                    {
                        int ix = bx * bw + x;
                        if (ix >= w) break;
                        int s = y * rowSamples + x * 3;
                        long d = ((long)iy * w + ix) * 3;
                        lin[d] = samples[s];
                        lin[d + 1] = samples[s + 1];
                        lin[d + 2] = samples[s + 2];
                    }
                }
            }, "Reading the DNG");

            // levels, then the default crop
            var blackL = Reals(main, TagBlackLevel);
            var whiteL = Reals(main, TagWhiteLevel);
            var blk = new double[3];
            var wht = new double[3];
            for (int c = 0; c < 3; c++)
            {
                blk[c] = blackL == null || blackL.Length == 0 ? 0 : blackL[blackL.Length >= 3 ? c : 0];
                wht[c] = whiteL == null || whiteL.Length == 0 ? (1 << bps) - 1 : whiteL[whiteL.Length >= 3 ? c : 0];
            }
            var origin = Reals(main, TagDefaultCropOrigin);
            var size = Reals(main, TagDefaultCropSize);
            int cx = 0, cy = 0, cw = w, chh = h;
            if (origin != null && size != null && origin.Length >= 2 && size.Length >= 2)
            {
                cx = (int)Math.Round(origin[0]);
                cy = (int)Math.Round(origin[1]);
                cw = (int)Math.Round(size[0]);
                chh = (int)Math.Round(size[1]);
                if (cx < 0 || cy < 0 || cw < 1 || chh < 1 || cx + cw > w || cy + chh > h)
                {
                    cx = cy = 0;
                    cw = w;
                    chh = h;
                }
            }
            var img = new PixelImage(cw, chh, 3, 16) { SourceFormat = ImageFileFormat.Dng };
            var enc = RawColor.Encode16;
            var dst = img.Data16;
            var scale = new float[3];
            for (int c = 0; c < 3; c++) scale[c] = wht[c] > blk[c] ? (float)(1 / (wht[c] - blk[c])) : 1f;
            Parallel.For(0L, chh, yl =>
            {
                int y = (int)yl;
                for (int x = 0; x < cw; x++)
                {
                    long s = ((long)(y + cy) * w + x + cx) * 3;
                    int d = (y * cw + x) * 3;
                    for (int c = 0; c < 3; c++) dst[d + c] = enc[RawColor.Step((float)((lin[s + c] - blk[c]) * scale[c]))];
                }
            }, "Reading the DNG");

            // colour: the matrix for D65 if there is one
            var info = new RawInfo { Make = Ascii(ifd0, 271), Model = Ascii(ifd0, 272), UniqueCameraModel = Ascii(ifd0, TagUniqueCameraModel), Source = "DNG, linear" };
            var m1 = Reals(ifd0, TagColorMatrix1);
            var m2 = Reals(ifd0, TagColorMatrix2);
            long il1 = Int(ifd0, TagCalibrationIlluminant1, 0), il2 = Int(ifd0, TagCalibrationIlluminant2, 0);
            double[] matrix = null;
            long illuminant = 21;
            if (m2 != null && m2.Length == 9 && (il2 == 21 || m1 == null || m1.Length != 9 || il1 != 21))
            {
                matrix = m2;
                illuminant = il2;
            }
            else if (m1 != null && m1.Length == 9)
            {
                matrix = m1;
                illuminant = il1;
            }
            if (matrix == null) throw new NotSupportedException("This DNG has no colour matrix.");
            info.ColorMatrix = matrix;
            info.CalibrationIlluminant = (int)(illuminant > 0 ? illuminant : 21);
            var neutral = Reals(ifd0, TagAsShotNeutral);
            if (neutral != null && neutral.Length == 3 && neutral[0] > 0 && neutral[1] > 0 && neutral[2] > 0)
                info.AsShotNeutral = new[] { neutral[0] / neutral[1], 1.0, neutral[2] / neutral[1] };
            var be = Reals(ifd0, TagBaselineExposure);
            if (be != null && be.Length > 0) info.BaselineExposure = be[0];
            img.Metadata.Raw = info;
            try
            {
                img.Metadata.Exif = BuildExif(data, le, ifd0);
            }
            catch (Exception)
            {
                img.Metadata.Exif = null;
            }
            return img;
        }
    }
}
