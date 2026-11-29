using System;
using System.Collections.Generic;
using System.Diagnostics;
using System.Globalization;
using System.IO;
using System.Text;
using FisheyeFriend.Core.Batch;
using FisheyeFriend.Core.Codecs;
using FisheyeFriend.Core.Imaging;
using FisheyeFriend.Core.Raw;

namespace FisheyeFriend.Core.Testing
{
    /// <summary>
    /// The camera raw conformance suite. The raw code is held to the files in Tools/TestData/raw, which make_raw_tests.py
    /// makes there with Python mirrors of the C# (arw.py, develop.py, lj92.py, dng.py), themselves checked against LibRaw:
    /// <list type="bullet">
    /// <item>Sony ARW (ILCE-7RM2), uncompressed and compressed: the sensor values exactly, the black, white and white
    /// balance from the encrypted SR2 block, the developed picture (as develop.py's, within float rounding), turned upright,
    /// and its sRGB rendering for saving and for the viewer;</item>
    /// <item>lossless JPEG: lj92.py's streams read exactly and written byte for byte;</item>
    /// <item>linear DNG: dng.py's file read exactly (default crop and colour tags too), and every developed picture written
    /// as a DNG and read back (the DNGs go to <c>written/</c>, to be read by LibRaw with check_dng.py);</item>
    /// <item>file names, the formats a raw picture is saved in, batch naming, a camera that isn't supported, files that
    /// must be refused and damaged files (which must fail with a message, never with a crash);</item>
    /// <item>the real photos DSC01424.ARW (uncompressed) and DSC01425.ARW (compressed), when they are in <c>real/</c>:
    /// their sensor data, 4000 developed samples, and the time taken to open and save them.</item>
    /// </list>
    /// Run by the EditMode test RawTests.
    /// </summary>
    public static class RawConformance
    {
        public sealed class Report
        {
            public int Passed;
            public int Failed;
            public readonly StringBuilder Text = new StringBuilder();

            internal void Check(bool ok, string what)
            {
                Text.AppendLine((ok ? "PASS  " : "FAIL  ") + what);
                if (ok) Passed++;
                else Failed++;
            }

            internal void Note(string what)
            {
                Text.AppendLine("      " + what);
            }
        }

        /// <param name="folder">Tools/TestData/raw.</param>
        /// <param name="writeTo">When given, the DNGs written here are saved in this folder too, to be checked with other
        /// readers.</param>
        public static Report Run(string folder, string writeTo = null)
        {
            var r = new Report();
            string manifest = Path.Combine(folder, "manifest.txt");
            if (!File.Exists(manifest))
            {
                r.Check(false, "the test files: " + manifest + " is missing");
                return r;
            }
            if (writeTo != null) Directory.CreateDirectory(writeTo);
            foreach (var line in File.ReadAllLines(manifest))
            {
                if (line.Length == 0 || line[0] == '#') continue;
                var f = line.Split('\t');
                try
                {
                    if (f[0] == "lj92" && f.Length >= 4) Lj92Case(r, folder, f);
                    else if (f[0] == "arw" && f.Length >= 13) ArwCase(r, folder, f, writeTo);
                    else if (f[0] == "dng" && f.Length >= 8) DngCase(r, folder, f);
                    else if (f[0] == "reject" && f.Length >= 3) RejectCase(r, folder, f);
                    else if (f[0] == "real" && f.Length >= 3) RealCase(r, folder, f, writeTo);
                }
                catch (Exception e)
                {
                    r.Check(false, f[0] + " " + (f.Length > 1 ? f[1] : "") + ": " + e.GetType().Name + ": " + e.Message);
                }
            }
            Guarded(r, "formats", () => Formats(r, folder));
            Guarded(r, "damaged files", () => Damaged(r, folder));
            return r;
        }

        private static void Guarded(Report r, string what, Action a)
        {
            try
            {
                a();
            }
            catch (Exception e)
            {
                r.Check(false, what + ": " + e.GetType().Name + ": " + e.Message);
            }
        }

        // ---------------------------------------------------------------------------- lossless JPEG

        private static void Lj92Case(Report r, string folder, string[] f)
        {
            string name = "lossless JPEG " + f[1];
            byte[] stream = File.ReadAllBytes(Path.Combine(folder, f[2]));
            var expected = PngCodec.Decode(File.ReadAllBytes(Path.Combine(folder, f[3])));
            int w = expected.Width, h = expected.Height, c = expected.Channels;

            string read = SameSamples(LosslessJpeg.Decode(stream, 0, stream.Length), w, h, c, expected.Data16);
            r.Check(read == null, name + ": lj92.py's stream (" + stream.Length + " bytes) reads as " + w + " x " + h + " x " + c + Problem(read));

            byte[] mine = LosslessJpeg.Encode(expected.Data16, 0, w, w, h, c);
            int at = FirstDifference(mine, stream);
            string back = SameSamples(LosslessJpeg.Decode(mine, 0, mine.Length), w, h, c, expected.Data16);
            r.Check(at < 0 && back == null, name + ": written " + (at < 0
                ? "byte for byte as lj92.py writes it"
                : "differently from lj92.py (" + mine.Length + " bytes, expected " + stream.Length + "; the first difference is at byte " + at + ")") +
                (back == null ? ", reads back exactly" : "; read back, " + back));
        }

        private static string SameSamples(LosslessJpeg.Image j, int w, int h, int c, ushort[] expected)
        {
            if (j.Width != w || j.Height != h || j.Components != c) return "got " + j.Width + " x " + j.Height + " x " + j.Components;
            int n = w * h * c, bad = 0, first = -1;
            for (int i = 0; i < n; i++)
                if (j.Samples[i] != expected[i] && bad++ == 0)
                    first = i;
            return bad == 0 ? null : bad + " samples differ, the first (sample " + first + ") " + j.Samples[first] + " instead of " + expected[first];
        }

        // ---------------------------------------------------------------------------- ARW

        private static void ArwCase(Report r, string folder, string[] f, string writeTo)
        {
            string name = f[1];
            byte[] data = File.ReadAllBytes(Path.Combine(folder, f[2]));
            var mosaic = PngCodec.Decode(File.ReadAllBytes(Path.Combine(folder, f[3])));
            var developed = PngCodec.Decode(File.ReadAllBytes(Path.Combine(folder, f[4])));
            var srgb = PngCodec.Decode(File.ReadAllBytes(Path.Combine(folder, f[5])));
            int orientation = int.Parse(f[6], CultureInfo.InvariantCulture);
            var levels = new Levels(f, 7);

            // the sensor data and levels
            var problems = new List<string>();
            if (ImageIO.DetectFormat(data) != ImageFileFormat.Arw || ImageIO.FormatFromExtension(f[2]) != ImageFileFormat.Arw)
                problems.Add("not recognised as an ARW");
            var raw = TiffCodec.ReadArw(data);
            if (raw.Width != mosaic.Width || raw.Height != mosaic.Height)
                problems.Add("sensor data " + raw.Width + " x " + raw.Height + ", expected " + mosaic.Width + " x " + mosaic.Height);
            else
            {
                int bad = 0;
                for (int y = 0; y < raw.Height; y++)
                    for (int x = 0; x < raw.Width; x++)
                        if (raw.Mosaic[y * raw.Stride + x] != mosaic.Data16[y * mosaic.Width + x])
                            bad++;
                if (bad > 0) problems.Add(bad + " sensor values differ");
            }
            levels.Compare(raw, problems);
            r.Check(problems.Count == 0, name + ": " + raw.Info.Source + ", the sensor values (" + raw.Width + " x " + raw.Height + "), black " +
                                         Join(raw.Black) + ", white " + raw.White + " and white balance " + Join(raw.WhiteBalance) + " as expected" +
                                         Problems(problems));

            // developed, as the apps open it: upright, with its colour data
            var watch = Stopwatch.StartNew();
            var img = ImageIO.MakeUpright(RawDevelop.Decode(data));
            long ms = watch.ElapsedMilliseconds;
            var meta = img.Metadata;
            problems.Clear();
            if (img.SourceFormat != ImageFileFormat.Arw) problems.Add("source format " + img.SourceFormat);
            if (meta.Raw == null) problems.Add("the raw colour data is missing");
            if (Math.Max(meta.SourceOrientation, 1) != orientation) problems.Add("orientation " + meta.SourceOrientation + ", expected " + orientation);
            if (orientation > 1 && ExifPatcher.ReadOrientation(meta.Exif) != Orientation.Normal) problems.Add("the EXIF orientation wasn't reset to 1");
            var d = LinearDiff.Of(img, developed, 4);
            if (!d.Within(0.995, 0.9995, 256)) problems.Add("too far from develop.py's");
            r.Check(problems.Count == 0, name + ": developed " + (orientation > 1 ? "and turned upright, " : "") + Describe(img) + ", in " + ms + " ms; " +
                                         "against develop.py's: " + d + Problems(problems));
            if (meta.Raw == null) return;

            // rendered to sRGB (for JPEG, PNG and TIFF) and for the viewer, from develop.py's picture
            developed.Metadata.Raw = meta.Raw.Clone();
            var rendered = RawDevelop.RenderSrgb(developed);
            int worst;
            int differ = EncodedDiff(rendered, srgb, out worst);
            r.Check(differ >= 0 && worst <= 1 && rendered.Metadata.Raw == null && rendered.Metadata.IccProfile == null,
                name + ": rendered to sRGB as develop.py renders it: " + (differ < 0 ? "got " + Describe(rendered) + ", expected " + Describe(srgb)
                    : differ + " samples differ, by at most " + worst));
            var rgba = new byte[developed.Width * developed.Height * 4];
            developed.CopyToRgba32(0, 0, developed.Width, developed.Height, rgba, false);
            int view = 0;
            for (int i = 0; i < developed.Width * developed.Height; i++)
                for (int c = 0; c < 3; c++)
                    view = Math.Max(view, Math.Abs(rgba[i * 4 + c] - (srgb.Data16[i * 3 + c] * 255 + 32767) / 65535));
            r.Check(view <= 1, name + ": the viewer shows the sRGB rendering (8-bit samples within " + view + ")");
            // zoomed out: 2 x 2 blocks averaged in linear light, then turned into sRGB
            int rw, rh;
            var reduced = DisplayReducer.ReduceToRgba32(developed, 2, out rw, out rh);
            var mm = developed.Metadata.Raw.CameraToSrgb();
            int far = 0;
            for (int y = 0; y < rh; y++)
                for (int x = 0; x < rw; x++)
                {
                    var avg = new double[3];
                    int count = 0;
                    for (int dy = 0; dy < 2 && 2 * y + dy < developed.Height; dy++)
                        for (int dx = 0; dx < 2 && 2 * x + dx < developed.Width; dx++, count++)
                            for (int c = 0; c < 3; c++)
                                avg[c] += RawColor.ToLinear(developed.Data16[((2 * y + dy) * developed.Width + 2 * x + dx) * 3 + c] / 65535.0);
                    for (int c = 0; c < 3; c++)
                    {
                        double v = (mm[3 * c] * avg[0] + mm[3 * c + 1] * avg[1] + mm[3 * c + 2] * avg[2]) / count;
                        int e = (int)Math.Round(RawColor.FromLinear(v) * 255);
                        far = Math.Max(far, Math.Abs(reduced[(y * rw + x) * 4 + c] - e));
                    }
                }
            r.Check(far <= 1, name + ": zoomed out to 1/2, the viewer shows the sRGB rendering of the linear-light average (within " + far + ")");

            // saved as a DNG and opened again
            byte[] dng = ImageIO.Encode(img, ImageFileFormat.Dng);
            if (writeTo != null) File.WriteAllBytes(Path.Combine(writeTo, name + ".dng"), dng);
            var back = ImageIO.MakeUpright(RawDevelop.Decode(dng));
            problems.Clear();
            DngProblems(dng, back, img, new[] { "2026:11:27 12:06:33", "0230" }, problems);
            var bd = LinearDiff.Of(back, img, 2);
            if (!bd.Within(0, 1, 2)) problems.Add("the picture changed");
            r.Check(problems.Count == 0, name + ": saved as a DNG (" + dng.Length + " bytes) and read back: " + bd + Problems(problems));
        }

        /// <summary>A DNG written from a developed picture, read back: its kind, colour tags and EXIF.</summary>
        private static void DngProblems(byte[] dng, PixelImage back, PixelImage img, string[] exifTexts, List<string> problems)
        {
            if (ImageIO.DetectFormat(dng) != ImageFileFormat.Dng) problems.Add("not recognised as a DNG");
            if (back.SourceFormat != ImageFileFormat.Dng) problems.Add("source format " + back.SourceFormat);
            var a = back.Metadata.Raw;
            var e = img.Metadata.Raw;
            if (a == null)
            {
                problems.Add("the raw colour data is missing");
                return;
            }
            if (a.UniqueCameraModel != e.UniqueCameraModel) problems.Add("camera \"" + a.UniqueCameraModel + "\", expected \"" + e.UniqueCameraModel + "\"");
            if (a.Make != e.Make || a.Model != e.Model) problems.Add("make and model \"" + a.Make + " " + a.Model + "\"");
            if (!Near(a.ColorMatrix, e.ColorMatrix, 1e-4)) problems.Add("colour matrix " + Join(a.ColorMatrix) + ", expected " + Join(e.ColorMatrix));
            if (!Near(a.AsShotNeutral, e.AsShotNeutral, 2e-6)) problems.Add("as-shot neutral " + Join(a.AsShotNeutral) + ", expected " + Join(e.AsShotNeutral));
            if (a.CalibrationIlluminant != e.CalibrationIlluminant) problems.Add("illuminant " + a.CalibrationIlluminant);
            if (a.Source != "DNG, linear") problems.Add("described as \"" + a.Source + "\"");
            if (back.Metadata.Exif == null) problems.Add("the EXIF is missing");
            else if (ExifPatcher.ReadOrientation(back.Metadata.Exif) > Orientation.Normal) problems.Add("the orientation isn't 1");
            if (exifTexts != null)
                foreach (var s in exifTexts)
                    if (!Contains(back.Metadata.Exif, s)) problems.Add("the EXIF lacks \"" + s + "\"");
        }

        // ---------------------------------------------------------------------------- DNG

        private static void DngCase(Report r, string folder, string[] f)
        {
            byte[] data = File.ReadAllBytes(Path.Combine(folder, f[2]));
            var expected = PngCodec.Decode(File.ReadAllBytes(Path.Combine(folder, f[3])));
            double[] wb = Numbers(f[4]), matrix = Numbers(f[5]), crop = Numbers(f[6]);
            var problems = new List<string>();
            if (ImageIO.DetectFormat(data) != ImageFileFormat.Dng || ImageIO.FormatFromExtension(f[2]) != ImageFileFormat.Dng)
                problems.Add("not recognised as a DNG");
            var img = ImageIO.MakeUpright(RawDevelop.Decode(data));
            var info = img.Metadata.Raw;
            if (img.SourceFormat != ImageFileFormat.Dng) problems.Add("source format " + img.SourceFormat);
            if (info == null) problems.Add("the raw colour data is missing");
            else
            {
                if (!Near(info.WhiteBalance(), wb, 1e-5)) problems.Add("white balance " + Join(info.WhiteBalance()) + ", expected " + Join(wb));
                if (!Near(info.ColorMatrix, matrix, 1e-9)) problems.Add("colour matrix " + Join(info.ColorMatrix) + ", expected " + Join(matrix));
                if (info.Source != f[7]) problems.Add("described as \"" + info.Source + "\", expected \"" + f[7] + "\"");
            }
            if (img.Width != (int)crop[2] || img.Height != (int)crop[3]) problems.Add("the default crop (" + Join(crop) + ") wasn't applied");
            int worst;
            int differ = EncodedDiff(img, expected, out worst);
            if (differ < 0 || worst > 1) problems.Add(differ < 0 ? "got " + Describe(img) + ", expected " + Describe(expected) : differ + " samples differ, by up to " + worst);
            r.Check(problems.Count == 0, f[1] + ": dng.py's linear DNG reads as " + Describe(img) + (differ > 0 ? " (" + differ + " samples off by 1)" : ", exactly") +
                                         ", with its crop, white balance and colour matrix" + Problems(problems));
        }

        private static void RejectCase(Report r, string folder, string[] f)
        {
            byte[] data = File.ReadAllBytes(Path.Combine(folder, f[2]));
            try
            {
                var img = RawDevelop.Decode(data);
                r.Check(false, "refuse " + f[1] + ": it was read (" + Describe(img) + ")");
            }
            catch (Exception e) when (e is NotSupportedException || e is InvalidDataException)
            {
                r.Check(e.Message.Length > 0, "refuse " + f[1] + ": \"" + e.Message + "\"");
            }
        }

        // ---------------------------------------------------------------------------- real photos

        private static void RealCase(Report r, string folder, string[] f, string writeTo)
        {
            string path = Path.Combine(folder, "real", f[1]);
            if (!File.Exists(path))
            {
                r.Note("the real photo " + f[1] + " isn't in " + Path.Combine(folder, "real") + ": skipped");
                return;
            }
            int refW = 0, refH = 0;
            long[] sums = null;
            Levels levels = null;
            var samples = new List<double[]>();
            foreach (var line in File.ReadAllLines(Path.Combine(folder, f[2])))
            {
                if (line.Length == 0 || line[0] == '#') continue;
                var t = line.Split('\t');
                if (t[0] == "size" && t.Length >= 3)
                {
                    refW = int.Parse(t[1], CultureInfo.InvariantCulture);
                    refH = int.Parse(t[2], CultureInfo.InvariantCulture);
                }
                else if (t[0] == "mosaic_sums" && t.Length >= 5)
                {
                    sums = new long[4];
                    for (int i = 0; i < 4; i++) sums[i] = long.Parse(t[1 + i], CultureInfo.InvariantCulture);
                }
                else if (t[0] == "fields" && t.Length >= 7) levels = new Levels(t, 1);
                else if (t[0] == "sample" && t.Length >= 6)
                    samples.Add(new[] { Number(t[1]), Number(t[2]), Number(t[3]), Number(t[4]), Number(t[5]) });
            }

            // the sensor data
            byte[] data = File.ReadAllBytes(path);
            var watch = Stopwatch.StartNew();
            var raw = TiffCodec.ReadArw(data);
            long readMs = watch.ElapsedMilliseconds;
            var problems = new List<string>();
            var got = new long[4];
            for (int y = 0; y < raw.Height; y++)
            {
                int py = (y & 1) << 1, row = y * raw.Stride;
                for (int x = 0; x < raw.Width; x++) got[py | (x & 1)] += raw.Mosaic[row + x];
            }
            if (sums == null || got[0] != sums[0] || got[1] != sums[1] || got[2] != sums[2] || got[3] != sums[3])
                problems.Add("sums per pattern position " + Join(got) + ", expected " + (sums != null ? Join(sums) : "(none in the reference)"));
            if (levels != null) levels.Compare(raw, problems);
            else problems.Add("the reference has no levels");
            r.Check(problems.Count == 0, f[1] + ": " + raw.Info.Source + ", the sensor values (" + raw.Width + " x " + raw.Height + ", the sums per pattern " +
                                         "position) and levels as expected, read in " + readMs + " ms" + Problems(problems));

            // developed, as the apps open it
            watch.Restart();
            var img = ImageIO.MakeUpright(RawDevelop.Decode(data));
            long openMs = watch.ElapsedMilliseconds;
            problems.Clear();
            int close = 0;
            double worst = 0;
            if (img.Width != refW || img.Height != refH) problems.Add("size " + img.Width + " x " + img.Height + ", expected " + refW + " x " + refH);
            else
            {
                var dec = RawColor.Decode16;
                foreach (var s in samples)
                {
                    int i = ((int)s[1] * img.Width + (int)s[0]) * 3;
                    double e = 0;
                    for (int c = 0; c < 3; c++) e = Math.Max(e, Math.Abs(dec[img.Data16[i + c]] - s[2 + c]));
                    if (e <= 3e-5) close++;
                    if (e > worst) worst = e;
                }
                // 3e-5: the 16-bit encoding's rounding, near white about 2.5e-5 in linear light
                if (samples.Count == 0 || close < 0.999 * samples.Count || worst > 0.004) problems.Add("too far from develop.py's");
            }
            r.Check(problems.Count == 0, f[1] + ": opened (read and developed) in " + openMs + " ms, " + Describe(img) + "; " + close + " of " + samples.Count +
                                         " samples within 3e-5 of develop.py's (linear), the worst " + worst.ToString("0.#######", CultureInfo.InvariantCulture) +
                                         Problems(problems));

            // saved as a DNG and opened again
            watch.Restart();
            byte[] dng = ImageIO.Encode(img, ImageFileFormat.Dng);
            long saveMs = watch.ElapsedMilliseconds;
            if (writeTo != null) File.WriteAllBytes(Path.Combine(writeTo, Path.GetFileNameWithoutExtension(f[1]) + ".dng"), dng);
            watch.Restart();
            var back = ImageIO.MakeUpright(RawDevelop.Decode(dng));
            long reopenMs = watch.ElapsedMilliseconds;
            problems.Clear();
            DngProblems(dng, back, img, null, problems);
            var bd = LinearDiff.Of(back, img, 2);
            if (!bd.Within(0, 1, 2)) problems.Add("the picture changed");
            r.Check(problems.Count == 0, f[1] + ": saved as a DNG of " + (dng.Length >> 20) + " MB in " + saveMs + " ms, opened again in " + reopenMs + " ms: " + bd +
                                         Problems(problems));
        }

        // ---------------------------------------------------------------------------- formats

        private static void Formats(Report r, string folder)
        {
            bool names = ImageIO.FormatFromExtension("a.ARW") == ImageFileFormat.Arw && ImageIO.FormatFromExtension("b.arw") == ImageFileFormat.Arw &&
                         ImageIO.FormatFromExtension("c.DNG") == ImageFileFormat.Dng && ImageIO.IsSupportedPath("d.Arw") && ImageIO.IsSupportedPath("e.dng") &&
                         Array.IndexOf(ImageIO.SupportedExtensions, ".arw") >= 0 && Array.IndexOf(ImageIO.SupportedExtensions, ".dng") >= 0 &&
                         ImageIO.DefaultExtension(ImageFileFormat.Dng) == ".dng" && ImageIO.OutputFormatFor(ImageFileFormat.Arw) == ImageFileFormat.Dng &&
                         ImageIO.OutputFormatFor(ImageFileFormat.Dng) == ImageFileFormat.Dng && ImageIO.OutputFormatFor(ImageFileFormat.Tiff) == ImageFileFormat.Tiff &&
                         ImageIO.OutputFormatFor(ImageFileFormat.Jpeg) == ImageFileFormat.Jpeg;
            r.Check(names, ".arw and .dng are recognised, and a raw photo is saved as a DNG by default");

            byte[] data = File.ReadAllBytes(Path.Combine(folder, "syn-uncompressed.arw"));
            var img = ImageIO.MakeUpright(RawDevelop.Decode(data));
            var rendered = RawDevelop.RenderSrgb(img);

            // PNG, TIFF and JPEG hold the sRGB rendering, without the raw colour data
            var png = PngCodec.Decode(ImageIO.Encode(img, ImageFileFormat.Png));
            string pd = Compare(png, rendered);
            r.Check(pd == null && png.Metadata.Raw == null, "a raw photo saved as PNG: the sRGB rendering, " + Describe(png) + Problem(pd));
            byte[] tifBytes = ImageIO.Encode(img, ImageFileFormat.Tiff);
            var tif = TiffCodec.Decode(tifBytes);
            string td = Compare(tif, rendered);
            r.Check(td == null && tif.Metadata.Raw == null && ImageIO.DetectFormat(tifBytes) == ImageFileFormat.Tiff && Contains(tif.Metadata.Exif, "ILCE-7RM2"),
                "a raw photo saved as TIFF: the sRGB rendering, " + Describe(tif) + ", the camera's EXIF kept, and read as a TIFF, not an ARW" + Problem(td));
            var jpg = JpegInfo.Read(ImageIO.Encode(img, ImageFileFormat.Jpeg));
            r.Check(jpg != null && jpg.Width == img.Width && jpg.Height == img.Height && Contains(jpg.Exif, "ILCE-7RM2"),
                "a raw photo saved as JPEG: " + (jpg != null ? jpg.Width + " x " + jpg.Height + ", the camera's EXIF kept" : "unreadable"));
            try
            {
                ImageIO.Encode(img, ImageFileFormat.Arw);
                r.Check(false, "saving as ARW: it was written");
            }
            catch (NotSupportedException e)
            {
                r.Check(e.Message.Length > 0, "saving as ARW is refused: \"" + e.Message + "\"");
            }

            // copies of the metadata carry their own copy of the colour data
            var copy = img.Metadata.Clone();
            r.Check(copy.Raw != null && !ReferenceEquals(copy.Raw, img.Metadata.Raw) && copy.Raw.Source == img.Metadata.Raw.Source &&
                    Near(copy.Raw.ColorMatrix, img.Metadata.Raw.ColorMatrix, 0), "copied metadata keeps the raw colour data");

            // a camera that isn't in the table
            try
            {
                var other = RawDevelop.Decode(Replace(data, "ILCE-7RM2", "ILCE-7RM9"));
                r.Check(false, "an unsupported camera: it was read (" + Describe(other) + ")");
            }
            catch (NotSupportedException e)
            {
                r.Check(e.Message.Contains("ILCE-7RM9") && e.Message.Contains("A7R II"), "an unsupported camera is refused: \"" + e.Message + "\"");
            }

            // batch: a raw photo is saved as a DNG, a DNG as a DNG
            string dir = Path.Combine(Path.GetTempPath(), "raw-batch-" + Guid.NewGuid().ToString("N"));
            Directory.CreateDirectory(dir);
            try
            {
                File.WriteAllBytes(Path.Combine(dir, "A.ARW"), data);
                File.WriteAllBytes(Path.Combine(dir, "b.dng"), File.ReadAllBytes(Path.Combine(folder, "py-linear.dng")));
                string error;
                var items = BatchPlanner.Plan(new BatchOptions { InputFolder = dir, OutputFolder = Path.Combine(dir, "out") }, out error);
                bool ok = error == null && items.Count == 2 && items[0].Format == ImageFileFormat.Dng && Path.GetFileName(items[0].OutputPath) == "A.dng" &&
                          items[1].Format == ImageFileFormat.Dng && Path.GetFileName(items[1].OutputPath) == "b.dng";
                var planned = new List<string>();
                foreach (var i in items) planned.Add(Path.GetFileName(i.InputPath) + " -> " + Path.GetFileName(i.OutputPath) + " (" + i.Format + ")");
                r.Check(ok, "batch: " + (error ?? string.Join(", ", planned.ToArray())));
            }
            finally
            {
                try
                {
                    Directory.Delete(dir, true);
                }
                catch (Exception)
                {
                    // a temporary folder; the system clears it
                }
            }
        }

        /// <summary>Cut short and changed files must fail with a message (InvalidDataException or NotSupportedException).</summary>
        private static void Damaged(Report r, string folder)
        {
            var rnd = new Random(7);
            int clean = 0, read = 0, bad = 0;
            var examples = new List<string>();
            foreach (var name in new[] { "syn-uncompressed.arw", "syn-compressed.arw", "py-linear.dng" })
            {
                string path = Path.Combine(folder, name);
                if (!File.Exists(path)) continue;
                byte[] data = File.ReadAllBytes(path);
                for (int k = 0; k < 80; k++)
                {
                    byte[] v;
                    if (k < 20)
                    {
                        v = new byte[(long)data.Length * k / 20];
                        Buffer.BlockCopy(data, 0, v, 0, v.Length);
                    }
                    else
                    {
                        v = (byte[])data.Clone();
                        int changes = 1 + rnd.Next(4);
                        // most of the changes in the directories at the start, where they matter most
                        for (int i = 0; i < changes; i++) v[k % 4 != 0 ? rnd.Next(Math.Min(v.Length, 1024)) : rnd.Next(v.Length)] = (byte)rnd.Next(256);
                    }
                    try
                    {
                        RawDevelop.Decode(v);
                        read++;
                    }
                    catch (Exception e) when (e is NotSupportedException || e is InvalidDataException)
                    {
                        clean++;
                    }
                    catch (Exception e)
                    {
                        bad++;
                        if (examples.Count < 5)
                            examples.Add(name + " (" + (k < 20 ? "cut to " + v.Length + " bytes" : "bytes changed") + "): " + e.GetType().Name + ": " + e.Message);
                    }
                }
            }
            r.Check(bad == 0, "damaged files: " + clean + " refused with a message, " + read + " read anyway" +
                              (bad > 0 ? ", " + bad + " failed otherwise: " + string.Join("; ", examples.ToArray()) : ""));
        }

        // ---------------------------------------------------------------------------- helpers

        /// <summary>The levels, white balance, crop, colour and description a manifest line or reference gives for an ARW.</summary>
        private sealed class Levels
        {
            private readonly double[] _black, _whiteBalance, _crop, _cameraToSrgb;
            private readonly double _white;
            private readonly string _source;

            public Levels(string[] f, int at)
            {
                _black = Numbers(f[at]);
                _white = Number(f[at + 1]);
                _whiteBalance = Numbers(f[at + 2]);
                _crop = Numbers(f[at + 3]);
                _cameraToSrgb = Numbers(f[at + 4]);
                _source = f[at + 5];
            }

            public void Compare(RawPhoto raw, List<string> problems)
            {
                if (!Near(raw.Black, _black, 1e-9)) problems.Add("black " + Join(raw.Black) + ", expected " + Join(_black));
                if (Math.Abs(raw.White - _white) > 1e-9) problems.Add("white " + raw.White + ", expected " + _white);
                if (!Near(raw.WhiteBalance, _whiteBalance, 1e-9)) problems.Add("white balance " + Join(raw.WhiteBalance) + ", expected " + Join(_whiteBalance));
                var crop = new double[] { raw.CropX, raw.CropY, raw.CropWidth, raw.CropHeight };
                if (!Near(crop, _crop, 0)) problems.Add("crop " + Join(crop) + ", expected " + Join(_crop));
                var m = raw.Info.CameraToSrgb();
                if (!Near(m, _cameraToSrgb, 1e-9)) problems.Add("camera to sRGB " + Join(m) + ", expected " + Join(_cameraToSrgb));
                if (raw.Info.Source != _source) problems.Add("described as \"" + raw.Info.Source + "\", expected \"" + _source + "\"");
            }
        }

        /// <summary>
        /// How far a developed picture (sRGB-curve encoded, 16-bit) is from another, in linear light, in 16-bit steps: two
        /// pictures computed in float and in double round a few samples differently, and near white a step in linear light
        /// is less than a step of the encoding, so close is a few steps.
        /// </summary>
        private sealed class LinearDiff
        {
            private string _shape;
            private long _samples, _identical, _close;
            private int _max, _closeSteps;

            public static LinearDiff Of(PixelImage a, PixelImage e, int closeSteps)
            {
                var d = new LinearDiff { _closeSteps = closeSteps };
                if (a.Width != e.Width || a.Height != e.Height || a.Channels != e.Channels || a.BitDepth != 16 || e.BitDepth != 16)
                {
                    d._shape = "got " + Describe(a) + ", expected " + Describe(e);
                    return d;
                }
                var lin = RawColor.Linear16;
                long n = (long)a.Width * a.Height * a.Channels;
                d._samples = n;
                var sa = a.Data16;
                var se = e.Data16;
                for (long i = 0; i < n; i++)
                {
                    int x = sa[i], y = se[i];
                    if (x == y)
                    {
                        d._identical++;
                        d._close++;
                        continue;
                    }
                    int s = Math.Abs(lin[x] - lin[y]);
                    if (s <= closeSteps) d._close++;
                    if (s > d._max) d._max = s;
                }
                return d;
            }

            public bool Within(double identical, double close, int max)
            {
                return _shape == null && _samples > 0 && _identical >= identical * _samples && _close >= close * _samples && _max <= max;
            }

            public override string ToString()
            {
                if (_shape != null) return _shape;
                return Percent(_identical, _samples) + " of the samples identical, " + Percent(_close, _samples) + " within " + _closeSteps +
                       " linear steps, the most " + _max;
            }
        }

        /// <summary>The number of 16-bit samples that differ and the largest difference (-1 when the pictures' shapes differ).</summary>
        private static int EncodedDiff(PixelImage a, PixelImage e, out int worst)
        {
            worst = 0;
            if (a.Width != e.Width || a.Height != e.Height || a.Channels != e.Channels || a.BitDepth != 16 || e.BitDepth != 16) return -1;
            int n = a.Width * a.Height * a.Channels, differ = 0;
            for (int i = 0; i < n; i++)
            {
                int d = Math.Abs(a.Data16[i] - e.Data16[i]);
                if (d == 0) continue;
                differ++;
                if (d > worst) worst = d;
            }
            return differ;
        }

        private static string Compare(PixelImage a, PixelImage e)
        {
            if (a.Width != e.Width || a.Height != e.Height || a.Channels != e.Channels || a.BitDepth != e.BitDepth)
                return "got " + Describe(a) + ", expected " + Describe(e);
            int n = a.Width * a.Height * a.Channels, bad = 0, first = -1;
            for (int i = 0; i < n; i++)
            {
                if (Sample(a, i) == Sample(e, i)) continue;
                if (bad++ == 0) first = i;
            }
            if (bad == 0) return null;
            int px = first / a.Channels;
            return bad + " samples differ, the first at x " + px % a.Width + ", y " + px / a.Width + ", channel " + first % a.Channels + ": " +
                   Sample(a, first) + " instead of " + Sample(e, first);
        }

        private static int Sample(PixelImage img, int i)
        {
            return img.BitDepth == 8 ? img.Data8[i] : img.Data16[i];
        }

        private static string Describe(PixelImage img)
        {
            string model = img.Channels == 1 ? "grey" : img.Channels == 2 ? "grey + alpha" : img.Channels == 3 ? "RGB" : "RGBA";
            return img.Width + " x " + img.Height + " " + model + " " + img.BitDepth + "-bit";
        }

        private static double Number(string s)
        {
            return double.Parse(s, NumberStyles.Float, CultureInfo.InvariantCulture);
        }

        private static double[] Numbers(string s)
        {
            var parts = s.Split(',');
            var v = new double[parts.Length];
            for (int i = 0; i < parts.Length; i++) v[i] = Number(parts[i]);
            return v;
        }

        /// <summary>Equal in length and within <paramref name="tolerance"/> (relative to values above 1).</summary>
        private static bool Near(double[] a, double[] b, double tolerance)
        {
            if (a == null || b == null || a.Length != b.Length) return false;
            for (int i = 0; i < a.Length; i++)
                if (!(Math.Abs(a[i] - b[i]) <= tolerance * Math.Max(1, Math.Abs(b[i])))) return false;
            return true;
        }

        private static string Join(double[] v)
        {
            if (v == null) return "(none)";
            var s = new string[v.Length];
            for (int i = 0; i < v.Length; i++) s[i] = v[i].ToString("0.#########", CultureInfo.InvariantCulture);
            return string.Join(", ", s);
        }

        private static string Join(long[] v)
        {
            var s = new string[v.Length];
            for (int i = 0; i < v.Length; i++) s[i] = v[i].ToString(CultureInfo.InvariantCulture);
            return string.Join(", ", s);
        }

        private static string Percent(long part, long whole)
        {
            return (whole > 0 ? 100.0 * part / whole : 0).ToString("0.###", CultureInfo.InvariantCulture) + "%";
        }

        private static string Problem(string diff)
        {
            return diff != null ? ": " + diff : "";
        }

        private static string Problems(List<string> problems)
        {
            return problems.Count > 0 ? ": " + string.Join("; ", problems.ToArray()) : "";
        }

        private static bool Contains(byte[] hay, string text)
        {
            if (hay == null) return false;
            byte[] needle = Encoding.ASCII.GetBytes(text);
            for (int i = 0; i + needle.Length <= hay.Length; i++)
            {
                int k = 0;
                while (k < needle.Length && hay[i + k] == needle[k]) k++;
                if (k == needle.Length) return true;
            }
            return false;
        }

        /// <summary>A copy with every occurrence of one ASCII text replaced by another of the same length.</summary>
        private static byte[] Replace(byte[] data, string from, string to)
        {
            byte[] a = Encoding.ASCII.GetBytes(from), b = Encoding.ASCII.GetBytes(to);
            var v = (byte[])data.Clone();
            for (int i = 0; i + a.Length <= v.Length; i++)
            {
                int k = 0;
                while (k < a.Length && v[i + k] == a[k]) k++;
                if (k == a.Length) Buffer.BlockCopy(b, 0, v, i, b.Length);
            }
            return v;
        }

        /// <summary>The first byte where the two differ (or the shorter one's length), or -1 when they're the same.</summary>
        private static int FirstDifference(byte[] a, byte[] b)
        {
            int n = Math.Min(a.Length, b.Length);
            for (int i = 0; i < n; i++)
                if (a[i] != b[i]) return i;
            return a.Length == b.Length ? -1 : n;
        }
    }
}
