using System;
using System.IO;
using FisheyeFriend.Core.Defish;
using FisheyeFriend.Core.Imaging;
using FisheyeFriend.Core.Testing;
using FisheyeFriend.Gpu;
using NUnit.Framework;
using UnityEngine;

namespace FisheyeFriend.Tests
{
    /// <summary>
    /// The live preview in the main window (GpuLiveView, FisheyeFriendLive.compute). Its plan maps result points to the photo
    /// as the defish does (Defisher.ResultToPhoto), for landscape and portrait photos and each edge and size choice. The GPU's
    /// picture matches a CPU reference: sample for sample where it samples bicubically (a magnified view), and on average
    /// where it samples the mip levels (a reduced view, against the photo's linear-light mean over each window pixel).
    /// </summary>
    public class LiveViewTests
    {
        private static DefishModel Model => DefishModel.Parse(File.ReadAllText(Path.Combine(Application.streamingAssetsPath, "defish-hemi-model.json")));

        private static DefishSettings Settings(DefishEdges edges, DefishOutputSize size)
        {
            var s = new DefishSettings { Edges = edges, OutputSize = size };
            s.Adjust.Strength = 0.95;
            s.Adjust.AmountX = 1.1;
            s.Adjust.AmountY = 0.85;
            s.Adjust.ShapeX = new[] { 1.0, 1.05, 1.0, 0.9 };
            return s;
        }

        [Test]
        public void Plan_MapsLikeTheDefish()
        {
            var model = Model;
            var rnd = new System.Random(3);
            double worst = 0;
            int cases = 0;
            // width, height, the camera's orientation tag (portraits are turned into the lens' frame by it, or a quarter turn)
            foreach (var shape in new[] { new[] { 300, 200, 1 }, new[] { 200, 300, 0 }, new[] { 200, 300, 6 }, new[] { 200, 300, 8 }, new[] { 301, 199, 3 } })
                foreach (var edges in new[] { DefishEdges.Extend, DefishEdges.Crop })
                    foreach (var size in new[] { DefishOutputSize.FullDetail, DefishOutputSize.SameAsPhoto })
                    {
                        var photo = new PixelImage(shape[0], shape[1], 3, 8);
                        photo.Metadata.SourceOrientation = shape[2];
                        var s = Settings(edges, size);
                        var g = DefishGeometry.FromModel(model, s.Adjust, Defisher.SensorAspect(photo), 129);
                        var plan = LiveViewPlan.For(g, photo, s);
                        int w, h;
                        Defisher.OutputSize(g, photo, s, out w, out h);
                        string what = shape[0] + " x " + shape[1] + ", orientation " + shape[2] + ", " + edges + ", " + size;
                        Assert.AreEqual(w, plan.ResultWidth, what + ": width");
                        Assert.AreEqual(h, plan.ResultHeight, what + ": height");
                        Assert.IsTrue(plan.Fits(g, photo, s), what + ": the plan fits its own settings");
                        for (int k = 0; k < 200; k++)
                        {
                            double rx = rnd.NextDouble() * w - 0.5, ry = rnd.NextDouble() * h - 0.5;
                            double ex, ey, ax, ay;
                            Defisher.ResultToPhoto(g, photo, s, rx, ry, out ex, out ey);
                            plan.PhotoPoint(rx, ry, out ax, out ay);
                            worst = Math.Max(worst, Math.Max(Math.Abs(ax - ex), Math.Abs(ay - ey)));
                        }
                        cases++;
                    }
            Debug.Log("[LiveViewTests] the live plan against ResultToPhoto, " + cases + " cases: at most " + worst.ToString("0.###e0") + " px apart");
            Assert.Less(worst, 1e-6, "the live plan's chain and ResultToPhoto disagree");
        }

        [Test]
        public void Gpu_LivePictureMatchesCpu()
        {
            string why;
            var gpu = GpuLiveView.Create(out why);
            if (gpu == null) Assert.Ignore("No live preview on the GPU here: " + why);
            var model = Model;
            try
            {
                foreach (int orientation in new[] { 1, 6 })      // landscape; a portrait turned by its tag
                {
                    var photo = orientation == 1 ? Conformance.Scene(600, 400, 3, 8) : Conformance.Scene(400, 600, 3, 8);
                    photo.Metadata.SourceOrientation = orientation;
                    var s = Settings(DefishEdges.Extend, DefishOutputSize.FullDetail);
                    var g = DefishGeometry.FromModel(model, s.Adjust, Defisher.SensorAspect(photo), 129);
                    var plan = LiveViewPlan.For(g, photo, s);
                    gpu.SetPhoto(photo);
                    Assert.IsTrue(gpu.Ready(photo), "the photo is on the GPU");
                    var src = new byte[photo.Width * photo.Height * 4];
                    photo.CopyToRgba32(0, 0, photo.Width, photo.Height, src, false);
                    string what = "orientation " + orientation + ", result " + plan.ResultWidth + " x " + plan.ResultHeight;

                    // magnified 3x, whole pixels: Catmull-Rom on the photo's own samples
                    {
                        const int vw = 96, vh = 72;
                        const double scale = 3;
                        double offX = Math.Round(plan.ResultWidth * 0.3) * scale, offY = Math.Round(plan.ResultHeight * 0.4) * scale;
                        var px = Read(gpu.Render(plan, vw, vh, offX, offY, scale, true));
                        int worst = 0, off = 0, n = 0;
                        for (int j = 0; j < vh; j++)
                            for (int i = 0; i < vw; i++)
                            {
                                double rx = Math.Floor((i + 0.5 + offX) / scale), ry = Math.Floor((j + 0.5 + offY) / scale);
                                double x, y;
                                plan.PhotoPoint(rx, ry, out x, out y);
                                var e = Bicubic(src, photo.Width, photo.Height, x, y);
                                int o = ((vh - 1 - j) * vw + i) * 4;
                                for (int c = 0; c < 3; c++)
                                {
                                    int d = Math.Abs(px[o + c] - e[c]);
                                    worst = Math.Max(worst, d);
                                    if (d > 1) off++;
                                    n++;
                                }
                            }
                        Debug.Log("[LiveViewTests] " + what + ", magnified 3x: " + off + " of " + n + " samples more than 1 level from the CPU's, at most " + worst);
                        Assert.LessOrEqual(worst, 4, what + ", magnified: the largest difference");
                        Assert.LessOrEqual(off, n / 100, what + ", magnified: samples more than 1 level off");
                    }

                    // reduced to 1/4: the mip levels, against each window pixel's linear-light mean of 4 x 4 result pixels
                    {
                        const int vw = 80, vh = 60, at = 8;         // the window starts 8 of its pixels into the result
                        const double scale = 0.25;
                        var px = Read(gpu.Render(plan, vw, vh, at, at, scale, false));
                        double absSum = 0, signed = 0;
                        int n = 0;
                        for (int j = 0; j < vh; j++)
                            for (int i = 0; i < vw; i++)
                            {
                                var mean = new double[3];
                                for (int b = 0; b < 4; b++)
                                    for (int a = 0; a < 4; a++)
                                    {
                                        double x, y;
                                        plan.PhotoPoint((i + at) / scale + a, (j + at) / scale + b, out x, out y);   // the 4 x 4 result pixels window pixel (i, j) covers
                                        var lin = BilinearLinear(src, photo.Width, photo.Height, x, y);
                                        for (int c = 0; c < 3; c++) mean[c] += lin[c] / 16;
                                    }
                                int o = ((vh - 1 - j) * vw + i) * 4;
                                for (int c = 0; c < 3; c++)
                                {
                                    double e = FromLinear(mean[c]) * 255;
                                    absSum += Math.Abs(px[o + c] - e);
                                    signed += px[o + c] - e;
                                    n++;
                                }
                            }
                        double meanAbs = absSum / n, bias = signed / n;
                        Debug.Log("[LiveViewTests] " + what + ", reduced to 1/4: mean difference " + meanAbs.ToString("0.00") + " levels, bias " + bias.ToString("0.00"));
                        Assert.LessOrEqual(meanAbs, 8, what + ", reduced: the mean difference");
                        Assert.LessOrEqual(Math.Abs(bias), 2, what + ", reduced: the bias (mip levels averaged in linear light, and the right part of the photo)");
                    }
                }
            }
            finally
            {
                gpu.Dispose();
            }
        }

        // ---------------------------------------------------------------------------- the CPU reference

        private static byte[] Read(RenderTexture rt)
        {
            Assert.IsNotNull(rt, "no picture was made");
            var prev = RenderTexture.active;
            var t = new Texture2D(rt.width, rt.height, TextureFormat.RGBA32, false, true);
            try
            {
                RenderTexture.active = rt;
                t.ReadPixels(new Rect(0, 0, rt.width, rt.height), 0, 0, false);
                t.Apply(false, false);
                return t.GetRawTextureData();
            }
            finally
            {
                RenderTexture.active = prev;
                UnityEngine.Object.DestroyImmediate(t);
            }
        }

        private static double[] CatmullRom(double x)
        {
            double x2 = x * x, x3 = x2 * x;
            return new[] { 0.5 * (-x3 + 2 * x2 - x), 0.5 * (3 * x3 - 5 * x2 + 2), 0.5 * (-3 * x3 + 4 * x2 + x), 0.5 * (x3 - x2) };
        }

        /// <summary>Catmull-Rom at (x, y) (pixel centres at whole numbers, top row first), edges repeated, as 8-bit samples.</summary>
        private static int[] Bicubic(byte[] src, int w, int h, double x, double y)
        {
            double fx = Math.Floor(x), fy = Math.Floor(y);
            var wx = CatmullRom(x - fx);
            var wy = CatmullRom(y - fy);
            var r = new double[3];
            for (int j = 0; j < 4; j++)
            {
                int yy = Math.Max(0, Math.Min(h - 1, (int)fy - 1 + j));
                for (int i = 0; i < 4; i++)
                {
                    int xx = Math.Max(0, Math.Min(w - 1, (int)fx - 1 + i));
                    int o = (yy * w + xx) * 4;
                    for (int c = 0; c < 3; c++) r[c] += wx[i] * wy[j] * src[o + c];
                }
            }
            return new[] { Clamp8(r[0]), Clamp8(r[1]), Clamp8(r[2]) };
        }

        /// <summary>Bilinear at (x, y) in linear light (0..1).</summary>
        private static double[] BilinearLinear(byte[] src, int w, int h, double x, double y)
        {
            x = Math.Max(0, Math.Min(w - 1, x));
            y = Math.Max(0, Math.Min(h - 1, y));
            int x0 = (int)x, y0 = (int)y, x1 = Math.Min(w - 1, x0 + 1), y1 = Math.Min(h - 1, y0 + 1);
            double fx = x - x0, fy = y - y0;
            var r = new double[3];
            for (int c = 0; c < 3; c++)
            {
                double a = ToLinear(src[(y0 * w + x0) * 4 + c] / 255.0), b = ToLinear(src[(y0 * w + x1) * 4 + c] / 255.0);
                double d = ToLinear(src[(y1 * w + x0) * 4 + c] / 255.0), e = ToLinear(src[(y1 * w + x1) * 4 + c] / 255.0);
                r[c] = (a + (b - a) * fx) * (1 - fy) + (d + (e - d) * fx) * fy;
            }
            return r;
        }

        private static int Clamp8(double v)
        {
            return (int)Math.Max(0, Math.Min(255, Math.Round(v)));
        }

        private static double ToLinear(double v)
        {
            return v <= 0.04045 ? v / 12.92 : Math.Pow((v + 0.055) / 1.055, 2.4);
        }

        private static double FromLinear(double v)
        {
            v = Math.Max(0, Math.Min(1, v));
            return v <= 0.0031308 ? v * 12.92 : 1.055 * Math.Pow(v, 1 / 2.4) - 0.055;
        }
    }
}
