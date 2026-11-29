using System;

namespace FisheyeFriend.Core.Imaging
{
    /// <summary>
    /// What a picture developed from a camera raw file is, so that it can be shown, saved, and written back as a raw
    /// (a linear DNG). Such a picture holds the camera's own colours: camera-native RGB, demosaiced but not
    /// white-balanced, with black at 0 and the sensor's white at 1, in linear light encoded with the sRGB transfer curve,
    /// in 16 bits. The curve lets every resampler in the apps treat it like any other photo (they decode sRGB to linear
    /// light themselves); its colours are turned into sRGB, with the white balance and colour matrix below, only for
    /// display (<see cref="PixelImage.CopyToRgba32"/>) and for JPEG, PNG and TIFF output.
    /// </summary>
    public sealed class RawInfo
    {
        public string Make = "";
        public string Model = "";
        /// <summary>The camera's name as DNG readers look it up (DNG UniqueCameraModel), e.g. "Sony ILCE-7RM2".</summary>
        public string UniqueCameraModel = "";

        /// <summary>XYZ to camera colour, 3 x 3 row by row (DNG ColorMatrix1), for <see cref="CalibrationIlluminant"/>.</summary>
        public double[] ColorMatrix = { 1, 0, 0, 0, 1, 0, 0, 0, 1 };

        /// <summary>The EXIF light source the matrix is for: 21 = D65.</summary>
        public int CalibrationIlluminant = 21;

        /// <summary>A neutral grey's camera colour as shot (DNG AsShotNeutral): the inverse of the white balance, green 1.</summary>
        public double[] AsShotNeutral = { 1, 1, 1 };

        /// <summary>The exposure the raw needs to look right, in EV (DNG BaselineExposure).</summary>
        public double BaselineExposure;

        /// <summary>Where the picture came from, for messages, e.g. "Sony ARW, compressed".</summary>
        public string Source = "";

        public RawInfo Clone()
        {
            return new RawInfo
            {
                Make = Make,
                Model = Model,
                UniqueCameraModel = UniqueCameraModel,
                ColorMatrix = (double[])ColorMatrix.Clone(),
                CalibrationIlluminant = CalibrationIlluminant,
                AsShotNeutral = (double[])AsShotNeutral.Clone(),
                BaselineExposure = BaselineExposure,
                Source = Source,
            };
        }

        /// <summary>The as-shot white balance: the multipliers that make a neutral grey neutral (green 1).</summary>
        public double[] WhiteBalance()
        {
            var wb = new double[3];
            for (int c = 0; c < 3; c++) wb[c] = AsShotNeutral[c] > 0 ? AsShotNeutral[1] / AsShotNeutral[c] : 1;
            return wb;
        }

        /// <summary>
        /// Camera-native linear RGB to linear sRGB, white balance included: 3 x 3, row by row. As dcraw and LibRaw do it:
        /// the camera matrix times XYZ-to-sRGB, its rows scaled so a white-balanced neutral stays neutral, inverted, and then
        /// applied to the white-balanced camera colour.
        /// </summary>
        public double[] CameraToSrgb()
        {
            double[] xyzRgb = { 0.412453, 0.357580, 0.180423, 0.212671, 0.715160, 0.072169, 0.019334, 0.119193, 0.950227 };
            var camRgb = new double[9];
            for (int i = 0; i < 3; i++)
            {
                double sum = 0;
                for (int j = 0; j < 3; j++)
                {
                    double v = 0;
                    for (int k = 0; k < 3; k++) v += ColorMatrix[3 * i + k] * xyzRgb[3 * k + j];
                    camRgb[3 * i + j] = v;
                    sum += v;
                }
                if (Math.Abs(sum) < 1e-12) sum = 1;
                for (int j = 0; j < 3; j++) camRgb[3 * i + j] /= sum;
            }
            var rgbCam = Invert3(camRgb);
            var wb = WhiteBalance();
            var m = new double[9];
            for (int i = 0; i < 3; i++)
                for (int j = 0; j < 3; j++)
                    m[3 * i + j] = rgbCam[3 * i + j] * wb[j];
            return m;
        }

        internal static double[] Invert3(double[] a)
        {
            double c00 = a[4] * a[8] - a[5] * a[7], c01 = a[5] * a[6] - a[3] * a[8], c02 = a[3] * a[7] - a[4] * a[6];
            double det = a[0] * c00 + a[1] * c01 + a[2] * c02;
            if (Math.Abs(det) < 1e-15) throw new ArgumentException("The camera's colour matrix can't be inverted.");
            double inv = 1 / det;
            return new[]
            {
                c00 * inv, (a[2] * a[7] - a[1] * a[8]) * inv, (a[1] * a[5] - a[2] * a[4]) * inv,
                c01 * inv, (a[0] * a[8] - a[2] * a[6]) * inv, (a[2] * a[3] - a[0] * a[5]) * inv,
                c02 * inv, (a[1] * a[6] - a[0] * a[7]) * inv, (a[0] * a[4] - a[1] * a[3]) * inv,
            };
        }
    }

    /// <summary>The sRGB transfer curve as the raw pictures use it, with tables for the conversions done per sample.</summary>
    public static class RawColor
    {
        public static double ToLinear(double v)
        {
            if (v <= 0) return 0;
            if (v >= 1) return 1;
            return v <= 0.04045 ? v / 12.92 : Math.Pow((v + 0.055) / 1.055, 2.4);
        }

        public static double FromLinear(double v)
        {
            if (v <= 0) return 0;
            if (v >= 1) return 1;
            return v <= 0.0031308 ? v * 12.92 : 1.055 * Math.Pow(v, 1 / 2.4) - 0.055;
        }

        private static float[] _decode16, _decode8;
        private static ushort[] _encode16, _linear16;
        private static byte[] _encode8;
        private static readonly object Gate = new object();

        /// <summary>16-bit encoded sample to linear light (0..1).</summary>
        public static float[] Decode16
        {
            get
            {
                if (_decode16 == null)
                    lock (Gate)
                        if (_decode16 == null)
                        {
                            var t = new float[65536];
                            for (int i = 0; i < t.Length; i++) t[i] = (float)ToLinear(i / 65535.0);
                            _decode16 = t;
                        }
                return _decode16;
            }
        }

        /// <summary>8-bit encoded sample to linear light (0..1).</summary>
        public static float[] Decode8
        {
            get
            {
                if (_decode8 == null)
                    lock (Gate)
                        if (_decode8 == null)
                        {
                            var t = new float[256];
                            for (int i = 0; i < t.Length; i++) t[i] = (float)ToLinear(i / 255.0);
                            _decode8 = t;
                        }
                return _decode8;
            }
        }

        /// <summary>Linear light in 16-bit steps (index = round(v * 65535)) to the 16-bit encoded sample.</summary>
        public static ushort[] Encode16
        {
            get
            {
                if (_encode16 == null)
                    lock (Gate)
                        if (_encode16 == null)
                        {
                            var t = new ushort[65536];
                            for (int i = 0; i < t.Length; i++) t[i] = (ushort)Math.Round(FromLinear(i / 65535.0) * 65535);
                            _encode16 = t;
                        }
                return _encode16;
            }
        }

        /// <summary>16-bit encoded sample to linear light in 16-bit steps (what a linear DNG stores).</summary>
        public static ushort[] Linear16
        {
            get
            {
                if (_linear16 == null)
                    lock (Gate)
                        if (_linear16 == null)
                        {
                            var t = new ushort[65536];
                            for (int i = 0; i < t.Length; i++) t[i] = (ushort)Math.Round(ToLinear(i / 65535.0) * 65535);
                            _linear16 = t;
                        }
                return _linear16;
            }
        }

        /// <summary>Linear light in 16-bit steps to the 8-bit sRGB sample (for display).</summary>
        public static byte[] Encode8
        {
            get
            {
                if (_encode8 == null)
                    lock (Gate)
                        if (_encode8 == null)
                        {
                            var t = new byte[65536];
                            for (int i = 0; i < t.Length; i++) t[i] = (byte)Math.Round(FromLinear(i / 65535.0) * 255);
                            _encode8 = t;
                        }
                return _encode8;
            }
        }

        /// <summary>A linear value (any range) to its 16-bit step, clamped.</summary>
        public static int Step(float v)
        {
            if (!(v > 0)) return 0;
            if (v >= 1) return 65535;
            return (int)(v * 65535 + 0.5f);
        }
    }
}
