using System;
using FisheyeFriend.Core.Imaging;

namespace FisheyeFriend.Core.Defish
{
    /// <summary>
    /// What the GPU's live preview (FisheyeFriendLive.compute, driven by GpuLiveView) needs to show a photo defished with a
    /// geometry and settings without making the result: the result's size, and the chain from a point of the upright result
    /// to the photo point it shows, in normalised coordinates (0..1 across): the turn into the lens' landscape frame (an
    /// affine map), the canvas (the part of the defished frame the result covers), the geometry's own node grid and
    /// interpolation, and the turn back. It is <see cref="Defisher.ResultToPhoto"/> laid out for a shader;
    /// <see cref="PhotoPoint"/> runs it in C#, and LiveViewTests holds the two together.
    /// </summary>
    public sealed class LiveViewPlan
    {
        /// <summary>The geometry the plan maps with.</summary>
        public DefishGeometry Geometry { get; private set; }

        /// <summary>The result's size, upright, as <see cref="Defisher.Process"/> makes it.</summary>
        public int ResultWidth { get; private set; }
        public int ResultHeight { get; private set; }

        /// <summary>The photo's size (upright).</summary>
        public int PhotoWidth { get; private set; }
        public int PhotoHeight { get; private set; }

        /// <summary>The upright result to the lens frame's output (normalised): (T0 x + T1 y + T4, T2 x + T3 y + T5).</summary>
        public readonly double[] Turn = new double[6];

        /// <summary>The lens frame's photo to the upright photo (normalised), in the same form.</summary>
        public readonly double[] Back = new double[6];

        /// <summary>The part of the defished frame the result shows (in the lens frame).</summary>
        public DefishCanvas Canvas { get; private set; }

        public static LiveViewPlan For(DefishGeometry g, PixelImage upright, DefishSettings settings)
        {
            if (g == null) throw new ArgumentNullException(nameof(g));
            if (upright == null) throw new ArgumentNullException(nameof(upright));
            var s = (settings ?? new DefishSettings()).Clone();
            s.Validate();
            int turn = Defisher.SensorTurn(upright);
            bool swap = Orientation.SwapsAxes(turn);
            int w = swap ? upright.Height : upright.Width, h = swap ? upright.Width : upright.Height;
            DefishCanvas c;
            int ow, oh;
            Defisher.Plan(g, w, h, s, out c, out ow, out oh);
            var p = new LiveViewPlan
            {
                Geometry = g,
                Canvas = c,
                ResultWidth = swap ? oh : ow,
                ResultHeight = swap ? ow : oh,
                PhotoWidth = upright.Width,
                PhotoHeight = upright.Height,
                _edges = s.Edges,
                _size = s.OutputSize,
            };
            Affine(turn, p.Turn);
            Affine(Orientation.Inverse(turn), p.Back);
            return p;
        }

        /// <summary>An orientation on normalised coordinates, which is an affine map (a turn or flip of the unit square).</summary>
        private static void Affine(int orientation, double[] m)
        {
            double x0, y0, x1, y1, x2, y2;
            DefishPreview.Turn(orientation, 0, 0, out x0, out y0);
            DefishPreview.Turn(orientation, 1, 0, out x1, out y1);
            DefishPreview.Turn(orientation, 0, 1, out x2, out y2);
            m[0] = x1 - x0;
            m[1] = x2 - x0;
            m[2] = y1 - y0;
            m[3] = y2 - y0;
            m[4] = x0;
            m[5] = y0;
        }

        /// <summary>
        /// The photo point (upright, pixel centres at whole numbers) shown at result point (<paramref name="rx"/>,
        /// <paramref name="ry"/>) (pixel centres at whole numbers), by the shader's chain.
        /// </summary>
        public void PhotoPoint(double rx, double ry, out double x, out double y)
        {
            double nx = (rx + 0.5) / ResultWidth, ny = (ry + 0.5) / ResultHeight;
            double ox = Turn[0] * nx + Turn[1] * ny + Turn[4], oy = Turn[2] * nx + Turn[3] * ny + Turn[5];
            var c = Canvas;
            double s, t, a, b, cc, d;
            Geometry.Map(c.U0 + ox * c.Width, c.V0 + oy * c.Height, out s, out t, out a, out b, out cc, out d);
            double px = Back[0] * s + Back[1] * t + Back[4], py = Back[2] * s + Back[3] * t + Back[5];
            x = px * PhotoWidth - 0.5;
            y = py * PhotoHeight - 0.5;
        }

        /// <summary>Whether a plan made now for these settings would be this one (the same geometry, edges and output size).</summary>
        public bool Fits(DefishGeometry g, PixelImage upright, DefishSettings s)
        {
            return ReferenceEquals(g, Geometry) && upright != null && upright.Width == PhotoWidth && upright.Height == PhotoHeight &&
                   s != null && s.Edges == _edges && s.OutputSize == _size;
        }

        private DefishEdges _edges;
        private DefishOutputSize _size;
    }
}
