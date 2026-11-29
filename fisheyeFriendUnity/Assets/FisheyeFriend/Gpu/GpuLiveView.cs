using System;
using System.Threading.Tasks;
using FisheyeFriend.Core.Defish;
using FisheyeFriend.Core.Imaging;
using UnityEngine;

namespace FisheyeFriend.Gpu
{
    /// <summary>
    /// The live preview on the GPU (FisheyeFriendLive.compute): the open photo defished for the part of the main window that
    /// shows it, at the window's zoom, as the settings change, without making the result. The photo goes to the GPU once, with
    /// mip levels averaged in linear light; each picture maps every window pixel through a <see cref="LiveViewPlan"/> (the
    /// geometry's own nodes and interpolation) and samples the photo: bicubically where the result is magnified or about the
    /// photo's size, from the mip levels where it is reduced. A picture is made again only when something it shows changed.
    /// Call it on Unity's main thread.
    /// </summary>
    public sealed class GpuLiveView : IDisposable
    {
        public const string ShaderName = "FisheyeFriendLive";

        private readonly ComputeShader _cs;
        private readonly int _kLive, _kDown, _kCopy;

        private PixelImage _photo;            // the photo on the GPU (or being prepared for it)
        private int _serial;
        private RenderTexture _src;           // its samples (sRGB-encoded) with mip levels
        private int _srcW, _srcH;

        private ComputeBuffer _nodes;
        private DefishGeometry _nodesFor;

        private RenderTexture _out;
        private LiveViewPlan _outPlan;
        private int _outSerial = -1;
        private double _outX, _outY, _outScale;
        private bool _outWhole;

        private GpuLiveView(ComputeShader cs, int kLive, int kDown, int kCopy)
        {
            _cs = cs;
            _kLive = kLive;
            _kDown = kDown;
            _kCopy = kCopy;
        }

        /// <summary>The live preview, or null (with the reason) where this computer or build can't make it.</summary>
        public static GpuLiveView Create(out string why)
        {
            why = null;
            if (!SystemInfo.supportsComputeShaders)
            {
                why = "this computer's graphics don't support compute shaders";
                return null;
            }
            if (!SystemInfo.SupportsRandomWriteOnRenderTextureFormat(RenderTextureFormat.ARGB32))
            {
                why = "the graphics can't write 8-bit textures from compute shaders";
                return null;
            }
            var cs = Resources.Load<ComputeShader>(ShaderName);
            if (cs == null)
            {
                why = "the shader " + ShaderName + " is missing from the build";
                return null;
            }
            int kLive, kDown, kCopy;
            try
            {
                kLive = cs.FindKernel("Live");
                kDown = cs.FindKernel("LiveDown");
                kCopy = cs.FindKernel("LiveCopy");
            }
            catch (ArgumentException)
            {
                why = "the shader " + ShaderName + " has no live preview kernels";
                return null;
            }
            if (!cs.IsSupported(kLive) || !cs.IsSupported(kDown) || !cs.IsSupported(kCopy))
            {
                why = "the live preview shader didn't compile for this graphics device (see the console)";
                return null;
            }
            return new GpuLiveView(cs, kLive, kDown, kCopy);
        }

        /// <summary>The photo the GPU holds or is preparing (null for none).</summary>
        public PixelImage Photo => _photo;

        /// <summary>True when pictures of <paramref name="photo"/> can be made.</summary>
        public bool Ready(PixelImage photo)
        {
            return photo != null && ReferenceEquals(photo, _photo) && _src != null;
        }

        // ================================================================== the photo

        /// <summary>
        /// Puts a photo on the GPU: its samples are prepared on a worker thread, then uploaded with their mip levels. A photo
        /// larger than the GPU's largest texture is reduced (by whole factors, averaged in linear light) to fit.
        /// </summary>
        public async Task SetPhotoAsync(PixelImage upright)
        {
            int serial = Begin(upright);
            if (upright == null) return;
            int w = 0, h = 0;
            int max = Math.Max(1, SystemInfo.maxTextureSize);
            byte[] bytes = await Task.Run(() => Samples(upright, max, out w, out h));
            if (serial != _serial) return;    // another photo came meanwhile
            Build(bytes, w, h);
        }

        /// <summary><see cref="SetPhotoAsync"/>, all on the calling (main) thread (for tests and tools).</summary>
        public void SetPhoto(PixelImage upright)
        {
            Begin(upright);
            if (upright == null) return;
            int w, h;
            var bytes = Samples(upright, Math.Max(1, SystemInfo.maxTextureSize), out w, out h);
            Build(bytes, w, h);
        }

        /// <summary>Lets go of the photo (the GPU memory too).</summary>
        public void Clear()
        {
            Begin(null);
        }

        private int Begin(PixelImage upright)
        {
            ReleaseSource();
            _photo = upright;
            _outPlan = null;
            return ++_serial;
        }

        /// <summary>The photo's samples as the viewer shows them (RGBA32, sRGB, bottom row first), reduced to fit if need be.</summary>
        private static byte[] Samples(PixelImage img, int max, out int w, out int h)
        {
            int n = 1;
            while ((img.Width + n - 1) / n > max || (img.Height + n - 1) / n > max) n++;
            if (n == 1)
            {
                w = img.Width;
                h = img.Height;
                var b = new byte[(long)w * h * 4];
                img.CopyToRgba32(0, 0, w, h, b, true);
                return b;
            }
            var top = DisplayReducer.ReduceToRgba32(img, n, out w, out h);
            var flipped = new byte[top.Length];
            int row = w * 4;
            for (int y = 0; y < h; y++) Buffer.BlockCopy(top, y * row, flipped, (h - 1 - y) * row, row);
            return flipped;
        }

        private void Build(byte[] bytes, int w, int h)
        {
            var upload = new Texture2D(w, h, TextureFormat.RGBA32, false, true)
            {
                filterMode = FilterMode.Point,
                wrapMode = TextureWrapMode.Clamp,
                hideFlags = HideFlags.HideAndDontSave,
            };
            var temps = new System.Collections.Generic.List<RenderTexture>();
            RenderTexture src = null;
            try
            {
                upload.LoadRawTextureData(bytes);
                upload.Apply(false, true);
                src = new RenderTexture(new RenderTextureDescriptor(w, h, RenderTextureFormat.ARGB32, 0)
                {
                    useMipMap = true,
                    autoGenerateMips = false,
                    enableRandomWrite = true,
                    sRGB = false,
                    msaaSamples = 1,
                })
                {
                    filterMode = FilterMode.Trilinear,
                    wrapMode = TextureWrapMode.Clamp,
                    anisoLevel = 8,
                    hideFlags = HideFlags.HideAndDontSave,
                };
                src.Create();

                // level 0: the samples as they are
                _cs.SetTexture(_kCopy, "_DownSrc", upload);
                _cs.SetTexture(_kCopy, "_DownMip", src, 0);
                _cs.SetInts("_DownDstSize", w, h);
                _cs.Dispatch(_kCopy, (w + 7) / 8, (h + 7) / 8, 1);

                // each further level from the one before (kept in a texture of its own: a level can't be read and written at once)
                int levels = 1;
                for (int s = Math.Max(w, h); s > 1; s >>= 1) levels++;
                Texture prev = upload;
                int pw = w, ph = h;
                for (int level = 1; level < levels; level++)
                {
                    int lw = Math.Max(1, w >> level), lh = Math.Max(1, h >> level);
                    var temp = new RenderTexture(new RenderTextureDescriptor(lw, lh, RenderTextureFormat.ARGB32, 0)
                    {
                        enableRandomWrite = true,
                        sRGB = false,
                        msaaSamples = 1,
                    })
                    {
                        hideFlags = HideFlags.HideAndDontSave,
                    };
                    temp.Create();
                    temps.Add(temp);
                    _cs.SetTexture(_kDown, "_DownSrc", prev);
                    _cs.SetTexture(_kDown, "_DownDst", temp);
                    _cs.SetTexture(_kDown, "_DownMip", src, level);
                    _cs.SetInts("_DownSrcSize", pw, ph);
                    _cs.SetInts("_DownDstSize", lw, lh);
                    _cs.Dispatch(_kDown, (lw + 7) / 8, (lh + 7) / 8, 1);
                    prev = temp;
                    pw = lw;
                    ph = lh;
                }
                _src = src;
                _srcW = w;
                _srcH = h;
                src = null;
            }
            finally
            {
                foreach (var t in temps) Destroy(t);
                Destroy(src);
                UnityEngine.Object.Destroy(upload);
            }
        }

        private void ReleaseSource()
        {
            Destroy(_src);
            _src = null;
        }

        private static void Destroy(RenderTexture rt)
        {
            if (rt == null) return;
            rt.Release();
            UnityEngine.Object.Destroy(rt);
        }

        // ================================================================== a picture

        /// <summary>
        /// The picture of the part of the result a window <paramref name="width"/> x <paramref name="height"/> pixels shows:
        /// window pixel (i, j) (counted from the top left) shows result point ((i + 0.5 + <paramref name="offsetX"/>) /
        /// <paramref name="scale"/>, (j + 0.5 + <paramref name="offsetY"/>) / <paramref name="scale"/>) (pixel edges at
        /// whole numbers), or that result pixel's centre when <paramref name="wholePixels"/> (a magnified view). Null until
        /// the photo is on the GPU. The texture is reused, and kept as it is while nothing it shows changed.
        /// </summary>
        public RenderTexture Render(LiveViewPlan plan, int width, int height, double offsetX, double offsetY, double scale, bool wholePixels)
        {
            if (_src == null || plan == null || width < 1 || height < 1 || !(scale > 0)) return null;
            SetNodes(plan.Geometry);
            if (_out != null && _out.width == width && _out.height == height && ReferenceEquals(plan, _outPlan) && _outSerial == _serial &&
                _outX == offsetX && _outY == offsetY && _outScale == scale && _outWhole == wholePixels)
                return _out;
            if (_out == null || _out.width != width || _out.height != height)
            {
                Destroy(_out);
                _out = new RenderTexture(new RenderTextureDescriptor(width, height, RenderTextureFormat.ARGB32, 0)
                {
                    enableRandomWrite = true,
                    sRGB = false,
                    msaaSamples = 1,
                })
                {
                    filterMode = FilterMode.Point,
                    wrapMode = TextureWrapMode.Clamp,
                    hideFlags = HideFlags.HideAndDontSave,
                };
                _out.Create();
            }

            var g = plan.Geometry;
            var c = plan.Canvas;
            double step = 1 / scale;
            _cs.SetTexture(_kLive, "_LiveSrc", _src);
            _cs.SetBuffer(_kLive, "_LiveNodes", _nodes);
            _cs.SetTexture(_kLive, "_LiveOut", _out);
            _cs.SetVector("_LiveSrcSize", new Vector4(_srcW, _srcH, 1f / _srcW, 1f / _srcH));
            _cs.SetInts("_LiveGridSize", g.NodesU, g.NodesV);
            _cs.SetVector("_LiveGrid", new Vector4((float)g.OriginU, (float)g.OriginV, (float)(1 / g.CellU), (float)(1 / g.CellV)));
            _cs.SetVector("_LiveCanvas", new Vector4((float)c.U0, (float)c.V0, (float)c.Width, (float)c.Height));
            _cs.SetVector("_LiveTurn", new Vector4((float)plan.Turn[0], (float)plan.Turn[1], (float)plan.Turn[2], (float)plan.Turn[3]));
            _cs.SetVector("_LiveTurnC", new Vector4((float)plan.Turn[4], (float)plan.Turn[5], 0, 0));
            _cs.SetVector("_LiveBack", new Vector4((float)plan.Back[0], (float)plan.Back[1], (float)plan.Back[2], (float)plan.Back[3]));
            _cs.SetVector("_LiveBackC", new Vector4((float)plan.Back[4], (float)plan.Back[5], 0, 0));
            _cs.SetVector("_LiveResult", new Vector4(plan.ResultWidth, plan.ResultHeight, 1f / plan.ResultWidth, 1f / plan.ResultHeight));
            // the result point of window pixel (0, 0)'s centre, worked out in doubles (far into a magnified result, floats would drift)
            _cs.SetVector("_LiveView", new Vector4((float)((0.5 + offsetX) * step), (float)((0.5 + offsetY) * step), (float)step, wholePixels ? 1 : 0));
            _cs.SetInts("_LiveOutSize", width, height);
            _cs.SetInt("_LiveOutLinear", QualitySettings.activeColorSpace == ColorSpace.Linear ? 1 : 0);
            _cs.Dispatch(_kLive, (width + 7) / 8, (height + 7) / 8, 1);

            _outPlan = plan;
            _outSerial = _serial;
            _outX = offsetX;
            _outY = offsetY;
            _outScale = scale;
            _outWhole = wholePixels;
            return _out;
        }

        private void SetNodes(DefishGeometry g)
        {
            if (ReferenceEquals(g, _nodesFor) && _nodes != null) return;
            int n = g.GridNodes;
            var data = new float[2 * n];
            for (int i = 0; i < n; i++)
            {
                float s, t;
                g.Node(i, out s, out t);
                data[2 * i] = s;
                data[2 * i + 1] = t;
            }
            if (_nodes == null || _nodes.count != n)
            {
                if (_nodes != null) _nodes.Release();
                _nodes = new ComputeBuffer(n, 8);
            }
            _nodes.SetData(data);
            _nodesFor = g;
            _outPlan = null;
        }

        public void Dispose()
        {
            ReleaseSource();
            Destroy(_out);
            _out = null;
            if (_nodes != null) _nodes.Release();
            _nodes = null;
            _nodesFor = null;
            _photo = null;
        }
    }
}
