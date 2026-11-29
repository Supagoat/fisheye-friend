using System;
using System.Collections.Generic;
using System.Globalization;
using System.IO;
using System.Threading;
using System.Threading.Tasks;
using FisheyeFriend.App.IO;
using FisheyeFriend.App.UI;
using FisheyeFriend.Core;
using FisheyeFriend.Core.Codecs;
using FisheyeFriend.Core.Defish;
using FisheyeFriend.Core.Imaging;
using FisheyeFriend.Gpu;
using UnityEngine;

namespace FisheyeFriend.App
{
    /// <summary>Open one photo, inspect it pixel-perfectly, defish it and save the result.</summary>
    internal sealed class InteractiveMode : IDisposable
    {
        private readonly FisheyeFriendApp _app;
        private readonly ImageViewer _viewer = new ImageViewer();
        private readonly ProgressTracker _progress = new ProgressTracker();
        private readonly int[] _px = new int[4];

        private ImageLayer _originalLayer, _resultLayer;
        private PixelImage _original, _result;
        private DefishSettings _resultSettings;
        private DefishGeometry _resultGeometry;
        private string _path = "";
        private string _pathField = "";
        private bool _showResult;
        private bool _defishOnOpen;
        private CancellationTokenSource _cts;
        private string _busy;                       // non-null while working
        private FileDialogs.SaveFormat _saveFormat;
        /// <summary>The save format for photos opened from a camera raw, remembered apart (DNG unless another is chosen).</summary>
        private FileDialogs.SaveFormat _saveFormatRaw;
        /// <summary>Whether the open photo is a raw, as of this frame's Layout event (so Layout and Repaint draw the same buttons).</summary>
        private bool _rawShown;
        private string _lastSaved;

        // the live preview on the GPU (see LiveOn): the Defished view shows it wherever the result isn't current
        private readonly GpuLiveView _liveGpu;
        private readonly LivePicture _live;
        private ImageLayer _liveLayer;
        private DefishSettings _liveSettings;       // the settings the live picture's plan was made with
        private DefishSettings _seenSettings;       // the settings as last seen by Tick (to notice a change)
        private bool _turnPending;                  // a setting changed while the original was shown: show the defished picture

        public InteractiveMode(FisheyeFriendApp app)
        {
            _app = app;
            _viewer.SetMaxZoom(app.Config.maxZoom);
            _saveFormat = ParseSaveFormat(app.Config.defaultSaveFormat, FileDialogs.SaveFormat.Jpeg);
            _saveFormat = ParseSaveFormat(Prefs.GetString("SaveFormat", _saveFormat.ToString()), _saveFormat);
            if (_saveFormat == FileDialogs.SaveFormat.Dng) _saveFormat = FileDialogs.SaveFormat.Jpeg;    // DNG is only for raws
            _saveFormatRaw = ParseSaveFormat(Prefs.GetString("SaveFormatRaw", FileDialogs.SaveFormat.Dng.ToString()), FileDialogs.SaveFormat.Dng);
            _defishOnOpen = Prefs.GetBool("DefishOnOpen", app.Config.defishOnOpen);
            string why;
            try
            {
                _liveGpu = GpuLiveView.Create(out why);
            }
            catch (Exception e)
            {
                _liveGpu = null;
                why = e.Message;
            }
            if (_liveGpu != null) _live = new LivePicture(_liveGpu);
            else if (app.Engine.Available) Debug.Log("[Fisheye Friend] No live preview on the GPU (" + why + "): the panel shows a small one.");
        }

        public bool Busy => _busy != null;
        public PixelImage Original => _original;

        private bool ResultIsCurrent => _result != null && _resultSettings != null && _resultSettings.Same(_app.Settings);

        // ============================================================================ the live preview

        /// <summary>
        /// True when the main window previews the settings live on the GPU (GpuLiveView): the Defished view then shows the live
        /// picture wherever the result isn't current, and the settings panel leaves out its small preview.
        /// </summary>
        public bool LiveOn => _live != null && _live.Error == null && _app.Engine.UsesGpu;

        /// <summary>The live picture is ready for the open photo and the current settings.</summary>
        private bool LiveShowable => LiveOn && _liveLayer != null && _original != null && _liveGpu.Ready(_original);

        /// <summary>What the Defished view shows: the result if it is current (or there is no live picture), else the live picture.</summary>
        private ImageLayer DefishedLayer
        {
            get
            {
                if (_resultLayer != null && (ResultIsCurrent || !LiveShowable)) return _resultLayer;
                return LiveShowable ? _liveLayer : null;
            }
        }

        /// <summary>
        /// Follows the settings; call once per frame from Update, after the settings panel's Tick, with its geometry. Keeps the
        /// photo on the GPU and the live picture planned for the current settings, keeps the Defished view on what it should
        /// show, and turns to it when a setting changes while the original is shown.
        /// </summary>
        public void Tick(DefishGeometry geometry)
        {
            if (_live == null) return;
            var settings = _app.Settings;
            bool changed = _seenSettings != null && !_seenSettings.Same(settings);
            if (_seenSettings == null || changed) _seenSettings = settings.Clone();
            if (!LiveOn || _original == null)
            {
                if (_liveGpu.Photo != null) _liveGpu.Clear();            // the GPU's memory back while it isn't used
                if (_liveLayer != null) DropLive();
                return;
            }
            if (!ReferenceEquals(_liveGpu.Photo, _original)) Upload(_original);
            if (geometry != null && (_live.Plan == null || !_live.Plan.Fits(geometry, _original, settings)))
            {
                try
                {
                    var plan = LiveViewPlan.For(geometry, _original, settings);
                    if (_liveLayer == null || _liveLayer.Width != plan.ResultWidth || _liveLayer.Height != plan.ResultHeight)
                        _liveLayer = ImageLayer.ForLive(_live, plan.ResultWidth, plan.ResultHeight, _original.HasAlpha);
                    _live.Plan = plan;
                    _liveSettings = settings.Clone();
                }
                catch (Exception e)
                {
                    _live.Error = "Could not plan the live preview: " + e.Message;
                    Debug.LogException(e);
                    _app.ShowError(_live.Error + " The panel shows a small preview instead.");
                    DropLive();
                    return;
                }
            }
            if (changed && !_showResult) _turnPending = true;
            if (_turnPending && !_showResult && !Busy && DefishedLayer != null) SetShowResult(true);     // show what the change does
            else if (_showResult) ShowDefished();
        }

        /// <summary>Keeps the Defished view on the picture it should show, at the same place (see ImageViewer.Show).</summary>
        private void ShowDefished()
        {
            var want = DefishedLayer;
            if (want == null)
            {
                _showResult = false;
                if (_originalLayer != null && !ReferenceEquals(_viewer.Layer, _originalLayer)) _viewer.Show(_originalLayer, true);
                return;
            }
            if (!ReferenceEquals(_viewer.Layer, want)) _viewer.Show(want, true);
        }

        private void DropLive()
        {
            _liveLayer = null;
            _liveSettings = null;
            if (_live != null) _live.Plan = null;
            if (_showResult && _viewer.Layer != null && _viewer.Layer.Live != null) ShowDefished();
        }

        private async void Upload(PixelImage photo)
        {
            try
            {
                await _liveGpu.SetPhotoAsync(photo);
            }
            catch (Exception e)
            {
                _live.Error = "Could not put the photo on the GPU: " + e.Message;
                Debug.LogException(e);
                _app.ShowError(_live.Error + " The panel shows a small preview instead.");
            }
        }

        /// <summary>The geometry and settings a defished layer was made with (to map the view between it and the original).</summary>
        private bool MadeWith(ImageLayer layer, out DefishGeometry g, out DefishSettings s)
        {
            g = null;
            s = null;
            if (layer == null) return false;
            if (ReferenceEquals(layer, _liveLayer) && _live != null && _live.Plan != null)
            {
                g = _live.Plan.Geometry;
                s = _liveSettings;
            }
            else if (ReferenceEquals(layer, _resultLayer))
            {
                g = _resultGeometry;
                s = _resultSettings;
            }
            return g != null && s != null;
        }

        /// <summary>The live preview as the viewer draws it: the current plan, rendered on the GPU.</summary>
        private sealed class LivePicture : ILivePicture
        {
            private readonly GpuLiveView _gpu;
            public LiveViewPlan Plan;
            public string Error;

            public LivePicture(GpuLiveView gpu)
            {
                _gpu = gpu;
            }

            public Texture Render(int width, int height, double offsetX, double offsetY, double scale, bool wholePixels)
            {
                if (Plan == null || Error != null) return null;
                try
                {
                    return _gpu.Render(Plan, width, height, offsetX, offsetY, scale, wholePixels);
                }
                catch (Exception e)
                {
                    Error = "The live preview failed: " + e.Message;
                    Debug.LogException(e);
                    return null;
                }
            }
        }

        // ============================================================================ main area

        public void DrawMain(Rect area, UiStyles ui)
        {
            float barH = ui.S(42);
            float statusH = ui.S(26);
            var toolbar = new Rect(area.x, area.y, area.width, barH);
            var view = new Rect(area.x, area.y + barH, area.width, area.height - barH - statusH);
            var status = new Rect(area.x, area.yMax - statusH, area.width, statusH);

            // Snap the view to whole device pixels so the image grid lines up with the screen.
            float ppp = UiStyles.PixelsPerPoint;
            view = new Rect(Mathf.Round(view.x * ppp) / ppp, Mathf.Round(view.y * ppp) / ppp,
                Mathf.Round(view.width * ppp) / ppp, Mathf.Round(view.height * ppp) / ppp);

            _viewer.HandleInput(view);
            _viewer.Draw(view, ui);
            if (_viewer.Layer == null) DrawEmptyHint(view, ui);
            DrawToolbar(toolbar, ui);
            DrawStatus(status, ui);
        }

        private void DrawEmptyHint(Rect view, UiStyles ui)
        {
            var style = new GUIStyle(ui.Label) { alignment = TextAnchor.MiddleCenter, wordWrap = true };
            style.normal.textColor = UiStyles.Muted;
            GUI.Label(view, "Open a JPEG, PNG or TIFF shot with the fisheye lens\n(Open…, or type a path above and press Enter)", style);
        }

        private void DrawToolbar(Rect r, UiStyles ui)
        {
            GUILayout.BeginArea(r, ui.Bar);
            GUILayout.BeginHorizontal();
            GUI.enabled = !Busy;
            if (GUILayout.Button(new GUIContent("Open…", "Open a photo (Ctrl/Cmd+O)"), ui.Button, GUILayout.Width(ui.S(80))))
                _app.Defer(OpenWithDialog);
            if (Event.current.type == EventType.KeyDown && (Event.current.keyCode == KeyCode.Return || Event.current.keyCode == KeyCode.KeypadEnter) &&
                GUI.GetNameOfFocusedControl() == "pathField")
            {
                Event.current.Use();
                GUI.FocusControl(null);
                string typed = _pathField.Trim().Trim('"');
                _app.Defer(() => Open(typed));
            }
            GUI.SetNextControlName("pathField");
            _pathField = GUILayout.TextField(_pathField, ui.TextField, GUILayout.MinWidth(ui.S(120)), GUILayout.ExpandWidth(true));
            GUI.enabled = !Busy && _original != null;
            if (GUILayout.Button(new GUIContent("<", "Previous photo in this folder ([ or Page Up)"), ui.Button, GUILayout.Width(ui.S(30))))
                _app.Defer(() => Step(-1));
            if (GUILayout.Button(new GUIContent(">", "Next photo in this folder (] or Page Down)"), ui.Button, GUILayout.Width(ui.S(30))))
                _app.Defer(() => Step(+1));
            GUI.enabled = true;

            GUILayout.Space(ui.S(10));
            bool hasDefished = DefishedLayer != null;
            if (GUILayout.Button(new GUIContent("Original", "Show the fisheye photo (Space or Tab toggles)"), !_showResult || !hasDefished ? ui.ButtonSelected : ui.Button, GUILayout.Width(ui.S(84))))
                SetShowResult(false);
            GUI.enabled = hasDefished;
            if (GUILayout.Button(new GUIContent("Defished", "Show the defished photo (Space or Tab toggles): the result, or with the GPU a live preview of the settings until Defish makes it"),
                    _showResult && hasDefished ? ui.ButtonSelected : ui.Button, GUILayout.Width(ui.S(84))))
                SetShowResult(true);
            GUI.enabled = true;

            GUILayout.Space(ui.S(10));
            if (GUILayout.Button(new GUIContent("-", "Zoom out (-)"), ui.Button, GUILayout.Width(ui.S(30)))) _viewer.ZoomOut();
            GUILayout.Label(_viewer.ZoomLabel, new GUIStyle(ui.Label) { alignment = TextAnchor.MiddleCenter }, GUILayout.Width(ui.S(92)));
            if (GUILayout.Button(new GUIContent("+", "Zoom in (+)"), ui.Button, GUILayout.Width(ui.S(30)))) _viewer.ZoomIn();
            if (GUILayout.Button(new GUIContent("Fit", "Largest exact zoom that fits (F)"), ui.Button, GUILayout.Width(ui.S(44)))) _viewer.Fit();
            if (GUILayout.Button(new GUIContent("1:1", "Actual pixels (1)"), ui.Button, GUILayout.Width(ui.S(44)))) _viewer.ActualSize();
            GUILayout.EndHorizontal();
            _app.CaptureTooltip();
            GUILayout.EndArea();
        }

        private void DrawStatus(Rect r, UiStyles ui)
        {
            ui.Fill(r, UiStyles.Hex(0x1D1F22));
            var shown = _viewer.Layer;
            var img = shown != null ? shown.Image : null;
            string text;
            if (shown != null && shown.Live != null)
            {
                text = "Defished, live preview  ·  " + shown.Width + " x " + shown.Height + "  ·  " + Path.GetFileName(_path);
                var lh = _viewer.Hover;
                if (lh.HasValue) text += "  ·  (" + lh.Value.x + ", " + lh.Value.y + ")";
                text += "  ·  Defish (Ctrl/Cmd+Enter) for the full-quality result";
            }
            else if (img == null)
            {
                text = "No image";
            }
            else
            {
                string which = _showResult && _result != null ? "Defished" : "Original";
                text = which + "  ·  " + img.Describe() + "  ·  " + Path.GetFileName(_path);
                var h = _viewer.Hover;
                if (h.HasValue)
                {
                    img.GetPixel(h.Value.x, h.Value.y, _px);
                    text += "  ·  (" + h.Value.x + ", " + h.Value.y + ")  ";
                    for (int c = 0; c < img.Channels; c++) text += (c > 0 ? " " : "") + _px[c];
                }
                if (_showResult && _result != null && !ResultIsCurrent) text += "  ·  settings changed since Defish";
            }
            var style = new GUIStyle(ui.MutedSmall) { alignment = TextAnchor.MiddleLeft, wordWrap = false };
            GUI.Label(new Rect(r.x + ui.S(10), r.y, r.width - ui.S(20), r.height), text, style);
        }

        // ============================================================================ side panel actions

        public void DrawActions(UiStyles ui)
        {
            if (Busy)
            {
                ui.ProgressBar(_progress.Value, _busy + "  " + Mathf.RoundToInt(_progress.Value * 100) + "%");
                if (_cts != null && GUILayout.Button("Cancel", ui.Button)) _cts.Cancel();
                return;
            }

            GUI.enabled = _original != null && !_app.Projection.Failed;
            string applyLabel = _result != null && ResultIsCurrent ? "Defished" : "Defish";
            if (GUILayout.Button(new GUIContent(applyLabel, "Defish at full resolution with the settings above (Ctrl/Cmd+Enter)"), ui.Primary))
                _app.Defer(() => Apply(false));
            GUI.enabled = true;
            bool auto = ui.Toggle(_defishOnOpen, new GUIContent("Defish when opened", "Defish each photo as soon as it opens (also with < and >)"));
            if (auto != _defishOnOpen)
            {
                _defishOnOpen = auto;
                Prefs.SetBool("DefishOnOpen", auto);
            }

            GUI.enabled = _original != null && !_app.Projection.Failed;
            GUILayout.Space(ui.S(6));
            GUILayout.BeginHorizontal();
            if (Event.current.type == EventType.Layout) _rawShown = IsRaw;
            var shown = _rawShown ? _saveFormatRaw : _saveFormat;
            GUILayout.Label("Save as", ui.Label, GUILayout.Width(ui.S(60)));
            if (GUILayout.Button(new GUIContent("JPG", "JPEG at maximum quality: Q100, 4:4:4, optimised Huffman"), shown == FileDialogs.SaveFormat.Jpeg ? ui.ButtonSelected : ui.Button))
                SetSaveFormat(FileDialogs.SaveFormat.Jpeg);
            if (GUILayout.Button(new GUIContent("PNG", "Lossless PNG; 16-bit sources stay 16-bit"), shown == FileDialogs.SaveFormat.Png ? ui.ButtonSelected : ui.Button))
                SetSaveFormat(FileDialogs.SaveFormat.Png);
            if (GUILayout.Button(new GUIContent("TIFF", "Lossless TIFF (ZIP compression); 16-bit sources stay 16-bit"), shown == FileDialogs.SaveFormat.Tiff ? ui.ButtonSelected : ui.Button))
                SetSaveFormat(FileDialogs.SaveFormat.Tiff);
            if (_rawShown && GUILayout.Button(new GUIContent("DNG", "Linear DNG for raw editors (Lightroom, Camera Raw, Capture One): the camera's colours in linear light, 16-bit, white balance still adjustable"),
                    shown == FileDialogs.SaveFormat.Dng ? ui.ButtonSelected : ui.Button))
                SetSaveFormat(FileDialogs.SaveFormat.Dng);
            GUILayout.EndHorizontal();
            if (GUILayout.Button(new GUIContent("Save As…", "Save the defished photo (Ctrl/Cmd+S). Defishes first if needed."), ui.Button))
                _app.Defer(SaveAs);
            GUI.enabled = true;

            if (!string.IsNullOrEmpty(_lastSaved))
                GUILayout.Label("Saved " + _lastSaved, ui.Success);
        }

        private void SetSaveFormat(FileDialogs.SaveFormat f)
        {
            if (_rawShown)
            {
                _saveFormatRaw = f;
                Prefs.SetString("SaveFormatRaw", f.ToString());
                return;
            }
            _saveFormat = f;
            Prefs.SetString("SaveFormat", f.ToString());
        }

        /// <summary>Whether the open photo was developed from a camera raw (it can then be saved as DNG).</summary>
        private bool IsRaw => _original != null && _original.Metadata != null && _original.Metadata.Raw != null;

        /// <summary>The format Save As uses for the open photo.</summary>
        private FileDialogs.SaveFormat SaveFormatNow => IsRaw ? _saveFormatRaw : _saveFormat;

        /// <summary>A save format from the config ("jpg", "png", "tif", "dng") or the prefs ("Jpeg", "Png", "Tiff", "Dng").</summary>
        private static FileDialogs.SaveFormat ParseSaveFormat(string s, FileDialogs.SaveFormat fallback)
        {
            switch ((s ?? "").Trim().TrimStart('.').ToLowerInvariant())
            {
                case "jpg":
                case "jpeg":
                    return FileDialogs.SaveFormat.Jpeg;
                case "png":
                    return FileDialogs.SaveFormat.Png;
                case "tif":
                case "tiff":
                    return FileDialogs.SaveFormat.Tiff;
                case "dng":
                    return FileDialogs.SaveFormat.Dng;
                default:
                    return fallback;
            }
        }

        private static ImageFileFormat FileFormat(FileDialogs.SaveFormat f)
        {
            return f == FileDialogs.SaveFormat.Png ? ImageFileFormat.Png : f == FileDialogs.SaveFormat.Tiff ? ImageFileFormat.Tiff :
                f == FileDialogs.SaveFormat.Dng ? ImageFileFormat.Dng : ImageFileFormat.Jpeg;
        }

        private void SetShowResult(bool show)
        {
            _turnPending = false;
            var defished = DefishedLayer;
            bool target = show && defished != null;
            var layer = target ? defished : _originalLayer;
            if (layer == null) return;
            // Keep the same part of the scene under the view: the projection moves it, so map the view centre through it.
            double cx = 0, cy = 0;
            bool mapped = false;
            DefishGeometry g;
            DefishSettings s;
            if (target != _showResult && _viewer.Layer != null)
            {
                double x, y;
                _viewer.GetCentre(out x, out y);
                if (target && MadeWith(layer, out g, out s))
                {
                    mapped = Defisher.PhotoToResult(g, _original, s, x - 0.5, y - 0.5, out cx, out cy);
                }
                else if (!target && MadeWith(_viewer.Layer, out g, out s))
                {
                    Defisher.ResultToPhoto(g, _original, s, x - 0.5, y - 0.5, out cx, out cy);
                    mapped = true;
                }
            }
            _showResult = target;
            _viewer.Show(layer, true);
            if (mapped) _viewer.SetCentre(cx + 0.5, cy + 0.5);
        }

        // ============================================================================ keyboard

        public void HandleShortcuts(Event e)
        {
            if (e.type != EventType.KeyDown) return;
            bool cmd = e.command || e.control;
            if (cmd && e.keyCode == KeyCode.O) { if (!Busy) _app.Defer(OpenWithDialog); e.Use(); return; }
            if (cmd && e.keyCode == KeyCode.S) { if (!Busy && _original != null) _app.Defer(SaveAs); e.Use(); return; }
            if (cmd && (e.keyCode == KeyCode.Return || e.keyCode == KeyCode.KeypadEnter)) { if (!Busy && _original != null) _app.Defer(() => Apply(false)); e.Use(); return; }
            if (cmd) return;
            if (GUIUtility.keyboardControl != 0) return; // typing in a text field
            switch (e.keyCode)
            {
                case KeyCode.Space:
                case KeyCode.Tab: SetShowResult(!_showResult); e.Use(); break;
                case KeyCode.Equals:
                case KeyCode.Plus:
                case KeyCode.KeypadPlus: _viewer.ZoomIn(); e.Use(); break;
                case KeyCode.Minus:
                case KeyCode.KeypadMinus: _viewer.ZoomOut(); e.Use(); break;
                case KeyCode.Alpha1:
                case KeyCode.Alpha0:
                case KeyCode.Keypad1: _viewer.ActualSize(); e.Use(); break;
                case KeyCode.F: _viewer.Fit(); e.Use(); break;
                case KeyCode.LeftArrow:
                case KeyCode.A: _viewer.PanPixels(Pan(e), 0); e.Use(); break;
                case KeyCode.RightArrow:
                case KeyCode.D: _viewer.PanPixels(-Pan(e), 0); e.Use(); break;
                case KeyCode.UpArrow:
                case KeyCode.W: _viewer.PanPixels(0, Pan(e)); e.Use(); break;
                case KeyCode.DownArrow:
                case KeyCode.S: _viewer.PanPixels(0, -Pan(e)); e.Use(); break;
                case KeyCode.LeftBracket:
                case KeyCode.PageUp: if (!Busy && _original != null) _app.Defer(() => Step(-1)); e.Use(); break;
                case KeyCode.RightBracket:
                case KeyCode.PageDown: if (!Busy && _original != null) _app.Defer(() => Step(+1)); e.Use(); break;
            }
        }

        private static float Pan(Event e)
        {
            return e.shift ? 400f : 80f;
        }

        // ============================================================================ actions

        private async void OpenWithDialog()
        {
            if (Busy) return;
            string start = !string.IsNullOrEmpty(_path) ? Path.GetDirectoryName(_path) : Prefs.GetString("OpenDir", "");
            string p = await FileDialogs.OpenImageAsync("Open fisheye photo", start);
            if (!string.IsNullOrEmpty(p)) Open(p);
        }

        /// <summary>Opens the previous (-1) or next (+1) photo in the open photo's folder, by name.</summary>
        private void Step(int dir)
        {
            if (Busy || string.IsNullOrEmpty(_path)) return;
            string folder = Path.GetDirectoryName(Path.GetFullPath(_path));
            List<string> files;
            try
            {
                files = new List<string>();
                foreach (var f in Directory.GetFiles(folder))
                    if (ImageIO.IsSupportedPath(f)) files.Add(f);
                files.Sort(StringComparer.OrdinalIgnoreCase);
            }
            catch (Exception e)
            {
                _app.ShowError("Could not list " + folder + ": " + e.Message);
                return;
            }
            int i = files.FindIndex(f => string.Equals(Path.GetFullPath(f), Path.GetFullPath(_path), StringComparison.OrdinalIgnoreCase));
            int j = i < 0 ? 0 : i + dir;
            if (j < 0 || j >= files.Count)
            {
                _app.ShowInfo(dir < 0 ? "This is the first photo in the folder." : "This is the last photo in the folder.");
                return;
            }
            Open(files[j]);
        }

        public async void Open(string path)
        {
            if (Busy || string.IsNullOrEmpty(path)) return;
            if (!File.Exists(path))
            {
                _app.ShowError("File not found: " + path);
                return;
            }
            _busy = "Loading";
            _progress.BeginStage("Loading", 0f, 1f);
            _cts = null;
            bool opened = false;
            try
            {
                var img = await ImageLoader.LoadAsync(path, CancellationToken.None);
                var layer = await ImageLayer.CreateAsync(img);
                DisposeLayers();
                _original = img;
                _originalLayer = layer;
                _result = null;
                _resultSettings = null;
                _resultGeometry = null;
                _showResult = false;
                _path = path;
                _pathField = path;
                _lastSaved = null;
                _viewer.Show(_originalLayer, false);
                Prefs.SetString("OpenDir", Path.GetDirectoryName(path));
                int o = img.Metadata != null ? img.Metadata.SourceOrientation : 0;
                _app.ShowInfo("Opened " + Path.GetFileName(path) + " (" + img.Describe() + ")" +
                              (o > Orientation.Normal ? " - " + Orientation.Describe(o) + " as the camera's orientation tag asks" : ""));
                opened = true;
                GC.Collect();
            }
            catch (Exception e)
            {
                _app.ShowError("Could not open " + Path.GetFileName(path) + ": " + e.Message);
            }
            finally
            {
                _busy = null;
            }
            if (opened && _defishOnOpen && !_app.Projection.Failed) await ApplyAsync();
        }

        private async void Apply(bool thenSave)
        {
            await ApplyAsync();
            if (thenSave && ResultIsCurrent) SaveAs();
        }

        private async Task ApplyAsync()
        {
            if (Busy || _original == null) return;
            var settings = _app.Settings.Clone();
            var src = _original;
            _cts = new CancellationTokenSource();
            var ct = _cts.Token;
            _busy = "Defishing";
            _progress.BeginStage("Preparing the projection", 0f, 0f);
            var sw = System.Diagnostics.Stopwatch.StartNew();
            try
            {
                if (!_app.Projection.Ready) _busy = "Preparing the projection";
                else if (_app.Projection.PeekGeometry(Defisher.SensorAspect(src), settings.Adjust) == null) _busy = "Preparing the defish";
                var g = await _app.Projection.GeometryAsync(Defisher.SensorAspect(src), settings.Adjust);
                ct.ThrowIfCancellationRequested();
                _busy = "Defishing";
                sw.Restart();
                _progress.BeginStage("Resampling", 0f, 0.85f);
                var outcome = await _app.Engine.DefishAsync(src, g, settings, _progress, ct);
                var result = outcome.Image;
                if (src != _original) return;   // another photo was opened meanwhile
                _progress.BeginStage("Preparing view", 0.85f, 0.15f);
                var layer = await ImageLayer.CreateAsync(result);
                var previous = _resultLayer;
                bool wasShowingDefished = _showResult && _viewer.Layer != null && !ReferenceEquals(_viewer.Layer, _originalLayer);
                _result = result;
                _resultLayer = layer;
                _resultSettings = settings;
                _resultGeometry = g;
                _lastSaved = null;
                if (wasShowingDefished)
                {
                    // Compare results of different settings (or the live preview and the result) at the same spot.
                    ShowDefished();
                }
                else
                {
                    _showResult = false;   // so the toggle maps the view through the projection
                    SetShowResult(true);
                }
                if (previous != null) previous.Dispose();
                _app.ShowInfo("Defished to " + result.Width + " x " + result.Height + " in " +
                              sw.Elapsed.TotalSeconds.ToString("0.00", CultureInfo.InvariantCulture) + " s " + DefishEngine.Where(outcome) +
                              " (" + Describe(settings) + ")");
                GC.Collect();
            }
            catch (OperationCanceledException)
            {
                _app.ShowInfo("Cancelled.");
            }
            catch (Exception e)
            {
                _app.ShowError("Defish failed: " + e.Message);
            }
            finally
            {
                _busy = null;
                _cts = null;
            }
        }

        internal static string Describe(DefishSettings s)
        {
            return SettingsPanel.FilterName(s) + ", " + (s.OutputSize == DefishOutputSize.FullDetail ? "full detail" : "photo size") +
                   (s.Edges == DefishEdges.Crop ? ", cropped to the photo" : "") + DescribeAdjustment(s.Adjust);
        }

        internal static string DescribeAdjustment(DefishAdjustment a)
        {
            if (a == null || a.IsDefault) return "";
            var ci = CultureInfo.InvariantCulture;
            string t = ", lens " + (a.Strength * 100).ToString("0", ci) + "%";
            if (Math.Abs(a.AmountX - a.AmountY) < 1e-9) t += ", amount " + (a.AmountX * 100).ToString("0", ci) + "%";
            else t += ", horizontal " + (a.AmountX * 100).ToString("0", ci) + "%, vertical " + (a.AmountY * 100).ToString("0", ci) + "%";
            if (!a.ShapesFlat) t += ", curved";
            return t;
        }

        private async void SaveAs()
        {
            if (Busy || _original == null) return;
            if (!ResultIsCurrent)
            {
                await ApplyAsync();
                if (!ResultIsCurrent) return;
            }
            string dir = Prefs.GetString("SaveDir", Path.GetDirectoryName(_path));
            var saveFormat = SaveFormatNow;
            string ext = ImageIO.DefaultExtension(FileFormat(saveFormat));
            string suffix = string.IsNullOrEmpty(_app.Config.batchFileSuffix) ? "_defished" : _app.Config.batchFileSuffix;
            string name = Path.GetFileNameWithoutExtension(_path) + suffix + ext;
            string target = await FileDialogs.SaveImageAsync("Save defished photo", dir, name, saveFormat);
            if (string.IsNullOrEmpty(target)) return;

            // The extension the user typed wins; with none, use the selected format.
            var fmt = ImageIO.FormatFromExtension(target);
            if (fmt == ImageFileFormat.Unknown)
            {
                fmt = FileFormat(saveFormat);
                target += ImageIO.DefaultExtension(fmt);
            }
            if (string.Equals(Path.GetFullPath(target), Path.GetFullPath(_path), StringComparison.OrdinalIgnoreCase))
            {
                _app.ShowError("Choose a different file name - this would overwrite the original.");
                return;
            }

            var img = _result;
            _busy = "Saving";
            _progress.BeginStage("Encoding", 0f, 1f);
            try
            {
                await Task.Run(() =>
                {
                    byte[] bytes = ImageIO.Encode(img, fmt);
                    _progress.Report(0.9f);
                    FileUtil.WriteAllBytesSafely(target, bytes);
                });
                Prefs.SetString("SaveDir", Path.GetDirectoryName(target));
                _lastSaved = Path.GetFileName(target);
                _app.ShowInfo("Saved " + target + (fmt == ImageFileFormat.Jpeg ? " (JPEG Q100, 4:4:4)" : fmt == ImageFileFormat.Tiff ? " (TIFF, " + img.BitDepth + "-bit, ZIP)" : fmt == ImageFileFormat.Dng ? " (DNG, linear, 16-bit)" : " (PNG)"));
            }
            catch (Exception e)
            {
                _app.ShowError("Save failed: " + e.Message);
            }
            finally
            {
                _busy = null;
            }
        }

        private void DisposeLayers()
        {
            if (_originalLayer != null) _originalLayer.Dispose();
            if (_resultLayer != null) _resultLayer.Dispose();
            _originalLayer = _resultLayer = null;
            _liveLayer = null;
            _liveSettings = null;
            if (_live != null) _live.Plan = null;
            _viewer.Show(null, false);
        }

        public void Dispose()
        {
            if (_cts != null) _cts.Cancel();
            DisposeLayers();
            if (_liveGpu != null) _liveGpu.Dispose();
        }
    }

    internal static class FileUtil
    {
        /// <summary>Writes to a temporary file first, then replaces the target, so a failed write never leaves a half file.</summary>
        public static void WriteAllBytesSafely(string path, byte[] bytes)
        {
            string dir = Path.GetDirectoryName(Path.GetFullPath(path));
            if (!string.IsNullOrEmpty(dir)) Directory.CreateDirectory(dir);
            string tmp = path + ".partial";
            File.WriteAllBytes(tmp, bytes);
            if (File.Exists(path)) File.Delete(path);
            File.Move(tmp, path);
        }
    }
}
