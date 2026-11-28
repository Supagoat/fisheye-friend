#!/usr/bin/env python3
"""
gpu_model_f32.py: the MapModel kernel of FisheyeFriendDefish.compute, line for line in 32-bit floats (numpy float32),
to measure how much the GPU's model depends on the precision of sin, cos and atan.

  python3 gpu_model_f32.py <Fisheye Friend project folder> [nodes across for the grid check, default 257]

For each golden case it runs the kernel with:
  exact     sin, cos, atan, atan2 correctly rounded (what MathF gives, so what Tools/Bench/GpuEmulator.cs measured)
  approx    the same plus a fixed error of up to 2^-15 / 2^-13 per input: a GPU's built-in approximations (Metal's
            fast-math sin and cos are specified to 2^-13 absolute)
  own       the shader's own arithmetic-only AccurateSin / AccurateCos / AccurateAtan2 (no built-in trig at all)
  own+slop  own, with every division and square root also off by up to 4 ulp (fast-math division and sqrt)
and compares with the golden points (8000 px frame, as Conformance.CompareMapping) and with a float64 run of the same
code over the geometry's grid (as GpuCheck's "grid nodes vs CPU"). It first checks that the shader and
Tools/Bench/GpuEmulator.cs hold the same constants as this file, so the three stay copies of each other.

Measured 2026-11-27 (an Apple M4 gave 0.03-0.08 px with the GPU's built-in trig, which "approx 2^-18" reproduces):
golden points exact 0.0013 px, own 0.0019, own+slop 0.0036; grid (513 across) exact 0.0026, own 0.0030, own+slop 0.0062.
"""
import json, math, sys
import numpy as np

np.seterr(all="ignore")
f32, f64 = np.float32, np.float64
REF_W = 8000

# ======================================================================== the shader's own trig (float32, as in HLSL)

def lit(v):
    """A float literal as the shader writes it (shortest decimal that gives this float)."""
    return f32(np.format_float_positional(f32(v), unique=True))

# sin x = x + x^3 (-1/3! + x^2 (1/5! - ...)), through x^13; cos x = 1 + x^2 (-1/2! + ...), through x^14
SIN_C = [lit((-1) ** k / math.factorial(2 * k + 1)) for k in range(1, 7)]      # x^3 .. x^13
COS_C = [lit((-1) ** k / math.factorial(2 * k)) for k in range(1, 8)]          # x^2 .. x^14
ATAN_C = [lit((-1) ** k / (2 * k + 1)) for k in range(1, 7)]                   # z^3 .. z^13
PI = lit(math.pi); PI_2 = lit(math.pi / 2); PI_6 = lit(math.pi / 6)
SQRT3 = lit(math.sqrt(3)); TAN_PI_12 = lit(2 - math.sqrt(3))

def own_sin(x):
    x = np.asarray(x, f32); x2 = x * x
    p = SIN_C[5]
    for c in reversed(SIN_C[:5]): p = p * x2 + c
    return x + x * x2 * p

def own_cos(x):
    x = np.asarray(x, f32); x2 = x * x
    p = COS_C[6]
    for c in reversed(COS_C[:6]): p = p * x2 + c
    return f32(1) + x2 * p

def own_atan01(a):
    """atan for a in [0, 1]: above tan(pi/12), atan a = pi/6 + atan((a sqrt3 - 1) / (a + sqrt3)), so |z| <= 0.268."""
    big = a > TAN_PI_12
    z = np.where(big, (a * SQRT3 - f32(1)) / (a + SQRT3), a)
    z2 = z * z
    p = ATAN_C[5]
    for c in reversed(ATAN_C[:5]): p = p * z2 + c
    r = z + z * z2 * p
    return np.where(big, PI_6 + r, r)

def own_atan2(y, x):
    y = np.asarray(y, f32); x = np.asarray(x, f32)
    ax, ay = np.abs(x), np.abs(y)
    r = own_atan01(np.minimum(ax, ay) / np.maximum(np.maximum(ax, ay), f32(1e-30)))
    r = np.where(ay > ax, PI_2 - r, r)
    r = np.where(x < 0, PI - r, r)
    return np.where(y < 0, -r, r)

def own_atan(t):
    return own_atan2(t, np.ones_like(np.asarray(t, f32)))

# ======================================================================== trig variants

def exact_trig():
    d = lambda fn: (lambda x: fn(np.asarray(x, f64)).astype(f32))
    return dict(sin=d(np.sin), cos=d(np.cos), atan=d(np.arctan),
                atan2=lambda y, x: np.arctan2(np.asarray(y, f64), np.asarray(x, f64)).astype(f32))

def noise(x, salt):
    h = np.sin(np.asarray(x, f64) * (12.9898 + salt) + 78.233 * salt) * 43758.5453
    return (h - np.floor(h)) * 2 - 1

def approx_trig(eps):
    e = exact_trig()
    w = lambda fn, salt: (lambda x: (fn(x).astype(f64) + eps * noise(x, salt)).astype(f32))
    return dict(sin=w(e["sin"], 1), cos=w(e["cos"], 2), atan=w(e["atan"], 3),
                atan2=lambda y, x: (e["atan2"](y, x).astype(f64) + eps * noise(np.asarray(y, f64) * 1.7 + np.asarray(x, f64), 4)).astype(f32))

def own_trig():
    return dict(sin=own_sin, cos=own_cos, atan=own_atan, atan2=own_atan2)

def double_trig():
    return dict(sin=np.sin, cos=np.cos, atan=np.arctan, atan2=np.arctan2)

# ======================================================================== the model's constants (GpuPlan.ModelParams.For)

def params(model, case):
    th, pr = model["lens"]["theta"], model["projection"]
    pan, pv, scale = pr["panini"], pr["paniniVertical"], pr["scale"]
    lens = lambda r: sum(t * r ** (2 * i + 1) for i, t in enumerate(th))
    def px(lon):
        s, c = math.sin(lon), math.cos(lon)
        return (pan + 1) * s / (pan + c) * (1 + sum(h * (s * s) ** (i + 1) for i, h in enumerate(pr["horizontal"])))
    V = np.zeros((4, 4))
    for i, row in enumerate(pr["vertical"]): V[i, :len(row)] = row
    a = case["aspect"]
    flat = all(abs(v - 1) <= 1e-9 for v in case["shapeX"] + case["shapeY"])
    return dict(theta=list(th) + [0] * (8 - len(th)), horizontal=list(pr["horizontal"]) + [0] * (4 - len(pr["horizontal"])),
                V=V, panini=pan, pv=pv, K=scale * px(lens(0.5)) / px(lens(0.5 * case["strength"])),
                strength=case["strength"], ax=case["amountX"], ay=case["amountY"], aspect=a,
                rhoNorm=1 / math.sqrt(0.25 + 0.25 * a * a), shapeX=case["shapeX"], shapeY=case["shapeY"], flat=flat)

# ======================================================================== MapPoint (the kernel), vectorised

def map_points(P, u, v, T, dt=f32, slop=False):
    c = lambda val: dt(val)
    def DIV(a, b):
        q = a / b
        return (q * (1 + 4 * 2.0 ** -24 * noise(q, 5))).astype(dt) if slop else q
    def SQRT(a):
        q = np.sqrt(a)
        return (q * (1 + 4 * 2.0 ** -24 * noise(q, 6))).astype(dt) if slop else q
    K, aspect, strength = c(P["K"]), c(P["aspect"]), c(P["strength"])
    th = [c(t) for t in P["theta"]]; hz = [c(h) for h in P["horizontal"]]
    V = [[c(P["V"][i][j]) for j in range(4)] for i in range(4)]
    pan, pv = c(P["panini"]), c(P["pv"])
    sin, cos, atan, atan2 = T["sin"], T["cos"], T["atan"], T["atan2"]

    def projectX(lon):
        s, co = sin(lon), cos(lon); uu = s * s
        den = pan + co
        basis = DIV((pan + 1) * s, den)
        dBasis = DIV((pan + 1) * (co * den + s * s), den * den)
        corr, dCorr, prev = c(1), c(0), c(1)
        for i in range(4):
            h = hz[i]
            corr = corr + h * prev * uu
            dCorr = dCorr + h * (i + 1) * prev * 2 * s * co
            prev = prev * uu
        return basis * corr, dBasis * corr + basis * dCorr

    def projectY(lon, lat):
        sl, cl = sin(lon), cos(lon); uu = sl * sl
        sp, cp = sin(lat), cos(lat); vv = sp * sp
        side = DIV(pv + 1, pv + cl)
        tn, dTan = DIV(sp, cp), DIV(c(1), cp * cp)
        corr, dCorr, prev = c(1), c(0), c(1)
        for i in range(4):
            row, up = c(0), c(1)
            for j in range(4):
                row = row + V[i][j] * up
                up = up * uu
            corr = corr + row * prev * vv
            dCorr = dCorr + row * (i + 1) * prev * 2 * sp * cp
            prev = prev * vv
        return side * tn * corr, side * (dTan * corr + tn * dCorr)

    def newton(z, fn, lim, iters):
        act = np.ones(z.shape, bool)
        for _ in range(iters):
            f, d = fn(z)
            d = np.where(d > 1e-9, d, K) if lim else d
            step = np.clip(DIV(f, d), -0.2, 0.2).astype(dt)
            z = np.where(act, np.clip(z - step, -lim, lim) if lim else z - step, z).astype(dt)
            act &= ~(np.abs(step) < 1e-7)
            if not act.any(): break
        return z

    x = u - c(0.5); y = (v - c(0.5)) * aspect
    lon = newton(atan(DIV(x, K)), lambda lo: (lambda r: (K * r[0] - x, r[1] * K))(projectX(lo)), c(1.55), 60)
    lat = newton(atan(DIV(y, K * c(1.2))), lambda la: (lambda r: (K * r[0] - y, r[1] * K))(projectY(lon, la)), c(1.5), 60)

    cp = cos(lat)
    X, Y, Z = cp * sin(lon), sin(lat), cp * cos(lon)
    sinTh = SQRT(X * X + Y * Y)
    theta = atan2(sinTh, Z)

    # LensRadius
    t0 = th[0]
    def lensAngle(r):
        r2, p, s = r * r, r, c(0)
        for i in range(8): s = s + th[i] * p; p = p * r2
        return s
    def lensD(r):
        r2, p, s = r * r, c(1), c(0)
        for i in range(8): s = s + (2 * i + 1) * th[i] * p; p = p * r2
        return s
    r = DIV(theta, t0)
    act = np.ones(r.shape, bool)
    for _ in range(50):
        f, d = lensAngle(r) - theta, lensD(r)
        d = np.where(d <= 1e-9, t0, d)
        step = np.clip(DIV(f, d), -0.2, 0.2).astype(dt)
        rn = r - step
        r = np.where(act, np.where(rn < 0, c(0), rn), r).astype(dt)
        act &= ~(np.abs(step) < 1e-7)
        if not act.any(): break
    r = DIV(r, strength)
    inv = DIV(c(1), t0 * strength)
    small = theta < 1e-9
    sx = np.where(small, X * inv, DIV(r * X, sinTh))
    sy = np.where(small, Y * inv, DIV(r * Y, sinTh))

    ax, ay = c(P["ax"]), c(P["ay"])
    if not P["flat"]:
        rho = SQRT(x * x + y * y) * c(P["rhoNorm"])
        ax = ax * shape_at([c(q) for q in P["shapeX"]], rho, DIV, dt)
        ay = ay * shape_at([c(q) for q in P["shapeY"]], rho, DIV, dt)
    sx = x + ax * (sx - x)
    sy = y + ay * (sy - y)
    return sx + c(0.5), DIV(sy, aspect) + c(0.5)

def shape_at(yv, rho, DIV, dt):
    h = dt(1) / dt(3)
    def tangent(k):
        if k == 0: return dt(0)
        if k == 3: return DIV(yv[3] - yv[2], h)
        d0, d1 = DIV(yv[k] - yv[k - 1], h), DIV(yv[k + 1] - yv[k], h)
        if d0 * d1 <= 0: return dt(0)
        return DIV(dt(2), DIV(dt(1), d0) + DIV(dt(1), d1))
    m = np.array([tangent(k) for k in range(4)], dt)
    Y = np.array(yv, dt)
    k = np.minimum(2, np.where(rho > 0, rho / h, 0).astype(np.int64))
    t = DIV(rho - k.astype(dt) * h, h)
    t2 = t * t; t3 = t2 * t
    mid = (2 * t3 - 3 * t2 + 1) * Y[k] + (t3 - 2 * t2 + t) * h * m[k] + (-2 * t3 + 3 * t2) * Y[k + 1] + (t3 - t2) * h * m[k + 1]
    return np.where(rho <= 0, Y[0], np.where(rho >= 1, Y[3] + m[3] * (rho - 1), mid)).astype(dt)

# ======================================================================== checks

def constants_check(proj):
    """The shader's and the emulator's AccurateSin, AccurateCos and AtanUnit hold this file's constants."""
    import re
    want = {"AccurateSin": SIN_C[::-1], "AccurateCos": COS_C[::-1], "AtanUnit": ATAN_C[::-1]}
    others = [TAN_PI_12, SQRT3, PI_6, PI_2, PI]
    for path in ("/Assets/FisheyeFriend/Gpu/Resources/FisheyeFriendDefish.compute", "/Tools/Bench/GpuEmulator.cs"):
        src = open(proj + path).read()
        for fn, coeffs in want.items():
            m = re.search(r"float " + fn + r"\(float \w+\)\s*\{(.*?)\n\s*\}", src, re.S)
            assert m, "no " + fn + " in " + path
            got = [f32(v) for v in re.findall(r"float p = (-?[0-9.]+(?:e[-+]?[0-9]+)?)f?;", m.group(1))]
            got += [f32(sign + v) for sign, v in re.findall(r"p = p \* [xz]2 ([+-]) ([0-9.]+(?:e[-+]?[0-9]+)?)f?;", m.group(1))]
            assert got == list(coeffs), "%s in %s: %s, want %s" % (fn, path, got, list(coeffs))
        lits = {f32(v) for v in re.findall(r"\b([0-9]+\.[0-9]+)f?\b", src)}
        missing = [float(c) for c in others if c not in lits]
        assert not missing, "constants missing in %s: %s" % (path, missing)
    print("The shader's and the emulator's trig constants match this file's.\n")

def trig_check():
    print("The shader's own trig against float64 (absolute error; float's spacing near 1 is 1.2e-7):")
    x = np.linspace(-math.pi / 2, math.pi / 2, 2_000_001).astype(f32)
    print("  AccurateSin  on [-pi/2, pi/2]: max %.2e" % np.max(np.abs(own_sin(x).astype(f64) - np.sin(x.astype(f64)))))
    print("  AccurateCos  on [-pi/2, pi/2]: max %.2e" % np.max(np.abs(own_cos(x).astype(f64) - np.cos(x.astype(f64)))))
    rng = np.random.default_rng(1)
    t = np.concatenate([np.linspace(-4, 4, 1_000_001), np.tan(rng.uniform(-1.5707, 1.5707, 1_000_000))]).astype(f32)
    print("  AccurateAtan over all t:       max %.2e" % np.max(np.abs(own_atan(t).astype(f64) - np.arctan(t.astype(f64)))))
    ang = rng.uniform(-math.pi, math.pi, 2_000_000); rad = np.exp(rng.uniform(-8, 8, 2_000_000))
    yy, xx = (rad * np.sin(ang)).astype(f32), (rad * np.cos(ang)).astype(f32)
    e = np.abs(own_atan2(yy, xx).astype(f64) - np.arctan2(yy.astype(f64), xx.astype(f64)))
    e = np.minimum(e, 2 * math.pi - e)
    print("  AccurateAtan2 all directions:  max %.2e" % np.max(e))
    print("  (for comparison, correctly rounded float sin on the same range: max %.2e)" %
          np.max(np.abs(np.sin(x.astype(f64)).astype(f32).astype(f64) - np.sin(x.astype(f64)))))

def golden_err(P, case, s, t):
    pts = np.array(case["points"])
    dx = (s.astype(f64) - pts[:, 2]) * REF_W; dy = (t.astype(f64) - pts[:, 3]) * REF_W * case["aspect"]
    d = np.sqrt(dx * dx + dy * dy)
    return d.max(), math.sqrt((d * d).mean())

def main():
    proj = sys.argv[1]; nodes = int(sys.argv[2]) if len(sys.argv) > 2 else 257
    model = json.load(open(proj + "/Assets/StreamingAssets/defish-hemi-model.json"))
    golden = json.load(open(proj + "/Tools/TestData/defish-golden.json"))
    constants_check(proj)
    trig_check()
    variants = [("exact", exact_trig(), False), ("approx 2^-15", approx_trig(2.0 ** -15), False),
                ("approx 2^-13", approx_trig(2.0 ** -13), False), ("own", own_trig(), False), ("own+slop", own_trig(), True)]
    print("\nGolden points, max px on an 8000 px frame (the GPU check needs < 0.01; the M4 gave 0.03-0.08):")
    print("  %-32s" % "case" + "".join("%14s" % n for n, _, _ in variants) + "%16s" % "f64 mirror")
    worst = {n: 0 for n, _, _ in variants}; worst["f64"] = 0
    for case in golden["cases"]:
        P = params(model, case)
        pts = np.array(case["points"])
        row = "  %-32s" % case["name"]
        for n, T, slop in variants:
            s, t = map_points(P, pts[:, 0].astype(f32), pts[:, 1].astype(f32), T, f32, slop)
            m, _ = golden_err(P, case, s, t); worst[n] = max(worst[n], m); row += "%14.5f" % m
        s, t = map_points(P, pts[:, 0], pts[:, 1], double_trig(), f64)
        m, _ = golden_err(P, case, s, t); worst["f64"] = max(worst["f64"], m); row += "%16.2e" % m
        print(row)
    print("  %-32s" % "WORST" + "".join("%14.5f" % worst[n] for n, _, _ in variants) + "%16.2e" % worst["f64"])

    print("\nGrid nodes (%d across, with the margin) vs the float64 mirror, max px:" % nodes)
    gv = [v for v in variants if v[0] in ("exact", "approx 2^-15", "own", "own+slop")]
    print("  %-32s" % "case" + "".join("%14s" % n for n, _, _ in gv))
    gw = {n: 0 for n, _, _ in gv}
    for case in golden["cases"]:
        P = params(model, case); a = case["aspect"]
        hu = 1.0 / (nodes - 1); hv = hu / a; nu = math.ceil(1.12 / hu) + 1; nv = math.ceil(1.12 / hv) + 1
        U, Vv = np.meshgrid(-0.06 + np.arange(nu) * hu, -0.06 + np.arange(nv) * hv)
        U, Vv = U.ravel(), Vv.ravel()
        s64, t64 = map_points(P, U.astype(f32).astype(f64), Vv.astype(f32).astype(f64), double_trig(), f64)
        row = "  %-32s" % case["name"]
        for n, T, slop in gv:
            s, t = map_points(P, U.astype(f32), Vv.astype(f32), T, f32, slop)
            d = np.max(np.maximum(np.abs(s - s64), np.abs(t - t64) * a)) * REF_W
            gw[n] = max(gw[n], d); row += "%14.5f" % d
        print(row)
    print("  %-32s" % "WORST" + "".join("%14.5f" % gw[n] for n, _, _ in gv))

if __name__ == "__main__":
    main()
