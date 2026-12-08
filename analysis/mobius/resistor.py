"""resistor -- does the Moebius twist make Davis's resistor less inductive than a plain bifilar strip?

THE QUESTION (owner, 2026-12-07). R. L. Davis (Sandia, US 3,267,406, 1966;
T3 catalog 1.12.429, synthesis 1.11.1071) closed a two-layer resistive ribbon
(conductor on both faces of a thin dielectric) into a Moebius strip, with the
leads on the two faces at one cross-section, and reported a non-inductive
resistor. Plain bifilar windings (Maxwell's hairpin, Ayrton-Perry, Chaperon)
cancel inductance the same way, by putting the return current on top of the
outgoing one. Does the twist buy anything a folded strip does not?

THE MODEL. Low-frequency partial-element inductance (PEEC). Each conducting
layer is nw filaments across its width, cut into straight segments. Every
path between the two feed buses is a resistor of length/width_f squares
(filaments carry no transverse current; buses and leads are ideal), so the DC
current in a path is proportional to 1/length and R = 1/sum(width_f/length):
nothing is set by hand. Then

    L I^2 = sum_i I_i  int_seg_i  A . dl,   A from each straight segment exact (asinh form)

with a conductor's field on itself regularised by its GMD radius r0 (the
thin-conductor model) and the exact thin-filament kernel between conductors.
Each face pass is its own conductor: the hairpin's two legs and fold, the
Moebius filament's face-A and face-B passes. Every circuit is closed by two
radial leads (2.5 mm ribbons, 10 mm beyond the strip edge) and a straight bar
between their tips, so the loop L includes the leads; the strip's own partial
inductance (strip segments against strip segments) is reported beside it.

Geometries share the strip (centre-line length C, width w, layer gap g):
  moebius   ribbon twisted by pi; face A at s = C joins face B at s = 0, v -> -v.
            Leads on A at s = 0 and on B at s = D (D = 0: the same cross-section).
  hairpin   the same two-layer ribbon, untwisted (a flat washer), cut 0.3 mm at
            s = 0: A runs out to s = C, folds to B, B returns.
  ring      one layer only, cut at s = 0, current once round: no bifilar return.
tau = L/R (nH per square of sheet resistance) is Davis's figure of merit.

THIN-GAP EXPECTATION (parallel plates, fringing and ends ignored): moebius
L = mu0 g C/4w, R = C/2w; hairpin L = mu0 g C/w, R = 2C/w; tau = mu0 g/2 for
both, whatever the shape. Equal tau is therefore analytic at leading order;
the numerics resolve only second-order differences (fringing, ends, curvature).

WHAT IS GATED (instrument facts; a FAIL is a bug, not a result).
  G1  A straight conductor's segmented self term converges to the exact
      partial inductance of two parallel filaments at spacing r0.
  G2  Two parallel conductors: segmented 2(Ls - M) equals the closed form.
  G3  A thin circular ring: L = mu0 R (ln(8R/a) - 7/4).
  G4  Kirchhoff at every node in every configuration, lead offsets included;
      the Moebius face A at s = C lands on face B at s = 0, filament v on -v.
  G5  The current split is the resistive one: sum I^2 len/w_f over the strip
      equals R I^2 (a wrong split dissipates more); in the thin-ribbon,
      thin-gap limit the Moebius R is C/2w and R(D)/R(0) = 1 - (D/C)^2; a loop
      sharper than the ribbon (tip radius < 0.75 w) is refused.
  G6  The hairpin/moebius strip-L ratio converges in filament count (nw 12 ->
      16 by < 1%). Absolute L converges slowly, about as 1/nw: at the nw = 8
      used below it reads ~10% low.
  G7  Every measured number is finite.

WHAT IS MEASURED (C = 100 mm, w = 10 mm, g = 1-2 mm): L, R, tau for the three
geometries; the Moebius at w/4 (same R as the hairpin); a lead-offset sweep
D/C; the loops squashed into ellipses of the same perimeter (aspect <= 1.5).

LIMITS. g/w here is 0.1-0.2. Davis's dimensions are not in the patent text
we hold; for an assumed 25 um Mylar on a 10 mm x 100 mm strip, g/w ~ 0.0025,
and since strip inductance scales with g the strip would be ~0.1 nH -- orders
below the 30-90 nH in his Table 1, which would then be leads and fixture.
The loop numbers depend on the lead model (length, width, the straight
closing bar). Face-to-face capacitance is not modelled: for those assumed
dimensions it is of order 1 nF, so his 0.07-0.1 pF figures cannot be that
capacitance and are not engaged here. Low frequency only (uniform current through the ribbon
thickness; skin depth at 200 kHz is ~1 mm in Tophet A).

NOT THE MEDIUM. A side study (analysis/README.md, studies); nothing here is a
statement about the jitterbug medium.
"""
import sys
import numpy as np

MU0 = 4e-7 * np.pi


# ---------------------------------------------------------------- kernel
def vecpot(P, pfid, parc, S0, S1, I, r0, sfid, sarc, per, chunk_elems=2_000_000):
    """Vector potential at points P from straight segments S0->S1 carrying I.

    Exact straight-segment potential (asinh form). A conductor's field on
    itself is regularised by its GMD radius r0 (the usual thin-conductor
    model); between distinct conductors -- including a filament's two face
    passes, which are separate conductors g apart -- the kernel is the exact
    thin-filament one. rho is floored at 1e-15 m so a collinear segment ahead
    of or behind the point (a junction between conductors) gives its exact
    logarithmic value instead of inf - inf.
    """
    d = S1 - S0
    ln = np.linalg.norm(d, axis=1)
    t = d / ln[:, None]
    A = np.zeros_like(P)
    chunk = max(1, int(chunk_elems // len(S0)))
    for k in range(0, len(P), chunk):
        p = P[k:k + chunk]
        d0 = S0[None] - p[:, None]                      # (m, n, 3)
        z0 = (d0 * t[None]).sum(2)
        z1 = z0 + ln[None]
        near = pfid[k:k + chunk, None] == sfid[None]
        rho = np.sqrt(np.maximum((d0 * d0).sum(2) - z0 * z0, 0.0) + np.where(near, r0[None] ** 2, 0.0))
        rho = np.maximum(rho, 1e-15)
        f = np.arcsinh(z1 / rho) - np.arcsinh(z0 / rho)
        A[k:k + chunk] = MU0 / (4 * np.pi) * ((I[None] * f)[..., None] * t[None]).sum(1)
    return A


GX = np.array([-1, 1]) / np.sqrt(3.0)                   # 2-point Gauss on [-1, 1]


def inductance(arr, src=None, tgt=None, Itot=1.0):
    """(1/Itot^2) sum_{i in tgt} I_i int_i A_src . dl. With src = tgt = all, the
    loop inductance; with both = the strip, the strip's own partial inductance."""
    S0, S1, I, r0, tag, fid, arc, per = arr
    n = len(S0)
    src = np.ones(n, bool) if src is None else src
    tgt = np.ones(n, bool) if tgt is None else tgt
    d = S1 - S0
    ln = np.linalg.norm(d, axis=1)
    t = d / ln[:, None]
    mid, half = 0.5 * (S0 + S1), 0.5 * d
    T = np.where(tgt)[0]
    P = np.concatenate([mid[T] + g * half[T] for g in GX])
    A = vecpot(P, np.tile(fid[T], len(GX)), np.tile(arc[T], len(GX)),
               S0[src], S1[src], I[src], r0[src], fid[src], arc[src], per[src])
    m = len(T)
    acc = sum(((A[k * m:(k + 1) * m] * t[T]).sum(1)) for k in range(len(GX))) * 0.5 * ln[T] * I[T]
    return float(acc.sum()) / Itot ** 2


# ---------------------------------------------------------------- geometry
def frame(s, C, shape, twist):
    """Centre point, tangent, width direction n, face normal b, in-plane outward
    normal rr at arc parameter s (the parameter is the ellipse angle * C / 2pi)."""
    s = np.asarray(s, float)
    phi = 2 * np.pi * s / C
    a, bb = shape
    c = np.stack([a * np.cos(phi), bb * np.sin(phi), 0 * phi], -1)
    tg = np.stack([-a * np.sin(phi), bb * np.cos(phi), 0 * phi], -1)
    tg /= np.linalg.norm(tg, axis=-1, keepdims=True)
    rr = np.stack([tg[..., 1], -tg[..., 0], 0 * phi], -1)
    z = np.array([0, 0, 1.0])
    th = (np.pi * s / C) if twist else 0 * s
    n = np.cos(th)[..., None] * rr + np.sin(th)[..., None] * z
    b = np.cross(tg, n)
    return c, tg, n, b, rr


def ellipse_axes(C, aspect):
    """Semi-axes (a, a/aspect) of the ellipse whose perimeter (Ramanujan) is C."""
    if aspect == 1:
        return (C / (2 * np.pi),) * 2
    lo, hi = 1e-6, C
    a = 0.5 * C
    for _ in range(80):
        a = 0.5 * (lo + hi)
        b = a / aspect
        h = ((a - b) / (a + b)) ** 2
        p = np.pi * (a + b) * (1 + 3 * h / (10 + np.sqrt(4 - 3 * h)))
        lo, hi = (a, hi) if p < C else (lo, a)
    return a, a / aspect


class Circuit:
    """Polylines of straight segments with their currents; each polyline is one
    conductor (filament id), with arc positions for the regularisation window."""
    def __init__(self):
        self.parts = []

    def add(self, pts, I, r0, tag, closed=False):
        pts = np.asarray(pts, float)
        n = len(pts) - 1
        ln = np.linalg.norm(pts[1:] - pts[:-1], axis=1)
        arc = np.cumsum(ln) - 0.5 * ln
        per = ln.sum() if closed else np.inf
        self.parts.append((pts[:-1], pts[1:], np.broadcast_to(np.asarray(I, float), (n,)).copy(),
                           np.full(n, r0), np.array([tag] * n), np.full(n, len(self.parts)), arc, np.full(n, per)))

    def arrays(self):
        return tuple(np.concatenate([p[k] for p in self.parts]) for k in range(8))

    def kirchhoff(self):
        """Largest net current into any node (nodes matched to 1e-9 m)."""
        S0, S1, I = self.arrays()[:3]
        key = lambda x: tuple(np.round(x / 1e-9).astype(np.int64))
        net = {}
        for a, b, i in zip(S0, S1, I):
            net[key(a)] = net.get(key(a), 0.0) - i
            net[key(b)] = net.get(key(b), 0.0) + i
        return max(abs(v) for v in net.values())


def plen(pts):
    return float(np.linalg.norm(np.diff(pts, axis=0), axis=1).sum())


def feed(cir, centre, wdir, rr, taps_v, tap_I, w, Ld, I, rl, into):
    """A lead and its bus as one conductor: from Ld outside the strip's outer edge
    (along the in-plane outward normal rr) to the edge, then across the width
    touching the filaments at centre + v wdir, dropping (into) or collecting
    (out) each filament's current. Returns the lead tip."""
    key = wdir @ rr
    if abs(key) < 1e-6:                                   # strip standing vertical here
        key = wdir[2]
    e = wdir if key >= 0 else -wdir
    edge = centre + 0.5 * w * e
    order = np.argsort(-(taps_v * (wdir @ e)))            # nearest the outer edge first
    taps = [centre + taps_v[k] * wdir for k in order]
    left = I - np.cumsum(tap_I[order])
    tip = edge + Ld * rr
    pts = list(np.linspace(tip, edge, 12)) + taps
    cur = [I] * 12 + list(left[:-1])
    if not into:
        pts, cur = pts[::-1], cur[::-1]
    cir.add(np.array(pts), np.array(cur), rl, "lead")
    return tip


def close(cir, tB, tA, I, rl):
    cir.add(np.linspace(tB, tA, 4 + int(np.linalg.norm(tB - tA) / 1e-3)), I, rl, "lead")


def build(kind, C=0.1, w=0.01, g=1e-3, Ld=0.01, wl=2.5e-3, nw=8, ns=240, D=0.0, aspect=1, I=1.0, eps=3e-4):
    """Return (circuit, R in squares). kind: moebius, hairpin, ring.

    DC current: every conducting path between the two feed buses is a resistor
    of length/width_f squares (filaments carry no transverse current; buses and
    leads are ideal), so the current in a path is proportional to 1/length and
    R = 1 / sum(width_f / length). Nothing is set by hand.
    """
    shape = ellipse_axes(C, aspect)
    rmin = min(shape) ** 2 / max(shape)
    if rmin < 0.75 * w:
        raise ValueError(f"loop too sharp for the ribbon: min radius {rmin * 1e3:.2f} mm < 0.75 w")
    vk = (np.arange(nw) + 0.5) / nw * w - w / 2
    wf, tf = w / nw, min(g / 4, 25e-6)
    r0 = 0.2235 * (wf + tf)
    rl = 0.2235 * (wl + tf)
    cir = Circuit()
    if kind == "moebius":
        ue = C + D
        u = np.linspace(0, 2 * C, 2 * ns + 1)
        for x in (C, ue):                                 # exact nodes at both feeds, no sliver segments
            j = int(np.argmin(np.abs(u - x)))
            u = np.sort(np.append(u, x)) if abs(u[j] - x) > 1e-9 * C else np.where(np.arange(len(u)) == j, x, u)
        # A face for u < C at s = u; B face for u >= C at s = u - C. u = 2C is B at s = C,
        # which the twist puts exactly on A at s = 0 (gate G4), closing the filament.
        s = np.where(u < C, u, u - C)
        side = np.where(u < C, 1.0, -1.0)
        c, tg, n, b, _ = frame(s, C, shape, True)
        je = int(np.argmin(np.abs(u - ue)))
        jc = int(np.argmin(np.abs(u - C)))
        fil, lf, lb = [], [], []
        for v in vk:
            pts = c + (side * v)[:, None] * n + (side * g / 2)[:, None] * b
            fil.append(pts); lf.append(plen(pts[:je + 1])); lb.append(plen(pts[je:]))
        G = np.concatenate([wf / np.array(lf), wf / np.array(lb)])
        R = 1.0 / G.sum()
        If, Ib = I * R * wf / np.array(lf), I * R * wf / np.array(lb)
        um = 0.5 * (u[:-1] + u[1:])
        for k, pts in enumerate(fil):                    # face A pass and face B pass: two conductors
            cur = np.where(um < u[je], If[k], -Ib[k])
            cir.add(pts[:jc + 1], cur[:jc], r0, "strip")
            cir.add(pts[jc:], cur[jc:], r0, "strip")
        cA, _, nA, bA, rA = frame([0.0], C, shape, True)
        cB, _, nB, bB, rB = frame([D], C, shape, True)
        tA = feed(cir, cA[0] + g / 2 * bA[0], nA[0], rA[0], vk, If + Ib, w, Ld, I, rl, True)
        tB = feed(cir, cB[0] - g / 2 * bB[0], -nB[0], rB[0], vk, If + Ib, w, Ld, I, rl, False)
        close(cir, tB, tA, I, rl)
        return cir, R
    s = np.linspace(eps / 2, C - eps / 2, ns + 1)
    c, tg, n, b, rr = frame(s, C, shape, False)
    if kind == "hairpin":
        fil = [np.concatenate([c + v * n + g / 2 * b, (c + v * n - g / 2 * b)[::-1]]) for v in vk]
        L_ = np.array([plen(p) for p in fil])
        R = 1.0 / (wf / L_).sum()
        Ik = I * R * wf / L_
        for k, pts in enumerate(fil):                    # face A leg, the fold, face B leg
            cir.add(pts[:ns + 1], Ik[k], r0, "strip")
            cir.add(pts[ns:ns + 2], Ik[k], r0, "strip")
            cir.add(pts[ns + 1:], Ik[k], r0, "strip")
        tA = feed(cir, c[0] + g / 2 * b[0], n[0], rr[0], vk, Ik, w, Ld, I, rl, True)
        tB = feed(cir, c[0] - g / 2 * b[0], n[0], rr[0], vk, Ik, w, Ld, I, rl, False)
        close(cir, tB, tA, I, rl)
        return cir, R
    if kind == "ring":
        # the reference ring's cut is 3 mm, so its two leads are farther apart than their GMD radius
        s = np.linspace(1.5e-3, C - 1.5e-3, ns + 1)
        c, tg, n, b, rr = frame(s, C, shape, False)
        fil = [c + v * n for v in vk]
        L_ = np.array([plen(p) for p in fil])
        R = 1.0 / (wf / L_).sum()
        Ik = I * R * wf / L_
        for k, pts in enumerate(fil):
            cir.add(pts, Ik[k], r0, "strip")
        tA = feed(cir, c[0], n[0], rr[0], vk, Ik, w, Ld, I, rl, True)
        tB = feed(cir, c[-1], n[-1], rr[-1], vk, Ik, w, Ld, I, rl, False)
        close(cir, tB, tA, I, rl)
        return cir, R
    raise ValueError(kind)


def measure_L(cir):
    """(loop inductance with leads, the strip's own partial inductance)."""
    arr = cir.arrays()
    strip = arr[4] == "strip"
    return inductance(arr), inductance(arr, src=strip, tgt=strip)


# ---------------------------------------------------------------- exact references
def m_parallel(l, D):
    """Exact mutual inductance of two parallel, aligned filaments of length l at spacing D."""
    x = l / D
    return MU0 * l / (2 * np.pi) * (np.arcsinh(x) - np.sqrt(1 + 1 / x ** 2) + 1 / x)


# ---------------------------------------------------------------- gates
def wire(pts, r0, closed=False, I=1.0):
    cir = Circuit()
    cir.add(pts, I, r0, "strip", closed)
    return cir


def gate():
    checks = []
    def row(name, ok, got, want):
        checks.append((name, bool(ok), got, want))

    l, a = 0.05, 2e-4
    errs = []
    for nseg in (5, 40, 200):
        L1 = inductance(wire(np.linspace([0, 0, 0], [l, 0, 0], nseg + 1), a).arrays())
        errs.append(abs(L1 / m_parallel(l, a) - 1))
    row("G1 segmented straight conductor -> exact filament pair at r0 (5/40/200 segments, 50 mm, r0 0.2 mm)",
        errs[0] > errs[1] > errs[2] and errs[1] < 1e-3, " ".join(f"{e:.1e}" for e in errs), "decreasing; < 1e-3 at 40")

    D = 2e-3
    cir = Circuit()
    cir.add(np.linspace([0, 0, 0], [l, 0, 0], 101), 1.0, a, "strip")
    cir.add(np.linspace([l, D, 0], [0, D, 0], 101), 1.0, a, "strip")
    Lp = inductance(cir.arrays())
    want = 2 * (m_parallel(l, a) - m_parallel(l, D))
    row("G2 two-conductor line, open ends: 2(Ls - M) exact (other conductor unregularised)",
        abs(Lp / want - 1) < 1e-4, f"{Lp * 1e9:.4f} nH vs {want * 1e9:.4f} nH", "to 1e-4")

    Rr, aw = 0.02, 5e-4
    ph = np.linspace(0, 2 * np.pi, 801)
    Lr = inductance(wire(np.stack([Rr * np.cos(ph), Rr * np.sin(ph), 0 * ph], -1), aw * np.exp(-0.25), closed=True).arrays())
    wantr = MU0 * Rr * (np.log(8 * Rr / aw) - 1.75)
    row("G3 thin circular ring (closed filament): mu0 R (ln 8R/a - 7/4)", abs(Lr / wantr - 1) < 2e-3,
        f"{Lr * 1e9:.3f} nH vs {wantr * 1e9:.3f} nH", "to 2e-3")

    worst = 0.0
    for kind, kw in (("moebius", {}), ("moebius", {"D": 0.025}), ("moebius", {"D": 0.05}), ("hairpin", {}),
                     ("ring", {}), ("moebius", {"aspect": 1.5}), ("hairpin", {"aspect": 1.5})):
        cir, _ = build(kind, nw=4, ns=60, **kw)
        worst = max(worst, cir.kirchhoff())
    C, w, g = 0.1, 0.01, 1e-3
    sh = (C / 2 / np.pi,) * 2
    c0, _, n0, b0, _ = frame([0.0], C, sh, True)
    cC, _, nC, bC, _ = frame([C], C, sh, True)
    clos = float(np.abs((cC + 0.3 * w * nC + g / 2 * bC) - (c0 - 0.3 * w * n0 - g / 2 * b0)).max())
    row("G4 Kirchhoff at every node, all configurations (lead offsets included)", worst < 1e-9, f"{worst:.1e} A", "< 1e-9")
    row("G4 Moebius closure: face A at s = C is face B at s = 0, v -> -v", clos < 1e-15, f"{clos:.1e} m", "< 1e-15")
    nf = {}
    for kind in ("moebius", "hairpin"):
        arr = build(kind, nw=4, ns=60)[0].arrays()
        nf[kind] = len(set(arr[5][arr[4] == "strip"]))
    row("G4 each face pass is its own conductor (moebius 2 per filament, hairpin 3: legs and fold)",
        nf == {"moebius": 8, "hairpin": 12}, str(nf), "{'moebius': 8, 'hairpin': 12} at nw = 4")

    def power(cir, R):
        S0, S1, I, r0, tag = cir.arrays()[:5]
        m = tag == "strip"
        return float((I[m] ** 2 * np.linalg.norm(S1[m] - S0[m], axis=1)).sum() / (w / 8)) / R - 1
    pe = max(abs(power(*build(k, D=dd))) for k, dd in
             (("moebius", 0.0), ("moebius", 0.025), ("moebius", 0.06), ("hairpin", 0.0), ("ring", 0.0)))
    row("G5 dissipation sum I^2 len / w_f over the strip = R I^2 (the split is the resistive one)",
        pe < 1e-9, f"{pe:.1e}", "< 1e-9")
    wn = 5e-4
    R0 = build("moebius", w=wn, g=1e-5, nw=4)[1]
    rr_ = [build("moebius", w=wn, g=1e-5, nw=4, D=f * C)[1] / R0 for f in (0.25, 0.5)]
    exp_ = [1 - f * f for f in (0.25, 0.5)]
    # Thin-ring limit only: in the real twisted strip the face offset g/2 turns radial
    # half-way round, so face A's pass is ~2% longer than face B's at g = 1 mm.
    row("G5 thin ribbon (w = 0.5 mm, g = 10 um): Moebius R = C/2w, R(D)/R(0) = 1 - (D/C)^2",
        abs(R0 / (C / (2 * wn)) - 1) < 1e-3 and all(abs(x / y - 1) < 2e-3 for x, y in zip(rr_, exp_)),
        f"R0/(C/2w) = {R0 / (C / (2 * wn)):.5f}; ratios {rr_[0]:.5f} {rr_[1]:.5f}",
        f"1 to 1e-3; {exp_[0]:.4f} {exp_[1]:.4f} to 2e-3")
    try:
        build("hairpin", aspect=4)
        sharp = False
    except ValueError:
        sharp = True
    row("G5 a loop sharper than the ribbon (aspect 4, tip radius < 0.75 w) is refused", sharp, str(sharp), "True")

    rat = []
    for nw in (12, 16):
        Lm = measure_L(build("moebius", nw=nw)[0])[1]
        Lh = measure_L(build("hairpin", nw=nw)[0])[1]
        rat.append(Lh / Lm)
    row("G6 hairpin/moebius strip-L ratio converges in filament count (nw 12 -> 16)",
        abs(rat[1] / rat[0] - 1) < 0.01, f"{rat[0]:.4f} -> {rat[1]:.4f}", "< 1%")
    return checks


# ---------------------------------------------------------------- measurements
def measure():
    out, nums = [], []
    C, w = 0.1, 0.01
    out.append(f"  Strip C = {C * 1e3:.0f} mm, w = {w * 1e3:.0f} mm, nw = 8; leads 2.5 mm wide, 10 mm beyond the edge.")
    out.append("  R in squares; tau = L/R in nH per square (divide by the sheet resistance for seconds).")
    out.append("  thin-gap expectation (plates, no fringing): moebius mu0 g C/4w, hairpin mu0 g C/w; tau equal.")
    out.append(f"  {'gap':>6} {'geometry':>9} {'L loop nH':>10} {'L strip nH':>11} {'thin-gap':>9} {'R sq':>7}"
               f" {'tau strip':>10} {'tau loop':>9}")
    for g in (2e-3, 1e-3):
        for kind in ("moebius", "hairpin", "ring"):
            cir, R = build(kind, g=g)
            Lt, Ls = measure_L(cir)
            th = {"moebius": f"{MU0 * g * C / (4 * w) * 1e9:9.3f}", "hairpin": f"{MU0 * g * C / w * 1e9:9.3f}", "ring": f"{'-':>9}"}[kind]
            out.append(f"  {g * 1e3:>4.1f}mm {kind:>9} {Lt * 1e9:>10.3f} {Ls * 1e9:>11.3f} {th} {R:>7.3f}"
                       f" {Ls / R * 1e9:>10.4f} {Lt / R * 1e9:>9.4f}")
            nums += [Lt, Ls, R]
    out.append("")
    out.append("  Same resistance: moebius at w/4 (R = 2C/w) against the hairpin at w, g = 1 mm, same leads:")
    for kind, ww in (("moebius", w / 4), ("hairpin", w)):
        cir, R = build(kind, g=1e-3, w=ww)
        Lt, Ls = measure_L(cir)
        out.append(f"  {kind:>9} w = {ww * 1e3:4.1f} mm   R {R:7.3f} sq   L loop {Lt * 1e9:7.3f} nH   L strip {Ls * 1e9:7.3f} nH")
        nums += [Lt, Ls, R]
    out.append("  (not converged in nw: at nw = 16 the hairpin strip L rises ~8%, the moebius ~2%; the gap is")
    out.append("   fringing-sized for g/w 0.4 against 0.1, not a topology effect -- tau is equal at leading order)")
    out.append("")
    out.append("  Lead offset on the Moebius (B lead moved D along the strip), g = 1 mm:")
    out.append(f"  {'D/C':>6} {'L loop nH':>10} {'L strip nH':>11} {'R sq':>7}")
    for f in (0.0, 0.05, 0.1, 0.25, 0.4, 0.5, 0.6, 0.75):
        cir, R = build("moebius", g=1e-3, D=f * C)
        Lt, Ls = measure_L(cir)
        out.append(f"  {f:>6.2f} {Lt * 1e9:>10.3f} {Ls * 1e9:>11.3f} {R:>7.3f}")
        nums += [Lt, Ls, R]
    out.append("  (L loop includes the straight bar closing the leads, whose span grows with D.)")
    out.append("")
    out.append("  Shape: the loop squashed into an ellipse of the same perimeter, g = 1 mm (strip's own L, nH):")
    out.append(f"  {'aspect':>7} {'moebius':>9} {'hairpin':>9} {'ring':>9}")
    for asp in (1, 1.25, 1.5):
        vals = [measure_L(build(k, g=1e-3, aspect=asp)[0])[1] for k in ("moebius", "hairpin", "ring")]
        out.append(f"  {asp:>7} " + " ".join(f"{v * 1e9:>9.3f}" for v in vals))
        nums += vals
    return out, nums


def main():
    with np.errstate(all="ignore"):
        print("=" * 78)
        print("resistor -- Davis's Moebius resistor against a plain bifilar hairpin (PEEC)")
        print("=" * 78)
        checks = gate()
        lines, nums = measure()
        fin = bool(np.all(np.isfinite(nums)))
        checks.append(("G7 every measured number is finite", fin, f"{sum(not np.isfinite(x) for x in nums)} non-finite", "0"))
        bad = 0
        for name, ok, got, want in checks:
            bad += 0 if ok else 1
            print(f"  {'PASS' if ok else 'FAIL'}  {name}")
            print(f"        got {got}")
            print(f"        want {want}")
        print()
        print("  MEASURED")
        for line in lines:
            print(line)
        print()
        print("  ALL CHECKS PASSED." if not bad
              else f"  !! {bad} CHECK(S) FAILED -- this is a bug report, not a measurement.")
        return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
