"""mps -- Ziolkowski's modified-power-spectrum pulse: how far its centre re-forms, and where its energy is.

THE QUESTION (owner, 2026-12-09). Whittaker (1903) writes any regular wave as
a superposition of plane waves; Ziolkowski (Phys. Rev. A 39, 2005, 1989) used
that freedom to build electromagnetic directed-energy pulse trains, the MPS
pulse above all, whose centre keeps its amplitude for enormous distances. Is
that real, and what does it cost? DEVONthink holds all four papers (T3
knowledge__dt-papers); the explainer page is the artifact "The Pulse That
Re-forms", built from `export`.

THE FIELD. Eq. 3.4, as printed (no 4 pi i):

    f = exp(-b s/beta) / [(z0 + i tau) (s/beta + a)^alpha],
    s = rho^2/(z0 + i tau) - i sigma,   tau = z - ct,  sigma = z + ct.

Fig. 5 parameters as printed: z0 = 1.667e-3 cm, a = 1 cm, alpha = 1,
b = 1e10 /cm, beta = 6e15. Then w0 = sqrt(beta z0/b) = 31.6 cm, range
beta a/2 = 3e15 cm, oscillation length pi beta/b = 18.8 km. (The paper's text
gives beta/2b as 1.0e5 cm; these parameters give 3e5 cm. Which is the slip is
not settled here: the 32 cm waist fixes only beta/b.)

The EM field is the TE set of eq. 3.1c from a Hertz potential f z-hat:
E_theta ~ d_rho d_ct f, H_rho ~ d_rho d_z f, H_z ~ (d_z^2 - d_ct^2) f, with
d_z = d_tau + d_sigma, d_ct = -d_tau + d_sigma. Energy density
|E|^2 + |H|^2 of the complex field, in the normalisation where the total is
the paper's eq. 3.2 (that agreement is gate G4).

WHAT IS GATED (instrument facts; a FAIL is a bug, not a result).
  G1  f solves the wave equation: 4th-order FD residual < 1e-7 of the terms.
  G2  analytic first derivatives (rho, z and t separately) match FD.
  G3  analytic EM second derivatives match FD.
  G4  total EM energy at t = 0 equals eq. 3.2 (closed form) to 1e-3, at
      three parameter sets including Fig. 5.
  G5  the 50/90/99% points, along and across, interpolated, converge to 1%
      when every grid is refined (tau, rho, and the across bins).
  G6  eq. 3.5, the on-axis value at the pulse centre, is Re f there (to 1e-5:
      at z = beta a/2 the carrier phase is 1e10 rad).
  G7  every measured number is finite.
  G8  on the energy band at the across median, the flux direction is
      S_rho/S_z = -2 z0/w0 ahead of the centre and +2 z0/w0 behind it, with
      S_z > 0, for the scalar field and for the TE Poynting vector alike.

WHAT IS MEASURED (Fig. 5): the share of the energy at t = 0 inside the core
(|tau| < z0, rho < w0, and 10x that); the along and across medians, 90% and
99% points; the scalar and EM flux direction ahead of and behind the centre;
the Gaussian comparators.

FINDING. The centre re-forms (envelope above 71% to beta a/2) but the core
holds ~6e-11 of the energy; half of it is more than 2.8 million km off axis,
in a band of slope w0/z0. On that band the EM Poynting vector (and the scalar
flux) points inward at 2 z0/w0 ~ 1e-4 rad ahead of the centre and outward at
the same angle behind it. What sustains the centre over
time is not computed here (t = 0 snapshot only).
"""
import json
import re
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import quad

trapz = getattr(np, "trapezoid", None) or np.trapz

FIG5 = (1.667e-3, 1.0, 1e10, 6e15, 1.0)  # z0 cm, a cm, b /cm, beta, alpha
PAGE_DATA = Path("analysis/.pages/data/mps.json")
PAGE_TMPL = Path(__file__).with_name("mps_page.html")
PAGE_OUT = Path("analysis/.pages/mps.html")


# ---------------------------------------------------------------- the field
def f(r, tau, sig, z0, a, b, be, al):
    q = z0 + 1j * tau
    s = r ** 2 / q - 1j * sig
    return np.exp(-b * s / be) / (q * (s / be + a) ** al)


def first(r, tau, sig, z0, a, b, be, al):
    """f and its derivatives in rho, tau, sigma (exact)."""
    q = z0 + 1j * tau
    s = r ** 2 / q - 1j * sig
    D = s / be + a
    F = np.exp(-b * s / be) / (q * D ** al)
    L = lambda dq, ds: -dq / q - (b / be) * ds - al * (ds / be) / D
    return F, F * L(0, 2 * r / q), F * L(1j, -1j * r ** 2 / q ** 2), F * L(0, -1j)


def second(r, tau, sig, z0, a, b, be, al):
    """The mixed second derivatives the TE fields need: f_rho,tau  f_rho,sigma  f_tau,sigma."""
    q = z0 + 1j * tau
    s = r ** 2 / q - 1j * sig
    D = s / be + a
    F = np.exp(-b * s / be) / (q * D ** al)
    s_r, s_t, s_s, s_rt = 2 * r / q, -1j * r ** 2 / q ** 2, -1j, -2j * r / q ** 2
    Lr = -(b / be) * s_r - al * s_r / (be * D)
    Lt = -(b / be) * s_t - 1j / q - al * s_t / (be * D)
    Ls = -(b / be) * s_s - al * s_s / (be * D)
    Lrt = -(b / be) * s_rt - al * (s_rt / (be * D) - s_r * s_t / (be ** 2 * D ** 2))
    Lrs = al * s_r * s_s / (be ** 2 * D ** 2)
    Lts = al * s_t * s_s / (be ** 2 * D ** 2)
    return F * (Lrt + Lr * Lt), F * (Lrs + Lr * Ls), F * (Lts + Lt * Ls)


def em_density(r, T, P):
    """EM energy density at t = 0 (tau = sigma = T)."""
    frt, frs, fts = second(r, T, T, *P)
    return abs(frs - frt) ** 2 + abs(frt + frs) ** 2 + abs(4 * fts) ** 2


def eq32_total(P):
    """Paper eq. 3.2 / B10: total EM energy of the MPS EDEPT (alpha = 1)."""
    z0, a, b, be = P[:4]
    g = lambda u: 16 * np.pi ** 2 * be ** 2 * np.exp(-2 * a * u) * ((b + u) / be * z0 + ((b + u) / be * z0) ** 2)
    v, _ = quad(g, 0, 80 / a, limit=400)
    return v / be / (4 * z0 ** 4)


def ledger(P, n=1500, nr=6000, span=1.8, ng=2500):
    """Total energy at t = 0 and its cumulative distribution along (|tau|) and across (rho)."""
    z0, a, b, be = P[:4]
    R = be * a / 2
    w0 = np.sqrt(be * z0 / b)
    tp = np.logspace(np.log10(z0) - 3, np.log10(50 * R), n)
    rg = np.logspace(np.log10(w0) - 6, np.log10(w0) + (20 if R > 1e12 else 12), ng)
    E, acc, dt = [], np.zeros_like(rg), np.gradient(tp)
    for tau, d in zip(tp, dt):
        e = 0.0
        for sg in (1, -1):
            T = sg * tau
            wg = np.sqrt(be * (z0 ** 2 + T ** 2) / (b * z0))
            rho = np.concatenate([[0], np.logspace(np.log10(wg) - 5, np.log10(wg) + span, nr)])
            u = 2 * np.pi * rho * em_density(rho, T, P)
            c = np.concatenate([[0], np.cumsum(0.5 * (u[1:] + u[:-1]) * np.diff(rho))])
            e += c[-1]
            acc += d * np.interp(rg, rho, c, left=0, right=c[-1])
        E.append(e)
    E = np.array(E)
    cum = np.concatenate([[0], np.cumsum(0.5 * (E[1:] + E[:-1]) * np.diff(tp))])
    tot = cum[-1]
    cum, acc = cum / tot, acc / acc[-1]
    qa = lambda p: float(np.exp(np.interp(p, cum, np.log(tp))))
    qr = lambda p: float(np.exp(np.interp(p, acc, np.log(rg))))
    return dict(tot=tot, along=[qa(.5), qa(.9), qa(.99)], across=[qr(.5), qr(.9), qr(.99)], w0=w0, R=R)


def box(P, k, tot):
    z0, _, b, be = P[:4]
    w0 = np.sqrt(be * z0 / b)
    tau = np.linspace(-k * z0, k * z0, 801)
    rho = np.linspace(0, k * w0, 2001)
    T, Rr = np.meshgrid(tau, rho, indexing="ij")
    u = 2 * np.pi * Rr * em_density(Rr, T, P)
    return float(trapz(trapz(u, rho, axis=1), tau) / tot)


def flux(P, rho, sg):
    """Energy flux on the band (tau = sg rho z0/w0) at t = 0: (S_rho, S_z) for the scalar field,
    S = -Re(conj f_t grad f), and for the TE EM field, S_z = -Re(E_theta conj H_rho), S_rho = Re(E_theta conj H_z),
    with E_theta ~ d_rho d_t f, H_rho ~ d_rho d_z f, H_z ~ (d_z^2 - d_t^2) f in the normalisation of em_density."""
    z0, _, b, be = P[:4]
    w0 = np.sqrt(be * z0 / b)
    T = sg * rho * z0 / w0
    r = np.array([rho])
    _, fr, ftau, fsig = first(r, T, T, *P)
    fz, ft = ftau + fsig, -ftau + fsig  # d_z, d_t (c = 1)
    scalar = (-(np.conj(ft) * fr).real[0], -(np.conj(ft) * fz).real[0])
    frt, frs, fts = second(r, T, T, *P)
    Et, Hr, Hz = frs - frt, frt + frs, 4 * fts
    em = ((Et * np.conj(Hz)).real[0], -(Et * np.conj(Hr)).real[0])
    return scalar, em


# ---------------------------------------------------------------- gates
def gate():
    checks = []
    def row(name, ok, got, want):
        checks.append((name, bool(ok), got, want))

    rng = np.random.default_rng(1)
    d2 = lambda g, x, h: (-g(x + 2 * h) + 16 * g(x + h) - 30 * g(x) + 16 * g(x - h) - g(x - 2 * h)) / (12 * h * h)
    d1 = lambda g, x, h: (-g(x + 2 * h) + 8 * g(x + h) - 8 * g(x - h) + g(x - 2 * h)) / (12 * h)
    F = lambda r, z, t, p: f(r, z - t, z + t, *p)
    res, der = [], []
    for _ in range(6):
        r, z, t = rng.uniform(.3, 3), rng.uniform(-3, 3), rng.uniform(-3, 3)
        p = (rng.uniform(.3, 2), rng.uniform(.3, 2), rng.uniform(.1, 2), rng.uniform(1, 10), rng.uniform(.5, 2))
        h = 1e-3
        frr = d2(lambda x: F(x, z, t, p), r, h)
        fzz = d2(lambda x: F(r, x, t, p), z, h)
        ftt = d2(lambda x: F(r, z, x, p), t, h)
        fr = d1(lambda x: F(x, z, t, p), r, h)
        res.append(abs(frr + fr / r + fzz - ftt) / max(abs(frr), abs(fzz), abs(ftt)))
        _, ar, atau, asig = first(r, z - t, z + t, *p)
        fz = d1(lambda x: F(r, x, t, p), z, h)
        ft = d1(lambda x: F(r, z, x, p), t, h)
        der.append(max(abs(ar - fr) / abs(fr), abs((atau + asig) - fz) / abs(fz), abs((asig - atau) - ft) / abs(ft)))
    row("G1 eq. 3.4 solves the wave equation (6 random points and parameters)", max(res) < 1e-7,
        f"max {max(res):.1e}", "< 1e-7 relative")
    row("G2 analytic first derivatives = FD (d_rho, d_z, d_t)", max(der) < 1e-7, f"max {max(der):.1e}", "< 1e-7 relative")

    p = (1.3, 1.0, 50., 300., 1.0)
    r, z, t, h = 2.1, 0.7, 0.2, 1e-4
    g = lambda r, z, t: F(r, z, t, p)
    frz = (g(r + h, z + h, t) - g(r + h, z - h, t) - g(r - h, z + h, t) + g(r - h, z - h, t)) / (4 * h * h)
    frct = (g(r + h, z, t + h) - g(r + h, z, t - h) - g(r - h, z, t + h) + g(r - h, z, t - h)) / (4 * h * h)
    zz_tt = (g(r, z + h, t) - 2 * g(r, z, t) + g(r, z - h, t)) / h ** 2 - (g(r, z, t + h) - 2 * g(r, z, t) + g(r, z, t - h)) / h ** 2
    frt, frs, fts = second(r, z - t, z + t, *p)
    e3 = max(abs(frz - (frt + frs)) / abs(frz), abs(frct - (frs - frt)) / abs(frct), abs(zz_tt - 4 * fts) / abs(zz_tt))
    row("G3 analytic EM second derivatives = FD (H_rho, E_theta, H_z)", e3 < 1e-5, f"{e3:.1e}", "< 1e-5 relative")

    rat = []
    for P in ((1, 1, 1e4, 1e6, 1.0), (2, 1, 1e4, 1e7, 1.0), FIG5):
        rat.append(ledger(P, n=1200)["tot"] / eq32_total(P))
    row("G4 total EM energy at t = 0 = eq. 3.2 (three parameter sets, Fig. 5 last)",
        max(abs(x - 1) for x in rat) < 1e-3, " ".join(f"{x:.5f}" for x in rat), "1 to 1e-3")
    return checks


# ---------------------------------------------------------------- measurements
def measure():
    P = FIG5
    z0, a, b, be = P[:4]
    L0 = ledger(P, n=1000, nr=4000, ng=1800)
    L1 = ledger(P, n=1500, nr=6000, ng=2500)
    conv = max(abs(x / y - 1) for x, y in zip(L0["along"] + L0["across"], L1["along"] + L1["across"]))
    c1, c10 = box(P, 1, L1["tot"]), box(P, 10, L1["tot"])
    zc = np.array([1e3, 3e5, 3e6, 9.42e7, 3e15])
    x, th = 2 * zc / (be * a), 2 * b * zc / be
    eq35 = (np.cos(th) - x * np.sin(th)) / (1 + x * x)
    ref = (f(0.0, 0.0, 2 * zc, *P) * z0 * a).real
    e6 = float(np.max(np.abs(eq35 - ref)))
    w0, R = L1["w0"], L1["R"]
    rmed = L1["across"][0]
    fx = [flux(P, rmed, s) for s in (1, -1)]  # ahead, behind
    fl = [sc[0] / sc[1] for sc, _ in fx]
    fe = [em[0] / em[1] for _, em in fx]
    szpos = all(sc[1] > 0 and em[1] > 0 for sc, em in fx)
    ferr = max(abs(abs(x) / (2 * z0 / w0) - 1) for x in fl + fe)
    gz = lambda w: np.pi * w * w / 2e-3  # Rayleigh range, cm, at 15 THz (lambda 20 um): the paper's 1.5e13 Hz top of the spectrum
    num = dict(w0=w0, R=R, z0=z0, along=L1["along"], across=L1["across"], core1=c1, core10=c10,
               totratio=L1["tot"] / eq32_total(P), flux=fl, flux_em=fe, conv=conv, ferr=ferr,
               zR_32cm=gz(w0), zR_1m=gz(100.0), zR_2m=gz(200.0), period=np.pi * be / b)
    km = lambda cm: f"{cm / 1e5:,.0f} km"
    out = [
        f"  Fig. 5: z0 {z0:g} cm, a {a:g} cm, b {b:g} /cm, beta {be:g}; w0 {w0:.2f} cm, range beta a/2 {km(R)},"
        f" oscillation length pi beta/b {np.pi * be / b / 1e5:.1f} km",
        f"  energy at t = 0: total / eq. 3.2 = {num['totratio']:.5f}",
        f"    inside |tau| < z0, rho < w0        {c1:.3g}",
        f"    inside |tau| < 10 z0, rho < 10 w0  {c10:.3g}",
        f"    along  (|z - ct|)  50% {km(L1['along'][0])}   90% {km(L1['along'][1])}   99% {km(L1['along'][2])}",
        f"    across (rho)       50% {km(L1['across'][0])}   90% {km(L1['across'][1])}   99% {km(L1['across'][2])}",
        f"    band: across median x z0/w0 = {km(rmed * z0 / w0)}, beside the along median {km(L1['along'][0])}",
        f"    grid convergence (all grids raised): {conv:.2%}",
        f"  flux on the band at the across median, S_rho/S_z (S_z > 0 both sides: {szpos}):",
        f"    scalar  ahead {fl[0]:+.4e}  behind {fl[1]:+.4e}",
        f"    EM      ahead {fe[0]:+.4e}  behind {fe[1]:+.4e}   (2 z0/w0 = {2 * z0 / w0:.4e})",
        f"  Gaussian Rayleigh range at 15 THz: 32 cm waist {km(num['zR_32cm'])}, 1 m {km(num['zR_1m'])}, 2 m {km(num['zR_2m'])}",
        f"  eq. 3.5 against Re f on axis at the centre: max diff {e6:.1e}",
    ]
    return out, num, e6, szpos


# ---------------------------------------------------------------- page export
def export(num):
    P = FIG5
    lt = np.linspace(-6, 18, 121)
    lr = np.linspace(-3, 21, 121)
    T, Rr = np.meshgrid(10 ** lt, 10 ** lr, indexing="ij")
    U = em_density(Rr, T, P) + em_density(Rr, -T, P)
    W = U * 2 * np.pi * Rr ** 2 * T
    W /= W.sum()
    L = np.round(np.clip(np.log10(np.maximum(W, 1e-300)), -14, 0), 1)
    d = dict(z0=num["z0"], w0=num["w0"], R=num["R"], median=num["along"][0], p90=num["along"][1],
             p99=num["along"][2], rmedian=num["across"][0], rp90=num["across"][1], rp99=num["across"][2],
             core1=num["core1"], core10=num["core10"], totratio=num["totratio"],
             emap=dict(lt=lt.tolist(), lr=lr.tolist(), L=L.tolist()))
    PAGE_DATA.parent.mkdir(parents=True, exist_ok=True)
    blob = json.dumps(d, separators=(",", ":"), allow_nan=False)
    PAGE_DATA.write_text(blob)
    html = PAGE_TMPL.read_text()
    html, n = re.subn(r"__DATA__", lambda _: blob.replace("</", "<\\/"), html)
    if n != 1:
        raise SystemExit("page template has no single __DATA__ slot")
    PAGE_OUT.write_text(html)
    print(f"  wrote {PAGE_DATA} and {PAGE_OUT}")


def main():
    with np.errstate(all="ignore"):
        print("=" * 78)
        print("mps -- Ziolkowski's MPS pulse: re-forming centre, energy layout at t = 0")
        print("=" * 78)
        checks = gate()
        lines, num, e6, szpos = measure()
        checks.append(("G5 the 50/90/99% points along and across converge in grid size (n, nr, ng all raised)", num["conv"] < 0.01,
                       f"{num['conv']:.2%}", "< 1%"))
        checks.append(("G6 eq. 3.5 = Re f on axis at the pulse centre (normalised; phase up to 1e10 rad)", e6 < 1e-5, f"{e6:.1e}", "< 1e-5"))
        checks.append(("G8 flux on the band: S_rho/S_z = -/+ 2 z0/w0 ahead/behind, scalar and EM, with S_z > 0",
                       num["ferr"] < 1e-6 and szpos and num["flux"][0] < 0 < num["flux"][1] and num["flux_em"][0] < 0 < num["flux_em"][1],
                       f"max rel dev {num['ferr']:.1e}; S_z > 0 {szpos}", "< 1e-6; True; inward ahead, outward behind"))
        vals = [v for x in num.values() for v in (x if isinstance(x, list) else [x])]
        fin = bool(np.all(np.isfinite(vals)))
        checks.append(("G7 every measured number is finite", fin, f"{sum(not np.isfinite(v) for v in vals)} non-finite", "0"))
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
        if len(sys.argv) > 1 and sys.argv[1] == "export" and not bad:
            export(num)
        print()
        print("  ALL CHECKS PASSED." if not bad
              else f"  !! {bad} CHECK(S) FAILED -- this is a bug report, not a measurement.")
        return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
