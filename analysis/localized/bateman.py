"""bateman -- the Hopfion beside the MPS pulse: one scalar, two polarizations of its Hertz potential.

THE QUESTION (owner, 2026-12-09). Kedia, Bialynicki-Birula, Peralta-Salas and
Irvine, "Tying knots in light fields" (arXiv 1302.0342; DEVONthink
776D7988-9066-4DCA-B3CE-7F9035E8E7B1) build the Hopfion and its torus-knot
family with Bateman's construction. How does that relate to Ziolkowski's MPS
pulse (mps.py)?

THE SHARED SCALAR. The Hopfion's Bateman functions (their eq. 9)
alpha = (r^2 - t^2 - 1 + 2iz)/d and beta = 2(x - iy)/d share the denominator
d = r^2 - (t - i)^2, and psi = 1/d solves the wave equation. Its conjugate
1/conj(d) is Ziolkowski's eq. 3.4 at alpha = beta = 1, b = 0, a = z0 (his
splash pulse), in units z0 = 1; 1/d is the same scalar at -t. The Hopfion is
the Hertz field of psi with a circularly polarized transverse potential:
grad alpha x grad beta = -F[Pi], Pi = psi (x - iy), with
F = E + iB, E = grad(div Pi) - d_t^2 Pi, B = curl d_t Pi (gate B2).
Ziolkowski's TE field takes 1/conj(d) with Pi along z.

TWO KINDS OF FIELD.
  Bateman (Kedia et al. eqs. 1-2): for a pair (alpha, beta) obeying Bateman's
  conditions, F = E + iB = grad alpha x grad beta is null: F.F = 0, so E and B
  are perpendicular and equal in size everywhere. By Robinson's theorem its
  energy rides a shear-free family of straight light rays, which carries the
  field lines along and preserves their topology.
  Ziolkowski (eq. 3.1c): the scalar as a Hertz potential along z gives TE
  fields E_theta, H_rho, H_z (mps.second). E and B are perpendicular; nothing
  makes them equal in size.

THE NULLNESS MEASURE. nu = |E.E - B.B| / (|E|^2 + |B|^2) of the complex pair
(E.B = 0 for TE). It lies in [0, 1], is unchanged if the field is multiplied by
a phase, and is 0 exactly where the complex E + iB is null in the Bateman sense.
A real field's own nullness is a stronger condition.
For TE, E.E - B.B = -4 (f_rt f_rs + 4 f_ts^2), formed without subtracting moduli.

WHAT IS GATED (instrument facts; a FAIL is a bug, not a result).
  B1  1/conj(d) equals mps.f at alpha = 1, b = 0, beta = 1, a = z0 = 1.
  B2  grad alpha x grad beta = 4 x the paper's closed form F_hp =
      d^-3 (b^2 - a^2, -i(a^2 + b^2), 2ab), a = x - iy, b = t - i - z; and
      = -F[Pi], the Hertz field of Pi = (x - iy)/d, by analytic derivatives.
  B3  F solves Maxwell in Riemann-Silberstein form: div F = 0 and
      dF/dt = -i curl F (c = 1), by finite differences; and Bateman's
      condition (Kedia eq. 1) holds.
  B4  F is null: F.F = 0.
  B5  |F_hp|^2 = 2(rho^2 + |t - i - z|^2)^2 / |d|^6, and the total is pi^2/4
      at t = 0, 1, 10; at t = 10, 100 the peak is asymptotically 1/(4t^2 + 1) of
      its t = 0 value (2/(4t^2+1) absolute), on the -z axis.
  B6  nu measures nullness: E = x, B = i x (equal energies, not null) gives 1;
      the Hopfion as (E, B) = (F, -iF) gives 0.
  B7  the TE field of the splash seed is not null: nu = 1 at t = 0, > 0.1 at
      sampled t != 0.
  B8  the nullness grids hold eq. 3.2's energy to 1% with no non-finite cells;
      the energy-weighted nu converges between grids (n 120 -> 240) to 10%.
  B9  at Fig. 5, on the band line tau = rho z0/w0 at rho = 3e3..3e4 cm,
      nu = 2 (z0/rho)^2 (= theta^2/2 (w0/rho)^2, theta = 2 z0/w0) to 1e-3.
      Farther out, where the energy is, the law continues (checked once in
      80-digit mpmath by review) but double precision floors nu near 1e-25.
  B10 every measured number is finite.

WHAT IS MEASURED. Energy-weighted rms nu at t = 0 for the TE fields of the
splash seed, a scaled MPS and Fig. 5; the Hopfion's peak against time and the
share of its energy behind the centre (z < 0).

FINDING. The splash seed's TE field is not null anywhere sampled (nu ~ 1); a
scaled MPS is partly null; the Fig. 5 TE field is null to ~2e-13
energy-weighted (good to ~20% against grid bounds). That figure is set by the
innermost ~1e-7 of the energy near the core; out on the energy band nu falls
as 2 (z0/rho)^2 and is far smaller. On the band that is the same statement as mps G12's |S|/U = 1:
for a real field, energy moving at c and nullness are one condition, and a
pair whose two parts both move at c along one direction has nu = 0. The
Hopfion is exactly null but has no re-forming centre: its energy leaves as a
shell at c, mostly toward -z, with peak 2/(4t^2 + 1) at late times.
"""
import sys

import numpy as np

from analysis.localized.mps import FIG5, f, second, eq32_total, trapz


# ---------------------------------------------------------------- Bateman's Hopfion
def grads(x, y, z, t):
    """(grad alpha, d alpha/dt), (grad beta, d beta/dt), analytic."""
    d = x * x + y * y + z * z - (t - 1j) ** 2
    dd = np.array([2 * x, 2 * y, 2 * z], dtype=complex)
    ddt = -2 * (t - 1j)
    N = x * x + y * y + z * z - t * t - 1 + 2j * z
    gN = np.array([2 * x, 2 * y, 2 * z + 2j], dtype=complex)
    M = 2 * (x - 1j * y)
    gM = np.array([2, -2j, 0], dtype=complex)
    ga = (gN * d - N * dd) / d ** 2
    gb = (gM * d - M * dd) / d ** 2
    at = (-2 * t * d - N * ddt) / d ** 2
    bt = (-M * ddt) / d ** 2
    return (ga, at), (gb, bt)


def hopfion(x, y, z, t):
    """F = grad alpha x grad beta (Kedia et al. eq. 9, p = q = 1)."""
    (ga, _), (gb, _) = grads(x, y, z, t)
    return np.cross(ga, gb)


def hopfion_paper(x, y, z, t):
    a, b = x - 1j * y, t - 1j - z
    d = x * x + y * y + z * z - (t - 1j) ** 2
    return np.array([b * b - a * a, -1j * (a * a + b * b), 2 * a * b]) / d ** 3


def hertz_circ(x, y, z, t, e=np.array([1, -1j, 0])):
    """F = E + iB of the Hertz potential Pi = e/d (E = grad div Pi - Pi_tt, B = curl Pi_t), analytic."""
    X = np.array([x, y, z], dtype=complex)
    T = t - 1j
    d = x * x + y * y + z * z - T * T
    hess = -2 * np.eye(3) / d ** 2 + 8 * np.outer(X, X) / d ** 3
    tt = 2 / d ** 2 + 8 * T * T / d ** 3
    gt = -8 * X * T / d ** 3
    return hess @ e - e * tt + 1j * np.cross(gt, e)


def hopf_energy(rho, z, t):
    """|F_hp|^2, axisymmetric."""
    d = rho * rho + z * z - (t - 1j) ** 2
    return 2 * (rho * rho + (t - z) ** 2 + 1) ** 2 / np.abs(d) ** 6


def hopf_grid(t, n=2400):
    L = t + 60.0
    rho = np.linspace(0, L, n)
    z = np.linspace(-L, L, 2 * n)
    R, Z = np.meshgrid(rho, z, indexing="ij")
    return rho, z, Z, 2 * np.pi * R * hopf_energy(R, Z, t)


def hopf_total(t):
    rho, z, _, u = hopf_grid(t)
    return float(trapz(trapz(u, z, axis=1), rho))


def hopf_back_share(t):
    rho, z, Z, u = hopf_grid(t)
    tot = trapz(trapz(u, z, axis=1), rho)
    back = trapz(trapz(np.where(Z < 0, u, 0), z, axis=1), rho)
    return float(back / tot)


def hopf_peak(t, n=1500):
    L = t + 6.0
    rho = np.linspace(0, L, n)
    z = np.linspace(-L, L, 2 * n)
    R, Z = np.meshgrid(rho, z, indexing="ij")
    u = hopf_energy(R, Z, t)
    k = np.unravel_index(np.argmax(u), u.shape)
    return float(u[k]), float(R[k]), float(Z[k])


# ---------------------------------------------------------------- nullness
def nu(E, B):
    """|E.E - B.B| / (|E|^2 + |B|^2) of a complex pair with E.B = 0."""
    E, B = np.asarray(E, complex), np.asarray(B, complex)
    return float(abs(np.dot(E, E) - np.dot(B, B)) / (np.vdot(E, E).real + np.vdot(B, B).real))


def equipartition(E, B):
    """(|E|^2 - |B|^2)/(|E|^2 + |B|^2): balance of energies, NOT nullness (control only)."""
    E, B = np.asarray(E, complex), np.asarray(B, complex)
    e, b = np.vdot(E, E).real, np.vdot(B, B).real
    return float((e - b) / (e + b))


def te_point(r, z, t, P):
    frt, frs, fts = second(np.array([r]), z - t, z + t, *P)
    return [(frs - frt)[0]], [(frt + frs)[0], (4 * fts)[0]]


def te_nu(r, T, P):
    """|E.E - B.B| and |E|^2 + |B|^2 of the TE field at t = 0 (tau = sigma = T), without cancellation."""
    frt, frs, fts = second(r, T, T, *P)
    s = abs(frs - frt) ** 2 + abs(frt + frs) ** 2 + abs(4 * fts) ** 2
    return 4 * np.abs(frt * frs + 4 * fts ** 2), s


def te_nu_grid(P, n=240):
    """Energy-weighted rms nu at t = 0 over a log grid in |tau| (both signs) and rho; weight is the
    cell's energy (|E|^2 + |B|^2) rho^2 |tau| per log cell. Returns (nu, grid energy / eq. 3.2 or nan,
    skipped energy share, non-finite count)."""
    z0, a, b, be = P[:4]
    R = max(be * a / 2, z0)
    w0 = np.sqrt(be * z0 / b) if b > 0 else 1.0
    lt = np.linspace(np.log10(z0) - 2, np.log10(50 * R), n)
    lr = np.linspace(np.log10(w0) - 3, np.log10(w0) + np.log10(max(50 * R, z0) / z0) + 1, n)
    T = np.concatenate([10 ** lt, -10 ** lt])
    RR, TT = np.meshgrid(10 ** lr, T, indexing="ij")
    inv, s = te_nu(RR, TT, P)
    w = s * RR ** 2 * abs(TT)
    ok = np.isfinite(w) & (s > 0)
    v = np.where(ok, inv / np.where(ok, s, 1), 0)
    out = float(np.sqrt((w[ok] * v[ok] ** 2).sum() / w[ok].sum()))
    cell = np.log(10) ** 2 * (lt[1] - lt[0]) * (lr[1] - lr[0])
    eg = float(2 * np.pi * w[ok].sum() * cell / eq32_total(P)) if b > 0 else float("nan")
    fin = np.isfinite(w)
    return out, eg, float(w[fin & ~ok].sum() / w[fin].sum()), int((~fin).sum())


SETS = [("splash seed (alpha = beta = 1, b = 0, a = z0 = 1)", (1.0, 1.0, 0.0, 1.0, 1.0)),
        ("scaled MPS (z0 = a = 1, b = 2, beta = 5)", (1.0, 1.0, 2.0, 5.0, 1.0)),
        ("Fig. 5 MPS", FIG5)]


# ---------------------------------------------------------------- gates
def gate():
    checks = []
    def row(name, ok, got, want):
        checks.append((name, bool(ok), got, want))

    rng = np.random.default_rng(3)
    pts = rng.uniform(-2, 2, (8, 4))

    e1 = 0.0
    for x, y, z, t in pts:
        d = x * x + y * y + z * z - (t - 1j) ** 2
        m = f(np.hypot(x, y), z - t, z + t, 1.0, 1.0, 0.0, 1.0, 1.0)
        e1 = max(e1, abs(1 / np.conj(d) - m) / abs(m))
    row("B1 1/conj(d) = Ziolkowski eq. 3.4 at alpha = 1, b = 0, beta = 1, a = z0 = 1 (splash seed)",
        e1 < 1e-12, f"{e1:.1e}", "< 1e-12 relative")

    e2 = max(np.linalg.norm(hopfion(*p) - 4 * hopfion_paper(*p)) / np.linalg.norm(hopfion(*p)) for p in pts)
    e2h = max(np.linalg.norm(hopfion(*p) + hertz_circ(*p)) / np.linalg.norm(hopfion(*p)) for p in pts)
    e2z = min(np.linalg.norm(hopfion(*p) + hertz_circ(*p, e=np.array([1, 1j, 0]))) / np.linalg.norm(hopfion(*p)) for p in pts)
    row("B2 grad alpha x grad beta = 4 F_hp (paper) = -F[(x - iy)/d], the Hertz field of 1/d (other helicity misses)",
        e2 < 1e-12 and e2h < 1e-12 and e2z > 0.1, f"paper {e2:.1e}; Hertz {e2h:.1e}; x + iy {e2z:.2f}", "< 1e-12; < 1e-12; > 0.1")

    h = 1e-3
    def d1(g, i, x):
        e = np.zeros(4); e[i] = h
        return (-g(*(x + 2 * e)) + 8 * g(*(x + e)) - 8 * g(*(x - e)) + g(*(x - 2 * e))) / (12 * h)
    e3 = eb = 0.0
    for x in pts:
        D = [d1(hopfion, i, x) for i in range(4)]
        div = D[0][0] + D[1][1] + D[2][2]
        curl = np.array([D[1][2] - D[2][1], D[2][0] - D[0][2], D[0][1] - D[1][0]])
        sc = np.linalg.norm(D[3])
        e3 = max(e3, abs(div) / sc, np.linalg.norm(D[3] + 1j * curl) / sc)
        (ga, at), (gb, bt) = grads(*x)
        lhs = np.cross(ga, gb)
        eb = max(eb, np.linalg.norm(lhs - 1j * (at * gb - bt * ga)) / np.linalg.norm(lhs))
    row("B3 Maxwell (div F = 0, dF/dt = -i curl F) and Bateman's condition grad a x grad b = i(a_t grad b - b_t grad a)",
        e3 < 1e-8 and eb < 1e-12, f"Maxwell {e3:.1e}; Bateman {eb:.1e}", "< 1e-8; < 1e-12")

    e4 = max(abs(np.dot(F, F)) / np.vdot(F, F).real for F in (hopfion(*p) for p in pts))
    row("B4 the Hopfion is null: F.F = 0", e4 < 1e-14, f"{e4:.1e}", "< 1e-14 of |F|^2")

    rr = np.random.default_rng(5).uniform(-2, 2, (6, 4))
    e5 = max(abs(np.vdot(hopfion_paper(*p), hopfion_paper(*p)).real / hopf_energy(np.hypot(p[0], p[1]), p[2], p[3]) - 1)
             for p in rr)
    e7 = max(abs(hopf_total(t) / (np.pi ** 2 / 4) - 1) for t in (0.0, 1.0, 10.0))
    pk0 = hopf_peak(0.0)[0]
    pk = [hopf_peak(t) for t in (1.0, 10.0, 100.0)]
    ep = max(abs(p[0] / pk0 * (4 * t * t + 1) - 1) for p, t in zip(pk[1:], (10.0, 100.0)))
    ax = max(p[1] / t for p, t in zip(pk[1:], (10.0, 100.0)))
    row("B5 |F_hp|^2 closed form; total pi^2/4 at t = 0, 1, 10; peak 1/(4t^2+1) of t = 0 on the -z axis at t = 10, 100",
        e5 < 1e-12 and e7 < 1e-3 and ep < 2e-3 and ax < 0.05 and all(p[2] < 0 for p in pk[1:]),
        f"form {e5:.1e}; total {e7:.1e}; peak {ep:.1e}; rho/t at peak {ax:.3f}", "< 1e-12; < 1e-3; < 2e-3; < 0.05 (within 3 deg of -z), z < 0")

    xh = np.array([1, 0, 0])
    F = hopfion(*pts[0])
    c1, q1, c2 = nu(xh, 1j * xh), equipartition(xh, 1j * xh), nu(F, -1j * F)
    row("B6 nu measures nullness: (x, i x) equipartitioned but not null -> 1; Hopfion (F, -iF) -> 0",
        abs(c1 - 1) < 1e-15 and abs(q1) < 1e-15 and c2 < 1e-14,
        f"nu {c1:.3f} (equipartition {q1:.3f}); Hopfion {c2:.1e}", "1 (0); < 1e-14")

    dev = [nu(*te_point(np.hypot(x, y), z, 0.0, SETS[0][1])) for x, y, z, _ in pts]
    dt = [nu(*te_point(np.hypot(x, y), z, t, SETS[0][1])) for x, y, z, t in pts]
    row("B7 the splash seed's TE field is not null: nu = 1 at t = 0 (each quadrature purely E or purely B), "
        "and nu > 0.1 at sampled t != 0", max(abs(v - 1) for v in dev) < 1e-12 and min(dt) > 0.1,
        f"t = 0: |nu - 1| {max(abs(v - 1) for v in dev):.1e}; t != 0: nu {min(dt):.2f} .. {max(dt):.2f}", "< 1e-12; > 0.1")

    z0, _, b, be = FIG5[:4]
    w0 = np.sqrt(be * z0 / b)
    rs = np.array([3e3, 1e4, 3e4])
    inv, s = te_nu(rs, rs * z0 / w0, FIG5)
    e9 = float(np.max(np.abs((inv / s) / (2 * (z0 / rs) ** 2) - 1)))
    row("B9 Fig. 5 band, rho >> w0: nu = 2 (z0/rho)^2 = theta^2/2 (w0/rho)^2, theta = 2 z0/w0",
        e9 < 1e-3, f"{e9:.1e} at rho 3e3, 1e4, 3e4 cm", "< 1e-3 relative")
    return checks


# ---------------------------------------------------------------- measurements
def measure():
    out, num = [], {}
    res, conv = [], []
    for name, P in SETS:
        r = te_nu_grid(P, 240)
        r2 = te_nu_grid(P, 120)
        res.append(r)
        conv.append(abs(r2[0] / r[0] - 1))
        eg = f"grid energy / eq. 3.2 {r[1]:.4f}; " if np.isfinite(r[1]) else ""
        out.append(f"  energy-weighted rms nu of the TE field at t = 0, {name}: {r[0]:.3g}")
        out.append(f"    ({eg}skipped {r[2]:.0e}; non-finite {r[3]}; n 120 -> 240 {conv[-1]:.1%})")
    num["nu_te"] = [r[0] for r in res]
    num["grid_energy"] = [r[1] for r in res[1:]]
    num["skipped"] = [r[2] for r in res]
    num["nonfinite"] = [float(r[3]) for r in res]
    num["conv"] = conv
    pk0 = hopf_peak(0.0)[0]
    pk = [hopf_peak(t) for t in (1.0, 10.0, 100.0)]
    num["hopf_peak"] = [p[0] / pk0 for p in pk]
    num["hopf_back"] = [hopf_back_share(t) for t in (1.0, 10.0)]
    z0, _, b, be = FIG5[:4]
    w0 = np.sqrt(be * z0 / b)
    inv, s = te_nu(np.array([3.0]), np.array([3.0 * z0 / w0]), FIG5)
    num["nu_3cm"] = [float(inv[0] / s[0])]
    out.append(f"  Fig. 5 TE nu on the band at rho = 3 cm: {num['nu_3cm'][0]:.2g}   (2 (z0/rho)^2 = {2 * (z0 / 3) ** 2:.2g}; the law holds for rho >> w0)")
    out.append("  Hopfion (Bateman): nu = 0 (gate B4)")
    out.append("  Hopfion peak |F|^2 / its t = 0 value, at t = 1, 10, 100: "
               + " ".join(f"{p:.3e}" for p in num["hopf_peak"]) + "   (1/(4t^2+1): "
               + " ".join(f"{1 / (4 * t * t + 1):.3e}" for t in (1.0, 10.0, 100.0)) + "); on the -z axis at t = 10, 100")
    out.append("  Hopfion energy share at z < 0, t = 1, 10: " + " ".join(f"{x:.3f}" for x in num["hopf_back"]))
    return out, num


def main():
    with np.errstate(all="ignore"):
        print("=" * 78)
        print("bateman -- Hopfion (null) beside the MPS TE field; shared denominator d")
        print("=" * 78)
        checks = gate()
        lines, num = measure()
        checks.append(("B8 nullness grids hold eq. 3.2's energy (to 1%), have no non-finite cells, and converge (n 120 -> 240, 10%)",
                       all(abs(x - 1) < 0.01 for x in num["grid_energy"]) and sum(num["nonfinite"]) == 0 and max(num["conv"]) < 0.10,
                       f"energy {' '.join(f'{x:.4f}' for x in num['grid_energy'])}; skipped {max(num['skipped']):.0e}; "
                       f"non-finite {int(sum(num['nonfinite']))}; conv {max(num['conv']):.1%}", "1 to 1e-2; (reported); 0; < 10%"))
        vals = [v for x in num.values() for v in x]
        checks.append(("B10 every measured number is finite", bool(np.all(np.isfinite(vals))),
                       f"{sum(not np.isfinite(v) for v in vals)} non-finite", "0"))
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
