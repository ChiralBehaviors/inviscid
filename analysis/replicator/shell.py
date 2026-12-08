"""shell -- the magnetic replicator in three dimensions, on polyhedral shells.

THE QUESTION (owner, 2026-12-07; bead inviscid-1z0). Mach-Batlle et al.
(PRL 125, 177204, 2020; T3 research doc 1.11.1068) make the field of a wire
appear outside a cylinder of wires. Can a sphere of radius R do the same for a
point dipole at distance d > R, with its sources at the vertices of a
polyhedron -- the icosahedron, a geodesic sphere, the jitterbug's twelve
vertices as it folds -- and how does the choice of vertex set decide what can
be replicated?

THE SOURCES. Radial magnetic poles on the sphere: a shell of radially
magnetised plates, or rods with one pole on the shell (Whitlock, US 5,517,083,
1996). Exterior (r > R) and interior (r < R) are current-free, H = -grad psi,

    point pole q at R n:  psi = q / (4 pi |r - R n|)
                              = sum_lm  q R^l Y_lm(n) / (2l+1)  Y_lm(rhat) / r^(l+1)   (r > R)

with Y_lm the real orthonormal spherical harmonics. The target is a dipole of
moment m along z at d z:

    psi_t = (m / 4 pi) d/dd [1/|r - d z|] = sum_l  (m/4pi) l d^(l-1) sqrt(4pi/(2l+1))  Y_l0 / r^(l+1)

so the shell must carry pole harmonics growing like (d/R)^l: the same
divergent series as the cylinder, cut at l <= L. Matching every (l, m) with
l <= L is (L+1)^2 linear equations in the N vertex strengths; the solution
taken is the minimum-norm one (least total pole strength squared). Matching
fixes the exterior field only for r > d, by construction; between R and d the
shell's field is not a dipole's and cannot be (Earnshaw: no |H| maximum in
free space).

WHAT IS GATED (instrument facts; a FAIL is a bug, not a result).
  G1  The real harmonics obey the addition theorem to 1e-12.
  G2  The pole expansion reproduces the exact pole field at r > R, and the
      dipole series reproduces the exact dipole field at r > d (truncation
      error falls as (d/r)^(L+1)).
  G3  The jitterbug's twelve vertices lie on one sphere at every angle; the
      whole path (sampled 0..58 deg) is a spherical 3-design (sum of Y_lm vanishes for l = 1, 2, 3);
      l = 4 vanishes only at the icosahedron, a = 22.2387560930 deg, which is
      then a 5-design with l = 6 surviving.
  G4  Consequence of G3: the normalised Gram matrix of the l <= 2 harmonics on
      the twelve vertices is exactly the identity at the icosahedron and
      nowhere else on the path (a 4-design is needed). The l <= 1 Gram is the
      identity everywhere (a 2-design suffices). With the weights 1/(2l+1)
      the l <= 2 design system then has condition exactly 2L+1 = 5, the floor
      for any point set (each l-block of the Gram has trace 2l+1): every
      4-design reaches it (dodecahedron, geodesics), and on the path only the
      icosahedron does.
  G5  Whitlock's arrangement -- equal like poles at the vertices -- has an
      interior field |H| ~ r^5 on the icosahedron (only l = 0, 6, 10, 12, ...
      survive) and ~ r^3 on the cuboctahedron (l = 4 survives): a flat
      field-free well, which Earnshaw allows because it is a minimum.
  G6  A continuum shell (20000 Fibonacci poles) matched to l <= L leaves an
      exterior error at r = 2d within 2x of the pure truncation tail.
  G7  The radial point dipole (plate) field equals the limit of a +/- pole pair
      straddling the shell, and its expansion l R^(l-1) Y_lm / (2l+1) matches
      the exact potential; a plate shell carries no l = 0 term at any strengths.

WHAT IS MEASURED (printed, not gated): for each vertex set and L, the rank of
the harmonic system, its condition, the largest pole |q| R / m, and the
exterior RMS field error on spheres r/d = 1.25, 1.5, 2, 3; and along the
jitterbug path, the condition of the l <= 2 system and the replica error;
and rods against plates on the same vertices. A rod's l-th harmonic is weighted
R^l/(2l+1), a plate's l R^(l-1)/(2l+1) -> 1/2, so rods need strengths ~L times
larger for the same multipoles, and that is what 1% source noise sees.

NOT THE MEDIUM. This borrows the jitterbug's vertex positions only
(analysis.model.jitterbug); nothing here is a statement about the medium.
"""
import sys
import numpy as np
from scipy.optimize import brentq
from scipy.special import sph_harm_y, eval_legendre

from analysis.model import jitterbug as J

R = 1.0      # shell radius
M = 1.0      # target dipole moment


# ---------------------------------------------------------------- harmonics
def angles(P):
    P = np.asarray(P, float)
    r = np.linalg.norm(P, axis=-1)
    return np.arccos(np.clip(P[..., 2] / r, -1, 1)), np.arctan2(P[..., 1], P[..., 0])


def ylm(L, P):
    """Real orthonormal Y_lm, l <= L, at directions P: shape ((L+1)^2, N)."""
    th, ph = angles(P)
    rows = []
    for l in range(L + 1):
        for m in range(-l, l + 1):
            y = sph_harm_y(l, abs(m), th, ph)
            if m > 0:
                rows.append(np.sqrt(2) * (-1) ** m * y.real)
            elif m < 0:
                rows.append(np.sqrt(2) * (-1) ** m * y.imag)
            else:
                rows.append(y.real)
    return np.array(rows)


def lindex(L):
    return np.repeat(np.arange(L + 1), 2 * np.arange(L + 1) + 1)


def fib(n):
    """n quasi-uniform points on the unit sphere (Fibonacci lattice)."""
    i = np.arange(n) + 0.5
    z = 1 - 2 * i / n
    ph = np.pi * (1 + 5 ** 0.5) * i
    s = np.sqrt(1 - z * z)
    return np.c_[s * np.cos(ph), s * np.sin(ph), z]


# ---------------------------------------------------------------- vertex sets
def unit(P):
    P = np.asarray(P, float)
    return P / np.linalg.norm(P, axis=1, keepdims=True)


def jb_verts(a):
    reps, mult, _ = J.cluster(J.corners(a), tol=1e-7)
    return reps


def _other_nn(a):
    P = jb_verts(a)
    d = np.sort(np.linalg.norm(P[:, None] - P[None], axis=2), axis=1)[0, 1:6]
    return d[np.argmax(abs(d - np.sqrt(2)))] - np.sqrt(2)


A_ICO = brentq(_other_nn, 15, 25, xtol=1e-14)


def icosahedron():
    return unit(jb_verts(A_ICO))


def geodesic(nu):
    """Class-I geodesic sphere of frequency nu: 10 nu^2 + 2 vertices."""
    V = icosahedron()
    D = np.linalg.norm(V[:, None] - V[None], axis=2)
    e = np.sort(D[D > 1e-9])[0]
    faces = [(i, j, k) for i in range(12) for j in range(i + 1, 12) for k in range(j + 1, 12)
             if abs(D[i, j] - e) < 1e-6 and abs(D[j, k] - e) < 1e-6 and abs(D[i, k] - e) < 1e-6]
    pts = []
    for i, j, k in faces:
        for s in range(nu + 1):
            for t in range(nu + 1 - s):
                pts.append((V[i] * (nu - s - t) + V[j] * s + V[k] * t) / nu)
    P = unit(np.array(pts))
    keep = []
    for p in P:
        if not any(np.linalg.norm(p - q) < 1e-9 for q in keep):
            keep.append(p)
    return np.array(keep)


def platonic():
    p = (1 + 5 ** 0.5) / 2
    octa = np.vstack([np.eye(3), -np.eye(3)])
    cube = np.array([(x, y, z) for x in (1, -1) for y in (1, -1) for z in (1, -1)], float)
    dode = np.vstack([cube] + [np.array([(0, s / p, t * p), (s / p, t * p, 0), (t * p, 0, s / p)])
                               for s in (1, -1) for t in (1, -1)])
    return {"octahedron": unit(octa), "cube": unit(cube), "cuboctahedron": unit(jb_verts(0.0)),
            "icosahedron": icosahedron(), "dodecahedron": unit(dode)}


def rot_to(u):
    """Rotation taking unit vector u to +z."""
    u = u / np.linalg.norm(u)
    v = np.cross(u, [0, 0, 1.0])
    s, c = np.linalg.norm(v), u[2]
    if s < 1e-12:
        return np.eye(3) if c > 0 else np.diag([1, -1, -1.0])
    K = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]]) / s
    return np.eye(3) + s * K + (1 - c) * K @ K


# ---------------------------------------------------------------- the solve
def target_coeffs(L, d):
    c = np.zeros((L + 1) ** 2)
    for l in range(1, L + 1):
        c[l * l + l] = M / (4 * np.pi) * l * d ** (l - 1) * np.sqrt(4 * np.pi / (2 * l + 1))
    return c


def design(P, L, d, kind="pole"):
    """Min-norm vertex source strengths matching every (l, m), l <= L.

    kind "pole": a point pole q at R n (one end of a long radial rod).
    kind "dip":  a radial point dipole p n at R n (a thin radially magnetised
                 plate); its l = 0 coefficient is identically zero, so no net
                 pole can ever appear, whatever the strengths.
    """
    ls = lindex(L)
    if kind == "pole":
        w = R ** ls / (2 * ls + 1.0)
    else:
        w = ls * R ** np.maximum(ls - 1, 0) / (2 * ls + 1.0)
    A = ylm(L, P) * w[:, None]
    b = target_coeffs(L, d)
    if kind == "dip":
        A, b = A[1:], b[1:]
    q, *_ = np.linalg.lstsq(A, b, rcond=None)
    sv = np.linalg.svd(A, compute_uv=False)
    rank = int((sv > sv[0] * 1e-10).sum())
    return q, rank, sv, np.linalg.norm(A @ q - b) / np.linalg.norm(b)


def H_poles(P, q, X, chunk=2000, kind="pole"):
    S = R * P
    out = np.zeros_like(X)
    for k in range(0, len(S), chunk):
        dv = X[:, None, :] - S[None, k:k + chunk]
        s = np.linalg.norm(dv, axis=2)
        if kind == "pole":
            out += (q[None, k:k + chunk, None] * dv / (s ** 3)[..., None]).sum(1) / (4 * np.pi)
        else:
            u = dv / s[..., None]
            pv = q[k:k + chunk, None] * P[k:k + chunk]            # p_i n_i
            pu = (u * pv[None]).sum(2)
            out += ((3 * pu[..., None] * u - pv[None]) / (s ** 3)[..., None]).sum(1) / (4 * np.pi)
    return out


def H_dip(X, d):
    v = X - np.array([0, 0, d])
    s = np.linalg.norm(v, axis=1)
    u = v / s[:, None]
    m = np.array([0, 0, M])
    return (3 * (u @ m)[:, None] * u - m) / (4 * np.pi * s[:, None] ** 3)


SPH = fib(3000)


def ext_error(P, q, d, rho, kind="pole"):
    X = rho * SPH
    Ht = H_dip(X, d)
    return float(np.sqrt(((H_poles(P, q, X, kind=kind) - Ht) ** 2).sum() / (Ht ** 2).sum()))


def tail_error(L, d, rho):
    """Error of the dipole series truncated at L, on the sphere rho (> d)."""
    X = rho * SPH
    r = np.linalg.norm(X, axis=1)
    ct = X[:, 2] / r
    # psi_L = (m/4pi) sum_{l<=L} l d^(l-1) P_l(ct) / r^(l+1); gradient numerically along r and theta
    def psi(Y):
        rr = np.linalg.norm(Y, axis=1); cc = Y[:, 2] / rr
        return sum(M / (4 * np.pi) * l * d ** (l - 1) * eval_legendre(l, cc) / rr ** (l + 1)
                   for l in range(1, L + 1))
    h = 1e-6 * rho
    H = -np.stack([(psi(X + h * e) - psi(X - h * e)) / (2 * h) for e in np.eye(3)], axis=1)
    Ht = H_dip(X, d)
    return float(np.sqrt(((H - Ht) ** 2).sum() / (Ht ** 2).sum()))


def noisy(P, q, d, eps=0.01, trials=20, kind="pole"):
    """RMS exterior error at r = 2d with each source off by eps (relative), seeded."""
    rng = np.random.default_rng(20261207)
    e = [ext_error(P, q * (1 + eps * rng.standard_normal(len(q))), d, 2 * d, kind) for _ in range(trials)]
    return float(np.sqrt(np.mean(np.square(e))))


def max_sum(P, l):
    return float(np.abs(ylm(l, P)[l * l:].sum(axis=1)).max()) if l else 0.0


def gram_dev(P, L):
    Y = ylm(L, P)
    G = Y @ Y.T * (4 * np.pi / len(P))
    return float(np.abs(G - np.eye(len(G))).max())


def slope_interior(P, q, rs):
    """Log-log slope of the mean interior |H| over a polar cap of SPH at radii rs.

    The equal-pole field near the centre is a cancellation of O(1) terms, so the
    radii must keep |H| well above roundoff: r^5 at r = 1e-3 is 1e-15.
    """
    rs = np.asarray(rs) * R
    hs = []
    for r in rs:
        X = r * SPH[:400]
        hs.append(np.linalg.norm(H_poles(P, q, X), axis=1).mean())
    return float(np.polyfit(np.log(rs), np.log(hs), 1)[0])


# ---------------------------------------------------------------- gates
def gate():
    checks = []
    def row(name, ok, got, want):
        checks.append((name, bool(ok), got, want))

    # G1 addition theorem
    U = fib(7)
    Y = ylm(8, U)
    worst = 0.0
    for l in range(9):
        blk = Y[l * l:(l + 1) ** 2]
        lhs = blk.T @ blk
        rhs = (2 * l + 1) / (4 * np.pi) * eval_legendre(l, np.clip(U @ U.T, -1, 1))
        worst = max(worst, float(np.abs(lhs - rhs).max()))
    row("G1 real harmonics obey the addition theorem, l <= 8", worst < 1e-12, f"{worst:.1e}", "< 1e-12")

    # G2 expansions: pole field from coefficients vs exact; dipole tail scaling
    Pn = unit(np.array([[0.3, -0.5, 0.8]]))
    L = 40
    ls = lindex(L)
    c = (ylm(L, Pn)[:, 0] * R ** ls / (2 * ls + 1)) * 1.0
    X = 2.5 * fib(50)
    r = np.linalg.norm(X, axis=1)
    psi_ser = (c[:, None] * ylm(L, X) / r[None] ** (ls[:, None] + 1)).sum(0)
    psi_ex = 1.0 / (4 * np.pi * np.linalg.norm(X - R * Pn[0], axis=1))
    e1 = float(np.abs(psi_ser - psi_ex).max() / np.abs(psi_ex).max())
    d = 1.5
    t = [tail_error(Lt, d, 2 * d) for Lt in (4, 8, 12, 16)]
    row("G2 pole expansion = exact pole potential at r = 2.5R (L = 40)", e1 < 1e-12, f"{e1:.1e}", "< 1e-12")
    row("G2 dipole series converges to the exact dipole at r = 2d, monotonically",
        all(a > b for a, b in zip(t, t[1:])) and t[-1] < 1e-3,
        "L 4/8/12/16: " + " ".join(f"{x:.2e}" for x in t), "decreasing, < 1e-3 at L = 16")

    # G3 jitterbug path: sphere, 3-design everywhere, 5-design only at the icosahedron
    angs = np.linspace(0, 58, 59)
    rad = max(float(np.ptp(np.linalg.norm(jb_verts(a), axis=1))) for a in angs)
    nv = {len(jb_verts(a)) for a in angs}
    row("G3 jitterbug path has twelve distinct vertices, 0..58 deg", nv == {12}, f"counts {sorted(nv)}", "{12}")
    s123 = max(max_sum(unit(jb_verts(a)), l) for a in angs for l in (1, 2, 3))
    s4 = [max_sum(unit(jb_verts(a)), 4) for a in angs]
    s4i, s5i, s6i = (max_sum(icosahedron(), l) for l in (4, 5, 6))
    away = min(s for a, s in zip(angs, s4) if abs(a - A_ICO) > 0.5)
    row("G3 jitterbug vertices on one sphere, 0..58 deg", rad < 1e-12, f"radius spread {rad:.1e}", "< 1e-12")
    row("G3 whole path is a 3-design (l = 1, 2, 3 sums vanish)", s123 < 1e-12, f"{s123:.1e}", "< 1e-12")
    row("G3 l = 4 vanishes at the icosahedron only", s4i < 1e-12 and away > 1e-2,
        f"at {A_ICO:.10f} deg {s4i:.1e}; elsewhere >= {away:.2e}", "< 1e-12; > 1e-2")
    row("G3 icosahedron is a 5-design, l = 6 survives", s5i < 1e-12 and s6i > 1, f"l5 {s5i:.1e}, l6 {s6i:.2f}", "< 1e-12, > 1")

    # G4 Gram of l <= 2 is identity only at the icosahedron; l <= 1 everywhere
    g2 = [gram_dev(unit(jb_verts(a)), 2) for a in angs]
    g1 = max(gram_dev(unit(jb_verts(a)), 1) for a in angs)
    g2i = gram_dev(icosahedron(), 2)
    g2away = min(g for a, g in zip(angs, g2) if abs(a - A_ICO) > 0.5)
    row("G4 l <= 1 Gram = identity on the whole path", g1 < 1e-12, f"{g1:.1e}", "< 1e-12")
    row("G4 l <= 2 Gram = identity at the icosahedron and nowhere else", g2i < 1e-12 and g2away > 1e-3,
        f"ico {g2i:.1e}; elsewhere >= {g2away:.2e}", "< 1e-12; > 1e-3")
    ci = (lambda v: v[0] / v[-1])(design(icosahedron(), 2, 1.5)[2])
    cway = min((lambda v: v[0] / v[-1])(design(unit(jb_verts(a)), 2, 1.5)[2])
               for a in angs if abs(a - A_ICO) > 0.5)
    row("G4 l <= 2 condition = 2L+1 = 5 at the icosahedron, above it elsewhere on the path",
        abs(ci - 5) < 1e-9 and cway > 5.01, f"ico {ci:.10f}; elsewhere >= {cway:.3f}", "5 to 1e-9; > 5.01")

    # G5 Whitlock: equal like poles inward, interior slope
    si = slope_interior(icosahedron(), np.ones(12), [1e-2, 3e-2, 1e-1])
    sc = slope_interior(unit(jb_verts(0.0)), np.ones(12), [1e-3, 3e-3, 1e-2])
    row("G5 equal poles on the icosahedron: interior |H| ~ r^5 (r = 0.01..0.1 R)", abs(si - 5) < 1e-3,
        f"slope {si:.6f}", "5 +- 1e-3")
    row("G5 equal poles on the cuboctahedron: interior |H| ~ r^3 (r = 0.001..0.01 R)", abs(sc - 3) < 1e-3,
        f"slope {sc:.6f}", "3 +- 1e-3")

    # G6 continuum shells, rods and plates, vs truncation tail. Matched to l <= L a
    # dense shell leaves exactly the l > L tail, so the bound is tight: a wrong
    # target coefficient or source weight at any l <= L shows as excess error.
    F = fib(20000)
    for kind, label in (("pole", "rods"), ("dip", "plates")):
        rows = []
        ok6 = True
        for Lc in (4, 8):
            q, rank, sv, res = design(F, Lc, d, kind)
            e = ext_error(F, q, d, 2 * d, kind)
            tl = tail_error(Lc, d, 2 * d)
            rows.append(f"L={Lc}: {e:.6e} vs tail {tl:.6e}")
            ok6 &= res < 1e-10 and abs(e / tl - 1) < 1e-3
        row(f"G6 continuum shell (20000 {label}) leaves exactly the truncation tail at r = 2d", ok6,
            "; ".join(rows), "ratio 1 +- 1e-3")

    # G7 plates: radial point dipole = limit of a pole pair; expansion matches
    Pq = unit(np.array([[0.3, -0.5, 0.8], [-0.7, 0.1, 0.2]]))
    pv = np.array([1.0, -0.6])
    X = 2.2 * fib(40)
    h = 1e-5
    Hp = (H_poles(Pq * (1 + h / R), pv / (2 * h), X) - H_poles(Pq * (1 - h / R), pv / (2 * h), X))
    Hd = H_poles(Pq, pv, X, kind="dip")
    e7a = float(np.abs(Hp - Hd).max() / np.abs(Hd).max())
    L = 40
    ls = lindex(L)
    c = (ylm(L, Pq) * (ls * R ** np.maximum(ls - 1, 0) / (2 * ls + 1.0))[:, None]) @ pv
    r = np.linalg.norm(X, axis=1)
    psi_ser = (c[:, None] * ylm(L, X) / r[None] ** (ls[:, None] + 1)).sum(0)
    dv = X[:, None, :] - R * Pq[None]
    psi_ex = ((dv * (pv[:, None] * Pq)[None]).sum(2) / np.linalg.norm(dv, axis=2) ** 3).sum(1) / (4 * np.pi)
    e7b = float(np.abs(psi_ser - psi_ex).max() / np.abs(psi_ex).max())
    row("G7 plate field = limit of a pole pair across the shell", e7a < 1e-8, f"{e7a:.1e}", "< 1e-8")
    row("G7 plate expansion = exact plate potential at r = 2.2R (L = 40), no l = 0 term",
        e7b < 1e-12 and c[0] == 0.0, f"{e7b:.1e}, c00 = {c[0]}", "< 1e-12, 0")
    return checks


# ---------------------------------------------------------------- measurements
def measure(d=1.5):
    out = []
    sets = platonic()
    for nu in (2, 4, 8):
        sets[f"geodesic {10 * nu * nu + 2}"] = geodesic(nu)
    sets["fibonacci 642"] = fib(642)
    rhos = (1.25, 1.5, 2.0, 3.0)
    out.append(f"  d/R = {d}. Target dipole on the axis; for the polyhedra the axis is put through a vertex.")
    out.append(f"  {'set':<17}{'N':>5}{'L':>4}{'rank':>6}{'cond':>10}{'max|q|R/m':>11}  "
               + "  ".join(f"err r={r}d" for r in rhos) + "  1% q-noise r=2d")
    for name, P in sets.items():
        P = (rot_to(P[0]) @ P.T).T if "fibonacci" not in name else P
        N = len(P)
        Lmax = int(np.floor(np.sqrt(N))) - 1
        for L in sorted({1, 2, 3, Lmax, max(1, Lmax // 2)}):
            if (L + 1) ** 2 > N:
                continue
            q, rank, sv, res = design(P, L, d)
            errs = [ext_error(P, q, d, r * d) for r in rhos]
            out.append(f"  {name:<17}{N:>5}{L:>4}{rank:>6}{sv[0] / sv[-1]:>10.2e}{np.abs(q).max() * R / M:>11.2e}  "
                       + "  ".join(f"{e:>10.2e}" for e in errs) + f"  {noisy(P, q, d):>12.2e}"
                       + ("" if rank == (L + 1) ** 2 else "   rank-deficient: cannot match"))
    out.append("")
    out.append("  The jitterbug path, twelve vertices, L = 2 (9 equations), target through a vertex:")
    out.append(f"  {'a deg':>8}{'shape':>15}{'cond':>10}{'max|q|R/m':>11}{'err r=2d':>11}{'1% noise':>11}")
    for a in [0, 5, 10, 15, 20, A_ICO, 25, 30, 40, 50, 55]:
        P = unit(jb_verts(a))
        P = (rot_to(P[0]) @ P.T).T
        q, rank, sv, res = design(P, 2, d)
        shape = "cuboctahedron" if a == 0 else ("icosahedron" if a == A_ICO else "")
        out.append(f"  {a:>8.3f}{shape:>15}{sv[0] / sv[-1]:>10.3f}{np.abs(q).max():>11.3f}{ext_error(P, q, d, 2 * d):>11.3e}{noisy(P, q, d):>11.3e}")
    out.append("")
    out.append("  Rods (point poles) against plates (radial dipoles), same vertices, same L:")
    out.append(f"  {'set':<17}{'N':>5}{'L':>4}{'source':>8}{'cond':>10}{'max|s|/m':>11}{'err r=1.25d':>13}{'err r=2d':>11}{'1% noise':>11}")
    cmp_sets = {"icosahedron": icosahedron(), "geodesic 162": geodesic(4), "geodesic 642": geodesic(8)}
    for name, P in cmp_sets.items():
        P = (rot_to(P[0]) @ P.T).T
        N = len(P)
        for L in ((2,) if N == 12 else (6, 11) if N == 162 else (11, 20)):
            for kind in ("pole", "dip"):
                q, rank, sv, res = design(P, L, d, kind)
                scale = R if kind == "pole" else 1.0
                out.append(f"  {name:<17}{N:>5}{L:>4}{('rod' if kind == 'pole' else 'plate'):>8}{sv[0] / sv[-1]:>10.2e}"
                           f"{np.abs(q).max() * scale / M:>11.2e}{ext_error(P, q, d, 1.25 * d, kind):>13.2e}"
                           f"{ext_error(P, q, d, 2 * d, kind):>11.2e}{noisy(P, q, d, kind=kind):>11.2e}")
    return out


def main():
    np.set_printoptions(precision=6, suppress=True)
    with np.errstate(all="ignore"):
        print("=" * 78)
        print("shell -- the magnetic replicator in 3D on polyhedral and jitterbug vertex shells")
        print("=" * 78)
        checks = gate()
        bad = 0
        for name, ok, got, want in checks:
            bad += 0 if ok else 1
            print(f"  {'PASS' if ok else 'FAIL'}  {name}")
            print(f"        got {got}")
            print(f"        want {want}")
        print()
        print("  MEASURED")
        for line in measure(1.5):
            print(line)
        print()
        print("  ALL CHECKS PASSED." if not bad
              else f"  !! {bad} CHECK(S) FAILED -- this is a bug report, not a measurement.")
        return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
