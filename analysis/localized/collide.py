"""collide -- two opposed light pulses in vacuum: E cancels and B doubles, or the reverse; energy is kept.

THE QUESTION (owner, 2026-12-09). Two opposed electromagnetic waves: what happens
to the energy when they interfere?

THE PHYSICS. A plane wave travelling along +z with E along x has B along y with
B = E (c = 1); one travelling along -z has B = -E. Superpose a right-moving pulse
g(z - t) and a left-moving pulse s g(-z - t) (s = +1 or -1) with mirror-image
shapes. Where they overlap at t = 0:
  s = -1:  E = g(z) - g(z) = 0 everywhere, B = 2 g(z): all the energy magnetic;
  s = +1:  B cancels, E doubles: all the energy electric.
With r = (E + B)/2 the right-moving part and l = (E - B)/2 the left-moving
part, u = (E^2 + B^2)/2 = r^2 + l^2 and S = E B = r^2 - l^2 at every point and
time: the cross terms in E^2 and B^2 cancel pointwise, so for opposed waves the
energy density has no interference term at all, and interference only trades
energy between E and B. Afterwards the pulses separate unchanged: vacuum
Maxwell is linear.
Two continuous opposed beams make a standing wave E = 2 cos kz cos t,
B = 2 sin kz sin t (s = +1): E and B nodes are a quarter wavelength apart in z
and a quarter period apart in t, the period-averaged Poynting flux is zero, and
the energy per wavelength is the two beams' sum at every instant.

THE TEST IS DYNAMICAL. No field is read off the formulas above. The two
separated pulses are integrated forward with the 1D Maxwell equations
dE/dt = -dB/dz, dB/dt = -dE/dz (spectral derivatives, classical RK4), and the
overlap, energy and exit are measured from that integration; the standing wave
is integrated from E = 2 cos z, B = 0 and compared with the closed form.
Tolerances sit about 2.5x above the RK4 error floor (~4e-9 at dt = 0.0025).

WHAT IS GATED (instrument facts; a FAIL is a bug, not a result).
  C2  the integrator reproduces the free single pulse after travel 2T (to 1e-8).
  C3  s = -1: at overlap, max|E| < 1e-8 of one pulse's peak, B = 2g, the energy
      is all magnetic, and the total is the two pulses' sum (to 1e-8).
  C4  s = +1: at overlap B cancels and E doubles, likewise.
  C5  both cases: total energy is constant through the collision (to 1e-9) and
      the local Poynting theorem du/dt + dS/dz = 0 holds (S = E B).
  C6  both cases: after the collision each pulse is its own shape again.
  C7  standing wave, integrated: matches the closed form; E nodes and B nodes a
      quarter wavelength apart, a quarter period apart in time; period-averaged
      S = 0; energy per wavelength the beams' sum at every instant.
  C9  both cases: r = (E + B)/2 and l = (E - B)/2 each move rigidly
      (r(z, t) = g(z + T0 - t)), so u = r^2 + l^2 (an algebraic identity) is the
      two waves' own densities: no interference term in the energy.
  (C1, a check that g(z - t) solves Maxwell, was vacuous and was removed; C2
  covers it end to end.)
  C8  every measured number is finite.

WHAT IS MEASURED. For s = -1 and s = +1 at overlap: peak |E| and |B| over one
pulse's peak, electric share of energy, total over the sum, energy drift; the
standing wave's node positions and local energy range.
"""
import sys

import numpy as np

L, N = 80.0, 1024
W, K = 2.0, 3.0           # pulse width and carrier wavenumber (c = 1, units of the width)
T0 = 15.0                 # pulses start at z = -T0 and +T0, meet at t = T0


def g(x):
    return np.exp(-(x / W) ** 2) * np.cos(K * x)


def grid(L=L, N=N):
    z = np.linspace(-L / 2, L / 2, N, endpoint=False)
    k = 2 * np.pi * np.fft.fftfreq(N, d=L / N)
    return z, k


def d_dz(f, k):
    return np.real(np.fft.ifft(1j * k * np.fft.fft(f)))


def evolve(E, B, k, t, dt=0.0025):
    """RK4 on dE/dt = -dB/dz, dB/dt = -dE/dz; returns the states at each step's end and the times."""
    n = int(round(t / dt))
    def rhs(E, B):
        return -d_dz(B, k), -d_dz(E, k)
    out = [(0.0, E.copy(), B.copy())]
    for i in range(n):
        a1, b1 = rhs(E, B)
        a2, b2 = rhs(E + dt / 2 * a1, B + dt / 2 * b1)
        a3, b3 = rhs(E + dt / 2 * a2, B + dt / 2 * b2)
        a4, b4 = rhs(E + dt * a3, B + dt * b3)
        E = E + dt / 6 * (a1 + 2 * a2 + 2 * a3 + a4)
        B = B + dt / 6 * (b1 + 2 * b2 + 2 * b3 + b4)
        out.append(((i + 1) * dt, E.copy(), B.copy()))
    return out


def start(z, s):
    """Right-moving pulse centred at -T0 and left-moving mirror pulse (sign s) centred at +T0, at t = 0."""
    r = g(z + T0)
    l = s * g(-(z - T0))
    return r + l, r - l


def energy(E, B, z):
    return float(np.sum(E * E + B * B) / 2 * (z[1] - z[0]))


def collide(s):
    z, k = grid()
    E, B = start(z, s)
    hist = evolve(E, B, k, 2 * T0)
    return z, k, hist


# ---------------------------------------------------------------- gates and measurements
def run():
    checks, num, out = [], {}, []
    def row(name, ok, got, want):
        checks.append((name, bool(ok), got, want))

    z, k = grid()
    dz = z[1] - z[0]
    one = energy(g(z), g(z), z)                     # one pulse's energy
    gp = float(np.max(np.abs(g(z))))

    hist = evolve(g(z + T0), g(z + T0), k, 2 * T0)
    _, Ef, Bf = hist[-1]
    e2 = float(max(np.max(np.abs(Ef - g(z - T0))), np.max(np.abs(Bf - g(z - T0)))) / gp)
    row("C2 the integrator carries a lone pulse 2 T0 unchanged", e2 < 1e-8, f"{e2:.1e}", "< 1e-8 of the peak")

    rl_all = 0.0
    drifts, pts, exits = [], [], []
    for s, name in ((-1, "opposite E"), (1, "equal E")):
        _, _, hist = collide(s)
        ts = np.array([h_[0] for h_ in hist])
        i0 = int(np.argmin(np.abs(ts - T0)))
        _, E0, B0 = hist[i0]
        uE = float(np.sum(E0 ** 2) / 2 * dz)
        uB = float(np.sum(B0 ** 2) / 2 * dz)
        U0 = uE + uB
        Es = [energy(E, B, z) for _, E, B in hist]
        drift = float(np.max(np.abs(np.array(Es) / (2 * one) - 1)))
        mE, mB = float(np.max(np.abs(E0)) / gp), float(np.max(np.abs(B0)) / gp)
        if s == -1:
            fit = float(np.max(np.abs(B0 - 2 * g(z))) / gp)
            row("C3 opposite E: at overlap E = 0, B = 2g, energy all magnetic, total = the two pulses' sum",
                mE < 1e-8 and fit < 1e-8 and uE / U0 < 1e-14 and abs(U0 / (2 * one) - 1) < 1e-8,
                f"max|E| {mE:.1e}; |B - 2g| {fit:.1e}; electric share {uE / U0:.1e}; total/sum - 1 {U0 / (2 * one) - 1:.1e}",
                "< 1e-8; < 1e-8; < 1e-14; < 1e-8")
        else:
            fit = float(np.max(np.abs(E0 - 2 * g(z))) / gp)
            row("C4 equal E: at overlap B = 0, E = 2g, energy all electric, total = the two pulses' sum",
                mB < 1e-8 and fit < 1e-8 and uB / U0 < 1e-14 and abs(U0 / (2 * one) - 1) < 1e-8,
                f"max|B| {mB:.1e}; |E - 2g| {fit:.1e}; magnetic share {uB / U0:.1e}; total/sum - 1 {U0 / (2 * one) - 1:.1e}",
                "< 1e-8; < 1e-8; < 1e-14; < 1e-8")
        # local Poynting theorem at two times, centred difference in t from the stored states
        pt = 0.0
        for j in (i0 - 480, i0 - 240):
            _, Em, Bm = hist[j - 1]
            _, Ep, Bp = hist[j + 1]
            _, Ec, Bc = hist[j]
            dudt = ((Ep ** 2 + Bp ** 2) - (Em ** 2 + Bm ** 2)) / 2 / (ts[j + 1] - ts[j - 1])
            dSdz = d_dz(Ec * Bc, k)
            pt = max(pt, float(np.max(np.abs(dudt + dSdz)) / np.max(np.abs(dSdz))))
        rl = 0.0
        for tt, E, B in hist[::100]:
            r, l = (E + B) / 2, (E - B) / 2
            uu = (E * E + B * B) / 2
            rl = max(rl, float(np.max(np.abs(uu - (r * r + l * l)))), float(np.max(np.abs(E * B - (r * r - l * l)))),
                     float(np.max(np.abs(r - g(z + T0 - tt)))) / gp, float(np.max(np.abs(l - s * g(-(z - T0 + tt))))) / gp)
        rl_all = max(rl_all, rl)
        if s == 1:
            row("C9 on the integrated fields, both cases: r = (E+B)/2 and l = (E-B)/2 each move rigidly, so u = r^2 + l^2 is the two waves' own densities",
                rl_all < 1e-8, f"{rl_all:.1e}", "< 1e-8")
        _, Ee, Be = hist[-1]
        r = g(z - T0)
        l = s * g(-(z + T0))
        ex = float(max(np.max(np.abs(Ee - (r + l))), np.max(np.abs(Be - (r - l)))) / gp)
        drifts.append(drift); pts.append(pt); exits.append(ex)
        if s == 1:
            row("C5 both cases: total energy constant through the collision; du/dt + dS/dz = 0 locally (S = E B), sampled before overlap",
                max(drifts) < 1e-9 and max(pts) < 2e-4, f"drift {max(drifts):.1e}; Poynting residual {max(pts):.1e}",
                "< 1e-9; < 2e-4 (O(dt^2) centred difference in t)")
            row("C6 both cases: after the collision each pulse leaves with its own shape, displaced 2 T0", max(exits) < 1e-8,
                f"{max(exits):.1e}", "< 1e-8 of the peak (RK4 error floor ~4e-9)")
        num[f"peak_{'opp' if s < 0 else 'eq'}"] = [mE, mB]
        num[f"total_{'opp' if s < 0 else 'eq'}"] = [U0 / (2 * one)]
        num[f"drift_{'opp' if s < 0 else 'eq'}"] = [drift]
        out.append(f"  {name}: at overlap peak |E| {mE:.2e}, peak |B| {mB:.3f} (one pulse = 1); "
                   f"electric share {uE / U0:.3f}; total / sum {U0 / (2 * one):.10f}; energy drift {drift:.1e}")

    # standing wave, k = 1, period 2 pi: integrate E = 2 cos z, B = 0 forward one period
    zs, ks = grid(2 * np.pi, 128)
    nt = 1600
    sw = evolve(2 * np.cos(zs), 0 * zs, ks, 2 * np.pi, dt=2 * np.pi / nt)[:nt]
    ts = np.array([x[0] for x in sw])
    Es = np.array([x[1] for x in sw]).T
    Bs = np.array([x[2] for x in sw]).T
    Zs, Ts = np.meshgrid(zs, ts, indexing="ij")
    eE = float(np.max(np.abs(Es - 2 * np.cos(Zs) * np.cos(Ts))))
    eB = float(np.max(np.abs(Bs - 2 * np.sin(Zs) * np.sin(Ts))))
    half = zs >= 0
    zh = zs[half]
    nE, nB = zh[np.argmin(np.sqrt(np.mean(Es[half] ** 2, axis=1))[: len(zh) // 2 + 1])], zh[np.argmin(np.sqrt(np.mean(Bs[half] ** 2, axis=1))[: len(zh) // 2 + 1])]
    aE = np.sqrt(np.mean(Es ** 2, axis=0))
    aB = np.sqrt(np.mean(Bs ** 2, axis=0))
    tE, tB = ts[np.argmax(aE[: nt // 2])], ts[np.argmax(aB[: nt // 2])]
    Sav = float(np.max(np.abs(np.mean(Es * Bs, axis=1))))
    Uw = np.mean((Es ** 2 + Bs ** 2) / 2, axis=0)            # mean energy density over one wavelength, each instant
    eU = float(np.max(np.abs(Uw - 1.0)))                     # each beam contributes 1/2
    dq = abs(abs(nE - nB) - np.pi / 2)
    dtq = abs(abs(tE - tB) - np.pi / 2)
    row("C7 standing wave, integrated from E = 2 cos z, B = 0: matches 2 cos z cos t, 2 sin z sin t; nodes lambda/4 and T/4 apart; <S>_T = 0; energy per wavelength = beams' sum always",
        eE < 1e-8 and eB < 1e-8 and dq < 2 * (zs[1] - zs[0]) and dtq < 2 * (ts[1] - ts[0]) and Sav < 1e-8 and eU < 1e-8,
        f"form {max(eE, eB):.1e}; node gap - lambda/4 {dq:.1e}; time gap - T/4 {dtq:.1e}; <S> {Sav:.1e}; energy {eU:.1e}",
        "< 1e-8; < 2 cells; < 2 steps; < 1e-8; < 1e-8")
    u = (Es ** 2 + Bs ** 2) / 2
    num["standing_u"] = [float(u.min()), float(u.max())]
    out.append(f"  standing wave (each beam amplitude 1): E nodes at z = {nE:.4f}, B nodes at z = {nB:.4f} (lambda = 2 pi); "
               f"local energy density from {u.min():.3f} to {u.max():.3f}, mean 1 = the two beams' sum")
    vals = [v for x in num.values() for v in x]
    row("C8 every measured number is finite", len(vals) > 0 and all(np.isfinite(vals)), f"{sum(not np.isfinite(v) for v in vals)} non-finite", "0")
    return checks, num, out


def main():
    print("=" * 78)
    print("collide -- two opposed pulses in vacuum (1D Maxwell, integrated)")
    print("=" * 78)
    checks, num, out = run()
    bad = 0
    for name, ok, got, want in checks:
        bad += 0 if ok else 1
        print(f"  {'PASS' if ok else 'FAIL'}  {name}")
        print(f"        got {got}")
        print(f"        want {want}")
    print()
    print("  MEASURED")
    for line in out:
        print(line)
    print()
    print("  ALL CHECKS PASSED." if not bad
          else f"  !! {bad} CHECK(S) FAILED -- this is a bug report, not a measurement.")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
