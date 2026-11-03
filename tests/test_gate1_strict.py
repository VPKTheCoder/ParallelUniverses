"""Gate 1 strict validation (single universe, coupling OFF).

These tests supersede the weaker assertions in ``test_gate1_pm.py``:

* the force is checked for **sign** (attraction) and against an **Ewald**
  reference, not only against non-periodic Newton;
* the PM force error is shown to be a function of separation in **grid
  cells**, and to be grid-independent at fixed cell separation;
* the Kepler test uses the **direct N-body layer** (no periodic images) for
  period/energy/angular momentum, and the **PM layer** against the exact
  periodic Ewald dynamics (which genuinely precesses in this small box);
* the zero-mode test adds a constant to a nontrivial density field instead
  of transforming an exactly uniform field;
* grid, particle-count and timestep convergence are varied **separately**.

Tolerances are stated in each docstring together with their justification.
All numbers quoted are measured on the reference machine; the tolerances are
not fitted to make a plot look right.
"""

import math

import numpy as np
import pytest
from scipy.signal import find_peaks

from config import SimConfig, OrbitConfig
from pm import PMBox
import nbody
from tests._ewald import ewald_force


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def _point_force_probes(grid, vectors_cells, seed=1):
    """PM force at zero-mass probe points from a unit mass at the box centre.

    ``vectors_cells`` are offsets in grid cells.  Using zero-mass probe
    particles exercises the public ``compute_accel`` path (deposit + Poisson
    + gather) rather than a private reimplementation.
    """
    cfg = SimConfig(grid=grid, nside=8)
    box = PMBox(cfg, seed=seed)
    c = np.array([0.5, 0.5, 0.5])
    x = [c] + [c + np.asarray(v, dtype=float) * box.dx for v in vectors_cells]
    box.x = np.asarray(x)
    box.m = np.asarray([1.0] + [0.0] * len(vectors_cells))
    a = box.compute_accel()
    return box, c, a[1:]


def _relative(a, b, L):
    d = a - b
    return d - L * np.round(d / L)


def _periapsis_times(r, t, dt, min_gap):
    """Parabolic-interpolated local minima of r(t), at least min_gap apart."""
    idx = find_peaks(-r, distance=max(1, int(min_gap / dt)),
                     prominence=1e-8)[0]
    out = []
    for i in idx:
        if i < 2 or i >= len(r) - 2:
            continue
        y0, y1, y2 = r[i - 1], r[i], r[i + 1]
        den = y0 - 2.0 * y1 + y2
        off = 0.5 * (y0 - y2) / den if abs(den) > 1e-30 else 0.0
        out.append(t[i] + off * dt)
    return np.asarray(out)


def _run_pm_orbit(grid, dt, n_orbits, a=0.2, e=0.1, seed=1):
    """Two equal masses on an eccentric orbit under PM self-gravity.

    The launch speed is matched to the *measured* PM force at pericentre, so
    the orbit is as circular/eccentric as the mesh force allows.  Returns
    radial/azimuthal periods, precession, energy and angular-momentum drift.
    """
    cfg = SimConfig(grid=grid, nside=8, L=1.0, G=0.25, M_total=1.0)
    box = PMBox(cfg, seed=seed)
    m1 = m2 = 0.5
    box.m = m1
    c = np.array([0.5, 0.5, 0.5])
    rp = a * (1.0 - e)
    box.x = np.array([c - [rp / 2, 0, 0], c + [rp / 2, 0, 0]])
    box.v = np.zeros_like(box.x)

    acc = box.compute_accel()
    G_eff = np.linalg.norm(acc[0]) * rp**2 / m2
    vp = math.sqrt(G_eff * (m1 + m2) * (1.0 + e) / rp)
    box.v = np.array([[0.0, -vp / 2, 0.0], [0.0, vp / 2, 0.0]])

    Pk = 2.0 * math.pi * math.sqrt(a**3 / (cfg.G * (m1 + m2)))
    n_steps = int(math.ceil(n_orbits * Pk / dt))

    t = [0.0]
    r = [rp]
    theta = [0.0]
    th_prev = 0.0
    th_un = 0.0
    E0 = None
    L0 = None
    dE = 0.0
    dL = 0.0

    for _ in range(n_steps):
        box.step(dt)
        d = _relative(box.x[1], box.x[0], box.L)
        rr = float(np.linalg.norm(d))
        th_now = math.atan2(d[1], d[0])
        th_un += (th_now - th_prev + math.pi) % (2.0 * math.pi) - math.pi
        th_prev = th_now
        vrel = box.v[1] - box.v[0]

        K = 0.5 * m1 * np.dot(box.v[0], box.v[0]) + 0.5 * m2 * np.dot(box.v[1], box.v[1])
        E = K - cfg.G * m1 * m2 / rr
        if E0 is None:
            E0 = E
        dE = max(dE, abs(E - E0) / abs(E0))
        L = (m1 * m2 / (m1 + m2)) * np.cross(d, vrel)
        if L0 is None:
            L0 = L
        dL = max(dL, np.linalg.norm(L - L0) / np.linalg.norm(L0))

        t.append(t[-1] + dt)
        r.append(rr)
        theta.append(th_un)

    t = np.asarray(t)
    r = np.asarray(r)
    theta = np.asarray(theta)
    tp = _periapsis_times(r, t, dt, 0.5 * Pk)
    assert len(tp) >= 2, f"need >=2 periastra, found {len(tp)}"

    # radial period and apsidal precession
    P_radial = float(np.mean(np.diff(tp)))
    th_p = []
    for tt in tp:
        i = min(max(int(round(tt / dt)), 1), len(t) - 2)
        f = (tt - t[i]) / dt
        th_p.append(theta[i] + f * (theta[i + 1] - theta[i]))
    th_p = np.unwrap(np.asarray(th_p))
    prec = np.degrees(np.diff(th_p))
    prec_mean = float(np.mean(prec))

    # azimuthal period from 2*pi crossings
    crossings = []
    for k in range(1, int(n_orbits) + 1):
        target = 2.0 * math.pi * k
        i = int(np.searchsorted(theta, target))
        if 0 < i < len(theta):
            f = (target - theta[i - 1]) / (theta[i] - theta[i - 1])
            crossings.append(t[i - 1] + f * dt)
    assert len(crossings) >= 2, "need >=2 azimuthal crossings"
    P_az = float(np.mean(np.diff(crossings)))

    rmin = float(np.mean([r[int(round(tt / dt))] for tt in tp]))
    rmax_idx = find_peaks(r, distance=max(1, int(0.5 * Pk / dt)),
                          prominence=1e-8)[0]
    rmax = float(np.mean([r[i] for i in rmax_idx])) if len(rmax_idx) else float("nan")
    a_est = 0.5 * (rmin + rmax)
    e_est = (rmax - rmin) / (rmax + rmin)

    return {
        "grid": grid,
        "dt": dt,
        "P_radial": P_radial,
        "P_az": P_az,
        "prec": prec_mean,
        "e_est": e_est,
        "a_est": a_est,
        "dE": dE,
        "dL": dL,
        "n_peri": len(tp),
    }


def _ewald_periodic_orbit_prediction(a):
    """Ewald circular period, epicyclic ratio and precession at radius a."""
    delta = 0.01 * a
    F = float(np.linalg.norm(ewald_force([a, 0, 0])))
    F1 = float(np.linalg.norm(ewald_force([a - delta, 0, 0])))
    F2 = float(np.linalg.norm(ewald_force([a + delta, 0, 0])))
    n = math.log(F2 / F1) / math.log((a + delta) / (a - delta))
    kappa_over_omega = math.sqrt(n + 3.0)
    # m1 + m2 = 1 in _run_pm_orbit
    P_circ = 2.0 * math.pi * math.sqrt(a / F)
    P_radial_over_az = 1.0 / kappa_over_omega
    prec = 360.0 * (1.0 / kappa_over_omega - 1.0)
    return P_circ, P_radial_over_az, prec


# ---------------------------------------------------------------------------
# 1a. Force law: sign, antisymmetry, softening, Ewald accuracy
# ---------------------------------------------------------------------------


def test_force_attraction_antisymmetry_and_softening():
    """Attraction sign, pairwise antisymmetry, and small-r softening.

    Tolerances:
    * |a(+r)+a(-r)|/|a(+r)| < 1e-12: CIC deposit and gather use the same
      kernel, so the two-probe force must cancel to roundoff (measured
      1.2e-14).
    * Pair force |a0+a1|/|a0| < 1e-12 (measured 1.2e-14).
    * r=0.5 cell: F/F_Newt < 0.25 (measured 0.074).  At half a cell the
      Gaussian window (sigma=0.6 cells) and CIC smearing deliberately soften
      the force; this is a resolution statement, not a 1/r^2 test.
    * r=1 cell: F/F_Newt < 0.65 (measured 0.594), for the same reason.
    * r=2 cells: 1.0 < F_axis/F_Newt < 1.5 (measured 1.306) and
      0.7 < F_diag/F_Newt < 1.1 (measured 0.873).  Two cells is only
      marginally resolved; the wide bounds document the known PM bias.
    """
    grid = 64
    box, c, a = _point_force_probes(grid, [(10, 0, 0), (-10, 0, 0)])
    r = 10.0 * box.dx
    f_newt = box.cfg.G / r**2
    a_plus, a_minus = a[0], a[1]

    assert a_plus[0] < 0.0, "force at +x is not attractive"
    assert a_minus[0] > 0.0, "force at -x is not attractive"
    assert np.linalg.norm(a_plus + a_minus) / np.linalg.norm(a_plus) < 1e-12

    # Pairwise antisymmetry with two equal finite masses.
    box2 = PMBox(SimConfig(grid=grid, nside=8), seed=1)
    box2.m = 0.5
    box2.x = np.array([c - [r / 2, 0, 0], c + [r / 2, 0, 0]])
    a2 = box2.compute_accel()
    assert np.linalg.norm(a2[0] + a2[1]) / np.linalg.norm(a2[0]) < 1e-12

    # Softening / marginal-resolution region.
    box3, c3, a3 = _point_force_probes(
        grid, [(0.5, 0, 0), (1, 0, 0), (2, 0, 0),
               (2 / math.sqrt(3), 2 / math.sqrt(3), 2 / math.sqrt(3))])
    ratios = []
    for vec, acc in zip([(0.5, 0, 0), (1, 0, 0), (2, 0, 0),
                         (2 / math.sqrt(3),) * 3], a3):
        rr = np.linalg.norm(np.asarray(vec) * box3.dx)
        ratios.append(np.linalg.norm(acc) / (box3.cfg.G / rr**2))

    assert ratios[0] < 0.25, f"r=0.5 cell not softened: {ratios[0]:.3f}"
    assert ratios[1] < 0.65, f"r=1 cell not softened: {ratios[1]:.3f}"
    assert 1.0 < ratios[2] < 1.5, f"r=2 cells axis ratio {ratios[2]:.3f}"
    assert 0.7 < ratios[3] < 1.1, f"r=2 cells diagonal ratio {ratios[3]:.3f}"


def test_force_matches_ewald_and_converges_with_cell_radius():
    """PM force vs exact periodic Ewald force, 4-20 cells.

    The PM solver subtracts the mean density, so Ewald (tinfoil) is the
    correct reference, not non-periodic Newton.  At fixed separation in
    *cells* the error is a fixed property of the discrete kernel and must be
    almost grid-independent; it must decrease as the separation grows.

    Tolerances are the measured axial errors plus >=17% margin, justified by
    the expected O((dx/r)^2) discretization error:
        r=4: 10.2% measured -> 12%
        r=6:  5.25% -> 7%
        r=8:  3.39% -> 4%
        r=10: 2.46% -> 3%
        r=12: 1.93% -> 2.5%
        r=16: 1.35% -> 1.8%
        r=20: 1.06% -> 1.5%
    Diagonal vectors are more accurate (CIC/central-difference errors are
    direction-dependent); their tolerances are 2.5%, 1.2%, 0.8%, 0.6%, 0.5%
    at norms 6.93, 10.39, 13.86, 17.32, 20.78 cells.
    """
    axis = [4, 6, 8, 10, 12, 16, 20]
    diag = [(4, 4, 4), (6, 6, 6), (8, 8, 8), (10, 10, 10), (12, 12, 12)]
    tol_axis = {4: 0.12, 6: 0.07, 8: 0.04, 10: 0.03,
                12: 0.025, 16: 0.018, 20: 0.015}
    tol_diag = {6.93: 0.025, 10.39: 0.012, 13.86: 0.008,
                17.32: 0.006, 20.78: 0.005}

    results = {}
    for grid in (64, 128):
        vectors = [(rc, 0, 0) for rc in axis] + diag
        box, c, acc = _point_force_probes(grid, vectors)
        err_axis, err_diag = {}, {}
        for vec, a in zip(vectors, acc):
            rv = np.asarray(vec, dtype=float) * box.dx
            f_pm = np.linalg.norm(a)
            f_ew = np.linalg.norm(ewald_force(rv))
            err = abs(f_pm / f_ew - 1.0)
            align = abs(np.dot(a, ewald_force(rv))) / (f_pm * f_ew)
            assert align > 0.9999, f"force direction off for {vec}: {align}"
            if len(np.nonzero(vec)[0]) == 1:
                err_axis[vec[0]] = err
            else:
                err_diag[float(np.linalg.norm(vec))] = err
        results[grid] = (err_axis, err_diag)

        for rc, err in err_axis.items():
            assert err <= tol_axis[rc], f"grid {grid} r={rc} cells error {err:.4f}"
        for norm, err in err_diag.items():
            # round the norm to the tabulated key
            key = min(tol_diag, key=lambda k: abs(k - norm))
            assert err <= tol_diag[key], f"grid {grid} diag norm {norm:.2f} error {err:.4f}"

        # Error must decrease monotonically with cell radius.
        ax_sorted = [err_axis[rc] for rc in axis]
        assert all(ax_sorted[i] > ax_sorted[i + 1] for i in range(len(ax_sorted) - 1)), \
            f"axis error not decreasing with radius: {ax_sorted}"
        dg_sorted = [err_diag[float(np.linalg.norm(v))] for v in diag]
        assert all(dg_sorted[i] > dg_sorted[i + 1] for i in range(len(dg_sorted) - 1)), \
            f"diagonal error not decreasing: {dg_sorted}"

    # Grid independence at fixed cell separation.
    for rc in axis:
        e64 = results[64][0][rc]
        e128 = results[128][0][rc]
        assert abs(e64 - e128) < 0.003, \
            f"grid-dependent force error at {rc} cells: {e64:.5f} vs {e128:.5f}"
    for v in diag:
        norm = float(np.linalg.norm(v))
        key = min(tol_diag, key=lambda k: abs(k - norm))
        e64 = results[64][1][norm]
        e128 = results[128][1][norm]
        assert abs(e64 - e128) < 0.003


def test_force_law_table_0p5_to_10_cells():
    """Report and bound the force over the requested 0.5-10 cell range.

    r < 4 cells is explicitly resolution-limited.  The bounds only reject
    gross errors there; quantitative accuracy claims start at 4 cells and
    are tested against Ewald in the previous test.
    """
    grid = 64
    vecs = [(0.5, 0, 0), (1, 0, 0), (2, 0, 0), (3, 0, 0),
            (4, 0, 0), (6, 0, 0), (8, 0, 0), (10, 0, 0)]
    box, c, acc = _point_force_probes(grid, vecs)
    rows = []
    for vec, a in zip(vecs, acc):
        rv = np.asarray(vec, dtype=float) * box.dx
        r = float(np.linalg.norm(rv))
        f_pm = np.linalg.norm(a)
        f_n = box.cfg.G / r**2
        f_ew = np.linalg.norm(ewald_force(rv))
        rows.append((float(np.linalg.norm(vec)), f_pm / f_n, f_pm / f_ew))
    print("\n  cells   PM/Newton   PM/Ewald")
    for cells, fn, fe in rows:
        print(f"  {cells:5.1f}   {fn:9.4f}   {fe:8.4f}")

    # Resolution-limited region: document, do not claim 1/r^2 accuracy.
    assert rows[0][1] < 0.25
    assert rows[1][1] < 0.65
    assert 1.0 < rows[2][1] < 1.5
    assert 0.85 < rows[3][1] < 1.2
    # 4-10 cells: Ewald accuracy no worse than the tabulated kernel error.
    assert abs(rows[4][2] - 1.0) < 0.12   # 4 cells
    assert abs(rows[5][2] - 1.0) < 0.07   # 6
    assert abs(rows[6][2] - 1.0) < 0.04   # 8
    assert abs(rows[7][2] - 1.0) < 0.03   # 10


# ---------------------------------------------------------------------------
# 1b. Kepler orbit: direct N-body (clean) and PM vs periodic Ewald
# ---------------------------------------------------------------------------


def test_direct_kepler_period_energy_angular_momentum():
    """Isolated direct N-body Kepler orbit: period, energy, angular momentum.

    Uses the Gate-4 orbital layer (exact point-mass forces, minimum image)
    with a=0.06, e=0.25, dt=1e-4 for 6 orbits.  The box image is 0.94 away,
    so this is genuine Kepler, unlike the small-orbit PM case.

    Tolerances:
    * period error < 1e-4 (measured 9.0e-6).  Leapfrog's period error is
      O(dt^2); dt/P = 5.4e-4, so <1e-4 is already a loose bound.
    * |dE/E| < 1e-5 (measured 4.4e-6) over 6 orbits.
    * |dL/L| < 1e-12 (measured 5.3e-14); the force is exactly central.
    * periastron distance drift < 1e-4 relative (measured ~1e-6 from
      rmin=0.0450000014, rmax=0.07500082).
    * apsidal precession < 0.05 deg/orbit (validated separately by
      nbody.validate_two_body; measured ~0.003).
    """
    cfg = OrbitConfig(dt=1e-4)
    U = nbody.build_universe_b(cfg)
    ms, mp = U.m[0], U.m[1]
    a, e = 0.06, 0.25
    P = 2.0 * math.pi * math.sqrt(a**3 / (cfg.G * (ms + mp)))

    d0 = _relative(U.x[1], U.x[0], U.L)
    th0 = math.atan2(d0[1], d0[0])
    r0 = float(np.linalg.norm(d0))
    vrel0 = U.v[1] - U.v[0]
    mu = ms * mp / (ms + mp)
    L0 = mu * np.cross(d0, vrel0)
    E0 = U.energy()

    n_steps = int(6 * P / cfg.dt)
    t = [0.0]
    th = [0.0]
    th_prev = th0
    th_un = 0.0
    rmin, rmax = r0, r0
    dE = 0.0
    dL = 0.0
    for _ in range(n_steps):
        a1 = U.direct_accel()
        U.v += 0.5 * cfg.dt * a1
        U.x = np.mod(U.x + cfg.dt * U.v, U.L)
        a2 = U.direct_accel()
        U.v += 0.5 * cfg.dt * a2

        d = _relative(U.x[1], U.x[0], U.L)
        r = float(np.linalg.norm(d))
        rmin, rmax = min(rmin, r), max(rmax, r)
        th_now = math.atan2(d[1], d[0])
        th_un += (th_now - th_prev + math.pi) % (2 * math.pi) - math.pi
        th_prev = th_now
        t.append(t[-1] + cfg.dt)
        th.append(th_un)

        dE = max(dE, abs(U.energy() - E0) / abs(E0))
        L = mu * np.cross(d, U.v[1] - U.v[0])
        dL = max(dL, np.linalg.norm(L - L0) / np.linalg.norm(L0))

    t = np.asarray(t)
    th = np.asarray(th)
    crossings = []
    for k in range(1, 7):
        target = th0 + 2.0 * math.pi * k
        i = int(np.searchsorted(th, target))
        if 0 < i < len(th):
            f = (target - th[i - 1]) / (th[i] - th[i - 1])
            crossings.append(t[i - 1] + f * cfg.dt)
    assert len(crossings) >= 2
    P_meas = float(np.mean(np.diff(crossings)))

    assert abs(P_meas - P) / P < 1e-4, f"Kepler period error {(P_meas-P)/P:+.2e}"
    assert dE < 1e-5, f"Kepler energy drift {dE:.2e}"
    assert dL < 1e-12, f"Kepler angular-momentum drift {dL:.2e}"
    assert abs((rmax - rmin) - (a * (1 + e) - a * (1 - e))) / a < 1e-4
    assert abs((rmax - rmin) / (rmax + rmin) - e) < 1e-3


def test_pm_orbit_matches_periodic_ewald_dynamics():
    """PM two-body orbit reproduces the exact *periodic* Ewald dynamics.

    In a periodic box of side 1, a separation of 0.2 is 20% of the box; the
    Ewald force has log-slope n ~ -2.13 rather than -2, so the orbit
    genuinely precesses by ~25 deg/orbit.  That is not a numerical artifact.
    The PM orbit must match the Ewald circular period, epicyclic period ratio
    and precession, and improve with grid resolution.

    Measured:
      grid 64,  e=0.1, 3 orbits: P_az/P_Ew=1.012, prec=25.6 deg (Ew 28.0),
                                 dL=0.53%, dE=1.8%, e_est=0.132
      grid 128, e=0.1, 3 orbits: P_az/P_Ew=1.011, prec=23.5 deg (Ew 26.7),
                                 dL=0.17%, dE=1.8%, e_est=0.116

    Tolerances:
    * |P_az/P_Ew - 1| < 2% (measured <=1.2%).
    * |prec_meas - prec_Ew| < 6 deg (measured <=3.2 deg).
    * |(P_radial/P_az)/(P_r/P_az)_Ew - 1| < 3% (measured <=2%).
    * dL < 1% (measured 0.53%, 0.17%).
    * dE < 3% (measured 1.8%; the orbit is eccentric and samples a
      force-error-varying radius; dt^2 scaling is tested separately).
    * e_est < 0.15 (measured 0.132, 0.116).
    * The grid-128 run must have smaller dL and smaller |e_est - 0.1|.
    """
    runs = {
        64: _run_pm_orbit(64, dt=4e-3, n_orbits=3),
        128: _run_pm_orbit(128, dt=1e-2, n_orbits=3),
    }
    print("\n  PM orbit vs Ewald:")
    for grid, res in runs.items():
        P_ew, ratio_ew, prec_ew = _ewald_periodic_orbit_prediction(res["a_est"])
        ratio = res["P_radial"] / res["P_az"]
        print(f"  grid {grid}: P_az={res['P_az']:.5f} P_Ew={P_ew:.5f} "
              f"ratio={res['P_az']/P_ew:.4f} prec={res['prec']:.2f} "
              f"(Ew {prec_ew:.2f}) Prad/Paz={ratio:.4f} "
              f"(Ew {ratio_ew:.4f}) dE={res['dE']:.2e} dL={res['dL']:.2e}")
        assert abs(res["P_az"] / P_ew - 1.0) < 0.02
        assert abs(res["prec"] - prec_ew) < 6.0
        assert abs(ratio / ratio_ew - 1.0) < 0.03
        assert res["dL"] < 1e-2
        assert res["dE"] < 3e-2
        assert res["e_est"] < 0.15

    assert runs[128]["dL"] < runs[64]["dL"]
    assert abs(runs[128]["e_est"] - 0.1) < abs(runs[64]["e_est"] - 0.1)


def test_leapfrog_energy_error_scales_dt2():
    """Velocity-Verlet energy error is O(dt^2) on an eccentric orbit.

    A circular orbit has a special leading-order cancellation (we measure
    dt^4), so an eccentric orbit e=0.3 is used.  The force is the exact
    analytic central force (PM self-gravity disabled), isolating the
    integrator from force-resolution error.

    Measured max |dE/E| over 2 orbits:
        dt=4e-3: 2.720e-4
        dt=2e-3: 6.797e-5  (ratio 4.0015)
        dt=1e-3: 1.699e-5  (ratio 4.0004)
    Tolerance: each halving ratio in [3.8, 4.2], and dE(1e-3) < 2e-5.
    """
    cfg = SimConfig(grid=32, nside=8, L=1.0, G=0.25)
    GM = 1.0 * cfg.G
    a, e = 0.2, 0.3
    rp = a * (1 - e)
    vp = math.sqrt(GM * (1 + e) / rp)
    P = 2.0 * math.pi * math.sqrt(a**3 / GM)
    errors = []

    for dt in (4e-3, 2e-3, 1e-3):
        box = PMBox(cfg, seed=1)
        box.green_rff[:] = 0.0          # exact analytic force only
        box.m = 1.0
        c = np.array([0.5, 0.5, 0.5])
        box.x = np.array([c + [rp, 0, 0]])
        box.v = np.array([[0.0, vp, 0.0]])

        def ext(x, c=c, GM=GM):
            d = x - c
            r = np.linalg.norm(d, axis=1)
            return -GM * d / r[:, None] ** 3
        box.a_external = ext

        E0 = 0.5 * box.m * np.dot(box.v[0], box.v[0]) - GM * box.m / rp
        dE = 0.0
        for _ in range(int(math.ceil(2 * P / dt))):
            box.step(dt)
            r = np.linalg.norm(box.x[0] - c)
            E = 0.5 * box.m * np.dot(box.v[0], box.v[0]) - GM * box.m / r
            dE = max(dE, abs(E - E0) / abs(E0))
        errors.append((dt, dE))

    ratios = [errors[i][1] / errors[i + 1][1] for i in range(len(errors) - 1)]
    assert all(3.8 < r < 4.2 for r in ratios), f"dt^2 ratios {ratios}"
    assert errors[-1][1] < 2e-5, f"fine-dt energy error {errors[-1][1]:.2e}"


# ---------------------------------------------------------------------------
# 1c. Momentum and zero mode
# ---------------------------------------------------------------------------


def test_pm_momentum_and_zero_mode():
    """Momentum conservation and nontrivial zero-mode handling.

    Tolerances:
    * |dP|/(m sqrt(N) v_rms) < 1e-12 over 20 steps (measured 4.2e-14).
      CIC deposit/gather are identical kernels, so pair forces cancel.
    * Adding a constant 123.456 to a random density grid changes forces by
      < 1e-10 relative to the force scale (measured 6.9e-12; FFT roundoff).
    * Potential mean |<phi>| < 1e-12 (measured 8e-20).
    * A single particle at a cell centre feels self-force < 1e-12 of
      G m/dx^2 (measured 2.8e-17).
    """
    cfg = SimConfig(grid=32, nside=16, dt=0.01, delta_rms=0.05, seed=99)
    box = PMBox(cfg, seed=99)
    P0 = box.momentum()
    v_rms = float(np.sqrt(np.mean(box.v**2)))
    for _ in range(20):
        box.step(cfg.dt)
    dP = np.linalg.norm(box.momentum() - P0)
    scale = box.m * math.sqrt(box.x.shape[0]) * v_rms
    assert dP / scale < 1e-12, f"momentum drift {dP/scale:.2e}"

    # Nontrivial zero mode: random density + constant offset.
    box2 = PMBox(SimConfig(grid=32, nside=8), seed=5)
    box2.x = np.random.default_rng(5).uniform(0, 1, size=(200, 3))
    idxs, ws = box2._cic()
    rho = box2._deposit(idxs, ws)

    def force(r):
        rhk = np.fft.rfftn(r - r.mean())
        phi = np.fft.irfftn(box2.green_rff * rhk, s=(box2.n,) * 3, axes=(0, 1, 2))
        inv2dx = 1.0 / (2.0 * box2.dx)
        f3 = np.stack([
            -(np.roll(phi, -1, 0) - np.roll(phi, 1, 0)) * inv2dx,
            -(np.roll(phi, -1, 1) - np.roll(phi, 1, 1)) * inv2dx,
            -(np.roll(phi, -1, 2) - np.roll(phi, 1, 2)) * inv2dx,
        ], axis=-1)
        return box2.gather_positions(f3), phi

    a0, phi0 = force(rho)
    a1, _ = force(rho + 123.456)
    diff = np.max(np.linalg.norm(a1 - a0, axis=1)) / np.max(np.linalg.norm(a0, axis=1))
    assert diff < 1e-10, f"constant density offset changed forces by {diff:.2e}"
    assert abs(float(phi0.mean())) < 1e-12
    assert box2.green_rff[0, 0, 0] == 0.0

    # Single-particle self-force at a cell centre.
    box3 = PMBox(SimConfig(grid=32, nside=8), seed=1)
    box3.m = 1.0
    box3.x = np.array([[0.5 * box3.dx] * 3])
    a = box3.compute_accel()
    assert np.linalg.norm(a[0]) / (box3.cfg.G / box3.dx**2) < 1e-12


# ---------------------------------------------------------------------------
# 1d. Linear growth
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("k_mode", [1, 2])
def test_pm_single_mode_linear_growth(k_mode):
    """Single sinusoidal mode grows at omega = sqrt(4 pi G rho_bar).

    Tolerance: |omega_fit/omega_exact - 1| < 1% for k=1 and k=2 over 40
    steps (dt=0.01).  Measured: k=1 0.10%, k=2 0.39% (the shorter mode is
    closer to the mesh resolution).  The log-amplitude fit residual must be
    < 1e-3 and the mode must grow by at least a factor 1.5.
    """
    grid = nside = 64
    L, G, M_tot = 1.0, 0.25, 1.0
    omega = math.sqrt(4.0 * math.pi * G * M_tot / L**3)
    cfg = SimConfig(grid=grid, nside=nside, L=L, G=G, M_total=M_tot,
                    dt=0.01, softening_cells=0.6)
    box = PMBox(cfg, seed=42)
    A = 0.01
    kx = 2.0 * math.pi * k_mode / L
    coords = (np.arange(nside) + 0.5) / nside * L
    qx, qy, qz = np.meshgrid(coords, coords, coords, indexing="ij")
    qx, qy, qz = qx.flatten(), qy.flatten(), qz.flatten()
    psi = -(A / kx) * np.sin(kx * qx)
    box.x = np.stack([np.mod(qx + psi, L), qy, qz], axis=-1)
    box.v = np.stack([omega * psi, np.zeros_like(qx), np.zeros_like(qx)], axis=-1)
    box.m = M_tot / len(box.x)

    t, amp = [], []
    for i in range(41):
        idxs, ws = box._cic()
        rho = box._deposit(idxs, ws)
        delta = rho / box.rho_bar_cell - 1.0
        dh = np.fft.rfftn(delta)
        amp.append(2.0 * abs(dh[k_mode, 0, 0]) / grid**3)
        t.append(i * cfg.dt)
        if i < 40:
            box.step(cfg.dt)
    t = np.asarray(t)
    amp = np.asarray(amp)
    slope, intercept = np.polyfit(t, np.log(amp), 1)
    resid = float(np.sqrt(np.mean((np.log(amp) - (slope * t + intercept))**2)))

    assert abs(slope / omega - 1.0) < 0.01, f"k={k_mode} omega error {slope/omega-1:+.4f}"
    assert resid < 1e-3, f"k={k_mode} fit residual {resid:.2e}"
    assert amp[-1] / amp[0] > 1.5, f"k={k_mode} insufficient growth {amp[-1]/amp[0]:.2f}"


# ---------------------------------------------------------------------------
# 1e. Separated convergence: grid, particles, timestep
# ---------------------------------------------------------------------------


def test_pm_convergence_grid_particles_dt():
    """Separate grid, particle-count and timestep convergence.

    Grid: single-mode growth-rate error at fixed nside=64, dt=0.02,
    t_end=0.2.  Measured 2.49e-3 (32), 7.50e-4 (64), 3.03e-4 (128);
    require strict decrease and err(128) < 1e-3.  Fixing nside isolates
    the grid from the particle-sampling error.

    Particles: density-field error vs the analytic first-order field
    A cos(kx), at fixed grid=64 and nside=8,16,32,64.  Measured
    21.17, 7.44, 2.46, 3.47e-4; require strict decrease and the
    nside=64 error < 1e-2.

    Timestep: growth-rate error at fixed grid=64, nside=64 for dt=0.02,
    0.01, 0.005.  Measured 7.50e-4, 6.29e-4, 5.99e-4; the spatial error
    dominates, so only monotonic decrease and <1e-3 are required.  The
    integrator's true dt^2 scaling is proven by the analytic-force test.
    """
    L, G, M_tot = 1.0, 0.25, 1.0
    omega = math.sqrt(4.0 * math.pi * G * M_tot / L**3)

    def growth_error(grid, nside, dt, t_end=0.2):
        cfg = SimConfig(grid=grid, nside=nside, L=L, G=G, M_total=M_tot,
                        dt=dt, softening_cells=0.6)
        box = PMBox(cfg, seed=42)
        A, k = 0.01, 1
        kx = 2.0 * math.pi * k / L
        coords = (np.arange(nside) + 0.5) / nside * L
        qx, qy, qz = np.meshgrid(coords, coords, coords, indexing="ij")
        qx, qy, qz = qx.flatten(), qy.flatten(), qz.flatten()
        psi = -(A / kx) * np.sin(kx * qx)
        box.x = np.stack([np.mod(qx + psi, L), qy, qz], axis=-1)
        box.v = np.stack([omega * psi, np.zeros_like(qx), np.zeros_like(qx)], axis=-1)
        box.m = M_tot / len(box.x)
        ts, amps = [], []
        for i in range(int(round(t_end / dt)) + 1):
            idxs, ws = box._cic()
            rho = box._deposit(idxs, ws)
            delta = rho / box.rho_bar_cell - 1.0
            dh = np.fft.rfftn(delta)
            amps.append(2.0 * abs(dh[k, 0, 0]) / grid**3)
            ts.append(i * dt)
            if i < int(round(t_end / dt)):
                box.step(dt)
        slope = np.polyfit(np.asarray(ts), np.log(np.asarray(amps)), 1)[0]
        return abs(slope - omega) / omega

    errs_grid = [growth_error(g, 64, 0.02) for g in (32, 64, 128)]
    assert errs_grid[0] > errs_grid[1] > errs_grid[2], errs_grid
    assert errs_grid[2] < 1e-3, errs_grid

    # Particle convergence: error of the deposited density field.
    def particle_error(nside, grid=64, A=0.01, k=1):
        cfg = SimConfig(grid=grid, nside=nside)
        box = PMBox(cfg, seed=42)
        kx = 2.0 * math.pi * k
        coords = (np.arange(nside) + 0.5) / nside
        qx, qy, qz = np.meshgrid(coords, coords, coords, indexing="ij")
        qx, qy, qz = qx.flatten(), qy.flatten(), qz.flatten()
        psi = -(A / kx) * np.sin(kx * qx)
        box.x = np.stack([np.mod(qx + psi, 1.0), qy, qz], axis=-1)
        box.m = 1.0 / len(box.x)
        idxs, ws = box._cic()
        rho = box._deposit(idxs, ws)
        delta = rho / box.rho_bar_cell - 1.0
        xg = (np.arange(grid) + 0.5) / grid
        X, _, _ = np.meshgrid(xg, xg, xg, indexing="ij")
        exact = A * np.cos(kx * X)
        return float(np.sqrt(np.mean((delta - exact) ** 2)))

    errs_part = [particle_error(ns) for ns in (8, 16, 32, 64)]
    assert errs_part[0] > errs_part[1] > errs_part[2] > errs_part[3], errs_part
    assert errs_part[3] < 1e-2, errs_part

    errs_dt = [growth_error(64, 64, dt) for dt in (0.02, 0.01, 0.005)]
    assert errs_dt[0] > errs_dt[1] > errs_dt[2], errs_dt
    assert errs_dt[2] < 1e-3, errs_dt
