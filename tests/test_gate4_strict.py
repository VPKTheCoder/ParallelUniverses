"""Gate 4 strict validation: the orbital layer.

Two universes, A = star + 2 planets and B = star + 1 planet, are integrated in
lockstep.  The *only* thing Gate 4 claims is how B's internal relative orbit
responds to the bulk coupling to A; it makes no statement about the reality of
parallel universes.

Why the exact kernel, not the CIC mesh
--------------------------------------
The demo/film path deposits the handful of masses on a coarse CIC grid.  That
grid does not resolve the differential (tidal) force across a 0.06 orbit.
Measured against the exact periodic image sum at t=0 (probe_gate4_force.py),
the differential force (exact magnitude 0.17180) has absolute / relative error

    grid  8   5.26e-2 / 30.6%
    grid 16   1.40e-2 /  8.2%
    grid 32   2.86e-3 /  1.7%
    grid 64   9.09e-4 /  0.55%

so an orbital validation on the mesh would be measuring the deposit, not the
model.  `pairbulk.PairBulk` is the same screened 5D Green function used by
`bulk.BulkSolver`, evaluated exactly for a few point masses by summing periodic
images, with the force taken from the derivative of the same cubic-spline
potential.  Test 13 below is the negative control that keeps this honest.

Measurement provenance (frozen before this suite was written)
-------------------------------------------------------------
    probe_gate4_precession.py  integer vs interpolated apsides, dt scaling
    probe_gate4_force.py       mesh vs exact differential force
    probe_gate4.py             old common-mode metric vs relative orbit
    probe_gate4b.py            mesh-grid convergence (negative result)
    probe_gate4_exact.py       exact-kernel prototype
    probe_gate4_final.py       final numbers at dt=1e-4, 3.5 B-periods

The legacy `tests/test_gate4_orbital.py` is superseded and removed.  Its
linearity test used max|xB - xB_iso|, which is the *common-mode* displacement
of B's whole system (dominated by A's star monopole), not the orbit: 13x larger
than the relative-orbit signal at gamma=1.  Its energy test used
`driv_demo.tot_E`, which omits the cross-brane term U_cross, so it could not
detect a coupling error at all.
"""

from __future__ import annotations

import math

import numpy as np
import pytest

from config import OrbitConfig
from pairbulk import PairBulk
from bulk import BulkSolver
import nbody


# analytic periodic image sum, Gate 3 convergence table (N<=7):
F_EWALD = 1.207078510419       # |force| on unit mass at r=0.25 from unit mass
U_EWALD = -0.358230577198      # mutual energy of the same pair

DT = 1e-4
A_ORBIT = 0.06
E_ORBIT = 0.25
M_PLANET_B = 2e-4
MU = 0.25 * (1.0 + M_PLANET_B)

# early-time window: 0.25 of B's period
EARLY_FRAC = 0.25


def _minimg(d, L=1.0):
    return d - L * np.round(d / L)


def _elements(d, v, mu):
    r = np.linalg.norm(d, axis=1)
    vsq = np.sum(v * v, axis=1)
    eps = 0.5 * vsq - mu / r
    a = -mu / (2.0 * eps)
    h = np.cross(d, v)
    h2 = np.sum(h * h, axis=1)
    e = np.sqrt(np.maximum(1.0 + 2.0 * eps * h2 / mu ** 2, 0.0))
    return a, e


def _period(dt=DT, a=A_ORBIT):
    cfg = OrbitConfig(dt=dt)
    return 2.0 * math.pi * math.sqrt(a ** 3 / (cfg.G * (cfg.mass_star + M_PLANET_B)))


def _fit(x, y):
    coef = np.polyfit(x, y, 1)
    pred = np.polyval(coef, x)
    ss_res = float(np.sum((y - pred) ** 2))
    ss_tot = float(np.sum((y - np.mean(y)) ** 2))
    return coef, 1.0 - ss_res / ss_tot


def _run(pb, gamma, t_orbits, *, dt=DT):
    """Integrate the coupled pair for `t_orbits` B-periods with the exact kernel.

    Returns trajectories plus the diagnostics used by the tests.  No energy is
    computed here; the energy test does that separately on its own snapshots.
    """
    cfg = OrbitConfig(dt=dt)
    UA = nbody.build_universe_a(cfg)
    UB = nbody.build_universe_b(cfg)
    P = _period(dt)
    n_steps = int(t_orbits * P / dt)
    res = nbody.run_pair_exact(UA, UB, pb, cfg, n_steps=n_steps,
                               snap_every=1, control_B=True, gamma=gamma)

    xB, xBi = res["xB"], res["xB_iso"]
    d_c = _minimg(xB[:, 1, :] - xB[:, 0, :])
    d_i = _minimg(xBi[:, 1, :] - xBi[:, 0, :])
    dd = _minimg(d_c - d_i)
    disp = _minimg(xB - xBi)
    com = disp.mean(axis=1)

    # isolated velocities are finite-differenced from the stored trajectory;
    # the coupled ones come from the integrator but are not needed for the
    # secular element comparison (same estimator on both sides is what matters)
    v_c = np.gradient(d_c, dt, axis=0)
    v_i = np.gradient(d_i, dt, axis=0)
    a_c, e_c = _elements(d_c, v_c, MU)
    a_i, e_i = _elements(d_i, v_i, MU)

    q = max(2, int(EARLY_FRAC * P / dt))
    return dict(
        gamma=gamma, dt=dt, t_orbits=t_orbits, n_steps=n_steps,
        P=P, xA=res["xA"], vA=res["vA"], xB=xB, vB=res["vB"],
        xBi=xBi, vBi=res["vB_iso"],
        d_c=d_c, d_i=d_i, dd=dd, box=disp, com=com,
        a_c=a_c, a_i=a_i, e_c=e_c, e_i=e_i,
        rel_early=float(np.abs(dd[:q]).max()),
        rel_max=float(np.abs(dd).max()),
        com_max=float(np.abs(com).max()),
        box_max=float(np.abs(disp).max()),
        da_early=float(np.abs(a_c[:q] - a_i[:q]).max()),
        de_early=float(np.abs(e_c[:q] - e_i[:q]).max()),
        da_max=float(np.abs(a_c - a_i).max()),
        de_max=float(np.abs(e_c - e_i).max()),
    )


def _precession(run):
    ser = nbody.periapsis_series(run["xB"][:, 1, :], run["xB"][:, 0, :],
                                 run["dt"], L=1.0)
    om, _ = nbody.precession_per_orbit(ser)
    return om, ser


# ---------------------------------------------------------------------------
# fixtures
# ---------------------------------------------------------------------------
@pytest.fixture(scope="module")
def pb():
    """The exact periodic screened-5D kernel (build ~5 s)."""
    return PairBulk(L=1.0, nimg=5)


@pytest.fixture(scope="module")
def early(pb):
    """Short coupled runs, just past the early window, gammas across 3 decades."""
    gammas = (0.05, 0.1, 0.25, 0.5, 1.0)
    return {g: _run(pb, g, 0.30) for g in gammas}


@pytest.fixture(scope="module")
def weak(pb):
    """Weak-coupling precession runs at 3.5 B-periods (three pericentres)."""
    gammas = (0.025, 0.05, 0.1)
    return {g: _run(pb, g, 3.5) for g in gammas}


@pytest.fixture(scope="module")
def strong(pb):
    """gamma=1, 3.5 periods: the strongly coupled orbit and common-mode control."""
    return _run(pb, 1.0, 3.5)


# ---------------------------------------------------------------------------
# 4.1 isolated closure
# ---------------------------------------------------------------------------
def test_isolated_two_body_closure():
    """Isolated B orbit over 3 periods: periastron drift < 1e-4, |prec| < 0.05 deg/orbit.

    The apsis angle is quadratically interpolated (`periapsis_series`): the
    nearest-sample angle is quantised at v_p/r_p*dt = 0.34 deg at dt=1e-4,
    which is 260x the real integrator precession and made the legacy test look
    like it failed.  Measured here: drift 3.96e-11, precession -1.29e-3
    deg/orbit (std 3.7e-6).  The stated design gate is the legacy 1e-4 / 0.05;
    the measured values are printed so a regression cannot hide behind it.
    """
    cfg = OrbitConfig(dt=DT)
    dr, om = nbody.validate_two_body(cfg, n_orbits=3,
                                     tol_dr=1e-4, tol_omega=0.05)
    assert dr < 1e-4, f"periastron drift {dr:.3e} >= 1e-4"
    assert abs(om) < 0.05, f"apsidal precession {om:+.5f} >= 0.05 deg/orbit"
    # measured values are far inside the design gate; assert the real scale too
    assert dr < 1e-8, f"drift regressed: {dr:.3e} (measured 3.96e-11)"
    assert abs(om) < 5e-3, f"precession regressed: {om:+.3e} (measured -1.29e-3)"
    print(f"  drift={dr:.3e} (<1e-4)  precession={om:+.6f} deg/orbit (<0.05)")


def test_isolated_precession_is_dt_squared():
    """Halving dt must quarter the integrator precession: ratios in [3.5,4.5].

    Velocity-Verlet is a second-order symplectic integrator, but a circular
    orbit hides that in the energy (the dt^4 cancellation noted in Gate 1).
    Precession is the clean dt^2 observable.  Measured: -5.13e-3, -1.29e-3,
    -3.2e-4 deg/orbit at dt=2e-4,1e-4,5e-5 (ratios 3.98, 4.03).
    """
    P = _period()
    vals = {}
    for dt in (2e-4, 1e-4, 5e-5):
        cfg = OrbitConfig(dt=dt)
        U = nbody.build_universe_b(cfg)
        n_steps = int(3.5 * P / dt)
        traj = np.zeros((n_steps, 3))
        for it in range(n_steps):
            a1 = U.direct_accel()
            U.v += 0.5 * dt * a1
            U.x = np.mod(U.x + dt * U.v, U.L)
            a2 = U.direct_accel()
            U.v += 0.5 * dt * a2
            d = U.x[1] - U.x[0]
            traj[it] = _minimg(d)
        ser = nbody.periapsis_series(traj, np.zeros_like(traj), dt)
        om, _ = nbody.precession_per_orbit(ser)
        vals[dt] = om
        print(f"  dt={dt:.0e} precession={om:+.3e} deg/orbit")
    ratios = [vals[2e-4] / vals[1e-4], vals[1e-4] / vals[5e-5]]
    assert all(3.5 < r < 4.5 for r in ratios), \
        f"dt^2 ratios {ratios} outside [3.5,4.5] (measured 3.98, 4.03)"
    assert abs(vals[5e-5]) < 1e-3, f"finest-dt precession {vals[5e-5]:.3e} too large"


# ---------------------------------------------------------------------------
# 4.2 null control
# ---------------------------------------------------------------------------
def test_gamma_zero_is_bitwise_null(pb):
    """gamma=0 must reproduce the isolated control exactly (<1e-15).

    The gamma=0 cross term is multiplied by zero, not skipped, so this also
    checks that the coupling path itself does not perturb B when disabled.
    """
    r = _run(pb, 0.0, 0.30)
    dev = float(np.abs(_minimg(r["xB"] - r["xBi"])).max())
    assert dev < 1e-15, f"gamma=0 deviated from isolated control: {dev:.3e}"
    print(f"  max |xB - xB_iso| = {dev:.1e} (<1e-15)")


# ---------------------------------------------------------------------------
# 4.3 the exact kernel is the analytic periodic Green function
# ---------------------------------------------------------------------------
def test_exact_kernel_matches_periodic_image_sum(pb):
    """At r=0.25: force relative error < 1e-6, energy < 1e-7 vs the N<=7 sum.

    Also checks Newton's third law and that the force is the gradient of the
    tabulated energy at a generic off-axis configuration.  The last check is
    why the force is a spline derivative of u, not a separately quadratured
    radial function: a 1e-5 force/energy mismatch random-walked the joint
    energy at a dt-independent 1.9e-3 before this was fixed.
    """
    xt = np.array([[0.25, 0.0, 0.0]])
    xs = np.zeros((1, 3))
    m = np.array([1.0])
    F = float(pb.force(xt, xs, m)[0, 0])
    U = float(pb.energy(xt, xs, m, np.array([1.0])))
    f_rel = abs(abs(F) - F_EWALD) / F_EWALD
    u_rel = abs(U - U_EWALD) / abs(U_EWALD)
    assert f_rel < 1e-6, f"force rel error {f_rel:.3e} >= 1e-6"
    assert u_rel < 1e-7, f"energy rel error {u_rel:.3e} >= 1e-7"
    print(f"  F rel={f_rel:.2e} (<1e-6)  U rel={u_rel:.2e} (<1e-7)")

    # Newton's third law at a generic configuration
    xt = np.array([[0.23, 0.11, 0.03]])
    xs = np.array([[0.05, 0.02, -0.04]])
    Ft = pb.force(xt, xs, m)[0]
    Fs = pb.force(xs, xt, m)[0]
    third = float(np.linalg.norm(Ft + Fs))
    assert third < 1e-12, f"Newton's third law violated by {third:.3e}"
    # force = -dU/dx, central difference h=1e-6
    for j in range(3):
        h = 1e-6
        xp, xm = xt.copy(), xt.copy()
        xp[0, j] += h
        xm[0, j] -= h
        grad = -(pb.energy(xp, xs, m, m) - pb.energy(xm, xs, m, m)) / (2 * h)
        rel = abs(grad - Ft[j]) / abs(Ft[j])
        assert rel < 1e-8, f"force/energy mismatch dim {j}: {rel:.3e}"
    print(f"  Newton sum={third:.1e} (<1e-12), gradient check <1e-8")


# ---------------------------------------------------------------------------
# 4.4 early relative orbit scales linearly with coupling
# ---------------------------------------------------------------------------
def test_early_relative_orbit_linear_in_gamma(early):
    """max|d_B(coupled) - d_B(isolated)| over 0.25 period: R^2>0.99999.

    d_B = x_planet - x_star, the internal orbit, not the box displacement.
    This is the measurable signature: at gamma=1 the peak early deviation is
    2.52e-4, i.e. 0.42% of the 0.06 orbit radius.  Measured R^2=0.99999998,
    intercept -1.88e-8 (0.0074% of the gamma=1 value).
    """
    gs = np.array(sorted(early))
    ys = np.array([early[g]["rel_early"] for g in gs])
    coef, r2 = _fit(gs, ys)
    rel_int = abs(coef[1]) / ys[-1]
    assert r2 > 0.99999, f"R^2={r2:.8f} <= 0.99999"
    assert rel_int < 1e-3, f"intercept {rel_int:.2e} of signal >= 1e-3"
    assert np.all(np.diff(ys) > 0), "response is not monotone in gamma"
    print(f"  R^2={r2:.8f} (>0.99999)  intercept/signal={rel_int:.2e} (<1e-3)")
    print("  y/gamma:", np.round(ys / gs, 6))


def test_early_orbital_elements_linear_in_gamma(early):
    """Early change of osculating a and e: linear, R^2>0.9999.

    a and e are phase-independent, so this is not just a phase shift.  The e
    channel is noisier because velocities are finite-differenced; measured
    R^2 0.99999693 and intercept 0.093% of the gamma=1 value.  Tolerances are
    set from those measurements: a: R^2>0.99999, intercept<1e-3; e: R^2>0.9999,
    intercept<2e-3.
    """
    gs = np.array(sorted(early))
    for key, r2_min, int_max in (("da_early", 0.99999, 1e-3),
                                 ("de_early", 0.9999, 2e-3)):
        ys = np.array([early[g][key] for g in gs])
        coef, r2 = _fit(gs, ys)
        rel_int = abs(coef[1]) / ys[-1]
        assert r2 > r2_min, f"{key}: R^2={r2:.8f} <= {r2_min}"
        assert rel_int < int_max, \
            f"{key}: intercept {rel_int:.2e} of signal >= {int_max}"
        print(f"  {key:9s} R^2={r2:.8f} intercept/signal={rel_int:.2e} "
              f"y/g={np.round(ys / gs, 6)}")


def test_common_mode_dominates_box_displacement(strong):
    """max|xB-xB_iso| is 10x the relative-orbit signal: the legacy metric was wrong.

    A's star monopole accelerates B's star and planet almost equally; the
    resulting common-mode box displacement is not an orbital signature.  At
    gamma=1, 3.5 periods, measured relative-orbit max 1.33e-2 and common-mode
    max 1.83e-1 (ratio 13.7).  The legacy test's R^2>0.999 on the box
    displacement was therefore measuring translation of B, not a changing
    orbit.
    """
    ratio = strong["com_max"] / strong["rel_max"]
    assert ratio > 10.0, \
        f"common-mode/relative = {ratio:.2f} <= 10; metric interpretation changed"
    print(f"  rel_max={strong['rel_max']:.3e}  com_max={strong['com_max']:.3e} "
          f"ratio={ratio:.1f} (>10)")


# ---------------------------------------------------------------------------
# 4.5 precession: linear only in the weak regime, then nonlinear (negative)
# ---------------------------------------------------------------------------
def test_weak_coupling_precession_is_linear(weak):
    """gamma=0.025,0.05,0.1: dprec linear, R^2>0.999, intercept <3% of signal.

    dprec is the coupled-minus-isolated apsidal precession over 3.5 periods
    (three pericentres).  Measured 0.02210, 0.04376, 0.08485 deg/orbit;
    slope 0.8345, intercept 0.001557 (1.8% of the gamma=0.1 value), R^2=0.99983.
    The 1.8% intercept is real curvature, not noise: y/gamma falls 0.884->0.849.
    """
    gs = np.array(sorted(weak))
    ys = np.zeros(len(gs))
    for i, g in enumerate(gs):
        om, ser = _precession(weak[g])
        iso, _ = _precession(_run_isolated_for(weak[g]))
        ys[i] = om - iso
    coef, r2 = _fit(gs, ys)
    rel_int = abs(coef[1]) / ys[-1]
    assert r2 > 0.999, f"R^2={r2:.6f} <= 0.999"
    assert rel_int < 0.03, f"intercept {rel_int:.3f} of signal >= 0.03"
    assert np.all(np.diff(ys) > 0), "precession shift is not monotone"
    print(f"  dprec={np.round(ys, 6)}  slope={coef[0]:.4f} "
          f"intercept={coef[1]:+.5f} R^2={r2:.6f} "
          f"intercept/signal={rel_int:.3f}")


def _run_isolated_for(run):
    """Return a run-shaped dict for the stored isolated control trajectory."""
    xBi, vBi = run["xBi"], run["vBi"]
    d_i = _minimg(xBi[:, 1, :] - xBi[:, 0, :])
    return dict(xB=xBi, xBi=xBi, dt=run["dt"], d_c=d_i, d_i=d_i)


def test_precession_is_nonlinear_beyond_weak_coupling(strong, weak):
    """At gamma=1 the precession is -3.96 deg/orbit, nowhere near linear.

    Extrapolating the weak-coupling fit (slope 0.8345, intercept 0.00156) to
    gamma=1 predicts +0.836 deg/orbit; the measured shift is -3.957, a sign
    flip and a factor 4.7 away.  This is reported as a negative result: the
    linear response is an early-time/weak-coupling statement only, and no
    attempt is made to fit the strong regime.
    """
    gs = np.array(sorted(weak))
    ys = np.array([_precession(weak[g])[0] - _precession(
        _run_isolated_for(weak[g]))[0] for g in gs])
    coef, _ = _fit(gs, ys)
    actual = _precession(strong)[0] - _precession(
        _run_isolated_for(strong))[0]
    predicted = float(np.polyval(coef, 1.0))
    dev = abs(actual - predicted)
    assert dev > 2.0, \
        f"strong-coupling precession {actual:+.3f} too close to linear " \
        f"prediction {predicted:+.3f} (deviation {dev:.3f} <= 2)"
    print(f"  gamma=1 dprec={actual:+.4f} deg/orbit, linear prediction "
          f"{predicted:+.4f}, deviation {dev:.4f} (>2) -> nonlinear")


# ---------------------------------------------------------------------------
# 4.6 joint energy including the cross term
# ---------------------------------------------------------------------------
def _energy_series(pb, gamma, t_orbits, dt):
    cfg = OrbitConfig(dt=dt)
    UA = nbody.build_universe_a(cfg)
    UB = nbody.build_universe_b(cfg)
    P = _period(dt)
    n_steps = int(t_orbits * P / dt)
    res = nbody.run_pair_exact(UA, UB, pb, cfg, n_steps=n_steps,
                               snap_every=1, control_B=True, gamma=gamma)
    UAe = nbody.build_universe_a(cfg)
    UBe = nbody.build_universe_b(cfg)
    idx = list(range(0, len(res["t"]), 20))
    if idx[-1] != len(res["t"]) - 1:
        idx.append(len(res["t"]) - 1)
    E, Ei = [], []
    for i in idx:
        UAe.x, UAe.v = res["xA"][i], res["vA"][i]
        UBe.x, UBe.v = res["xB"][i], res["vB"][i]
        ei = UAe.energy() + UBe.energy()
        Ei.append(ei)
        E.append(ei + gamma * pb.energy(res["xA"][i], res["xB"][i],
                                        UB.m, UA.m))
    E, Ei = np.asarray(E), np.asarray(Ei)
    scale = abs(E[0])
    return (float(np.max(np.abs(E - E[0])) / scale),
            float(np.max(np.abs(Ei - Ei[0])) / scale),
            float(pb.energy(res["xA"][0], res["xB"][0], UB.m, UA.m)),
            float(E[0]))


def test_joint_energy_is_dt_squared(pb):
    """gamma=1, 1.5 periods: dE(2e-4)/dE(1e-4) and dE(1e-4)/dE(5e-5) in [3.6,4.4].

    Measured 2.227e-7, 5.567e-8, 1.392e-8 (ratios 4.0003, 3.9988).  This is a
    real dt^2 because force and U_cross are the same spline.  The Gate-3 PM
    production energy is a *plateau*, not dt^2, because there the mesh force
    and the CIC energy are not one discrete object; that negative result is
    unchanged and is not claimed here.
    """
    vals = []
    for dt in (2e-4, 1e-4, 5e-5):
        dE, _, _, _ = _energy_series(pb, 1.0, 1.5, dt)
        vals.append(dE)
        print(f"  dt={dt:.0e} dE={dE:.3e}")
    ratios = [vals[0] / vals[1], vals[1] / vals[2]]
    assert all(3.6 < r < 4.4 for r in ratios), \
        f"dt^2 ratios {ratios} outside [3.6,4.4]"
    assert vals[1] < 1e-6, f"dE at dt=1e-4 = {vals[1]:.3e} >= 1e-6"
    print(f"  ratios={np.round(ratios, 4)} ([3.6,4.4])")


def test_joint_energy_requires_cross_term(pb):
    """Omitting U_cross inflates the drift by >1e4 at gamma=1.

    Measured: dE with cross 5.57e-8, without cross 0.26659, ratio 4.79e6;
    U_cross(0) = -0.2783098, E(0) = -0.2794132.  This is the quantitative
    reason the legacy `driv_demo.tot_E` test was vacuous: it could not see the
    coupling term it was supposed to validate.
    """
    dE, dE_no, Uc0, E0 = _energy_series(pb, 1.0, 1.5, 1e-4)
    ratio = dE_no / dE
    assert ratio > 1e4, f"without/with cross ratio {ratio:.1e} <= 1e4"
    assert -0.279 < Uc0 < -0.277, f"U_cross(0)={Uc0:.6f} outside [-0.279,-0.277]"
    print(f"  Uc0={Uc0:.7f}  E0={E0:.7f}")
    print(f"  dE with={dE:.3e}  without={dE_no:.3e}  ratio={ratio:.2e} (>1e4)")


# ---------------------------------------------------------------------------
# 4.7 negative control: the coarse mesh cannot support this validation
# ---------------------------------------------------------------------------
def test_coarse_mesh_differential_force_is_inadequate(pb):
    """CIC differential-force error at t=0: >20% at grid 8, >1% at grid 32.

    Compared with the exact kernel on the same positions.  Measured relative
    errors 30.6%, 8.2%, 1.7%, 0.55% at grids 8/16/32/64 (absolute 5.26e-2,
    1.40e-2, 2.86e-3, 9.09e-4 against a 0.1718 signal).  Errors must decrease
    monotonically; the grid-64 residual is still >0.2%, so no percent-level
    orbital claim can use the mesh.  This test exists so the exact kernel is a
    documented necessity, not a preference.
    """
    cfg = OrbitConfig(dt=DT)
    UA = nbody.build_universe_a(cfg)
    UB = nbody.build_universe_b(cfg)
    exact = pb.force(UB.x, UA.x, UA.m)
    exact_diff = exact[1] - exact[0]
    denom = float(np.linalg.norm(exact_diff))

    errs = []
    for grid in (8, 16, 32, 64):
        c = OrbitConfig(grid=grid, dt=DT)
        UA2 = nbody.build_universe_a(c)
        UB2 = nbody.build_universe_b(c)
        UA2.deposit()
        bulk = BulkSolver(grid, c.dx, 6, 0.3, 3.0, G=c.G, gamma=1.0,
                          pad_efolds=4.0)
        u = bulk.field(UA2.rho, "A", "B")
        a = UB2.gather_positions(bulk.accel_field(u))
        err = float(np.linalg.norm((a[1] - a[0]) - exact_diff)) / denom
        errs.append(err)
        print(f"  grid={grid:3d} differential-force rel error={err:.3e}")

    assert errs[0] > 0.2, f"grid-8 error {errs[0]:.3f} <= 0.2"
    assert errs[2] > 0.01, f"grid-32 error {errs[2]:.3f} <= 0.01"
    assert errs[3] > 2e-3, f"grid-64 error {errs[3]:.3e} <= 2e-3"
    assert all(errs[i] > errs[i + 1] for i in range(3)), \
        f"mesh error is not monotonically decreasing: {errs}"
    # the exact kernel is converged at the same configuration
    pb6 = PairBulk(L=1.0, nimg=6)
    exact6 = pb6.force(UB.x, UA.x, UA.m)
    rel = float(np.linalg.norm(exact6 - exact)) / denom
    assert rel < 1e-6, f"nimg=5 vs 6 kernel difference {rel:.2e} >= 1e-6"
    print(f"  exact kernel nimg=5 vs 6 rel diff={rel:.2e} (<1e-6)")


# ---------------------------------------------------------------------------
# 4.8 universe A sanity: its planets stay bound under gamma=1
# ---------------------------------------------------------------------------
def test_universe_a_planets_remain_bound(strong):
    """A's two planets remain bound (0.5a < r < 1.5a, e<0.9) over 3.5 B-periods.

    A is the source universe; if its own hierarchy fell apart the coupled
    source would not be the stated star+2-planets system.  At gamma=1 the
    cross acceleration is ~0.6% of the star's internal pull on the inner
    planet, so this is a loose sanity bound, not a precision claim.
    """
    xA = strong["xA"]
    for j, a0, mp in ((1, 0.045, 2e-4), (2, 0.095, 1e-4)):
        d = _minimg(xA[:, j, :] - xA[:, 0, :])
        r = np.linalg.norm(d, axis=1)
        v = np.gradient(d, strong["dt"], axis=0)
        a, e = _elements(d, v, 0.25 * (1.0 + mp))
        assert r.min() > 0.5 * a0, f"planet {j} fell inside 0.5a: {r.min():.3f}"
        assert r.max() < 1.5 * a0, f"planet {j} escaped past 1.5a: {r.max():.3f}"
        assert np.nanmax(e) < 0.9, f"planet {j} eccentricity {np.nanmax(e):.2f}"
        print(f"  A planet-{j}: r in [{r.min():.4f},{r.max():.4f}] a0={a0}, "
              f"e_max={np.nanmax(e):.3f}")
