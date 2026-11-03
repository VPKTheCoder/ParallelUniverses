"""Gate 2 strict validation: diagnosis and resolution of the lattice pattern.

The observed "grid-locked lattice" is an initial-condition artifact: the
Zel'dovich ICs start from a regular particle lattice, which has a strong
Bragg peak at k = nside (cycles per box).  With the correct attractive PM
kernel the lattice is erased by gravitational collapse.  With the original
pre-fix kernel (repulsive and smaller by a factor dx) the collapse does not
happen, so the initial lattice survives and can even dominate the final
field.  This file pins down that causal statement and the controls requested
for Gate 2:

  * exact pre-fix kernel: ``green_broken = -dx * green_correct``;
  * lattice peak and smoothed variance, fixed vs broken kernel;
  * P(k) measured with ``pm.power_spectrum`` (which is itself regression
    tested here: it previously binned against normalized FFT frequencies and
    returned only one non-empty bin);
  * seeds, perturbation amplitude, grid and particle count;
  * lattice vs density-relaxed glass ICs;
  * coupling off/on through the bulk (lattice peak must not respond to the
    low-pass bulk channel);
  * wall-clock runtime, logged but not used as a physics pass criterion.

Every tolerance below is stated with the measured value and a margin.  The
thresholds are deliberately coarse: the fixed/broken separation is many
orders of magnitude in the Bragg peak, so no fine tuning is needed.

Terminology
-----------
``bragg`` is the axis power at k = nside divided by the median power in a
shell of radius nside, excluding the three axes.  It is dimensionless and
large when a particle lattice is present.  ``svar`` is the variance of the
density contrast after a Gaussian smoothing of 4 grid cells; it suppresses
particle shot noise and measures the collapsed field.  Raw variance is also
reported because it is what the original diagnostic used, but at nside <
grid it is dominated by shot noise and is not by itself evidence for or
against the lattice.
"""

from __future__ import annotations

import math
import os
import time

import numpy as np
import pytest
from scipy.ndimage import gaussian_filter

from config import SimConfig, BulkConfig
from pm import PMBox, power_spectrum, make_delta_from_pos
from bulk import BulkSolver
import stage3


# ---------------------------------------------------------------------------
# Metrics and IC helpers
# ---------------------------------------------------------------------------


def _density(box: PMBox) -> np.ndarray:
    idxs, ws = box._cic()
    rho = box._deposit(idxs, ws)
    return rho / box.rho_bar_cell - 1.0


def _smoothed_var(delta: np.ndarray, sigma: float = 4.0) -> float:
    d = gaussian_filter(delta, sigma=sigma, mode="wrap")
    return float(np.mean(d ** 2))


def _bragg_ratio(delta: np.ndarray, nside: int):
    """Axis peak at the particle-lattice wavenumber / off-axis shell median."""
    n = delta.shape[0]
    dh = np.fft.fftn(delta)
    kp = min(int(nside), n // 2)
    f = np.fft.fftfreq(n) * n
    KX, KY, KZ = np.meshgrid(f, f, f, indexing="ij")
    km = np.sqrt(KX ** 2 + KY ** 2 + KZ ** 2)
    shell = (km > 0.7 * kp) & (km < 1.3 * kp)
    # Remove the three axis lines; the Bragg peak is on one of them.
    shell &= ~(((np.abs(KX) > 0.9 * kp) & (np.abs(KY) < 1) & (np.abs(KZ) < 1)) |
               ((np.abs(KY) > 0.9 * kp) & (np.abs(KX) < 1) & (np.abs(KZ) < 1)) |
               ((np.abs(KZ) > 0.9 * kp) & (np.abs(KX) < 1) & (np.abs(KY) < 1)))
    peak = float(abs(dh[kp, 0, 0]) ** 2)
    bg = float(np.median(np.abs(dh[shell]) ** 2)) + 1e-30
    return peak / bg, peak, bg


def _projection_peak(x: np.ndarray, nside: int, bins: int = 128):
    """Peak/background of the 2D x-y density projection (the eye's dots)."""
    h, _, _ = np.histogram2d(x[:, 0], x[:, 1], bins=bins,
                             range=[[0.0, 1.0], [0.0, 1.0]])
    fh = np.abs(np.fft.rfft2(h - h.mean()))
    kp = min(int(nside), bins // 2 - 1)
    peak = float(fh[kp, 0])
    lo = max(0, kp - 5)
    hi = min(fh.shape[0], kp + 6)
    bg = float(np.median(np.concatenate([fh[lo:kp, 0], fh[kp + 1:hi, 0]]))) + 1e-30
    return peak / bg, peak, bg


def _set_glass_ic(box: PMBox, seed: int, iters: int = 8, alpha: float = 0.5):
    """Density-relaxed glass IC (not a molecular-dynamics glass).

    Random positions are pushed a few times along the Zel'dovich
    displacement that would cancel their own deposited density contrast.
    The result has no particle lattice and strongly suppressed large-scale
    density power.  Velocities are the linear growing-mode values from the
    final displacement field.
    """
    rng = np.random.default_rng(seed)
    n = box.n
    box.x = rng.uniform(0.0, box.L, size=(box.x.shape[0], 3))
    psi = np.zeros((n, n, n, 3))
    for _ in range(iters):
        idxs, ws = box._cic()
        rho = box._deposit(idxs, ws)
        d = rho / box.rho_bar_cell - 1.0
        dh = np.fft.fftn(d)
        f = np.fft.fftfreq(n)  # cycles/sample; psi is in grid-cell units
        KX, KY, KZ = np.meshgrid(f, f, f, indexing="ij")
        k2 = (2.0 * math.pi) ** 2 * (KX ** 2 + KY ** 2 + KZ ** 2)
        inv = np.divide(1.0, k2, out=np.zeros_like(k2), where=k2 > 0)
        psi = np.stack([
            np.fft.ifftn(-1j * (2.0 * math.pi * KX) * inv * dh).real,
            np.fft.ifftn(-1j * (2.0 * math.pi * KY) * inv * dh).real,
            np.fft.ifftn(-1j * (2.0 * math.pi * KZ) * inv * dh).real,
        ], axis=-1)
        psi_p = box.gather_positions(psi)
        box.x = np.mod(box.x + alpha * psi_p * box.dx, box.L)

    omega = math.sqrt(4.0 * math.pi * box.cfg.G
                      * (box.cfg.M_total / box.cfg.L ** 3))
    box.v = omega * box.gather_positions(psi) * box.dx
    return box


_RUNS: dict[tuple, dict] = {}


def _broken_kernel(box: PMBox) -> PMBox:
    """Apply the exact pre-fix kernel: ``green -> -dx * green_correct``."""
    box.green_rff = -box.dx * box.green_rff.copy()
    return box


def _run_lattice(grid=32, nside=16, dt=0.02, steps=200, delta_rms=0.08,
                 seed=42, broken=False, ic="lattice", glass_iters=8):
    key = (grid, nside, dt, steps, float(delta_rms), seed, bool(broken),
           ic, glass_iters)
    if key in _RUNS:
        return _RUNS[key]

    cfg = SimConfig(grid=grid, nside=nside, dt=dt, delta_rms=delta_rms,
                    seed=seed, n_snap=4)
    box = PMBox(cfg, seed=seed)
    if broken:
        _broken_kernel(box)
    if ic == "glass":
        _set_glass_ic(box, seed=seed + 77, iters=glass_iters)

    d0 = _density(box)
    b0 = _bragg_ratio(d0, nside)[0]
    p0 = _projection_peak(box.x, nside)[0]
    v0 = float(np.mean(d0 ** 2))
    s0 = _smoothed_var(d0)

    t0 = time.perf_counter()
    for _ in range(steps):
        box.step(dt)
    wall = time.perf_counter() - t0

    d1 = _density(box)
    b1 = _bragg_ratio(d1, nside)[0]
    p1 = _projection_peak(box.x, nside)[0]
    v1 = float(np.mean(d1 ** 2))
    s1 = _smoothed_var(d1)

    out = dict(
        grid=grid, nside=nside, steps=steps, dt=dt, seed=seed,
        delta_rms=delta_rms, broken=bool(broken), ic=ic,
        wall=wall,
        m0=dict(var=v0, svar=s0, bragg=b0, proj=p0),
        m1=dict(var=v1, svar=s1, bragg=b1, proj=p1),
        growth=v1 / v0, sgrowth=s1 / s0,
        delta0=d0, delta1=d1,
    )
    _RUNS[key] = out
    return out


# ---------------------------------------------------------------------------
# 2a. The diagnostic itself: P(k) binning regression
# ---------------------------------------------------------------------------


def test_power_spectrum_bins_match_integer_wavenumbers():
    """P(k) must put a k=4 cosine in the k=4 bin, not the k=1 bin.

    This is a regression test for the Gate-2 bug found on 2026-10-31:
    ``np.fft.fftfreq(n)`` returns cycles/sample (0..0.5), while the bin
    labels are integer cycles/box.  The old implementation therefore left
    only the k=1 bin non-empty.

    Tolerances: argmax must be exactly k=4; the peak is 2.38e-3 for this
    unit-amplitude cosine; all other bins must be < 1e-20 (FFT roundoff,
    measured < 3e-34).
    """
    n = 32
    q = (np.arange(n) + 0.5) / n
    X, _, _ = np.meshgrid(q, q, q, indexing="ij")
    delta = np.cos(2.0 * math.pi * 4.0 * X)
    k, P = power_spectrum(delta)
    assert int(k[np.argmax(P)]) == 4
    assert P[3] > 1e-3
    assert np.max(np.delete(P, 3)) < 1e-20


# ---------------------------------------------------------------------------
# 2b. Exact pre-fix kernel
# ---------------------------------------------------------------------------


def test_broken_kernel_is_exact_missing_dx_scale():
    """The pre-fix kernel is the correct kernel times ``-dx``.

    The old kernel omitted the 1/dx factor and had the wrong (repulsive)
    sign.  Therefore its acceleration must be exactly ``-dx`` times the
    corrected acceleration for the same particle configuration.

    Tolerance: relative vector residual < 1e-12 (both paths differ only by
    a scalar multiplication; measured at roundoff).
    """
    cfg = SimConfig(grid=32, nside=16)
    good = PMBox(cfg, seed=1)
    bad = PMBox(cfg, seed=1)
    bad.green_rff = -bad.dx * bad.green_rff.copy()
    a_good = good.compute_accel()
    a_bad = bad.compute_accel()
    residual = np.linalg.norm(a_bad + bad.dx * a_good) / np.linalg.norm(a_good)
    assert residual < 1e-12, f"broken kernel residual {residual:.2e}"
    assert bad.green_rff[1, 0, 0] > 0.0 > good.green_rff[1, 0, 0]


# ---------------------------------------------------------------------------
# 2c. Main causal test: fixed vs broken kernel
# ---------------------------------------------------------------------------


def test_lattice_survives_broken_kernel_and_is_erased_by_correct_kernel():
    """At t=4, the corrected kernel collapses; the broken kernel does not.

    grid=32, nside=16, dt=0.02, 200 steps, seed=42, delta_rms=0.08.
    Both runs start from the identical lattice (same bragg=1.947e4).

    Measured:
      fixed  : bragg 1.947e4 -> 4.07e-2, svar 6.37e-4 -> 2.479,
               raw variance growth 197.5
      broken : bragg 1.947e4 -> 4.148e2, svar 6.37e-4 -> 2.040e-2,
               raw variance growth 9.27

    Tolerances (all at least ~2x from the measured value unless noted):
    * fixed final bragg < 3 (measured 0.041; >70x margin);
    * broken final bragg > 10 (measured 415; >40x margin);
    * broken/fixed bragg ratio > 100 (measured 1.0e4);
    * fixed svar > 1 (measured 2.48); broken svar < 0.1 (measured 0.0204);
      ratio > 20 (measured 121);
    * fixed raw growth > 20 (measured 197); broken raw growth < 20
      (measured 9.3);
    * 0 < wall < 120 s (measured ~3 s; this is a stall guard, not a
      performance claim).
    """
    fixed = _run_lattice(steps=200, seed=42, broken=False)
    broken = _run_lattice(steps=200, seed=42, broken=True)

    assert fixed["m0"]["bragg"] == pytest.approx(broken["m0"]["bragg"],
                                                 rel=1e-12)
    assert fixed["m0"]["bragg"] > 1000.0
    assert fixed["m1"]["bragg"] < 3.0, fixed["m1"]["bragg"]
    assert broken["m1"]["bragg"] > 10.0, broken["m1"]["bragg"]
    assert broken["m1"]["bragg"] > 100.0 * fixed["m1"]["bragg"]
    assert fixed["m1"]["svar"] > 1.0, fixed["m1"]["svar"]
    assert broken["m1"]["svar"] < 0.1, broken["m1"]["svar"]
    assert fixed["m1"]["svar"] > 20.0 * broken["m1"]["svar"]
    assert fixed["growth"] > 20.0, fixed["growth"]
    assert broken["growth"] < 20.0, broken["growth"]
    assert 0.0 < fixed["wall"] < 120.0
    assert 0.0 < broken["wall"] < 120.0


# ---------------------------------------------------------------------------
# 2d. Seed and perturbation-amplitude controls
# ---------------------------------------------------------------------------


def test_lattice_diagnosis_is_robust_to_seed_and_amplitude():
    """The fixed/broken separation holds for 3 seeds and 4 amplitudes.

    Cases: seeds (10, 42, 101) at delta_rms=0.08; amplitudes
    (0.01, 0.02, 0.08, 0.15) at seed=42.  grid=32, nside=16, dt=0.02,
    200 steps (t=4).

    Measured ranges:
      fixed  bragg 2.25e-2 .. 1.99, svar 2.48 .. 3.87
      broken bragg 25.5 .. 4.32e4, svar 3.3e-4 .. 6.72e-2

    Tolerances: fixed bragg < 3 (measured max 1.99), broken bragg > 10
    (measured min 25.5), fixed svar > 1 (measured min 2.48), broken svar
    < 0.1 (measured max 0.0672).  These bounds do not assume a monotonic
    amplitude dependence; they only require that the artifact is not a
    single-seed or single-amplitude coincidence.
    """
    cases = [(10, 0.08), (42, 0.08), (101, 0.08),
             (42, 0.01), (42, 0.02), (42, 0.15)]
    rows = []
    for seed, amp in cases:
        fixed = _run_lattice(steps=200, seed=seed, delta_rms=amp, broken=False)
        broken = _run_lattice(steps=200, seed=seed, delta_rms=amp, broken=True)
        rows.append((seed, amp, fixed, broken))
        assert fixed["m1"]["bragg"] < 3.0, (seed, amp, fixed["m1"])
        assert broken["m1"]["bragg"] > 10.0, (seed, amp, broken["m1"])
        assert fixed["m1"]["svar"] > 1.0, (seed, amp, fixed["m1"])
        assert broken["m1"]["svar"] < 0.1, (seed, amp, broken["m1"])

    print("\n  seed  amp    fixed bragg  broken bragg  fixed svar  broken svar")
    for seed, amp, f, b in rows:
        print(f"  {seed:4d}  {amp:4.2f}  {f['m1']['bragg']:11.4g}  "
              f"{b['m1']['bragg']:12.4g}  {f['m1']['svar']:10.4g}  "
              f"{b['m1']['svar']:11.4g}")


# ---------------------------------------------------------------------------
# 2e. Initial-condition control: lattice vs glass
# ---------------------------------------------------------------------------


def test_glass_ic_has_no_lattice_peak():
    """A density-relaxed glass has no Bragg comb; the lattice does.

    grid=32, nside=16, glass seed=119 (42+77), 8 relaxation iterations.
    At t=0 the glass still has raw variance 1.244 from Poisson shot noise,
    but its smoothed variance is 6.7e-7 and its bragg ratio is 0.524.  The
    lattice has raw variance 0.168, smoothed variance 6.37e-4 and bragg
    1.95e4.

    Tolerances:
    * glass bragg < 10 (measured 0.524); lattice bragg > 1e4 (1.95e4);
    * glass projection peak < 5 (1.88); lattice > 10 (37.5);
    * glass smoothed variance < 1e-5 (6.7e-7); lattice > 1e-4 (6.4e-4);
    * glass raw variance > 1 (1.24) -> raw variance alone would be
      misleading, which is why the smoothed/Bragg metrics are required;
    * after 200 steps the glass still has bragg < 20 (measured 6.84), so
      the corrected collapse does not manufacture a particle-lattice comb.

    The glass is a *density-relaxed* toy, not an MD glass; this is labelled
    as an approximation, not a physical initial condition.
    """
    lattice = _run_lattice(steps=0, seed=42, ic="lattice", broken=False)
    glass = _run_lattice(steps=0, seed=42, ic="glass", glass_iters=8,
                         broken=False)
    glass_evolved = _run_lattice(steps=200, seed=42, ic="glass",
                                 glass_iters=8, broken=False)

    assert glass["m0"]["bragg"] < 10.0
    assert lattice["m0"]["bragg"] > 1.0e4
    assert glass["m0"]["proj"] < 5.0
    assert lattice["m0"]["proj"] > 10.0
    assert glass["m0"]["svar"] < 1.0e-5
    assert lattice["m0"]["svar"] > 1.0e-4
    assert glass["m0"]["var"] > 1.0
    assert glass_evolved["m1"]["bragg"] < 20.0
    assert glass_evolved["m1"]["svar"] > 1.0e-3


# ---------------------------------------------------------------------------
# 2f. Grid and particle-count controls
# ---------------------------------------------------------------------------


def test_lattice_diagnosis_is_robust_to_grid_and_particle_count():
    """The artifact is not tied to one mesh/particle combination.

    Three cases at t=2 (100 steps, dt=0.02, seed=42, delta_rms=0.08):
      (grid,nside) = (32,16), (64,16), (64,32).
    In (32,16) and (64,32) the particle-lattice k=nside sits at the grid
    Nyquist; in (64,16) it is sub-Nyquist.  All three show the same result.

    Measured:
      (32,16): fixed bragg 0.307, svar 0.555; broken 104.7, 0.0108
      (64,16): fixed bragg 1.36,  svar 0.794; broken 2.63e4, 0.0159
      (64,32): fixed bragg 0.197, svar 0.796; broken 2.04e3, 0.0159

    Tolerances: fixed bragg < 3, broken bragg > 10, fixed svar > 0.2,
    broken svar < 0.1, and broken/fixed bragg > 50.  Every threshold is
    at least ~2x from the measured extreme, except the deliberately loose
    svar bounds, which only separate the collapsed from the uncollapsed
    state.
    """
    cases = [(32, 16), (64, 16), (64, 32)]
    rows = []
    for grid, nside in cases:
        fixed = _run_lattice(grid=grid, nside=nside, steps=100, seed=42,
                             broken=False)
        broken = _run_lattice(grid=grid, nside=nside, steps=100, seed=42,
                              broken=True)
        rows.append((grid, nside, fixed, broken))
        assert fixed["m1"]["bragg"] < 3.0, (grid, nside, fixed["m1"])
        assert broken["m1"]["bragg"] > 10.0, (grid, nside, broken["m1"])
        assert fixed["m1"]["svar"] > 0.2, (grid, nside, fixed["m1"])
        assert broken["m1"]["svar"] < 0.1, (grid, nside, broken["m1"])
        assert broken["m1"]["bragg"] > 50.0 * fixed["m1"]["bragg"]

    print("\n  grid nside  fixed bragg  broken bragg  fixed svar  broken svar  wall/s")
    for grid, nside, f, b in rows:
        print(f"  {grid:4d} {nside:4d}  {f['m1']['bragg']:11.4g}  "
              f"{b['m1']['bragg']:12.4g}  {f['m1']['svar']:10.4g}  "
              f"{b['m1']['svar']:11.4g}  {f['wall']+b['wall']:6.2f}")


# ---------------------------------------------------------------------------
# 2g. P(k) and variance growth
# ---------------------------------------------------------------------------


def test_lattice_power_spectrum_moves_to_low_k_only_with_correct_kernel():
    """P(k) has a k=nside peak that survives only with the broken kernel.

    grid=64, nside=16, dt=0.02, 100 steps (t=2), seed=42.  k=16 cycles/box
    is sub-Nyquist here, so the standard binned P(k) contains the peak
    without Nyquist ambiguity.

    Measured binned P(k):
      initial          peak at k=16, P=9.00e-4; median off-peak 2.7e-5;
                       peak/median 33 (the shell average dilutes the 3 axis
                       peaks; the axis ratio is 1.87e4)
      fixed final      peak at k=1, P(1)=3.21e-2 (grew 1.1e3 from t=0);
                       P(16)/P_max=7.3e-3
      broken final     peak at k=16, P=4.77e-4; P(16)/P_max=1.0

    Tolerances:
    * initial argmax == 16; initial peak/median > 20 (measured 33);
    * fixed final argmax <= 2 (measured 1); P16/Pmax < 0.05 (0.0073);
      fixed low-k P(1) grows > 100x (measured 1.1e3);
    * broken final argmax == 16; P16/Pmax > 0.5 (1.0); P16 remains
      > 0.1 * initial (measured 0.53);
    * fixed svar > 0.5 (0.794); broken svar < 0.05 (0.0159).
    """
    fixed = _run_lattice(grid=64, nside=16, steps=100, seed=42, broken=False)
    broken = _run_lattice(grid=64, nside=16, steps=100, seed=42, broken=True)

    k, P0 = power_spectrum(fixed["delta0"])
    _, Pf = power_spectrum(fixed["delta1"])
    _, Pb = power_spectrum(broken["delta1"])

    # Off-peak median, using the bins shown in the docstring.
    assert int(k[np.argmax(P0)]) == 16
    off = np.delete(P0[2:28], 16 - 2)
    assert P0[15] / (np.median(off) + 1e-30) > 20.0

    assert int(k[np.argmax(Pf)]) <= 2
    assert Pf[15] / np.max(Pf) < 0.05
    assert Pf[0] / P0[0] > 100.0

    # P0[0] is k=1, P0[15] is k=16.  (k array starts at 1.)
    assert int(k[np.argmax(Pb)]) == 16
    assert Pb[15] / np.max(Pb) > 0.5
    assert Pb[15] > 0.1 * P0[15]

    assert fixed["m1"]["svar"] > 0.5
    assert broken["m1"]["svar"] < 0.05
    print(f"\n  initial P(16)={P0[15]:.3e}  fixed P(16)={Pf[15]:.3e}  "
          f"broken P(16)={Pb[15]:.3e}")


# ---------------------------------------------------------------------------
# 2h. Coupling off/on control
# ---------------------------------------------------------------------------


def test_bulk_coupling_does_not_create_or_remove_the_lattice(tmp_path):
    """The bulk channel cannot manufacture a high-k particle lattice.

    Control recalibrated after the bulk 1/dx^3 normalization fix.  At
    gamma=4 the cross acceleration is now 1.14x the internal acceleration
    (measured at t=0), so gamma=4 is a *strong* perturbation: it accelerates
    the gravitational collapse of the whole box (A Bragg ratio 190 -> 2.35).
    That is collapse, not a high-k artifact, but it makes the old
    "identical dynamics at gamma=4" control invalid.  The honest control is
    the weak-coupling regime, defined here as

        a_cross_rms / a_internal_rms < 1e-3,

    which selects gamma=0.002 (measured ratio 5.7e-4).  The direct statement
    that the bulk is low-pass is tested separately below on the leaked
    potential itself: P_u(k=16)/P_u(k=1) < 1e-10.

    setup: A seed 42, B seed 1042, grid=32, nside=16, dt=0.02, 60 steps.
    Measured at the last saved snapshot:
      A bragg 190.104 -> 190.329 (0.12%), svar 91353.65 -> 91401.38 (0.05%),
        projection peak 1.4619 -> 1.4666 (0.32%)
      B bragg 197.417 -> 197.909 (0.25%), svar 105579.40 -> 105627.65 (0.05%),
        projection peak 1.5232 -> 1.5139 (0.61%)
      gamma=0 u_rms = 0 exactly; gamma=0.002 u_rms = 4.26e-4

    Tolerances: same-universe Bragg ratio, smoothed variance and projection
    peak within 1% when gamma changes 0 -> 0.002.  (Coupled energy
    conservation is a Gate 3 question and is deliberately not asserted here;
    its scale-normalized value is meaningless at gamma=0 because the initial
    total energy is near-cancelling.)
    """
    cfg = SimConfig(grid=32, nside=16, dt=0.02, delta_rms=0.08, seed=42,
                    n_snap=4)
    gamma_weak = 0.002

    # Define "weak" quantitatively before running the dynamics.
    boxA, boxB = PMBox(cfg, 42), PMBox(cfg, 1042)
    a_int = boxA.compute_accel()
    a_int_rms = float(np.sqrt(np.mean(np.sum(a_int ** 2, axis=1))))
    probe_bulk = BulkSolver(cfg.grid, cfg.dx, 8, 0.3, 3.0, G=cfg.G,
                            gamma=gamma_weak, pad_efolds=4.0)
    a_cross = boxA.gather_positions(
        probe_bulk.accel_field(probe_bulk.field(
            stage3.deposit_mass(boxB), "B", "A")))
    a_cross_rms = float(np.sqrt(np.mean(np.sum(a_cross ** 2, axis=1))))
    assert a_cross_rms / a_int_rms < 1e-3, \
        f"gamma={gamma_weak} is not the weak-coupling regime"

    out = {}
    for gamma in (0.0, gamma_weak):
        bcfg = BulkConfig(nz=8, z_sep=0.3, k_warp=3.0,
                          coupling_strength=gamma, pad_efolds=4.0)
        tag = f"gate2_coup_{gamma:g}"
        base = str(tmp_path / tag)
        # stage3 creates the directory itself.
        diag = stage3.run_coupled(cfg, bcfg, seed_b=1042, out_base=base,
                                  n_steps=60, save_figs=False, tag=tag)
        peaks = {}
        for u in ("A", "B"):
            folder = os.path.join(base, f"run{u}")
            snaps = sorted(f for f in os.listdir(folder)
                           if f.startswith("snap_") and f.endswith(".npz"))
            assert snaps, f"no snapshots in {folder}"
            with np.load(os.path.join(folder, snaps[-1])) as z:
                x = z["x"].astype(float)
            d = make_delta_from_pos(x, cfg)
            peaks[u] = (float(_bragg_ratio(d, 16)[0]),
                        float(_smoothed_var(d)),
                        float(_projection_peak(x, 16)[0]))
        with np.load(os.path.join(base, "coupling_history.npz")) as h:
            kbins, Pu = h["kbins"], h["Pu"]
        if gamma == 0.0:
            lowpass = float("nan")      # u == 0, P(k) == 0
        else:
            p1 = float(Pu[np.argmin(np.abs(kbins - 1))])
            p16 = float(Pu[np.argmin(np.abs(kbins - 16))])
            lowpass = p16 / p1
        out[gamma] = (diag, peaks, lowpass)

    d0, p0, _ = out[0.0]
    dw, pw, lowpass = out[gamma_weak]
    assert d0["u_rms_final"] == 0.0
    assert dw["u_rms_final"] > 0.0
    for u in ("A", "B"):
        b0, s0, q0 = p0[u]
        bw, sw, qw = pw[u]
        assert abs(bw / b0 - 1.0) < 0.01, (u, b0, bw)
        assert abs(sw / s0 - 1.0) < 0.01, (u, s0, sw)
        assert abs(qw / q0 - 1.0) < 0.01, (u, q0, qw)
    # direct low-pass test: the leaked field itself has no high-k power
    assert lowpass < 1e-10, f"leaked P(16)/P(1)={lowpass:.3e} >= 1e-10"
    print(f"\n  a_cross/a_int={a_cross_rms / a_int_rms:.2e}  "
          f"gamma=0 u_rms={d0['u_rms_final']:.2e}  "
          f"gamma={gamma_weak:g} u_rms={dw['u_rms_final']:.2e}")
    print(f"  A bragg {p0['A'][0]:.3f} -> {pw['A'][0]:.3f}; "
          f"B bragg {p0['B'][0]:.3f} -> {pw['B'][0]:.3f}; "
          f"P(16)/P(1)={lowpass:.2e}")
