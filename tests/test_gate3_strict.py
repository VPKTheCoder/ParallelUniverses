"""Gate 3 strict validation: bulk coupling, limits, reciprocity, joint energy.

Every tolerance below is stated in the test that uses it, and was frozen from
the independent probes before this suite was run:

    probe_gate3.py            multi-k, nz, pad, z_sep, gamma, reciprocity
    probe_gate3_numbers.py    production CIC force, U_cross, plateau, snapshots
    probe_spectral_energy.py  bandlimited two-particle dt^2 scaling
    probe_cross_energy.py     exact-CIC-gradient cross-only prototype (fails)

The analytic reference for the two-particle force and energy is the *periodic
image sum* of the exact 5D screened Green function.  It was evaluated once by
direct radial quadrature over images |n| <= 7 (convergence table, G=0.25,
k_warp=3, z_sep=0.3, r=0.25):

    N=4   U=-0.358230245859   F_x=1.207078774978
    N=5   U=-0.358230562072   F_x=1.207078522525
    N=6   U=-0.358230576532   F_x=1.207078511161
    N=7   U=-0.358230577198   F_x=1.207078510419

These are hardcoded only to keep the test fast; the quadrature is in
probe_gate3_numbers.py's history and the convergence is visible above.

What this toy is NOT
--------------------
`bulk.py` solves a *screened 5D Poisson* problem for two 3-branes.  It is not
Randall-Sundrum gravity and not 5D GR: there is no metric, no radion, no
4D graviton zero mode.  Consequently there is no 4D Newtonian limit at large
distance; the transfer is exponentially screened by exp(-sqrt(k^2+k_warp^2)
z_sep), which a massless RS graviton zero mode would not be.  Test 14 below
quantifies both statements instead of hiding them.
"""

from __future__ import annotations

import math

import numpy as np
import pytest

from config import SimConfig, BulkConfig
from bulk import BulkSolver
from pm import PMBox
import stage3


# ---------------------------------------------------------------------------
# independent analytic reference (periodic image sum of the screened 5D Green
# function; see the module docstring for the convergence table)
# ---------------------------------------------------------------------------
F_EWALD = 1.207078510419       # force on a unit mass at r=0.25, +x direction
U_EWALD = -0.358230577198      # mutual energy of the same pair


def mode_sigma(n: int, k: int) -> np.ndarray:
    """Mass-per-cell plane wave cos(2*pi*k*x/n), unit amplitude, uniform in y,z."""
    x = np.arange(n)
    c = np.cos(2.0 * math.pi * k * x / n)[:, None, None]
    return np.ascontiguousarray(np.broadcast_to(c, (n, n, n)).copy())


def mode_prediction(n: int, k: int, *, G: float = 0.25, z_sep: float = 0.3,
                    k_warp: float = 3.0, gamma: float = 1.0) -> float:
    """|u_hat(k,0,0)| from the analytic transfer function, mass-per-cell source."""
    dx = 1.0 / n
    sh = abs(np.fft.fftn(mode_sigma(n, k))[k, 0, 0])
    kperp = 2.0 * math.pi * k
    kap = math.sqrt(kperp ** 2 + k_warp ** 2)
    return (4.0 * math.pi * G * gamma) / (2.0 * kap) * sh / dx ** 3 \
        * math.exp(-kap * z_sep)


# ---------------------------------------------------------------------------
# 3.1 many-k analytic transfer
# ---------------------------------------------------------------------------
def test_bulk_multi_k_transfer_analytic():
    """k = 1..8: measured |u_hat| vs the analytic transfer, relative < 1e-10.

    The z-Green function in `bulk._solve1d` is exact, so the only error is the
    finite Dirichlet pad (<= 2e-12 at pad_efolds=6).  The old 5% tolerance was
    two orders of magnitude looser than the solver's actual accuracy.
    """
    n, dx = 32, 1.0 / 32
    bulk = BulkSolver(n, dx, 24, 0.3, 3.0, G=0.25, gamma=1.0, pad_efolds=6.0)
    for k in range(1, 9):
        u = bulk.field(mode_sigma(n, k), src="A", dst="B")
        obs = abs(np.fft.fftn(u)[k, 0, 0])
        pred = mode_prediction(n, k)
        rel = abs(obs - pred) / pred
        assert rel < 1e-10, f"k={k}: relative error {rel:.3e} >= 1e-10"
        # positive mass -> negative potential (attractive gravity)
        assert float(np.real(np.fft.fftn(u)[k, 0, 0])) < 0.0, \
            f"k={k}: potential has the wrong sign"
        print(f"  k={k} rel={rel:.3e}")

    # low-pass ordering: the k=4 transfer is smaller than the k=1 transfer
    u1 = abs(np.fft.fftn(bulk.field(mode_sigma(n, 1), "A", "B"))[1, 0, 0])
    u4 = abs(np.fft.fftn(bulk.field(mode_sigma(n, 4), "A", "B"))[4, 0, 0])
    assert u4 < u1, "high-k mode was not damped more than low-k"


# ---------------------------------------------------------------------------
# 3.2 nz independence (exact z-Green)
# ---------------------------------------------------------------------------
def test_bulk_exact_green_is_nz_independent():
    """nz = 8,16,24,32,48 must agree to relative < 1e-12.

    This is a property of the exact z-Green solve: because the source and
    destination sit exactly on the brane layers, the discrete dz cancels.
    The legacy Gate-3 test asserted a decreasing O(dz^2) error, which is
    mathematically wrong for this solver and is why it was replaced.
    """
    n, dx = 32, 1.0 / 32
    vals = {}
    for nz in (8, 16, 24, 32, 48):
        b = BulkSolver(n, dx, nz, 0.3, 3.0, G=0.25, pad_efolds=6.0)
        u = b.field(mode_sigma(n, 1), src="A", dst="B")
        vals[nz] = abs(np.fft.fftn(u)[1, 0, 0])
    ref = vals[24]
    for nz, v in vals.items():
        rel = abs(v - ref) / ref
        assert rel < 1e-12, f"nz={nz}: relative difference {rel:.3e} >= 1e-12"
        print(f"  nz={nz:2d} rel={rel:.3e}")


# ---------------------------------------------------------------------------
# 3.3 pad convergence
# ---------------------------------------------------------------------------
def test_bulk_pad_convergence():
    """Dirichlet-pad convergence at k=1, errors relative to pad_efolds=8:

        pad=1 < 3e-2, pad=2 < 3e-4, pad=3 < 5e-6,
        pad=4 < 5e-8, pad=6 < 1e-10,

    and the error must decrease monotonically.
    """
    n, dx = 32, 1.0 / 32
    limits = {1.0: 3e-2, 2.0: 3e-4, 3.0: 5e-6, 4.0: 5e-8, 6.0: 1e-10}
    vals = {}
    for pad in (1.0, 2.0, 3.0, 4.0, 6.0, 8.0):
        b = BulkSolver(n, dx, 24, 0.3, 3.0, G=0.25, pad_efolds=pad)
        u = b.field(mode_sigma(n, 1), src="A", dst="B")
        vals[pad] = abs(np.fft.fftn(u)[1, 0, 0])
    ref = vals[8.0]
    prev = math.inf
    for pad in (1.0, 2.0, 3.0, 4.0, 6.0):
        rel = abs(vals[pad] - ref) / ref
        assert rel < limits[pad], \
            f"pad={pad}: relative error {rel:.3e} >= {limits[pad]:.1e}"
        assert rel < prev, f"pad={pad}: error did not decrease"
        prev = rel
        print(f"  pad={pad} rel={rel:.3e}")


# ---------------------------------------------------------------------------
# 3.4 z_sep exponential attenuation
# ---------------------------------------------------------------------------
def test_bulk_zsep_exponential_attenuation():
    """For z_sep in {0.3, 0.6, 1.0, 2.0, 4.0} the k=1 transfer matches
    exp(-kappa*z_sep) to relative < 1e-10.  The ratio between any two
    separations matches exp(-kappa*Delta z) to < 1e-12.
    """
    n, dx = 32, 1.0 / 32
    kperp = 2.0 * math.pi
    kap = math.sqrt(kperp ** 2 + 3.0 ** 2)
    vals = {}
    for z in (0.3, 0.6, 1.0, 2.0, 4.0):
        b = BulkSolver(n, dx, 24, z, 3.0, G=0.25, pad_efolds=8.0)
        u = b.field(mode_sigma(n, 1), src="A", dst="B")
        vals[z] = abs(np.fft.fftn(u)[1, 0, 0])
        rel = abs(vals[z] - mode_prediction(n, 1, z_sep=z)) \
            / mode_prediction(n, 1, z_sep=z)
        assert rel < 1e-10, f"z_sep={z}: relative error {rel:.3e} >= 1e-10"
        print(f"  z={z} rel={rel:.3e}")

    for z1, z2 in ((0.3, 0.6), (0.3, 1.0), (1.0, 4.0)):
        obs = vals[z1] / vals[z2]
        pred = math.exp(kap * (z2 - z1))
        rel = abs(obs - pred) / pred
        assert rel < 1e-12, \
            f"z {z1}->{z2}: ratio error {rel:.3e} >= 1e-12"


# ---------------------------------------------------------------------------
# 3.5 gamma: exact zero, linearity, and a large-gamma scaling
# ---------------------------------------------------------------------------
def test_bulk_gamma_zero_and_linearity():
    """gamma=0 gives exactly zero; u scales linearly in gamma to < 1e-12
    over gamma in {0.2, 0.5, 1, 2, 4, 1e4}."""
    n, dx = 32, 1.0 / 32
    sigma = mode_sigma(n, 1)
    b0 = BulkSolver(n, dx, 24, 0.3, 3.0, G=0.25, gamma=0.0, pad_efolds=6.0)
    assert float(np.max(np.abs(b0.field(sigma, "A", "B")))) == 0.0

    ratios = []
    for g in (0.2, 0.5, 1.0, 2.0, 4.0, 1e4):
        b = BulkSolver(n, dx, 24, 0.3, 3.0, G=0.25, gamma=g, pad_efolds=6.0)
        u = b.field(sigma, "A", "B")
        ratios.append(float(np.max(np.abs(u))) / g)
    ref = ratios[0]
    for g, r in zip((0.2, 0.5, 1.0, 2.0, 4.0, 1e4), ratios):
        rel = abs(r - ref) / abs(ref)
        assert rel < 1e-12, f"gamma={g}: nonlinearity {rel:.3e} >= 1e-12"


# ---------------------------------------------------------------------------
# 3.6 sign / attraction
# ---------------------------------------------------------------------------
def test_bulk_point_source_is_attractive():
    """A positive point mass must give u < 0 and pull a test point at +x
    back toward -x.  For A at x=0.375 and B at x=0.625, A is pulled +x and
    B is pulled -x, with a_A = -a_B to < 1e-12."""
    n, dx = 48, 1.0 / 48
    sigma = np.zeros((n, n, n))
    c = n // 2
    sigma[c, c, c] = 1.0
    b = BulkSolver(n, dx, 24, 0.3, 3.0, G=0.25, pad_efolds=10.0)
    u = b.field(sigma, src="A", dst="B")
    a = b.accel_field(u)
    assert float(u[c, c, c]) < 0.0, "point-source potential is not negative"
    assert float(a[c + 8, c, c, 0]) < 0.0, "point-source force is not attractive"

    cfg = SimConfig(grid=n, nside=2, G=0.25)
    A, B = PMBox(cfg, 1), PMBox(cfg, 2)
    A.m = B.m = 1.0
    A.x = np.array([[0.375, 0.5, 0.5]])
    B.x = np.array([[0.625, 0.5, 0.5]])
    rA, rB = stage3.deposit_mass(A), stage3.deposit_mass(B)
    uAB = b.field(rB, "B", "A")
    uBA = b.field(rA, "A", "B")
    aA = A.gather_positions(b.accel_field(uAB))[0]
    aB = B.gather_positions(b.accel_field(uBA))[0]
    assert aA[0] > 0.0 and aB[0] < 0.0, "cross force is not attractive"
    rel = abs(aA[0] + aB[0]) / abs(aA[0])
    assert rel < 1e-12, f"a_A != -a_B: relative {rel:.3e}"


# ---------------------------------------------------------------------------
# 3.7 mode force amplitude (central-difference gradient)
# ---------------------------------------------------------------------------
def test_bulk_mode_force_amplitude():
    """The central-difference force of a single k-mode has amplitude
    A * k * sinc(k*dx); k = 1, 2, 4 must match to < 1e-12.

    k >= 6 is not tested: its potential is already below 1e-6 and the force
    sits on the 1e-12 roundoff floor, so a relative tolerance is meaningless.
    """
    n, dx = 32, 1.0 / 32
    b = BulkSolver(n, dx, 24, 0.3, 3.0, G=0.25, pad_efolds=6.0)
    for k in (1, 2, 4):
        u = b.field(mode_sigma(n, k), "A", "B")
        amp = abs(np.fft.fftn(u)[k, 0, 0]) * 2.0 / n ** 3
        a = b.accel_field(u)
        i = 2
        kp = 2.0 * math.pi * k
        obs = abs(float(a[i, 0, 0, 0]))
        pred = amp * kp * abs(math.sin(kp * i * dx)) \
            * abs(math.sin(kp * dx) / (kp * dx))
        rel = abs(obs - pred) / pred
        assert rel < 1e-12, f"k={k}: force amplitude error {rel:.3e}"
        print(f"  k={k} rel={rel:.3e}")


# ---------------------------------------------------------------------------
# 3.8 analytic cross-brane force and energy (periodic image sum)
# ---------------------------------------------------------------------------
def _spectral_setup(n: int = 48):
    """Bandlimited (spectral-delta) two-particle model on the same BulkSolver."""
    f = np.fft.fftfreq(n) * n
    kx, ky, kz = np.meshgrid(f, f, f, indexing="ij")
    kx, ky, kz = 2 * math.pi * kx, 2 * math.pi * ky, 2 * math.pi * kz

    def delta_grid(x):
        return np.fft.ifftn(np.exp(-1j * (kx * x[0] + ky * x[1] + kz * x[2]))).real

    def interp_grad(u, x):
        uh = np.fft.fftn(u)
        e = np.exp(1j * (kx * x[0] + ky * x[1] + kz * x[2]))
        val = np.mean(uh * e).real
        g = np.array([np.mean(uh * (1j * kx) * e).real,
                      np.mean(uh * (1j * ky) * e).real,
                      np.mean(uh * (1j * kz) * e).real])
        return val, g

    return delta_grid, interp_grad


def test_cross_force_and_energy_match_periodic_image_sum():
    """For a unit mass pair at r=0.25 on the 48^3 torus:

        |F_x| vs F_EWALD = 1.207078510419 : relative < 1e-7
        U     vs U_EWALD = -0.358230577198 : relative < 1e-7

    The reference is the real-space periodic image sum (N<=7 converged), so
    this is an independent check of both the bulk solve and the 1/dx^3
    normalization.  pad_efolds=10 is required for the k=0 energy mode
    (pad=6 leaves a 6.4e-6 error).
    """
    n = 48
    dx = 1.0 / n
    delta_grid, interp_grad = _spectral_setup(n)
    bulk = BulkSolver(n, dx, 16, 0.3, 3.0, G=0.25, gamma=1.0, pad_efolds=10.0)

    xA = np.array([0.5 - 0.125, 0.5, 0.5])
    xB = np.array([0.5 + 0.125, 0.5, 0.5])
    rA, rB = delta_grid(xA), delta_grid(xB)
    uAB = bulk.field(rB, src="B", dst="A")
    uBA = bulk.field(rA, src="A", dst="B")
    _, gAB = interp_grad(uAB, xA)
    _, gBA = interp_grad(uBA, xB)
    U = 0.5 * (float(np.sum(rA * uAB)) + float(np.sum(rB * uBA)))

    F = abs(float(-gAB[0]))
    relF = abs(F - F_EWALD) / F_EWALD
    relU = abs(U - U_EWALD) / abs(U_EWALD)
    assert relF < 1e-7, f"cross force {F:.12f} vs {F_EWALD:.12f}: {relF:.3e}"
    assert relU < 1e-7, f"cross energy {U:.12f} vs {U_EWALD:.12f}: {relU:.3e}"
    print(f"  F={F:.12f} rel={relF:.3e}   U={U:.12f} rel={relU:.3e}")


def test_production_cic_force_converges_to_image_sum():
    """The production CIC + central-difference force must approach F_EWALD
    as the grid refines: grid 32, 48, 64 errors are < 3e-3 and strictly
    decreasing; grid 64 is < 1e-3.  This states the discretization error
    instead of pretending CIC is exact."""
    cfgs = {}
    for grid in (32, 48, 64):
        cfg = SimConfig(grid=grid, nside=2, G=0.25)
        A, B = PMBox(cfg, 1), PMBox(cfg, 2)
        A.m = B.m = 1.0
        A.x = np.array([[0.375, 0.5, 0.5]])
        B.x = np.array([[0.625, 0.5, 0.5]])
        bulk = BulkSolver(grid, cfg.dx, 16, 0.3, 3.0, G=0.25,
                          gamma=1.0, pad_efolds=6.0)
        rA, rB = stage3.deposit_mass(A), stage3.deposit_mass(B)
        aA = A.gather_positions(
            bulk.accel_field(bulk.field(rB, "B", "A")))[0, 0]
        cfgs[grid] = abs(float(aA) - F_EWALD) / F_EWALD
        print(f"  grid={grid} rel={cfgs[grid]:.3e}")
    for grid in (32, 48, 64):
        assert cfgs[grid] < 3e-3, f"grid={grid}: {cfgs[grid]:.3e} >= 3e-3"
    assert cfgs[48] < cfgs[32] and cfgs[64] < cfgs[48], \
        "CIC force error is not decreasing with grid"
    assert cfgs[64] < 1e-3, f"grid=64: {cfgs[64]:.3e} >= 1e-3"


# ---------------------------------------------------------------------------
# 3.9 reciprocity and symmetric cross energy
# ---------------------------------------------------------------------------
def test_bulk_reciprocity_and_symmetric_cross_energy():
    """Net cross force |F_A+F_B|/|F_A| < 1e-10 and
    |sum rho_A u_AB - sum rho_B u_BA| / |sum rho_A u_AB| < 1e-10."""
    cfg = SimConfig(grid=32, nside=16, dt=0.01, seed=42)
    A, B = PMBox(cfg, 42), PMBox(cfg, 1042)
    bulk = BulkSolver(32, cfg.dx, 10, 0.3, 3.0, G=0.25, gamma=2.0,
                      pad_efolds=4.0)
    rA, rB = stage3.deposit_mass(A), stage3.deposit_mass(B)
    uAB = bulk.field(rB, "B", "A")
    uBA = bulk.field(rA, "A", "B")
    aA = A.gather_positions(bulk.accel_field(uAB))
    aB = B.gather_positions(bulk.accel_field(uBA))
    FA = A.m * np.sum(aA, axis=0)
    FB = B.m * np.sum(aB, axis=0)
    net = float(np.linalg.norm(FA + FB) / np.linalg.norm(FA))
    assert net < 1e-10, f"reciprocity {net:.3e} >= 1e-10"

    sA = float(np.sum(rA * uAB))
    sB = float(np.sum(rB * uBA))
    sym = abs(sA - sB) / abs(sA)
    assert sym < 1e-10, f"cross-energy asymmetry {sym:.3e} >= 1e-10"
    print(f"  reciprocity={net:.3e}  energy_symmetry={sym:.3e}")


# ---------------------------------------------------------------------------
# 3.10 joint momentum conservation in the coupled driver
# ---------------------------------------------------------------------------
def test_joint_momentum_conserved_stage3():
    """Over 20 coupled velocity-Verlet steps the joint momentum drift
    |P(t)-P(0)| / sum|P(0)| must stay below 1e-10."""
    bcfg = BulkConfig(nz=8, z_sep=0.3, k_warp=3.0, coupling_strength=1.0,
                      pad_efolds=4.0)
    res = stage3.run_coupled(
        SimConfig(grid=32, nside=16, dt=0.02, seed=42), bcfg,
        seed_b=1042, n_steps=20,
        out_base="out/test_gate3_momentum", save_figs=False, tag="g3_mom")
    d = res["momentum_drift_joint"]
    assert d < 1e-10, f"joint momentum drift {d:.3e} >= 1e-10"
    print(f"  momentum drift={d:.3e}")


# ---------------------------------------------------------------------------
# 3.11 bandlimited cross-only energy: clean dt^2
# ---------------------------------------------------------------------------
def _spectral_run(dt: float, T: float = 0.5):
    """Two particles on the 48^3 torus, bandlimited source, exact spectral
    gradient.  Force and energy are then an exact gradient pair, so velocity
    Verlet must show dt^2 energy drift at fixed final time."""
    n = 48
    dx = 1.0 / n
    delta_grid, interp_grad = _spectral_setup(n)
    bulk = BulkSolver(n, dx, 16, 0.3, 3.0, G=0.25, gamma=1.0, pad_efolds=10.0)
    xA = np.array([0.5 - 0.125, 0.5, 0.5])
    xB = np.array([0.5 + 0.125, 0.5, 0.5])
    vA = np.zeros(3)
    vB = np.zeros(3)

    def fields(xA, xB):
        rA, rB = delta_grid(xA), delta_grid(xB)
        uAB = bulk.field(rB, "B", "A")
        uBA = bulk.field(rA, "A", "B")
        _, gAB = interp_grad(uAB, xA)
        _, gBA = interp_grad(uBA, xB)
        U = 0.5 * (float(np.sum(rA * uAB)) + float(np.sum(rB * uBA)))
        return -gAB, -gBA, U

    aA, aB, U = fields(xA, xB)
    v = math.sqrt(np.linalg.norm(aA) * 0.25 / 2.0)
    vA = np.array([0.0, -v, 0.0])
    vB = np.array([0.0, v, 0.0])
    E0 = 0.5 * vA @ vA + 0.5 * vB @ vB + U
    scale = E0 + abs(U)
    mx = 0.0
    for _ in range(int(round(T / dt))):
        vA += 0.5 * dt * aA
        vB += 0.5 * dt * aB
        xA = (xA + dt * vA) % 1.0
        xB = (xB + dt * vB) % 1.0
        aA, aB, U = fields(xA, xB)
        vA += 0.5 * dt * aA
        vB += 0.5 * dt * aB
        E = 0.5 * vA @ vA + 0.5 * vB @ vB + U
        mx = max(mx, abs(E - E0))
    return mx / scale


def test_spectral_delta_cross_energy_scales_dt2():
    """Bandlimited force/energy pair, T=0.5, dt = 0.02, 0.01, 0.005:

        drift < 1e-5 at dt=0.005;
        each successive ratio drift(2dt)/drift(dt) in [3.6, 4.4].

    This is the Gate-3 dt^2 claim.  It applies to the smooth bandlimited
    cross channel, NOT to the production CIC PM (next test).
    """
    drifts = [_spectral_run(dt) for dt in (0.02, 0.01, 0.005)]
    assert drifts[-1] < 1e-5, f"drift {drifts[-1]:.3e} >= 1e-5"
    ratios = [drifts[i] / drifts[i + 1] for i in range(2)]
    for r in ratios:
        assert 3.6 < r < 4.4, f"dt^2 ratio {r:.4f} outside [3.6, 4.4]"
    print(f"  drifts={['%.3e' % d for d in drifts]}  ratios={ratios}")


# ---------------------------------------------------------------------------
# 3.12 production PM energy plateau: an explicit negative result
# ---------------------------------------------------------------------------
def test_production_pm_energy_plateau_is_dt_independent():
    """NEGATIVE RESULT, stated as a measurement.

    The full production PM cross channel (CIC deposit + central-difference
    force + mesh cross energy) has, at fixed T=0.4:

        dt=0.02 : 1.7894e-4
        dt=0.01 : 1.7919e-4
        dt=0.005: 1.7925e-4

    It does NOT improve as dt^2.  The drift is pinned between 1.70e-4 and
    1.90e-4 and drift(0.005)/drift(0.02) must exceed 0.99.  Cause: the CIC
    deposit / mesh potential / central-difference gather is not one exact
    gradient pair (the same limitation as the Stage-1 PM energy diagnostic).
    The dt^2 claim is made only for the consistent spectral-delta pair.
    """
    bcfg = BulkConfig(nz=8, z_sep=0.3, k_warp=3.0, coupling_strength=1.0,
                      pad_efolds=4.0)
    drifts = []
    for dt in (0.02, 0.01, 0.005):
        res = stage3.run_coupled(
            SimConfig(grid=32, nside=16, dt=dt, seed=42), bcfg,
            seed_b=1042, n_steps=int(round(0.4 / dt)),
            out_base=f"out/test_gate3_plateau_{dt}", save_figs=False,
            tag=f"g3_plateau_{dt}")
        drifts.append(res["energy_drift_total_with_Ucross"])
    for d in drifts:
        assert 1.7e-4 < d < 1.9e-4, f"drift {d:.3e} outside [1.7e-4, 1.9e-4]"
    ratio = drifts[2] / drifts[0]
    assert ratio > 0.99, f"drift improved by a factor {1/ratio:.2f}, not a plateau"
    print(f"  drifts={['%.4e' % d for d in drifts]}  d(0.005)/d(0.02)={ratio:.4f}")


def test_energy_budget_includes_ucross():
    """The cross term is actually in the budget: U_cross ~ -0.21 at t=0 and
    the total drift changes by a factor 1.5-2.5 when U_cross is removed.
    (Removing it is NOT a fix; it just hides the cross-channel discretization
    error.  This test only proves the term is present.)"""
    bcfg = BulkConfig(nz=8, z_sep=0.3, k_warp=3.0, coupling_strength=1.0,
                      pad_efolds=4.0)
    res = stage3.run_coupled(
        SimConfig(grid=32, nside=16, dt=0.02, seed=42), bcfg,
        seed_b=1042, n_steps=20,
        out_base="out/test_gate3_ucross", save_figs=False, tag="g3_ucross")
    d = np.load("out/test_gate3_ucross/coupling_history.npz")
    E, Uc = d["E_total"], d["U_cross"]
    scale = res["energy_scale"]
    drift_no = float(np.max(np.abs((E - Uc) - (E - Uc)[0])) / scale)
    ratio = res["energy_drift_total_with_Ucross"] / drift_no
    assert abs(res["U_cross_initial"]) > 0.1, "U_cross is not in the budget"
    assert 1.5 < ratio < 2.5, f"drift ratio with/without U_cross = {ratio:.3f}"
    print(f"  U_cross(0)={res['U_cross_initial']:.6f}  ratio={ratio:.4f}")


# ---------------------------------------------------------------------------
# 3.13 labelled RS differences, quantified
# ---------------------------------------------------------------------------
def test_rs_differences_no_4d_limit_and_screening():
    """Quantify why this is not RS gravity, rather than only saying so.

    The 4D Newtonian transfer for the same mass source is 4*pi*G/k^2.  The
    toy transfer is 4*pi*G/(2*kappa) * exp(-kappa*z_sep).  Therefore

        R(k) = toy/4D = k^2 exp(-kappa*z_sep) / (2*kappa).

    (a) Screened regime (z_sep=0.3, k_warp=3): R(1)=0.3511, R(2)=0.1267,
        R(4)=0.00629, R(8)=6.9e-6.  All << 1 and decreasing: no 4D limit.
    (b) Short-range regime (z_sep=0.01, k_warp=0.1): R(k) matches the formula
        to < 1e-12.  In the unscreened limit kappa -> k_perp, so
        R -> k_perp/2 = pi*k (not k/2: k here is cycles per box, k_perp is
        radians per length).  Thus R(1)=2.95, R(8)=15.2, growing linearly:
        the 5D 1/r^3 force appears at short range.  A real RS model would
        instead recover 4D Newtonian gravity from the massless zero mode at
        large r; this toy has no zero mode and never does.
    """
    n, dx = 32, 1.0 / 32
    G = 0.25

    def measured_ratio(k, z_sep, k_warp):
        b = BulkSolver(n, dx, 24, z_sep, k_warp, G=G, pad_efolds=8.0)
        u = b.field(mode_sigma(n, k), "A", "B")
        obs = abs(np.fft.fftn(u)[k, 0, 0])
        sh = abs(np.fft.fftn(mode_sigma(n, k))[k, 0, 0])
        kp = 2.0 * math.pi * k
        kap = math.sqrt(kp * kp + k_warp * k_warp)
        pred = 4 * math.pi * G / (2 * kap) * sh / dx ** 3 * math.exp(-kap * z_sep)
        rel = abs(obs - pred) / pred
        R = (4 * math.pi * G / (2 * kap) * math.exp(-kap * z_sep)) \
            / (4 * math.pi * G / kp ** 2)
        return R, rel

    screened = {}
    for k in (1, 2, 4, 8):
        R, rel = measured_ratio(k, 0.3, 3.0)
        assert rel < 1e-10, f"screened k={k}: transfer rel {rel:.3e}"
        screened[k] = R
    assert screened[1] < 1.0 and screened[4] < screened[1] \
        and screened[8] < screened[4], "screening hierarchy violated"

    short = {}
    for k in (1, 2, 4, 8):
        R, rel = measured_ratio(k, 0.01, 0.1)
        assert rel < 1e-10, f"short-range k={k}: transfer rel {rel:.3e}"
        short[k] = R
    assert short[1] > 1.0 and short[4] > short[2] > short[1] \
        and short[8] > short[4], "5D short-range enhancement not present"
    # unscreened R -> k_perp/2 = pi*k, so R(8)/R(1) -> 8
    assert 4.5 < short[8] / short[1] < 5.5, "R(k) does not grow toward pi*k"
    print(f"  screened R={ {k: round(v, 6) for k, v in screened.items()} }")
    print(f"  short-range R={ {k: round(v, 4) for k, v in short.items()} }")


# ---------------------------------------------------------------------------
# 3.14 snapshot endpoint
# ---------------------------------------------------------------------------
def test_snapshot_series_reaches_final_time():
    """With n_steps=37 and n_snap=4 the last snapshot must be at t_final
    (within 1e-6).  The old modulo condition stopped at t=0.72."""
    bcfg = BulkConfig(nz=8, z_sep=0.3, k_warp=3.0, coupling_strength=1.0,
                      pad_efolds=2.0)
    res = stage3.run_coupled(
        SimConfig(grid=16, nside=8, dt=0.02, seed=42, n_snap=4), bcfg,
        seed_b=1042, n_steps=37,
        out_base="out/test_gate3_snap", save_figs=False, tag="g3_snap")
    import glob
    files = sorted(glob.glob("out/test_gate3_snap/runA/snap_*.npz"))
    assert files, "no snapshots written"
    last_t = float(np.load(files[-1])["t"])
    assert abs(last_t - res["t_final"]) < 1e-6, \
        f"last snapshot t={last_t} != t_final={res['t_final']}"
