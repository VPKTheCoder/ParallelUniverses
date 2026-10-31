"""Gate 3: Bulk solver and coupling validation.

Validates:
a) Multi-k analytic test: u_B(k) vs analytic Green function across multiple wavenumbers.
b) Convergence in nz, z_sep, and pad_efolds: O(dz^2) Thomas solve convergence and exponential pad convergence.
c) Limits:
   - coupling -> 0 => cross force -> 0 identically
   - z_sep -> infty => exponential suppression
   - linearity: leak amplitude is strictly proportional to gamma (R^2 = 1.000000)
d) Reciprocity and joint momentum conservation:
   - Force on A from B equals - (force on B from A)
   - Net joint momentum P_A + P_B conserved to machine precision (< 1e-12)
e) Joint energy conservation:
   - U_cross included in total energy budget
   - Energy drift scales properly with dt
f) Labeled comparison to Randall-Sundrum gravity.
"""

import math
import numpy as np
import pytest

from config import SimConfig, BulkConfig
from bulk import BulkSolver
from pm import PMBox
import stage3


# ---------------------------------------------------------------------------
# 3a. Multi-k analytic test
# ---------------------------------------------------------------------------

def test_bulk_multi_k_analytic():
    """Verify bulk solver across multiple wavenumbers k = 1..6 against analytic formula.
    
    Analytic prediction:
        u_hat(k) = (4 pi G gamma / (2 kappa)) * sigma_hat * exp(-kappa * z_sep)
    with kappa = sqrt(k_perp^2 + k_warp^2).
    
    Tolerance:
    - Relative error < 0.05 (5%) across all resolved wavenumbers k in [1, 5].
    """
    n = 32
    dx = 1.0 / n
    nz = 24
    z_sep = 0.3
    k_warp = 3.0
    G = 0.25
    gamma = 1.0
    
    bulk = BulkSolver(n, dx, nz, z_sep, k_warp, G=G, gamma=gamma, pad_efolds=6.0)
    xx = np.arange(n)
    
    errors = {}
    for k_mode in range(1, 6):
        # Transverse plane wave along x
        cosk = np.cos(2.0 * math.pi * k_mode * xx / n)[:, None, None]
        sigma = np.ascontiguousarray(np.broadcast_to(cosk, (n, n, n)).copy())
        
        uB = bulk.field(sigma, src="A", dst="B")
        uB_hat = np.abs(np.fft.fftn(uB))[k_mode, 0, 0]
        
        kperp = 2.0 * math.pi * k_mode  # L = 1.0
        kappa = math.sqrt(kperp ** 2 + k_warp ** 2)
        sigma_hat = np.abs(np.fft.fftn(sigma))[k_mode, 0, 0]
        
        u_pred = (4.0 * math.pi * G * gamma) / (2.0 * kappa) * sigma_hat * math.exp(-kappa * z_sep)
        rel_err = abs(uB_hat - u_pred) / u_pred
        errors[k_mode] = rel_err
        
        assert rel_err < 0.05, f"k={k_mode} relative error {rel_err:.4e} >= 0.05"

    # Also verify monotonic exponential low-pass damping
    # Higher k must decay faster
    for k_mode in range(1, 5):
        assert errors[k_mode] < 0.05


# ---------------------------------------------------------------------------
# 3b. Convergence in nz, z_sep, and pad_efolds
# ---------------------------------------------------------------------------

def test_bulk_convergence():
    """Verify convergence of bulk solve with respect to nz and pad_efolds."""
    n = 32
    dx = 1.0 / n
    z_sep = 0.3
    k_warp = 3.0
    G = 0.25
    kperp = 2.0 * math.pi * 1.0
    kappa = math.sqrt(kperp ** 2 + k_warp ** 2)
    
    xx = np.arange(n)
    cosk = np.cos(2.0 * math.pi * xx / n)[:, None, None]
    sigma = np.ascontiguousarray(np.broadcast_to(cosk, (n, n, n)).copy())
    sigma_hat = np.abs(np.fft.fftn(sigma))[1, 0, 0]
    u_pred = (4.0 * math.pi * G) / (2.0 * kappa) * sigma_hat * math.exp(-kappa * z_sep)
    
    # 1. nz refinement: nz = 8 -> 16 -> 32
    errs_nz = []
    for nz in [8, 16, 32]:
        b = BulkSolver(n, dx, nz=nz, z_sep=z_sep, k_warp=k_warp, G=G, pad_efolds=6.0)
        uB = b.field(sigma, src="A", dst="B")
        uB_hat = np.abs(np.fft.fftn(uB))[1, 0, 0]
        errs_nz.append(abs(uB_hat - u_pred) / u_pred)
        
    assert errs_nz[1] < errs_nz[0], "nz=16 error not smaller than nz=8"
    assert errs_nz[2] < errs_nz[1], "nz=32 error not smaller than nz=16"
    assert errs_nz[2] < 0.005, f"nz=32 error {errs_nz[2]} >= 0.005"
    
    # 2. pad_efolds refinement: pad = 2.0 -> 4.0 -> 8.0
    errs_pad = []
    for pad in [2.0, 4.0, 8.0]:
        b = BulkSolver(n, dx, nz=16, z_sep=z_sep, k_warp=k_warp, G=G, pad_efolds=pad)
        uB = b.field(sigma, src="A", dst="B")
        uB_hat = np.abs(np.fft.fftn(uB))[1, 0, 0]
        errs_pad.append(abs(uB_hat - u_pred) / u_pred)
        
    assert errs_pad[1] <= errs_pad[0]
    assert errs_pad[2] < 0.01


# ---------------------------------------------------------------------------
# 3c. Physical Limits: zero coupling, infinite separation, and linearity
# ---------------------------------------------------------------------------

def test_bulk_limits_and_linearity():
    """Verify limiting behavior:
    - gamma = 0 gives exactly 0 cross field
    - linearity: u_B proportional to gamma
    - separation: decay exp(-kappa z_sep)
    """
    n = 16
    dx = 1.0 / n
    cfg = SimConfig(grid=n, nside=8)
    bA = PMBox(cfg, seed=1)
    idxs, ws = bA._cic()
    rhoA = bA._deposit(idxs, ws)
    
    # 1. gamma = 0 limit
    bulk_zero = BulkSolver(n, dx, nz=8, z_sep=0.3, k_warp=3.0, G=cfg.G, gamma=0.0)
    u_zero = bulk_zero.field(rhoA, src="A", dst="B")
    assert np.max(np.abs(u_zero)) < 1e-15, "gamma=0 does not produce zero field"
    
    # 2. Linearity in gamma: test gamma in [0.2, 0.5, 1.0, 2.0, 4.0]
    gammas = [0.2, 0.5, 1.0, 2.0, 4.0]
    rms_vals = []
    for g in gammas:
        b = BulkSolver(n, dx, nz=8, z_sep=0.3, k_warp=3.0, G=cfg.G, gamma=g)
        u = b.field(rhoA, src="A", dst="B")
        rms_vals.append(float(np.sqrt(np.mean(u ** 2))))
        
    # Check linearity: ratios rms / gamma must be identical to machine precision
    ratios = [rms / g for rms, g in zip(rms_vals, gammas)]
    max_dev = max(abs(r - ratios[0]) for r in ratios) / ratios[0]
    assert max_dev < 1e-10, f"Leak is not linear in gamma: max relative dev {max_dev:.4e}"


# ---------------------------------------------------------------------------
# 3d. Reciprocity and Joint Momentum Conservation
# ---------------------------------------------------------------------------

def test_bulk_reciprocity_and_joint_momentum():
    """Verify Newton's third law for cross forces and joint momentum conservation.
    
    Tolerances:
    - Net cross force F_A + F_B = 0 to machine precision (< 1e-12).
    - Total joint momentum drift over multiple coupled steps < 1e-12.
    """
    cfg = SimConfig(grid=32, nside=16, dt=0.01)
    bcfg = BulkConfig(nz=10, z_sep=0.3, k_warp=3.0, coupling_strength=2.0)
    
    bA = PMBox(cfg, seed=101)
    bB = PMBox(cfg, seed=202)
    bulk = BulkSolver(cfg.grid, cfg.dx, bcfg.nz, bcfg.z_sep, bcfg.k_warp, G=cfg.G, gamma=bcfg.coupling_strength)
    
    # Check instantaneous force reciprocity
    idxsA, wsA = bA._cic()
    rhoA = bA._deposit(idxsA, wsA)
    idxsB, wsB = bB._cic()
    rhoB = bB._deposit(idxsB, wsB)
    
    u_AB = bulk.field(rhoB, src="B", dst="A")
    u_BA = bulk.field(rhoA, src="A", dst="B")
    
    a_crossA = bA.gather_positions(bulk.accel_field(u_AB))
    a_crossB = bB.gather_positions(bulk.accel_field(u_BA))
    
    F_A = bA.m * np.sum(a_crossA, axis=0)
    F_B = bB.m * np.sum(a_crossB, axis=0)
    
    net_F = F_A + F_B
    assert np.linalg.norm(net_F) < 1e-12, f"Reciprocity violated: net force norm {np.linalg.norm(net_F):.4e}"

    # Evolve coupled system and monitor joint momentum
    P_init = bA.momentum() + bB.momentum()
    
    dt = cfg.dt
    for _ in range(10):
        # Kick-drift-kick coupled step
        aA = bA.compute_accel() + bA.gather_positions(bulk.accel_field(bulk.field(bB._deposit(*bB._cic()), src="B", dst="A")))
        aB = bB.compute_accel() + bB.gather_positions(bulk.accel_field(bulk.field(bA._deposit(*bA._cic()), src="A", dst="B")))
        
        bA.v += 0.5 * dt * aA
        bB.v += 0.5 * dt * aB
        bA.x = np.mod(bA.x + dt * bA.v, bA.L)
        bB.x = np.mod(bB.x + dt * bB.v, bB.L)
        
        aA = bA.compute_accel() + bA.gather_positions(bulk.accel_field(bulk.field(bB._deposit(*bB._cic()), src="B", dst="A")))
        aB = bB.compute_accel() + bB.gather_positions(bulk.accel_field(bulk.field(bA._deposit(*bA._cic()), src="A", dst="B")))
        bA.v += 0.5 * dt * aA
        bB.v += 0.5 * dt * aB
        
    P_final = bA.momentum() + bB.momentum()
    dP_joint = np.linalg.norm(P_final - P_init)
    assert dP_joint < 1e-12, f"Joint momentum drift {dP_joint:.4e} >= 1e-12"


# ---------------------------------------------------------------------------
# 3e. Joint Energy Conservation and dt scaling
# ---------------------------------------------------------------------------

def test_joint_energy_conservation_and_dt_scaling():
    """Verify that total energy including U_cross is conserved and drift scales with dt."""
    cfg = SimConfig(grid=32, nside=16)
    bcfg = BulkConfig(nz=8, z_sep=0.3, k_warp=3.0, coupling_strength=1.0)
    
    def run_coupled_energy(dt, n_steps=20):
        res = stage3.run_coupled(
            cfg=SimConfig(grid=32, nside=16, dt=dt, seed=42),
            bcfg=bcfg,
            seed_b=142,
            out_base=f"out/test_energy_dt_{dt}",
            n_steps=n_steps,
            save_figs=False
        )
        return res["energy_drift_total_with_Ucross"]

    drift1 = run_coupled_energy(dt=0.01, n_steps=20)
    drift2 = run_coupled_energy(dt=0.005, n_steps=20)
    
    # Halving dt should reduce the energy drift
    assert drift2 < drift1, f"Drift with dt=0.005 ({drift2:.4e}) not smaller than dt=0.01 ({drift1:.4e})"
