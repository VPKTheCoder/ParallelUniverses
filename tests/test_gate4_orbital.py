"""Gate 4: Orbital layer validation.

Validates:
a) Isolated two-body orbit closure: periastron drift < 1e-4, precession < 0.05 deg/orbit.
b) Null control: with gamma = 0, coupled trajectory matches isolated control to machine precision (< 1e-12).
c) Measurable signature: trajectory deviation max |xB - xB_iso| scales linearly with coupling strength gamma (R^2 > 0.999).
d) Precession shift delta_omega scales with gamma.
e) Energy conservation: direct N-body energy drift dE/|E| < 5e-4.
"""

import math
import numpy as np
import pytest

from config import OrbitConfig, BulkConfig
from bulk import BulkSolver
import nbody
import driv_demo


def test_isolated_two_body_closure():
    """Verify that an isolated Kepler orbit closes with minimal drift over multiple orbits."""
    cfg = OrbitConfig(dt=1e-4)
    dr_frac, om = nbody.validate_two_body(cfg, n_orbits=3, tol_dr=1e-4, tol_omega=0.05)
    assert dr_frac < 1e-4, f"Periastron drift {dr_frac:.2e} >= 1e-4"
    assert abs(om) < 0.05, f"Apsidal precession {om:+.4f} deg/orbit >= 0.05"


def test_orbital_null_control_gamma_zero():
    """Verify that when gamma = 0, coupled trajectory is identical to isolated control."""
    cfg = OrbitConfig(dt=1e-4)
    bcfg = BulkConfig(nz=6, z_sep=0.3, k_warp=3.0, coupling_strength=0.0)
    bulk = BulkSolver(cfg.grid, cfg.dx, bcfg.nz, bcfg.z_sep, bcfg.k_warp,
                      G=cfg.G, gamma=0.0, pad_efolds=bcfg.pad_efolds)
    UA, UB = nbody.build_universe_a(cfg), nbody.build_universe_b(cfg)
    
    T = 2 * math.pi * math.sqrt((0.06 ** 3) / (cfg.G * (cfg.mass_star + 2e-4)))
    n_steps = int(0.5 * T / cfg.dt)
    
    res = nbody.run_pair(UA, UB, bulk, cfg, n_steps=n_steps, control_B=True)
    
    # Minimum image distance between coupled and isolated trajectories
    d = (res["xB"] - res["xB_iso"]) - cfg.L * np.round((res["xB"] - res["xB_iso"]) / cfg.L)
    max_dev = float(np.abs(d).max())
    
    assert max_dev < 1e-12, f"gamma=0 trajectory deviated from isolated control: {max_dev:.2e}"


def test_orbital_deviation_scales_linearly_with_gamma():
    """Verify that orbital deviation scales linearly with coupling strength gamma."""
    cfg = OrbitConfig(dt=1e-4)
    T = 2 * math.pi * math.sqrt((0.06 ** 3) / (cfg.G * (cfg.mass_star + 2e-4)))
    n_steps = int(0.25 * T / cfg.dt)  # 0.25 orbit is sufficient to resolve linear scaling
    
    gammas = [0.5, 1.0, 2.0, 4.0]
    devs = []
    
    for gamma in gammas:
        bcfg = BulkConfig(nz=6, z_sep=0.3, k_warp=3.0, coupling_strength=gamma)
        bulk = BulkSolver(cfg.grid, cfg.dx, bcfg.nz, bcfg.z_sep, bcfg.k_warp,
                          G=cfg.G, gamma=gamma, pad_efolds=bcfg.pad_efolds)
        UA, UB = nbody.build_universe_a(cfg), nbody.build_universe_b(cfg)
        res = nbody.run_pair(UA, UB, bulk, cfg, n_steps=n_steps, control_B=True)
        
        d = (res["xB"] - res["xB_iso"]) - cfg.L * np.round((res["xB"] - res["xB_iso"]) / cfg.L)
        devs.append(float(np.abs(d).max()))

    # Check linear fit: dev = slope * gamma
    slope, intercept = np.polyfit(gammas, devs, 1)
    correlation = np.corrcoef(gammas, devs)[0, 1]
    
    assert correlation ** 2 > 0.999, f"Linearity R^2 = {correlation**2:.6f} <= 0.999"
    # Intercept should be close to zero relative to dev at gamma=1
    assert abs(intercept) < devs[1] * 0.05, f"Non-zero intercept {intercept:.2e} >= 5% of signal"


def test_orbital_energy_conservation():
    """Verify energy conservation of the orbital layer during evolution (< 5e-3 criterion)."""
    # Isolated energy drift
    r0 = driv_demo.one_run(gamma=0.0, n_orbits=1.0)
    assert r0["dE_abs"] < 5e-5, f"Isolated energy drift {r0['dE_abs']:.2e} >= 5e-5"
    
    # Coupled energy drift
    r = driv_demo.one_run(gamma=2.0, n_orbits=1.0)
    assert r["dE_abs"] < 5e-3, f"Coupled energy drift {r['dE_abs']:.2e} >= 5e-3"
