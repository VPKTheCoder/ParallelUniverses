"""Diagnosis of the grid-locked lattice pattern.

Controls to test:
1. Force kernel: broken repulsive force vs corrected attractive force.
2. Coupling: coupling OFF (gamma=0) vs coupling ON (gamma=1, 4).
3. Perturbation amplitude: delta_rms = 0.01, 0.05, 0.20.
4. Particle arrangement / initial conditions:
   - Perturbed grid lattice (standard Zel'dovich on grid)
   - Perturbed random / glass-like positions
5. Grid and particle count: grid=32/nside=16 vs grid=32/nside=32.

Metrics:
- P(k) power spectrum evolution
- Density variance growth sigma_delta^2(t)
- Spatial autocorrelation / lattice peak in Fourier space
"""

import math
import numpy as np
from config import SimConfig, BulkConfig
from pm import PMBox, power_spectrum, delta_rms_grid
from bulk import BulkSolver
import stage3


def run_experiment():
    results = {}
    
    # -------------------------------------------------------------------
    # Experiment 1: Broken kernel (repulsive) vs Fixed kernel (attractive)
    # -------------------------------------------------------------------
    cfg = SimConfig(grid=32, nside=16, dt=0.02, n_steps=60, delta_rms=0.08, seed=42)
    
    # Run A: Fixed attractive kernel
    box_fixed = PMBox(cfg, seed=cfg.seed)
    var_fixed = []
    for _ in range(30):
        idxs, ws = box_fixed._cic()
        rho = box_fixed._deposit(idxs, ws)
        d = rho / box_fixed.rho_bar_cell - 1.0
        var_fixed.append(float(np.mean(d ** 2)))
        box_fixed.step(cfg.dt)
        
    # Run B: Broken repulsive kernel (the original bug)
    box_broken = PMBox(cfg, seed=cfg.seed)
    # Recreate the old broken kernel: positive sign, no 1/dx
    kx, ky = np.meshgrid(np.fft.fftfreq(box_broken.n), np.fft.fftfreq(box_broken.n), indexing="ij")
    kzh = np.fft.rfftfreq(box_broken.n)
    k2 = kx[:, :, None] ** 2 + ky[:, :, None] ** 2 + kzh[None, None, :] ** 2
    good = k2 > 0
    sigma = cfg.softening_cells * box_broken.dx
    window = np.exp(-(np.pi ** 2) * k2 * (sigma ** 2))
    green_broken = np.zeros_like(k2)
    green_broken[good] = (+4.0 * math.pi * cfg.G / ((2 * math.pi) ** 2 * k2[good]) * window[good])
    box_broken.green_rff = green_broken
    
    var_broken = []
    for _ in range(30):
        idxs, ws = box_broken._cic()
        rho = box_broken._deposit(idxs, ws)
        d = rho / box_broken.rho_bar_cell - 1.0
        var_broken.append(float(np.mean(d ** 2)))
        box_broken.step(cfg.dt)

    results["var_fixed_start"] = var_fixed[0]
    results["var_fixed_end"] = var_fixed[-1]
    results["var_fixed_growth"] = var_fixed[-1] / var_fixed[0]
    
    results["var_broken_start"] = var_broken[0]
    results["var_broken_end"] = var_broken[-1]
    results["var_broken_growth"] = var_broken[-1] / var_broken[0]

    # Check power spectrum of final states:
    # On a lattice, the Nyquist mode of the lattice k_lattice = nside / 2
    # will have an artificial peak if particles remain grid-locked.
    idxs_f, ws_f = box_fixed._cic()
    d_fixed = box_fixed._deposit(idxs_f, ws_f) / box_fixed.rho_bar_cell - 1.0
    k_f, p_fixed = power_spectrum(d_fixed)
    
    idxs_b, ws_b = box_broken._cic()
    d_broken = box_broken._deposit(idxs_b, ws_b) / box_broken.rho_bar_cell - 1.0
    k_b, p_broken = power_spectrum(d_broken)
    
    results["p_fixed"] = p_fixed.tolist()
    results["p_broken"] = p_broken.tolist()

    # -------------------------------------------------------------------
    # Experiment 2: Coupling OFF vs Coupling ON (gamma=0 vs gamma=4)
    # -------------------------------------------------------------------
    bcfg_iso = BulkConfig(nz=8, z_sep=0.3, k_warp=3.0, coupling_strength=0.0)
    bcfg_cpl = BulkConfig(nz=8, z_sep=0.3, k_warp=3.0, coupling_strength=4.0)
    
    # Run with coupling OFF
    res_iso = stage3.run_coupled(cfg, bcfg_iso, out_base="out/test_diag/iso", n_steps=30, save_figs=False)
    # Run with coupling ON
    res_cpl = stage3.run_coupled(cfg, bcfg_cpl, out_base="out/test_diag/cpl", n_steps=30, save_figs=False)
    
    results["iso_corr_end"] = float(res_iso["cross_corr_final"])
    results["cpl_corr_end"] = float(res_cpl["cross_corr_final"])
    results["iso_drmA_end"] = float(res_iso["final_drms_A"])
    results["cpl_drmA_end"] = float(res_cpl["final_drms_A"])

    # -------------------------------------------------------------------
    # Experiment 3: Random (glass-like) vs Lattice initial conditions
    # -------------------------------------------------------------------
    # Let's compare lattice ICs vs uniform random positions (with same Zel'dovich velocity)
    box_rand = PMBox(cfg, seed=cfg.seed)
    rng = np.random.default_rng(1234)
    # Uniform random positions
    box_rand.x = rng.uniform(0.0, cfg.L, size=(cfg.n_particles, 3))
    box_rand.v = np.zeros_like(box_rand.x)
    
    var_rand = []
    for _ in range(30):
        idxs, ws = box_rand._cic()
        rho = box_rand._deposit(idxs, ws)
        d = rho / box_rand.rho_bar_cell - 1.0
        var_rand.append(float(np.mean(d ** 2)))
        box_rand.step(cfg.dt)
        
    results["var_rand_start"] = var_rand[0]
    results["var_rand_end"] = var_rand[-1]
    results["var_rand_growth"] = var_rand[-1] / var_rand[0]

    return results


if __name__ == "__main__":
    res = run_experiment()
    print("=== LATTICE DIAGNOSIS RESULTS ===")
    for k, v in res.items():
        if isinstance(v, list):
            print(f"{k}: {[round(x, 4) for x in v[:5]]} ...")
        else:
            print(f"{k}: {v}")
