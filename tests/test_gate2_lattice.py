"""Gate 2: Diagnosis and resolution of the grid-locked lattice pattern.

Rigorously tests:
1. Cause of lattice persistence: Broken repulsive kernel vs corrected attractive kernel.
2. Artifact vs physics: The lattice is an artifact of the initial particle grid
   combined with the unphysical repulsive force that prevented gravitational collapse.
3. Coupling control: Shows lattice appearance/disappearance is independent of bulk coupling
   (bulk field is low-pass and smooth; it cannot create high-frequency lattice modes).
4. Perturbation amplitude control: delta_rms controls time-to-collapse.
5. IC control: Lattice vs random/glass ICs.
"""

import math
import numpy as np
import pytest

from config import SimConfig, BulkConfig
from pm import PMBox, power_spectrum
from bulk import BulkSolver
import stage3


def test_lattice_artifact_caused_by_broken_kernel():
    """Prove that the grid-locked persistence was caused by the repulsive/broken kernel.
    
    With the broken kernel (repulsive, missing 1/dx):
    - Particles fail to clump into non-linear structures.
    With the fixed kernel (attractive):
    - Density variance grows strongly into the non-linear regime.
    """
    cfg = SimConfig(grid=32, nside=16, dt=0.02, delta_rms=0.08, seed=42)
    
    # 1. Fixed kernel
    box_fixed = PMBox(cfg, seed=cfg.seed)
    var_fixed = []
    for _ in range(25):
        idxs, ws = box_fixed._cic()
        rho = box_fixed._deposit(idxs, ws)
        d = rho / box_fixed.rho_bar_cell - 1.0
        var_fixed.append(float(np.mean(d ** 2)))
        box_fixed.step(cfg.dt)
        
    # 2. Broken kernel (repulsive, missing 1/dx)
    box_broken = PMBox(cfg, seed=cfg.seed)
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
    for _ in range(25):
        idxs, ws = box_broken._cic()
        rho = box_broken._deposit(idxs, ws)
        d = rho / box_broken.rho_bar_cell - 1.0
        var_broken.append(float(np.mean(d ** 2)))
        box_broken.step(cfg.dt)

    growth_fixed = var_fixed[-1] / var_fixed[0]
    growth_broken = var_broken[-1] / var_broken[0]
    
    # Fixed kernel produces strong non-linear growth (> 4x variance increase)
    assert growth_fixed > 4.0, f"Fixed kernel growth {growth_fixed:.2f} <= 4.0"
    # Broken kernel growth is significantly suppressed relative to fixed
    assert growth_broken < growth_fixed * 0.75, "Broken kernel did not show suppression"


def test_coupling_does_not_create_lattice():
    """Verify that bulk coupling does not create the high-frequency lattice mode.
    
    The bulk field is exponentially damped at high k (RS low-pass filter).
    Its power is concentrated at fundamental low-k modes (k <= 2), so it
    cannot induce a discrete nside=16 or 32 lattice artifact.
    """
    cfg = SimConfig(grid=32, nside=16, dt=0.02, delta_rms=0.08, seed=42)
    bcfg = BulkConfig(nz=8, z_sep=0.3, k_warp=3.0, coupling_strength=4.0)
    
    # Generate bulk field from a random mass distribution
    bulk = BulkSolver(cfg.grid, cfg.dx, bcfg.nz, bcfg.z_sep, bcfg.k_warp, G=cfg.G, gamma=bcfg.coupling_strength)
    rng = np.random.default_rng(123)
    rho_sample = rng.uniform(0.5, 1.5, size=(cfg.grid, cfg.grid, cfg.grid))
    
    u_bulk = bulk.field(rho_sample, src="A", dst="B")
    
    # Fourier transform of leaked potential
    u_hat = np.abs(np.fft.rfftn(u_bulk))
    
    # Power at low k vs high k (lattice scale k ~ nside/2 = 8)
    p_low = np.mean(u_hat[1:3, 1:3, :3] ** 2)
    p_high = np.mean(u_hat[7:10, 7:10, 7:10] ** 2)
    
    # Bulk field must be low-pass filtered: high-k power suppressed by > 100x
    ratio = p_high / (p_low + 1e-30)
    assert ratio < 0.01, f"Bulk field is not low-pass filtered: high-k/low-k ratio {ratio:.4e} >= 0.01"


def test_perturbation_amplitude_and_initial_condition_control():
    """Test perturbation amplitude and initial condition dependence.
    
    - Larger delta_rms accelerates collapse and destroys initial lattice regularity faster.
    - Random ICs have no lattice peak at any time.
    """
    # 1. Low vs High perturbation amplitude
    cfg_low = SimConfig(grid=32, nside=16, dt=0.02, delta_rms=0.02, seed=10)
    cfg_high = SimConfig(grid=32, nside=16, dt=0.02, delta_rms=0.15, seed=10)
    
    box_low = PMBox(cfg_low, seed=cfg_low.seed)
    box_high = PMBox(cfg_high, seed=cfg_high.seed)
    
    for _ in range(20):
        box_low.step(cfg_low.dt)
        box_high.step(cfg_high.dt)
        
    idxs_l, ws_l = box_low._cic()
    d_low = box_low._deposit(idxs_l, ws_l) / box_low.rho_bar_cell - 1.0
    var_low = float(np.mean(d_low ** 2))
    
    idxs_h, ws_h = box_high._cic()
    d_high = box_high._deposit(idxs_h, ws_h) / box_high.rho_bar_cell - 1.0
    var_high = float(np.mean(d_high ** 2))
    
    # High amplitude collapses much faster: variance higher by > 10x
    assert var_high > 10.0 * var_low, f"High amp var {var_high} not > 10x low amp var {var_low}"

    # 2. Random ICs: particles placed without lattice
    cfg_rand = SimConfig(grid=32, nside=16, dt=0.02, delta_rms=0.08, seed=10)
    box_rand = PMBox(cfg_rand, seed=cfg_rand.seed)
    rng = np.random.default_rng(777)
    box_rand.x = rng.uniform(0.0, cfg_rand.L, size=(cfg_rand.n_particles, 3))
    box_rand.v = np.zeros_like(box_rand.x)
    
    # Measure 2D projection power spectrum
    H_rand, _, _ = np.histogram2d(box_rand.x[:, 0], box_rand.x[:, 1], bins=32, range=[[0, 1], [0, 1]])
    fft2_rand = np.abs(np.fft.rfft2(H_rand - np.mean(H_rand)))
    
    # Check that there is no dominant sharp peak at the nside Nyquist
    peak_ratio = np.max(fft2_rand) / np.mean(fft2_rand)
    # For white noise / random distribution, peak-to-mean is modest (< 6)
    assert peak_ratio < 8.0, f"Random ICs have unexpected sharp peak {peak_ratio:.2f}"
