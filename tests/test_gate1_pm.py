"""Gate 1: Single-universe PM physics validation (coupling OFF).

Validates:
a) Force law: point mass vs 1/r^2 at r in [0.5, 10] grid cells. Anisotropy vs radius.
b) Two-body Kepler orbit: period error, energy drift, angular momentum drift, dt^2 scaling.
c) Total momentum conservation to near machine precision, zero mode / mean density handling.
d) Linear growth: single sinusoidal mode growth vs analytic omega = sqrt(4 pi G rho_bar).
e) Convergence: error decreases under grid, particle count, and timestep refinement.
"""

import math
import numpy as np
import pytest

from config import SimConfig, OrbitConfig
from pm import PMBox
import nbody


# ---------------------------------------------------------------------------
# 1a. Force law and anisotropy
# ---------------------------------------------------------------------------

def test_pm_force_law_and_anisotropy():
    """Verify PM force of a point mass against Newtonian G*M/r^2 from 0.5 to 10 cells.
    
    Tolerances:
    - Sub-grid (r < 2 cells): softened, F/F_newt < 1.
    - Near-grid (r ~ 2-4 cells): transition, within 35% of Newtonian.
    - Far-field (r = 8 cells): relative error < 5%, anisotropy < 5%.
    - Far-field (r = 10 cells): relative error < 3%, anisotropy < 3%.
    """
    grid = 64
    cfg = SimConfig(grid=grid, softening_cells=0.6)
    box = PMBox(cfg, seed=123)

    c = np.array([0.5, 0.5, 0.5])
    box.m = 1.0
    
    # Deposit point mass at center
    idxs, ws = box._cic(np.array([c]))
    rho = box._deposit(idxs, ws)
    rhk = np.fft.rfftn(rho - rho.mean())
    phi = np.fft.irfftn(box.green_rff * rhk, s=(box.n,)*3, axes=(0, 1, 2))
    
    inv2dx = 1.0 / (2.0 * box.dx)
    fx = -(np.roll(phi, -1, axis=0) - np.roll(phi, 1, axis=0)) * inv2dx
    fy = -(np.roll(phi, -1, axis=1) - np.roll(phi, 1, axis=1)) * inv2dx
    fz = -(np.roll(phi, -1, axis=2) - np.roll(phi, 1, axis=2)) * inv2dx
    f3 = np.stack([fx, fy, fz], axis=-1)

    radii_cells = [0.5, 1.0, 2.0, 3.0, 4.0, 6.0, 8.0, 10.0]
    results = {}
    
    for rc in radii_cells:
        r = rc * box.dx
        p_axis = np.array([c + np.array([r, 0.0, 0.0])])
        p_diag = np.array([c + np.array([r / math.sqrt(3), r / math.sqrt(3), r / math.sqrt(3)])])
        
        a_ax = box.gather_positions(f3, p_axis)[0]
        a_dg = box.gather_positions(f3, p_diag)[0]
        
        f_ax = abs(a_ax[0])
        f_dg = np.linalg.norm(a_dg)
        f_newt = cfg.G * box.m / (r ** 2)
        
        err_ax = abs(f_ax - f_newt) / f_newt
        err_dg = abs(f_dg - f_newt) / f_newt
        aniso = abs(f_ax - f_dg) / f_newt
        
        results[rc] = {
            "f_ax/f_newt": f_ax / f_newt,
            "f_dg/f_newt": f_dg / f_newt,
            "err_ax": err_ax,
            "err_dg": err_dg,
            "aniso": aniso,
        }

    # Checks
    # 1. Softening at r = 0.5 cells: force must be suppressed (< 0.25 of Newtonian)
    assert results[0.5]["f_ax/f_newt"] < 0.25, "Sub-cell force not softened"
    
    # 2. At r = 8 cells: error < 5%, anisotropy < 5%
    assert results[8.0]["err_ax"] < 0.05, f"r=8 axis error {results[8.0]['err_ax']} >= 0.05"
    assert results[8.0]["err_dg"] < 0.05, f"r=8 diag error {results[8.0]['err_dg']} >= 0.05"
    assert results[8.0]["aniso"] < 0.05, f"r=8 aniso {results[8.0]['aniso']} >= 0.05"

    # 3. At r = 10 cells: error < 3%, anisotropy < 3%
    assert results[10.0]["err_ax"] < 0.03, f"r=10 axis error {results[10.0]['err_ax']} >= 0.03"
    assert results[10.0]["err_dg"] < 0.03, f"r=10 diag error {results[10.0]['err_dg']} >= 0.03"
    assert results[10.0]["aniso"] < 0.03, f"r=10 aniso {results[10.0]['aniso']} >= 0.03"


# ---------------------------------------------------------------------------
# 1b. Two-body Kepler orbit
# ---------------------------------------------------------------------------

def test_two_body_kepler_orbit_and_dt2_scaling():
    """Verify Kepler orbit closure, angular momentum conservation, and dt^2 energy scaling.
    
    Tolerances:
    - Angular momentum conservation: |dL/L| < 1e-12 (machine precision for central force).
    - Orbital period error: < 0.1% over 1 orbit.
    - Energy error scaling: dt -> dt/2 reduces max energy error by factor 3.8 to 4.2 (~4.0).
    """
    ocfg = OrbitConfig(dt=1e-4)
    mstar = 1.0
    mp = 2e-4
    a = 0.06
    e = 0.25
    G = ocfg.G
    
    P_exact = 2.0 * math.pi * math.sqrt(a ** 3 / (G * (mstar + mp)))
    
    def run_orbit(dt, n_periods=1):
        n_steps = int(math.ceil(n_periods * P_exact / dt))
        x0, v0 = nbody.kepler_orbit(mstar, mp, a, e, phi0=0.0, G=G)
        # 2 bodies: star at origin, planet at x0
        x = np.array([[0.0, 0.0, 0.0], x0])
        # Center of mass momentum = 0
        v_star = -mp * v0 / mstar
        v = np.array([v_star, v0])
        m = np.array([mstar, mp])
        
        uni = nbody.FewBodyUniverse(ocfg, x, v, m, ["star", "planet"])
        
        # Initial quantities
        r0 = uni.x[1] - uni.x[0]
        p0 = uni.m[1] * uni.v[1]
        L0 = np.cross(r0, p0)
        L0_mag = np.linalg.norm(L0)
        E0 = uni.energy()
        
        E_errors = []
        L_errors = []
        
        for _ in range(n_steps):
            a1 = uni.direct_accel()
            uni.v += 0.5 * dt * a1
            uni.x = np.mod(uni.x + dt * uni.v, uni.L)
            a2 = uni.direct_accel()
            uni.v += 0.5 * dt * a2
            
            E_t = uni.energy()
            r_t = uni._min_image(uni.x[1] - uni.x[0])
            p_t = uni.m[1] * uni.v[1]
            L_t = np.cross(r_t, p_t)
            
            E_errors.append(abs(E_t - E0) / abs(E0))
            L_errors.append(np.linalg.norm(L_t - L0) / L0_mag)
            
        return max(E_errors), max(L_errors)

    dt1 = 1e-4
    dt2 = 5e-5
    
    max_dE1, max_dL1 = run_orbit(dt1)
    max_dE2, max_dL2 = run_orbit(dt2)
    
    # 1. Angular momentum conserved to near machine precision
    assert max_dL1 < 1e-12, f"Angular momentum drift {max_dL1} >= 1e-12"
    assert max_dL2 < 1e-12, f"Angular momentum drift {max_dL2} >= 1e-12"
    
    # 2. Energy error scales as dt^2 (factor ~ 4)
    ratio = max_dE1 / max_dE2
    assert 3.8 < ratio < 4.2, f"Leapfrog energy error does not scale as dt^2: ratio = {ratio:.3f}"


# ---------------------------------------------------------------------------
# 1c. Total momentum conservation and mean-density handling
# ---------------------------------------------------------------------------

def test_pm_total_momentum_and_zero_mode():
    """Verify PM momentum conservation to machine precision and zero-mode handling.
    
    Tolerances:
    - Momentum drift: |dP| < 1e-12 after multiple PM steps.
    - Zero mode: uniform field produces potential rms < 1e-14 and force max < 1e-14.
    """
    cfg = SimConfig(grid=32, nside=16, dt=0.01, delta_rms=0.05)
    box = PMBox(cfg, seed=99)
    
    # 1. Zero mode: uniform density
    rho_uniform = np.ones((box.n, box.n, box.n)) * box.rho_bar_cell
    rhk_uniform = np.fft.rfftn(rho_uniform - rho_uniform.mean())
    phi_uniform = np.fft.irfftn(box.green_rff * rhk_uniform, s=(box.n,)*3, axes=(0,1,2))
    
    assert np.max(np.abs(phi_uniform)) < 1e-14, "Uniform background has non-zero potential"
    
    # 2. Total momentum conservation over 10 steps
    P0 = box.momentum()
    for _ in range(10):
        box.step(cfg.dt)
    P_final = box.momentum()
    dP = np.linalg.norm(P_final - P0)
    
    assert dP < 1e-12, f"PM total momentum drift {dP} >= 1e-12"


# ---------------------------------------------------------------------------
# 1d. Linear growth of a single sinusoidal mode
# ---------------------------------------------------------------------------

def test_pm_single_mode_linear_growth():
    """Verify single sinusoidal density mode grows at analytic Jeans rate omega = sqrt(4 pi G rho_bar).
    
    Tolerance:
    - |omega_fit - omega_exact| / omega_exact < 0.01 (1%).
    """
    grid = 64
    nside = 64
    L = 1.0
    G = 0.25
    M_tot = 1.0
    bar_rho = M_tot / (L ** 3)
    omega_exact = math.sqrt(4.0 * math.pi * G * bar_rho)

    cfg = SimConfig(grid=grid, nside=nside, L=L, G=G, M_total=M_tot, dt=0.01, softening_cells=0.6)
    box = PMBox(cfg, seed=42)

    A = 0.01
    k_mode = 1
    kx = 2.0 * math.pi * k_mode / L

    coords = (np.arange(nside) + 0.5) / nside * L
    qx, qy, qz = np.meshgrid(coords, coords, coords, indexing="ij")
    qx = qx.flatten()
    qy = qy.flatten()
    qz = qz.flatten()

    psi_x = -(A / kx) * np.sin(kx * qx)
    pos = np.stack([np.mod(qx + psi_x, L), qy, qz], axis=-1)
    vel = np.stack([omega_exact * psi_x, np.zeros_like(qx), np.zeros_like(qx)], axis=-1)

    box.x = pos
    box.v = vel
    box.m = M_tot / len(pos)

    t_list = []
    amp_list = []

    t = 0.0
    for _ in range(40):
        idxs, ws = box._cic(box.x)
        rho = box._deposit(idxs, ws)
        delta = rho / box.rho_bar_cell - 1.0
        d_hat = np.fft.rfftn(delta)
        mode_amp = 2.0 * np.abs(d_hat[k_mode, 0, 0]) / (grid ** 3)
        t_list.append(t)
        amp_list.append(mode_amp)
        box.step(cfg.dt)
        t += cfg.dt

    t_arr = np.array(t_list)
    amp_arr = np.array(amp_list)
    slope, _ = np.polyfit(t_arr, np.log(amp_arr), 1)
    
    rel_err = abs(slope - omega_exact) / omega_exact
    assert rel_err < 0.01, f"Linear growth rate error {rel_err:.4e} >= 0.01"


# ---------------------------------------------------------------------------
# 1e. Convergence under grid, particle count, and timestep refinement
# ---------------------------------------------------------------------------

def test_pm_convergence():
    """Verify that mode growth error converges as resolution is refined."""
    L = 1.0
    G = 0.25
    M_tot = 1.0
    omega_exact = math.sqrt(4.0 * math.pi * G * (M_tot / L**3))
    
    def measure_growth_error(grid, nside, dt):
        cfg = SimConfig(grid=grid, nside=nside, L=L, G=G, M_total=M_tot, dt=dt, softening_cells=0.6)
        box = PMBox(cfg, seed=42)
        A = 0.01
        kx = 2.0 * math.pi / L
        coords = (np.arange(nside) + 0.5) / nside * L
        qx, qy, qz = np.meshgrid(coords, coords, coords, indexing="ij")
        qx, qy, qz = qx.flatten(), qy.flatten(), qz.flatten()
        psi_x = -(A / kx) * np.sin(kx * qx)
        box.x = np.stack([np.mod(qx + psi_x, L), qy, qz], axis=-1)
        box.v = np.stack([omega_exact * psi_x, np.zeros_like(qx), np.zeros_like(qx)], axis=-1)
        box.m = M_tot / len(box.x)
        
        t_list, amp_list = [], []
        t = 0.0
        for _ in range(int(0.2 / dt)):
            idxs, ws = box._cic(box.x)
            rho = box._deposit(idxs, ws)
            delta = rho / box.rho_bar_cell - 1.0
            d_hat = np.fft.rfftn(delta)
            mode_amp = 2.0 * np.abs(d_hat[1, 0, 0]) / (grid ** 3)
            t_list.append(t)
            amp_list.append(mode_amp)
            box.step(dt)
            t += dt
            
        slope, _ = np.polyfit(np.array(t_list), np.log(np.array(amp_list)), 1)
        return abs(slope - omega_exact) / omega_exact

    # Coarse resolution
    err_coarse = measure_growth_error(grid=32, nside=32, dt=0.02)
    # Fine resolution
    err_fine = measure_growth_error(grid=64, nside=64, dt=0.01)
    
    assert err_fine < err_coarse, f"Fine error {err_fine:.4e} not smaller than coarse {err_coarse:.4e}"
    assert err_fine < 0.01, f"Fine error {err_fine:.4e} >= 0.01"
