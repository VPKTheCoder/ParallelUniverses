"""Measure every Gate 3 number before freezing the strict-suite tolerances."""
from __future__ import annotations

import math
import time

import numpy as np

from config import SimConfig, BulkConfig
from bulk import BulkSolver
from pm import PMBox
import stage3


def mode_sigma(n, k):
    x = np.arange(n)
    c = np.cos(2 * math.pi * k * x / n)[:, None, None]
    return np.ascontiguousarray(np.broadcast_to(c, (n, n, n)).copy())


n = 32
dx = 1.0 / n
G = 0.25
zsep = 0.3
kw = 3.0
s = BulkSolver(n, dx, 24, zsep, kw, G=G, gamma=1.0, pad_efolds=6.0)

print("=== pad convergence (k=1) ===")
ref = None
for pad in (1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0):
    b = BulkSolver(n, dx, 24, zsep, kw, G=G, pad_efolds=pad)
    u = b.field(mode_sigma(n, 1), src="A", dst="B")
    o = abs(np.fft.fftn(u)[1, 0, 0])
    if pad == 8.0:
        ref = o
    print(f"pad={pad:4.1f} layers={b.pad:4d} |u|={o:.12e} rel_to_pad8={abs(o-ref)/ref if ref else 0:.3e}")

print("\n=== mode force amplitude (central difference) ===")
for k in (1, 2, 4, 8):
    u = s.field(mode_sigma(n, k), src="A", dst="B")
    uh = np.fft.fftn(u)
    A = abs(uh[k, 0, 0]) * 2 / n ** 3
    a = s.accel_field(u)
    # x = 2 cells: sin(k*pi/4) nonzero for all k here
    i = 2
    obs = abs(float(a[i, 0, 0, 0]))
    kp = 2 * math.pi * k
    pred = A * kp * abs(math.sin(kp * i * dx)) * abs(math.sin(kp * dx) / (kp * dx))
    print(f"k={k} u_amp={A:.6e} |a|={obs:.6e} pred={pred:.6e} rel={abs(obs-pred)/pred:.3e}")

print("\n=== z_sep law / attenuation ===")
for z in (0.3, 0.6, 1.0, 2.0, 4.0):
    b = BulkSolver(n, dx, 24, z, kw, G=G, pad_efolds=8.0)
    u = b.field(mode_sigma(n, 1), src="A", dst="B")
    o = abs(np.fft.fftn(u)[1, 0, 0])
    sh = abs(np.fft.fftn(mode_sigma(n, 1))[1, 0, 0])
    kp = 2 * math.pi
    kap = math.sqrt(kp ** 2 + kw ** 2)
    pred = 4 * math.pi * G / (2 * kap) * sh / dx ** 3 * math.exp(-kap * z)
    print(f"z={z:4.2f} rel={abs(o-pred)/pred:.3e}")


def bulk_transfer(k, z, kw_, G_=0.25):
    kp = 2 * math.pi * k
    kap = math.sqrt(kp ** 2 + kw_ ** 2)
    return 4 * math.pi * G_ / (2 * kap) * math.exp(-kap * z)


print("\n=== ratio to 4D Newtonian transfer 4piG/k^2 ===")
for k in (1, 2, 4, 8):
    kp = 2 * math.pi * k
    R = bulk_transfer(k, zsep, kw) / (4 * math.pi * G / kp ** 2)
    print(f"k={k} toy/4D={R:.6e}")

print("\n=== point-source force: production CIC + central difference ===")
F_EWALD = 1.20707797       # continuum periodic image sum, N=1..5 converged


def production_force(grid, r0=0.25, gamma=1.0):
    cfg = SimConfig(grid=grid, nside=2, G=0.25)
    A = PMBox(cfg, 1)
    B = PMBox(cfg, 2)
    A.m = 1.0
    B.m = 1.0
    c = 0.5
    A.x = np.array([[c - r0 / 2, c, c]])
    B.x = np.array([[c + r0 / 2, c, c]])
    A.v = np.zeros_like(A.x)
    B.v = np.zeros_like(B.x)
    bulk = BulkSolver(grid, cfg.dx, 16, zsep, kw, G=0.25, gamma=gamma,
                      pad_efolds=6.0)
    rA = stage3.deposit_mass(A)
    rB = stage3.deposit_mass(B)
    uAB = bulk.field(rB, src="B", dst="A")
    uBA = bulk.field(rA, src="A", dst="B")
    aA = A.gather_positions(bulk.accel_field(uAB))
    aB = B.gather_positions(bulk.accel_field(uBA))
    U = 0.5 * (float(np.sum(rA * uAB)) + float(np.sum(rB * uBA)))
    return float(aA[0, 0]), float(aB[0, 0]), U


for grid in (32, 48, 64):
    aA, aB, U = production_force(grid)
    print(f"grid={grid:2d} aA={aA:.9f} aB={aB:.9f} -aB={-aB:.9f} "
          f"U={U:.12f} rel_err={abs(aA - F_EWALD) / F_EWALD:.3e}")

print("\n=== gamma scaling of production force ===")
for g in (1.0, 1e4):
    aA, aB, U = production_force(48, gamma=g)
    print(f"gamma={g:8.1f} aA={aA:.9e} U={U:.9e} aA/gamma={aA / g:.12f} U/gamma={U / g:.12f}")

print("\n=== stage3 energy: with vs without U_cross ===")
for dt in (0.02, 0.01, 0.005):
    nsteps = int(round(0.4 / dt))
    bcfg = BulkConfig(nz=8, z_sep=0.3, k_warp=3.0, coupling_strength=1.0,
                      pad_efolds=4.0)
    t0 = time.time()
    res = stage3.run_coupled(SimConfig(grid=32, nside=16, dt=dt, seed=42),
                             bcfg, seed_b=1042, n_steps=nsteps,
                             out_base=f"out/probe3_energy_{dt}", save_figs=False,
                             tag=f"probe3_{dt}")
    d = np.load(f"out/probe3_energy_{dt}/coupling_history.npz")
    E = d["E_total"]
    E_no = E - d["U_cross"]
    scale = res["energy_scale"]
    print(f"dt={dt:5.3f} drift_with={res['energy_drift_total_with_Ucross']:.6e} "
          f"drift_without={np.max(np.abs(E_no - E_no[0])) / scale:.6e} "
          f"ratio={res['energy_drift_total_with_Ucross'] / (np.max(np.abs(E_no - E_no[0])) / scale):.6f} "
          f"mom={res['momentum_drift_joint']:.3e} wall={time.time() - t0:.1f}s")

print("\n=== stage3 snapshot endpoint (n_steps not multiple of snap_every) ===")
bcfg = BulkConfig(nz=8, z_sep=0.3, k_warp=3.0, coupling_strength=1.0,
                  pad_efolds=2.0)
res = stage3.run_coupled(SimConfig(grid=16, nside=8, dt=0.02, seed=42, n_snap=4),
                         bcfg, seed_b=1042, n_steps=37,
                         out_base="out/probe3_snap", save_figs=False, tag="snap")
import glob
fs = sorted(glob.glob("out/probe3_snap/runA/snap_*.npz"))
print("t_final", res["t_final"], "n_snaps", len(fs),
      "last_snap_t", float(np.load(fs[-1])["t"]))
