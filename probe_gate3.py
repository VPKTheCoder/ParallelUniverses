"""Measure Gate 3 quantities before freezing tolerances."""
from __future__ import annotations

import math
import time

import numpy as np

from config import SimConfig, BulkConfig
from bulk import BulkSolver
from pm import PMBox
import stage3


def mode_sigma(n, k, axis=0):
    x = np.arange(n)
    shape = [1, 1, 1]
    shape[axis] = n
    c = np.cos(2 * math.pi * k * x / n).reshape(shape)
    return np.ascontiguousarray(np.broadcast_to(c, (n, n, n)).copy())


n = 32
dx = 1.0 / n
G = 0.25
zsep = 0.3
kw = 3.0
s = BulkSolver(n, dx, 24, zsep, kw, G=G, gamma=1.0, pad_efolds=6.0)

print("=== many-k magnitude / force ===")
for k in range(1, 9):
    sigma = mode_sigma(n, k)
    u = s.field(sigma, src="A", dst="B")
    uh = np.fft.fftn(u)
    obs = abs(uh[k, 0, 0])
    sh = abs(np.fft.fftn(sigma)[k, 0, 0])
    kp = 2 * math.pi * k
    kap = math.sqrt(kp ** 2 + kw ** 2)
    pred = 4 * math.pi * G / (2 * kap) * sh / dx ** 3 * math.exp(-kap * zsep)
    rel = abs(obs - pred) / pred
    # force amplitude at x=8 cells from the mode (sin maximal at k*8*dx)
    a = s.accel_field(u)
    i = 8 * n // 32
    obs_a = abs(float(a[i, 0, 0, 0]))
    pred_a = pred * kp * abs(math.sin(2 * math.pi * k * i * dx)) * np.sinc(k * dx)
    print(f"k={k}  |u|={obs:.6e} pred={pred:.6e} rel={rel:.3e} "
          f"|a|={obs_a:.6e} pred={pred_a:.6e} arel={abs(obs_a-pred_a)/pred_a:.3e}")

print("\n=== nz independence ===")
for nz in (8, 16, 24, 32, 48):
    b = BulkSolver(n, dx, nz, zsep, kw, G=G, pad_efolds=6.0)
    u = b.field(mode_sigma(n, 1), src="A", dst="B")
    o = abs(np.fft.fftn(u)[1, 0, 0])
    print(f"nz={nz:3d} dz={b.dz:.5f} |u|={o:.12e}")

print("\n=== pad convergence ===")
for pad in (1.0, 2.0, 3.0, 4.0, 6.0, 8.0):
    b = BulkSolver(n, dx, 24, zsep, kw, G=G, pad_efolds=pad)
    u = b.field(mode_sigma(n, 1), src="A", dst="B")
    o = abs(np.fft.fftn(u)[1, 0, 0])
    print(f"pad={pad:4.1f} layers={b.pad:3d} |u|={o:.12e}")

print("\n=== z_sep sweep ===")
for z in (0.3, 0.6, 1.0, 2.0, 4.0):
    b = BulkSolver(n, dx, 24, z, kw, G=G, pad_efolds=8.0)
    u = b.field(mode_sigma(n, 1), src="A", dst="B")
    o = abs(np.fft.fftn(u)[1, 0, 0])
    kp = 2 * math.pi
    kap = math.sqrt(kp ** 2 + kw ** 2)
    sh = abs(np.fft.fftn(mode_sigma(n, 1))[1, 0, 0])
    pred = 4 * math.pi * G / (2 * kap) * sh / dx ** 3 * math.exp(-kap * z)
    print(f"z={z:4.2f} |u|={o:.6e} pred={pred:.6e} rel={abs(o-pred)/pred:.3e}")

print("\n=== gamma linearity ===")
u1 = s.field(mode_sigma(n, 1), src="A", dst="B")
for g in (0.0, 0.2, 0.5, 1.0, 2.0, 4.0):
    b = BulkSolver(n, dx, 24, zsep, kw, G=G, gamma=g, pad_efolds=6.0)
    u = b.field(mode_sigma(n, 1), src="A", dst="B")
    print(f"gamma={g:4.1f} max|u|={np.max(np.abs(u)):.9e} "
          f"ratio={np.max(np.abs(u))/(g+1e-30):.9e}")

print("\n=== reciprocity / momentum, random boxes ===")
cfg = SimConfig(grid=32, nside=16, dt=0.01, seed=42)
A = PMBox(cfg, 42)
B = PMBox(cfg, 1042)
bulk = BulkSolver(32, 1/32, 10, 0.3, 3.0, G=0.25, gamma=2.0, pad_efolds=4.0)

def cross(box, src, dst):
    rho = stage3.deposit_mass(src)
    u = bulk.field(rho, src=dst, dst=dst) if False else bulk.field(rho, src=dst, dst=dst)
    return box.gather_positions(bulk.accel_field(u))

rhoA = stage3.deposit_mass(A)
rhoB = stage3.deposit_mass(B)
uAB = bulk.field(rhoB, src="B", dst="A")
uBA = bulk.field(rhoA, src="A", dst="B")
aA = A.gather_positions(bulk.accel_field(uAB))
aB = B.gather_positions(bulk.accel_field(uBA))
FA = A.m * aA.sum(axis=0)
FB = B.m * aB.sum(axis=0)
print("F_A", FA, "F_B", FB, "net", FA + FB)
print("net/|FA|", np.linalg.norm(FA + FB) / np.linalg.norm(FA))
Uc = 0.5 * (np.sum(rhoA * uAB) + np.sum(rhoB * uBA))
print("Uc", Uc, "sum rhoA uAB", np.sum(rhoA * uAB), "sym diff",
      np.sum(rhoA * uAB) - np.sum(rhoB * uBA))

print("\n=== stage3 energy / snapshots ===")
for dt in (0.02, 0.01, 0.005):
    t0 = time.time()
    bcfg = BulkConfig(nz=8, z_sep=0.3, k_warp=3.0, coupling_strength=1.0,
                      pad_efolds=4.0)
    res = stage3.run_coupled(SimConfig(grid=32, nside=16, dt=dt, seed=42),
                             bcfg, seed_b=1042, n_steps=40,
                             out_base=f"out/probe_energy_{dt}", save_figs=False,
                             tag=f"probe_{dt}")
    print(f"dt={dt} drift={res['energy_drift_total_with_Ucross']:.6e} "
          f"t_final={res['t_final']} wall={time.time()-t0:.1f}s")
