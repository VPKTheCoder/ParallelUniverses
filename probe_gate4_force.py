"""How well does the CIC orbital coupling resolve the differential force?

At t=0, compare the cross acceleration on B's star and planet from A's star
against the exact periodic image sum of the screened 5D Green function.
This decides whether an orbital Gate 4 can use the coarse mesh at all.
"""
from __future__ import annotations

import math

import numpy as np

from config import OrbitConfig
import nbody


G = 0.25
KW = 3.0
ZSEP = 0.3


def u_rad(R):
    k = np.linspace(1e-6, 80.0, 200001)
    kap = np.sqrt(k * k + KW * KW)
    return -(G / math.pi) * np.trapezoid(
        k * k * np.exp(-kap * ZSEP) * np.sin(k * R) / (k * R) / kap, k)


def f_rad(R):
    k = np.linspace(1e-6, 80.0, 200001)
    kap = np.sqrt(k * k + KW * KW)
    return -(G / math.pi) * np.trapezoid(
        k * k * np.exp(-kap * ZSEP)
        * (np.cos(k * R) * k * R - np.sin(k * R)) / (k * R * R) / kap, k)


def image_force(d, L=1.0, N=3):
    """Periodic image sum of the radial force, vector d (source -> target)."""
    out = np.zeros(3)
    for i in range(-N, N + 1):
        for j in range(-N, N + 1):
            for l in range(-N, N + 1):
                v = d + np.array([i, j, l]) * L
                R = float(np.linalg.norm(v))
                if R < 1e-9:
                    continue
                out += -f_rad(R) * v / R
    return out


def image_potential(d, L=1.0, N=3):
    out = 0.0
    for i in range(-N, N + 1):
        for j in range(-N, N + 1):
            for l in range(-N, N + 1):
                v = d + np.array([i, j, l]) * L
                R = float(np.linalg.norm(v))
                if R < 1e-9:
                    continue
                out += u_rad(R)
    return out


def minimg(d, L=1.0):
    return d - L * np.round(d / L)


cfg = OrbitConfig(grid=8)
UA = nbody.build_universe_a(cfg)
UB = nbody.build_universe_b(cfg)

# star A is body 0.  Source->target vectors to B star and B planet.
rA = UA.x[0]
d_star = minimg(UB.x[0] - rA)
d_planet = minimg(UB.x[1] - rA)
print("B star   -> A star distance", np.linalg.norm(d_star))
print("B planet -> A star distance", np.linalg.norm(d_planet))
print("orbit radius", np.linalg.norm(minimg(UB.x[1] - UB.x[0])))

F_star = image_force(d_star)
F_planet = image_force(d_planet)
print("\nexact image sum (A star only):")
print("  a_star  ", F_star)
print("  a_planet", F_planet)
print("  common  ", 0.5 * (F_star + F_planet))
print("  diff    ", F_planet - F_star, "|diff|", np.linalg.norm(F_planet - F_star))

print("\nCIC mesh force vs exact (grid, |a_star error|, |a_planet error|, "
      "|diff error|):")
for grid in (8, 16, 32, 64):
    c = OrbitConfig(grid=grid)
    UA2 = nbody.build_universe_a(c)
    UB2 = nbody.build_universe_b(c)
    UA2.deposit()
    from bulk import BulkSolver
    bulk = BulkSolver(grid, c.dx, 6, ZSEP, KW, G=G, gamma=1.0, pad_efolds=4.0)
    u = bulk.field(UA2.rho, "A", "B")
    a = UB2.gather_positions(bulk.accel_field(u))
    # exact at the same (unchanged) positions
    e_star = image_force(minimg(UB2.x[0] - UA2.x[0]))
    e_pl = image_force(minimg(UB2.x[1] - UA2.x[0]))
    print(f"  {grid:3d}  {np.linalg.norm(a[0]-e_star):.4e}  "
          f"{np.linalg.norm(a[1]-e_pl):.4e}  "
          f"{np.linalg.norm((a[1]-a[0])-(e_pl-e_star)):.4e}")
