"""Ewald summation reference force for a periodic point mass (validation only).

The PM solver subtracts the mean density, i.e. it uses "tinfoil" (zero-mean)
boundary conditions.  The exact force in that convention is the Ewald sum

    F(r) = -G m [ sum_n (erfc(a R)/R^3 + 2a/sqrt(pi) exp(-a^2 R^2)/R^2) R
                  + (4 pi / L^3) sum_{k != 0} k/k^2 exp(-k^2/4a^2) sin(k.r) ]

with R = r + n L and k = 2 pi n / L.  This is a reference implementation for
tests; it is not used by the simulation.

At r = 0.2, L = 1 the result is alpha- and cutoff-independent at the 1e-10
level for the parameters below, and F(0.5,0.5,0.5) = 0 by cubic symmetry.
"""

from __future__ import annotations

import math

import numpy as np


def ewald_force(r, L=1.0, G=0.25, m=1.0, alpha=6.0, n_real=3, n_recip=8):
    """Force on a unit test mass at r from a unit source at the origin."""
    r = np.asarray(r, dtype=float)
    F = np.zeros(3)

    # Real-space sum.
    for nx in range(-n_real, n_real + 1):
        for ny in range(-n_real, n_real + 1):
            for nz in range(-n_real, n_real + 1):
                R = r + L * np.array([nx, ny, nz])
                Rm = float(np.linalg.norm(R))
                if Rm < 1e-12:
                    continue
                erfc = math.erfc(alpha * Rm)
                gauss = 2.0 * alpha / math.sqrt(math.pi) * math.exp(-alpha**2 * Rm**2)
                F -= G * m * (erfc / Rm**3 + gauss / Rm**2) * R

    # Reciprocal-space sum.
    for nx in range(-n_recip, n_recip + 1):
        for ny in range(-n_recip, n_recip + 1):
            for nz in range(-n_recip, n_recip + 1):
                if nx == 0 and ny == 0 and nz == 0:
                    continue
                k = 2.0 * math.pi / L * np.array([nx, ny, nz])
                k2 = float(np.dot(k, k))
                F -= (G * m * 4.0 * math.pi / L**3
                      * math.exp(-k2 / (4.0 * alpha**2)) / k2
                      * math.sin(np.dot(k, r)) * k)
    return F
