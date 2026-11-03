"""Exact periodic point-particle kernel for the two-brane orbital layer.

The few-body orbital demo deposits its handful of masses on a coarse CIC grid
to source the bulk.  That is fine for a picture, but the grid does not resolve
the *differential* (tidal) force across a 0.06 orbit: measured against the
exact periodic image sum, the CIC differential force is wrong by 30% at
grid 8, 8% at grid 16, 1.7% at grid 32 and 0.5% at grid 64
(probe_gate4_force.py).  With only a few bodies the exact kernel is cheap, so
the orbital validation uses it instead of the mesh.

The kernel is the same screened 5D Green function solved by `bulk.BulkSolver`:

    (d_z^2 + grad_perp^2 - k_warp^2) u = +4 pi G rho delta(z-z_b),

whose opposite-brane point-particle potential is

    u(R) = -(G/pi) int_0^inf k^2 e^{-kappa z_sep} sin(kR)/(kR) / kappa dk,
    kappa = sqrt(k^2 + k_warp^2).

For a periodic box the potential and force are the image sums over n in Z^3:

    U_ij = sum_n u(|x_i - x_j + nL|)
    F_i  = -sum_n du/dR (x_i - x_j + nL)/R.

We tabulate u(R) with a cubic spline and take the force from the *derivative
of the same spline*, so force and energy are one discrete object.  Images are
summed over [-nimg,nimg]^3 after applying the minimum-image convention to the
base separation; at k_warp=3, nimg=5 converges the r=0.25 force to 2.1e-7
relative and the energy to 4.0e-8.

This is still the screened 5D *toy*, not Randall-Sundrum gravity or 5D GR:
there is no metric, no radion and no 4D graviton zero mode, hence no 4D
Newtonian limit.  See RESULTS.md, Gate 3.
"""
from __future__ import annotations

import math

import numpy as np
from scipy.interpolate import CubicSpline


def build_table(*, G=0.25, k_warp=3.0, z_sep=0.3,
                rmin=0.002, rmax=10.0, nr=2000, nk=20001, chunk=100):
    """Tabulate u(R) and du/dR for the screened 5D point-particle kernel."""
    R = np.linspace(rmin, rmax, nr)
    k = np.linspace(1e-6, 120.0, nk)
    kap = np.sqrt(k * k + k_warp * k_warp)
    pref = k * k * np.exp(-kap * z_sep) / kap
    u = np.empty_like(R)
    f = np.empty_like(R)
    for lo in range(0, nr, chunk):
        r = R[lo:lo + chunk, None]
        u[lo:lo + chunk] = -(G / math.pi) * np.trapezoid(
            pref * np.sin(k * r) / (k * r), k, axis=1)
        f[lo:lo + chunk] = -(G / math.pi) * np.trapezoid(
            pref * (np.cos(k * r) * k * r - np.sin(k * r)) / (k * r * r),
            k, axis=1)
    return R, u, f


class PairBulk:
    """Periodic screened-5D kernel for a handful of point masses.

    Parameters
    ----------
    L : box size (the same periodic box as the two universes).
    nimg : half-width of the image cube.  nimg=5 is converged to ~2e-7.
    G, k_warp, z_sep : the same parameters as `BulkSolver`.
    """

    def __init__(self, L: float = 1.0, nimg: int = 5, *,
                 G: float = 0.25, k_warp: float = 3.0, z_sep: float = 0.3,
                 **table_kw):
        self.L = float(L)
        self.nimg = int(nimg)
        self.G = float(G)
        self.k_warp = float(k_warp)
        self.z_sep = float(z_sep)
        self.R, self.u, self.f = build_table(G=G, k_warp=k_warp,
                                            z_sep=z_sep, **table_kw)
        # Force and energy must be the same function: differentiate the
        # spline through u rather than interpolating a separately quadratured f.
        self.us = CubicSpline(self.R, self.u, extrapolate=True)
        self.fs = self.us.derivative()
        offs = np.array([(i, j, l)
                         for i in range(-nimg, nimg + 1)
                         for j in range(-nimg, nimg + 1)
                         for l in range(-nimg, nimg + 1)], float) * self.L
        self.offs = offs

    def _sep(self, xt, xs):
        d = xt[:, None, :] - xs[None, :, :]
        d = d - self.L * np.round(d / self.L)      # minimum image first
        return d[:, :, None, :] + self.offs[None, None, :, :]

    def force(self, xt, xs, ms):
        """Acceleration on targets ``xt`` (Nt,3) from sources ``xs`` (Ns,3)."""
        d = self._sep(xt, xs)
        R = np.clip(np.linalg.norm(d, axis=-1), self.R[0], self.R[-1])
        fmag = -self.fs(R)                          # -du/dR, attractive
        return np.sum(fmag[..., None] * d / R[..., None]
                      * np.asarray(ms, float)[None, :, None, None],
                      axis=(1, 2))

    def energy(self, xt, xs, ms, mt):
        """Mutual cross energy between target and source sets."""
        d = self._sep(xt, xs)
        R = np.clip(np.linalg.norm(d, axis=-1), self.R[0], self.R[-1])
        u = self.us(R)
        return float(np.sum(u * np.asarray(mt, float)[:, None, None]
                            * np.asarray(ms, float)[None, :, None]))
