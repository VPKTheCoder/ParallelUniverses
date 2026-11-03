"""Bulk (5D) field solver used to couple the two brane-universes.

PHYSICS PEDIGREE
----------------
This is the ONLY toy part of the codebase. Everything else is exact
Newtonian PM gravity.  What we model here is a Newtonian-limit toy for a
Randall-Sundrum-style braneworld: two 3-branes sit at z = 0 and z = z_sep
in a shared 5D bulk.  A scalar potential u(x,z) propagates in the bulk via
the *screened* 5D Laplace equation

    (d^2/dz^2 + d^2/dx^2 + d^2/dy^2 + d^2/dw^2 - k_warp^2) u = +4 pi G rho ,

with the brane masses acting as delta-function sources on the two planes.
In Fourier space each transverse mode decays across the bulk as

    u(z) ~ exp( -sqrt(k_perp^2 + k_warp^2) * |z| ),

i.e. exponential (RS-warp-like) attenuation with bulk distance, and mode
dependent: high spatial frequencies are damped hardest (the extra dimension
acts as a low-pass filter on the leaking gravitational signal).  This is
the linearized-KK/graviton-leakage picture that motivates the toy.

We DO NOT build a dense 4D lattice (that would be ~ N^4 cells).  The bulk
is gridded as a small vertical stack of 3D layers; for each transverse
Fourier mode the problem reduces to a 1D line problem in z that we solve
exactly with a batched Thomas tridiagonal algorithm, vectorised over all
transverse modes at once.  Memory = O(Nz * n^2) per layer buffer; for the
default 64^3 transverse grid and Nz ~ 24 this is a few tens of MB.

API
---
    bulk = BulkSolver(n, dx, nz, z_sep, k_warp, G=..., gamma=1.0)
    uB   = bulk.field(sigma_A)              # u at B's brane, from A's mass
    uA   = bulk.field(sigma_B, src="B", dst="A")
    a    = bulk.accel_field(u)              # (n,n,n,3) extra acceleration

`python bulk.py` runs a unit test: exponential decay vs the analytic
prediction exp(-sqrt(k_perp^2 + k_warp^2) * z_sep).
"""

from __future__ import annotations

import math

import numpy as np


class BulkSolver:
    """Screened-Poisson bulk solver between two brane planes.

    Parameters
    ----------
    n      : transverse grid size in each of the 3 spatial dimensions
    dx     : cell size in the transverse plane
    nz     : number of layers in the extra dimension between the branes
    z_sep  : bulk separation A<->B (code units)
    k_warp : RS-style warp curvature (inverse length); the leak through the
             bulk decays like exp(-sqrt(k_perp^2 + k_warp^2) * z)
    G      : gravitational constant (code units; use the universe's cfg.G)
    gamma  : overall coupling-scale multiplier (1.0 = honest zero-mode scale)
    """

    def __init__(self, n: int, dx: float, nz: int, z_sep: float,
                 k_warp: float, G: float = 1.0, gamma: float = 1.0,
                 pad_efolds: float = 7.0):
        if nz < 3:
            raise ValueError("nz >= 3 required")
        if n < 4:
            raise ValueError("transverse grid too small")
        self.n = n
        self.dx = dx
        self.nz = nz
        self.z_sep = z_sep
        self.k_warp = k_warp
        self.G = G
        self.gamma = gamma
        self.dz = z_sep / (nz - 1)

        # padding layers beyond the branes: the zero-Dirichlet far boundaries
        # must be several e-folds away for the slowest mode (decay k_warp).
        self.pad = max(2, int(math.ceil(pad_efolds / (max(k_warp, 1e-9) * self.dz))) + 1)
        self.L = self.nz + 2 * self.pad          # total z-cells
        self._srcA = self.pad
        self._srcB = self.pad + self.nz - 1

        # transverse wavenumbers (radians per length)
        f = np.fft.fftfreq(n) / self.dx
        KX, KY = np.meshgrid(f, f, indexing="ij")
        self.k2_perp = (2 * math.pi * KX) ** 2 + (2 * math.pi * KY) ** 2  # (n,n)
        self.kwh = np.fft.rfftfreq(n) / self.dx           # compact axis

    # ------------------------------------------------------------ main solve
    def field(self, sigma, src: str = "A", dst: str = "B"):
        """Return the physical potential u at the dst brane plane, sourced by
        the mass distribution `sigma` on the src brane.

        sigma : (n,n,n) ndarray, mass per cell on the source brane.  The
            physical density is sigma/dx^3; its Fourier transform is exactly
            the rfftn of sigma (the cell volume cancels the Riemann sum).
            The inverse *discrete* transform still carries a 1/dx^3 relative
            to the continuous inverse transform, which is applied below.
        Returns a real (n,n,n) array equal to u at the dst brane layer.
        """
        n = self.n
        src_g = self._srcA if src == "A" else self._srcB
        dst_g = self._srcB if dst == "B" else self._srcA

        rhk = np.fft.rfftn(sigma)               # continuous rho_hat
        u_plane = np.zeros_like(rhk)

        for iz in range(n // 2 + 1):
            k2t = (self.k2_perp + (2 * math.pi * self.kwh[iz]) ** 2
                   + self.k_warp ** 2)          # (n,n)
            # RHS at the source layer: +4 pi G rho_hat / dz  (delta-plane).
            # The plus sign makes u < 0 for a positive mass, so a = -grad u
            # points toward the source (attractive gravity).
            bsrc = +(4 * math.pi * self.G * self.gamma) * rhk[:, :, iz] / self.dz
            u_plane[:, :, iz] = self._solve1d(bsrc, k2t, src_g, dst_g)

        # inverse DFT -> continuous inverse FT: divide by the cell volume
        return np.fft.irfftn(u_plane, s=(n, n, n), axes=(0, 1, 2)).real / self.dx ** 3

    # --------------------------------------------------- exact 1D z solution
    def _solve1d(self, f, k2t, src_g, dst_g):
        """Solve  -d^2u/dz^2 + k2t u = f(z)  with u = 0 at the far edges.

        ``f`` is a (n,n) complex source at global layer ``src_g``.  The
        transverse wavenumber is constant across z, so the 1D problem has a
        closed-form Green function; using it avoids the large O((kappa*dz)^2)
        error that a one-cell delta source makes at high k.

        Global layer j sits at z = j*dz.  For Dirichlet walls at z=0 and
        z=Lz=(L-1)*dz, the Green function of -G'' + kappa^2 G = delta is

            G(z,z') = sinh(kappa z_<) sinh(kappa (Lz-z_>))
                      / (kappa sinh(kappa Lz))

        and the source strength is S = -f*dz (the original RHS is per layer,
        f = -S/dz).  The expression below is the stable rearrangement

            G = exp(-kappa dz_sep) (1-exp(-2 kappa z_<))
                (1-exp(-2 kappa (Lz-z_>)))
                / (2 kappa (1-exp(-2 kappa Lz))).

        For kappa -> 0 this reduces to z_< (Lz-z_>)/Lz.
        """
        zs = src_g * self.dz
        zd = dst_g * self.dz
        zmin = min(zs, zd)
        zmax = max(zs, zd)
        sep = zmax - zmin
        Lz = (self.L - 1) * self.dz
        kap = np.sqrt(k2t)

        G = np.empty(kap.shape, dtype=np.complex128)
        large = kap > 1e-12
        kl = kap[large]
        G[large] = (np.exp(-kl * sep)
                    * (1.0 - np.exp(-2.0 * kl * zmin))
                    * (1.0 - np.exp(-2.0 * kl * (Lz - zmax)))
                    / (2.0 * kl * (1.0 - np.exp(-2.0 * kl * Lz))))
        G[~large] = zmin * (Lz - zmax) / Lz
        S = -f * self.dz
        return S * G

    # ------------------------------------------------------------ gradients
    def accel_field(self, u):
        """Extra acceleration field a = -grad u on the transverse grid."""
        n = self.n
        inv2dx = 1.0 / (2.0 * self.dx)
        ax = -(np.roll(u, -1, axis=0) - np.roll(u, 1, axis=0)) * inv2dx
        ay = -(np.roll(u, -1, axis=1) - np.roll(u, 1, axis=1)) * inv2dx
        aw = -(np.roll(u, -1, axis=2) - np.roll(u, 1, axis=2)) * inv2dx
        return np.stack([ax, ay, aw], axis=-1)      # (n,n,n,3)

    # ------------------------------------------------------------ unit test
    def unit_test(self, n=32, nz=24, k_warp=3.0, z_sep=0.3):
        """Check the exponential bulk decay against the analytic result.

        Source = single transverse plane wave (k=(1,0,0)).  Analytic:
            u(z) = -(4 pi G / (2 kappa)) * sigma_hat * exp(-kappa |z|)
        with kappa = sqrt(k_perp^2 + k_warp^2), sigma_hat the Fourier
        amplitude of the plane wave.  We compare at the opposite brane.
        """
        G = 1.0
        s = BulkSolver(n, 1.0 / n, nz, z_sep, k_warp, G=G, gamma=1.0)
        xx = np.arange(n)
        cosk = np.cos(2 * math.pi * xx / n)[:, None, None]
        sigma = np.broadcast_to(cosk, (n, n, n)).copy()
        sigma = np.ascontiguousarray(sigma)

        kperp = 2 * math.pi / (n * s.dx)
        kappa = math.sqrt(kperp ** 2 + k_warp ** 2)
        sigma_hat = np.abs(np.fft.fftn(sigma))[1, 0, 0]   # k=(1,0,0) amplitude

        uB = s.field(sigma, src="A", dst="B")
        uB_hat = np.abs(np.fft.fftn(uB))[1, 0, 0]
        # A positive mass must produce a negative potential (attractive
        # gravity).  The magnitude test alone cannot catch a sign error, so
        # check the real part of the k=1 coefficient and the value at the
        # source peak explicitly.
        uB_k1_real = float(np.real(np.fft.fftn(uB)[1, 0, 0]))
        sign_ok = (uB_k1_real < 0.0) and (float(uB[0, 0, 0]) < 0.0)
        assert sign_ok, "bulk potential has the wrong sign (repulsive gravity)"

        # sigma is mass per cell, so rho_hat = fft(sigma) (see field()); the
        # inverse discrete transform still needs the 1/dx^3 cell volume.
        u_pred = (4 * math.pi * G) / (2 * kappa) * (sigma_hat / s.dx ** 3) \
            * math.exp(-kappa * z_sep)
        rel = abs(uB_hat - u_pred) / u_pred

        # also verify the mode-filtering: at the same distance a shorter wave
        # (k=(4,0,0)) must decay by a larger factor
        cosk4 = np.cos(2 * math.pi * 4 * xx / n)[:, None, None]
        sigma4 = np.ascontiguousarray(np.broadcast_to(cosk4, (n, n, n)).copy())
        uB4 = s.field(sigma4, src="A", dst="B")
        kperp4 = 2 * math.pi * 4.0 / (n * s.dx)
        kappa4 = math.sqrt(kperp4 ** 2 + k_warp ** 2)
        uB4_hat = np.abs(np.fft.fftn(uB4))[4, 0, 0]
        pred4 = (4 * math.pi * G) / (2 * kappa4) * \
            (np.abs(np.fft.fftn(sigma4))[4, 0, 0] / s.dx ** 3) \
            * math.exp(-kappa4 * z_sep)
        rel4 = abs(uB4_hat - pred4) / pred4
        ratio_obs = uB_hat / uB4_hat
        ratio_pred = (math.exp(-kappa * z_sep) / kappa) / \
                     (math.exp(-kappa4 * z_sep) / kappa4)

        # Point-source direction regression: a mass at the centre of the
        # transverse grid must pull a test point at +x back toward -x.
        sigma_pt = np.zeros((n, n, n))
        c = n // 2
        sigma_pt[c, c, c] = 1.0
        u_pt = s.field(sigma_pt, src="A", dst="B")
        a_pt = s.accel_field(u_pt)
        a_test_x = float(a_pt[c + 8, c, c, 0])
        assert float(u_pt[c, c, c]) < 0.0, \
            "point-source potential is not negative"
        assert a_test_x < 0.0, \
            f"point-source force is repulsive (a_x={a_test_x:.6e})"
        print(f"  point source: u(0)={float(u_pt[c, c, c]):.6e}  "
              f"a_x(+8dx)={a_test_x:.6e}  (must be negative)")

        print(f"bulk unit test  n={n} nz={nz} k_warp={k_warp} z_sep={z_sep}")
        print(f"  k=1 : |u_B| obs {uB_hat:.6e}  pred {u_pred:.6e}  rel {rel:.3e}")
        print(f"  k=4 : |u_B| obs {uB4_hat:.6e}  pred {pred4:.6e}  rel {rel4:.3e}")
        print(f"  high-k damping ratio obs {ratio_obs:.4f}  pred {ratio_pred:.4f}")
        assert rel < 0.05 and rel4 < 0.05, "bulk solver disagrees with analytic"
        return {"rel_k1": rel, "rel_k4": rel4,
                "damping_ratio_obs": ratio_obs, "damping_ratio_pred": ratio_pred,
                "sign_ok": sign_ok, "a_point_x": a_test_x}


if __name__ == "__main__":
    BulkSolver(32, 1.0 / 32, 24, 1.0, 3.0).unit_test()
    print("bulk unit test passed")
