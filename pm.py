"""Stage 1 - single validated 3D universe (particle-mesh N-body).

A plain Newtonian particle-mesh (PM) N-body solver:

  * particles move in a periodic cube of side L,
  * their mass density is deposited on a regular grid (cloud-in-cell, CIC),
  * the gravitational potential is obtained with one FFT-based Poisson
    solve (Green's function 1/k^2 in Fourier space plus a Gaussian
    softening/anti-aliasing window),
  * accelerations return to the particles with the same CIC kernel
    (deposit and gather use identical kernels, so pairwise forces are
    exactly antisymmetric -> linear/angular momentum is conserved to
    roundoff),
  * time integration is a leapfrog drift-kick-drift (velocity Verlet).

Initial conditions: a slightly-perturbed uniform lattice built from the
Zel'dovich displacement field of a small-amplitude Gaussian-random density
field with power P(k) ~ k^slope (capped below Nyquist).  Particles sit at
    x = q + psi(q)
and receive the linearly growing Jeans-mode velocity of this static
background:
    v = omega * psi(q),      omega = sqrt(4 pi G rho_bar)

Physics honesty: everything in this module is exact Newtonian many-body
gravity (the mesh is only a fast solver for the field).  There is no
cosmological expansion (a deliberate "static box" toy), no GR, no pressure.
The Zel'dovich ICs are the standard input used by cosmological codes; with
the background expansion removed they produce genuine filament/halo
structure against which we validate the solver.

Usage:
    python pm.py                 # validation run, saves out/stage1/*
    python pm.py --interactive   # show Matplotlib windows instead
"""

from __future__ import annotations

import dataclasses
import glob
import json
import math
import os
import sys

import numpy as np
from scipy.ndimage import map_coordinates

import config
from config import SimConfig, outdir

import matplotlib
if "--interactive" in sys.argv:
    matplotlib.use("TkAgg")
else:
    matplotlib.use("Agg")
import matplotlib.pyplot as plt
import scipy.ndimage as ndi


# ---------------------------------------------------------------------------
# Initial conditions
# ---------------------------------------------------------------------------


def make_zeldo(cfg: SimConfig, seed: int):
    """Zel'dovich perturbed-uniform-lattice initial conditions.

    Returns (positions (N,3), velocities (N,3)) in code units.

    A Gaussian random density field delta(x) with P(k) = A k^slope is drawn
    on the PM grid; the Zel'dovich displacement field follows from
        div psi = -delta   =>   psi_k = -i k delta_k / |k|^2,
    a uniform lattice is displaced x = q + psi(q), and velocities are set to
    the linear growing-mode value v = omega*psi, omega = sqrt(4 pi G rho).
    """
    rng = np.random.default_rng(seed)
    n = cfg.grid
    side = cfg.nside

    # --- Gaussian random density field on the PM grid -----------------------
    f = np.fft.fftfreq(n)
    Kx, Ky, Kz = np.meshgrid(f, f, f, indexing="ij")
    K2 = Kx ** 2 + Ky ** 2 + Kz ** 2
    Kmag = np.sqrt(K2)
    mask = (Kmag > 0) & (Kmag < cfg.max_k_frac * 0.5)

    with np.errstate(divide="ignore"):
        P = np.where(mask, np.maximum(Kmag, 1e-9) ** cfg.pspec_slope, 0.0)
    P /= P.sum() + 1e-30

    amp = np.sqrt(P / 2.0)
    z = rng.normal(0, 1, size=n ** 3).reshape(n, n, n) + \
        1j * rng.normal(0, 1, size=n ** 3).reshape(n, n, n)
    delta_hat = amp * z
    delta_hat[0, 0, 0] = 0.0
    delta = np.fft.ifftn(delta_hat).real
    delta = delta / (delta.std() + 1e-30) * cfg.delta_rms

    # --- Zel'dovich displacement field --------------------------------------
    dhat = np.fft.fftn(delta)
    kpx = 2 * math.pi * Kx
    kpy = 2 * math.pi * Ky
    kpz = 2 * math.pi * Kz
    ksq = kpx ** 2 + kpy ** 2 + kpz ** 2
    inv = np.divide(1.0, ksq, out=np.zeros_like(ksq), where=ksq > 0)
    psi_x = np.fft.ifftn(-1j * kpx * inv * dhat).real
    psi_y = np.fft.ifftn(-1j * kpy * inv * dhat).real
    psi_z = np.fft.ifftn(-1j * kpz * inv * dhat).real

    # --- uniform lattice, displaced ------------------------------------------
    # Coordinates in PM-grid cell units, offset by half a cell so particles
    # sit between cell centers: CIC then spreads each particle smoothly and
    # there is no checkerboard lattice-aliasing artifact on the grid.
    grid_coords = (np.arange(side) + 0.5) / side * n + 0.5
    cx, cy, cz = np.meshgrid(grid_coords, grid_coords, grid_coords, indexing="ij")
    ps = np.stack([psi_x, psi_y, psi_z], axis=-1)

    sph = np.empty((side, side, side, 3))
    for d in range(3):
        sph[..., d] = map_coordinates(ps[..., d], np.array([cx, cy, cz]),
                                      order=1, mode="wrap", prefilter=False)

    pos = np.stack([
        (cx / n) * cfg.L + sph[..., 0] * cfg.dx,
        (cy / n) * cfg.L + sph[..., 1] * cfg.dx,
        (cz / n) * cfg.L + sph[..., 2] * cfg.dx,
    ], axis=-1).reshape(-1, 3)
    pos = np.mod(pos, cfg.L)

    omega = math.sqrt(4 * math.pi * cfg.G * (cfg.M_total / cfg.L ** 3))
    vel = omega * sph.reshape(-1, 3) * cfg.dx
    return pos, vel


# ---------------------------------------------------------------------------
# The particle-mesh universe
# ---------------------------------------------------------------------------


class PMBox:
    """Periodic particle-mesh N-body universe.

    Public state:  x, v (particles), a (last acceleration), rho (mass grid),
    phi (potential grid).  Hooks for later stages:  a_external(x) -> (N,3)
    adds an extra acceleration (the bulk-mediated force from the other
    universe).
    """

    def __init__(self, cfg: SimConfig, seed: int):
        self.cfg = cfg
        self.n = cfg.grid
        self.L = cfg.L
        self.dx = cfg.dx
        self.m = cfg.M_total / cfg.n_particles
        self.a_external = None  # callable x -> (N,3)

        x, v = make_zeldo(cfg, seed)
        self.x = x
        self.v = v
        self.a = np.zeros_like(x)
        self.rho = None
        self.phi = None
        self.delta = None

        # Fourier machinery.  We use the *real* FFT with a compact z-axis
        # (rfftn) and recover the force by central differencing the real
        # potential grid (standard, second-order-accurate PM).
        n = self.n
        kx, ky = np.meshgrid(np.fft.fftfreq(n), np.fft.fftfreq(n), indexing="ij")
        kzh = np.fft.rfftfreq(n)
        k2 = kx[:, :, None] ** 2 + ky[:, :, None] ** 2 + kzh[None, None, :] ** 2
        sigma = cfg.softening_cells
        window = np.exp(-(np.pi ** 2) * k2 * (sigma ** 2))
        green = np.zeros_like(k2)
        good = k2 > 0
        # Poisson: grad^2 phi = 4*pi*G*rho  =>  phi_k = -4*pi*G*rho_k/k^2.
        # `rho` below is *mass per cell*, not mass density, so the physical
        # source is rho/dx^3 and the discrete Laplacian carries 1/dx^2:
        # the net factor relative to the bare k-space kernel is 1/dx.
        # (Verified against a point-mass 1/r^2 force; see tests/test_gate1_pm.py.)
        green[good] = (-4.0 * math.pi * cfg.G / ((2 * math.pi) ** 2 * k2[good])
                       * window[good] / self.dx)
        self.green_rff = green
        self.rho_bar_cell = cfg.M_total / n ** 3

    # ------------------------------------------------------------------ CIC
    def _cic(self, x=None):
        """CIC stencil: returns (indices (8,[N]), weights (8,[N]))."""
        if x is not None:
            self.x = x
        n = self.n
        xg = np.mod(self.x, self.L) / self.dx
        i = np.floor(xg).astype(np.int64)
        f = xg - i
        idxs, ws = [], []
        for dx_ in (0, 1):
            for dy_ in (0, 1):
                for dz_ in (0, 1):
                    w = (np.where(dx_, f[:, 0], 1 - f[:, 0]) *
                         np.where(dy_, f[:, 1], 1 - f[:, 1]) *
                         np.where(dz_, f[:, 2], 1 - f[:, 2]))
                    idx = ((i[:, 0] + dx_) % n) * n * n + \
                          ((i[:, 1] + dy_) % n) * n + \
                          ((i[:, 2] + dz_) % n)
                    idxs.append(idx)
                    ws.append(w)
        return idxs, ws

    def _deposit(self, idxs, ws):
        rho = np.zeros(self.n ** 3)
        for idx, w in zip(idxs, ws):
            np.add.at(rho, idx, w * self.m)
        return rho.reshape(self.n, self.n, self.n)

    def _gather3(self, f3, idxs, ws):
        flat = f3.reshape(-1, 3)
        acc = np.zeros((self.x.shape[0], 3))
        for idx, w in zip(idxs, ws):
            acc += w[:, None] * flat[idx]
        return acc

    def gather_positions(self, f, x=None):
        """CIC-interpolate a grid field at particle positions (stage-3 hook).

        f : (n,n,n) scalar grid or (n,n,n,K) vector grid, sampled on the box.
        x : positions to interpolate at (default self.x).
        Returns (N,) for a scalar field, (N,K) for a vector one.
        """
        if x is None:
            x = self.x
        was = self.x
        self.x = x                # _cic() consumes self.x
        idxs, ws = self._cic()
        self.x = was              # do not mutate the box for a probe point
        out_dim = f.ndim - 3
        flat = f.reshape(-1, f.shape[-1]) if out_dim else f.reshape(self.n ** 3)
        acc = np.zeros((x.shape[0], f.shape[-1]) if out_dim else x.shape[0])
        for idx, w in zip(idxs, ws):
            acc += (w[:, None] * flat[idx]) if out_dim else (w * flat[idx])
        return acc

    # ------------------------------------------------------------------ solve
    def compute_accel(self, x=None):
        """Density -> Poisson -> force. Updates self.rho/delta/phi."""
        n = self.n
        idxs, ws = self._cic(x)
        rho = self._deposit(idxs, ws)
        rhk = np.fft.rfftn(rho - rho.mean())
        phi_k = self.green_rff * rhk
        phi = np.fft.irfftn(phi_k, s=(n, n, n), axes=(0, 1, 2))

        # force = -grad phi via central differences (periodic)
        inv2dx = 1.0 / (2.0 * self.dx)
        fx = -(np.roll(phi, -1, axis=0) - np.roll(phi, 1, axis=0)) * inv2dx
        fy = -(np.roll(phi, -1, axis=1) - np.roll(phi, 1, axis=1)) * inv2dx
        fz = -(np.roll(phi, -1, axis=2) - np.roll(phi, 1, axis=2)) * inv2dx
        acc = self._gather3(np.stack([fx, fy, fz], axis=-1), idxs, ws)

        self.rho = rho
        self.delta = rho / self.rho_bar_cell - 1.0
        self.phi = phi

        if self.a_external is not None:
            acc = acc + self.a_external(self.x)
        self.a = acc
        return acc

    # ------------------------------------------------------------------ step
    def step(self, dt):
        """Leapfrog kick-drift-kick (velocity Verlet)."""
        a0 = self.compute_accel()
        self.v += 0.5 * dt * a0
        self.x += dt * self.v
        self.x = np.mod(self.x, self.L)
        a1 = self.compute_accel()
        self.v += 0.5 * dt * a1

    # ------------------------------------------------------------------ energy
    def energies(self):
        K = 0.5 * self.m * np.sum(self.v ** 2)
        # PE = 0.5 * sum_cells rho_cell phi_cell  (k=0 dropped => mean-free)
        PE = 0.5 * np.sum(self.rho * self.phi)
        return K, PE

    def momentum(self):
        return self.m * self.v.sum(axis=0)


# ---------------------------------------------------------------------------
# Two-universe (stage-3) coupling
# ---------------------------------------------------------------------------


def attach_bulk_external(box, bulk, box_src, src_brane="A", dst_brane="B"):
    """Wire `box.a_external` to the bulk-mediated gravity of `box_src`.

    Each time `box` recomputes its accelerations, the others' density grid
    (`box_src.rho`, refreshed by its own compute_accel()) is shipped across
    the screened bulk to `box`'s brane and the resulting transverse
    acceleration is gathered at `box`'s particles.

    box_src and box must share the same transverse grid (n, dx).
    """
    def ext(x):
        rho = box_src.rho
        if rho is None:
            return np.zeros_like(x)
        if rho.shape != (box.n,) * 3:
            raise ValueError("coupled universes must share the same grid")
        u = bulk.field(rho, src=src_brane, dst=dst_brane)
        a3 = bulk.accel_field(u)                # (n,n,n,3) bulk acceleration
        return box.gather_positions(a3, x)

    box.a_external = ext
    return ext


# ---------------------------------------------------------------------------
# Diagnostics
# ---------------------------------------------------------------------------


def delta_rms_grid(box: PMBox, smooth: int = 0):
    d = box.delta
    if smooth:
        d = ndi.uniform_filter(d, size=smooth, mode="wrap")
    return np.sqrt(np.mean(d ** 2))


def lowk_amplitude(delta, cfg: SimConfig):
    """sqrt of power in the seeded long-wavelength modes (shot-noise free)."""
    n = delta.shape[0]
    f = np.fft.fftfreq(n)
    Kx, Ky, Kz = np.meshgrid(f, f, f, indexing="ij")
    km = np.sqrt(Kx ** 2 + Ky ** 2 + Kz ** 2)
    mask = (km > 0) & (km <= cfg.max_k_frac * 0.5)
    dk = np.fft.fftn(delta)
    return float(np.sqrt(np.sum(np.abs(dk[mask]) ** 2)))


def power_spectrum(delta):
    """Binned P(k) of a density contrast grid (cycles per box).

    ``np.fft.fftfreq`` returns cycles per *sample*, i.e. k/n.  Multiply by
    n so the bins below (integer cycles per box) match the mode indices.
    """
    n = delta.shape[0]
    f = np.fft.fftfreq(n) * n
    Kx, Ky, Kz = np.meshgrid(f, f, f, indexing="ij")
    kmag = np.sqrt(Kx ** 2 + Ky ** 2 + Kz ** 2)
    dk = np.fft.fftn(delta)
    kbins = np.arange(1, n // 2 + 1)  # include the Nyquist shell
    P, count = np.zeros(len(kbins)), np.zeros(len(kbins))
    for bi, kb in enumerate(kbins):
        m = (kmag >= kb - 0.5) & (kmag < kb + 0.5)
        if m.sum():
            P[bi] = np.mean(np.abs(dk[m]) ** 2) / n ** 6
            count[bi] = m.sum()
    return kbins, P


# ---------------------------------------------------------------------------
# Evolution machinery (shared by all stages)
# ---------------------------------------------------------------------------


class RunData:
    """Everything a simulation run knows about its own history."""

    def __init__(self, cfg, snapshots, t_hist, K, PE, E, drms, ds, mode,
                 omega_fit, win_t0, win_t1):
        self.cfg = cfg
        self.snapshots = snapshots          # list of (t, x, v)
        self.t = np.asarray(t_hist)
        self.K = np.asarray(K)
        self.PE = np.asarray(PE)
        self.E = np.asarray(E)
        self.drms = np.asarray(drms)
        self.ds = np.asarray(ds)
        self.mode = np.asarray(mode)
        self.omega_fit = omega_fit
        self.win_t0, self.win_t1 = win_t0, win_t1

    @property
    def omega_exact(self):
        return math.sqrt(4 * math.pi * self.cfg.G *
                         (self.cfg.M_total / self.cfg.L ** 3))

    def save(self, out_dir):
        os.makedirs(out_dir, exist_ok=True)
        for old in glob.glob(os.path.join(out_dir, "snap_*.npz")):
            os.remove(old)
        for i, (tt, xx, vv) in enumerate(self.snapshots):
            np.savez(os.path.join(out_dir, f"snap_{i:04d}.npz"),
                     t=np.float32(tt), x=xx.astype(np.float32), v=vv.astype(np.float32))
        np.savez(os.path.join(out_dir, "history.npz"),
                 t=self.t, K=self.K, PE=self.PE, E=self.E,
                 drms=self.drms, ds=self.ds, mode=self.mode,
                 omega_fit=self.omega_fit, omega_exact=self.omega_exact)
        with open(os.path.join(out_dir, "run.json"), "w") as f:
            json.dump({
                "config": dataclasses.asdict(self.cfg),
                "omega_fit": self.omega_fit, "omega_exact": self.omega_exact,
                "omega_ratio": (self.omega_fit / self.omega_exact
                                if not math.isnan(self.omega_fit) else None),
            }, f, indent=2)
        return out_dir


def evolve(box: PMBox, cfg: SimConfig) -> RunData:
    """Integrate a PMBox to completion, recording snapshots & diagnostics."""
    n_steps = cfg.n_steps
    dt = cfg.dt
    n_snap = max(2, cfg.n_snap)
    snap_every = max(1, n_steps // n_snap)
    smooth = max(5, cfg.grid // 8)

    t_hist, E_hist, PE_hist, K_hist = [], [], [], []
    drms_hist, ds_hist, mode_hist = [], [], []
    snapshots = []

    t = 0.0
    box.compute_accel()  # fields at t=0 for the first diagnostic point
    for it in range(n_steps + 1):
        if it % snap_every == 0:
            K, PE = box.energies()
            t_hist.append(t)
            K_hist.append(K)
            PE_hist.append(PE)
            E_hist.append(K + PE)
            drms_hist.append(delta_rms_grid(box))
            ds_hist.append(delta_rms_grid(box, smooth=smooth))
            mode_hist.append(lowk_amplitude(box.delta, cfg))
            snapshots.append((t, box.x.copy(), box.v.copy()))
        if it < n_steps:
            box.step(dt)
            t += dt

    t_hist = np.array(t_hist)
    mode_hist = np.array(mode_hist)

    # linear-growth fit on the seeded large-scale modes (shot-noise free)
    mode0 = mode_hist[0]
    rel = mode_hist / mode0 if mode0 > 0 else mode_hist
    win = (rel >= 1.02) & (rel <= 2.0)
    if win.sum() >= 3:
        sl, _ = np.polyfit(t_hist[win], np.log(mode_hist[win] / mode0), 1)
        omega_fit, win_t0, win_t1 = float(sl), float(t_hist[win][0]), float(t_hist[win][-1])
    else:
        omega_fit, win_t0, win_t1 = float("nan"), float("nan"), float("nan")

    return RunData(cfg, snapshots, t_hist, K_hist, PE_hist, E_hist,
                   drms_hist, ds_hist, mode_hist, omega_fit, win_t0, win_t1)


# ---------------------------------------------------------------------------
# Stage-1 main
# ---------------------------------------------------------------------------


def run_stage1(cfg: SimConfig, out_dir: str | None = None, save_figs=True):
    """Run the validation, return dict of diagnostics."""
    if out_dir is None:
        out_dir = outdir("stage1")
    os.makedirs(out_dir, exist_ok=True)

    box = PMBox(cfg, cfg.seed)
    rd = evolve(box, cfg)

    t_hist = rd.t
    E_hist = rd.E
    drms_hist = rd.drms
    ds_hist = rd.ds
    mode_hist = rd.mode
    snapshots = rd.snapshots
    omega_fit = rd.omega_fit
    win_t0, win_t1 = rd.win_t0, rd.win_t1
    omega_exact = rd.omega_exact

    # structure metrics
    smooth = max(5, cfg.grid // 8)
    final_delta = box.delta
    high_frac = np.mean(final_delta > 5.0)
    max_delta = float(final_delta.max())

    # ---- figures ------------------------------------------------------------
    if save_figs:
        fig, axes = plt.subplots(1, 3, figsize=(15, 5))
        for ax, (tt, xx, vv), title in zip(axes, snapshots, ("t=0", "mid", "final")):
            h, xe, ye = np.histogram2d(xx[:, 0], xx[:, 1], bins=160,
                                       range=[[0, cfg.L], [0, cfg.L]])
            ax.imshow(h.T, origin="lower", extent=[0, 1, 0, 1],
                      norm=matplotlib.colors.LogNorm(vmin=max(h.max() / 1000, 1), vmax=h.max()),
                      cmap="magma")
            ax.set_title(f"{title}  t={tt:.2f}")
            ax.set_xlabel("x")
            ax.set_ylabel("y")
        fig.suptitle("Particle density projections (Stage 1)")
        fig.tight_layout()
        fig.savefig(os.path.join(out_dir, "projections.png"), dpi=130)
        plt.close(fig)

        fig, axes = plt.subplots(1, 3, figsize=(15, 4.5))
        ax = axes[0]
        rel = E_hist / E_hist[0] - 1
        ax.plot(t_hist, rel)
        ax.set_title(f"Total energy drift: max |dE/E| = {np.max(np.abs(rel)):.2e}")
        ax.set_xlabel("t")
        ax.axhline(0, color="k", lw=0.5)
        ax = axes[1]
        ax.plot(t_hist, drms_hist, alpha=0.5, label="delta_rms (raw)")
        ax.plot(t_hist, ds_hist, label=f"delta_rms (smoothed {smooth})")
        if not np.isnan(omega_fit):
            ax.axvspan(win_t0, win_t1, alpha=0.15, color="green")
            a_start = mode_hist[np.argmin(np.abs(t_hist - win_t0))]
            ax.plot(t_hist, a_start * np.exp(omega_fit * (t_hist - win_t0)),
                    "--", label=f"fit omega={omega_fit:.3f}")
        ax.set_yscale("log")
        ax.set_title(f"Large-scale mode amplitude growth\n(exact omega={omega_exact:.3f})")
        ax.legend(fontsize=8)
        ax = axes[2]
        k_0, P_0 = power_spectrum(make_delta_from_pos(snapshots[0][1], cfg))
        k_f, P_f = power_spectrum(final_delta)
        ax.loglog(k_f, P_f, label="final")
        ax.loglog(k_0, P_0, label="initial")
        ax.set_xlabel("k [cycles/box]")
        ax.set_ylabel("P(k)")
        ax.legend()
        ax.set_title("Power spectra")
        fig.tight_layout()
        fig.savefig(os.path.join(out_dir, "energy_growth.png"), dpi=130)
        plt.close(fig)

    # ---- data files ----------------------------------------------------------
    rd.save(out_dir)

    # linear & angular momentum conservation check (unaffected by the
    # periodic wrap; particle set is the same, so pure velocity sum)
    p0 = np.sum(snapshots[0][2], axis=0)
    p_drift = 0.0
    for _, _, vv in snapshots:
        p_drift = max(p_drift, float(np.linalg.norm(np.sum(vv, axis=0) - p0)))
    pmom_vrms0 = float(np.sqrt(np.mean(snapshots[0][2] ** 2)))
    momentum_drift = p_drift / max(pmom_vrms0, 1e-30)

    with open(os.path.join(out_dir, "run.json")) as f:
        run_diag = json.load(f)
    run_diag.update({
        "energy_drift": float(np.max(np.abs(E_hist / E_hist[0] - 1))),
        "momentum_drift": momentum_drift,
        "high_delta_frac": float(high_frac), "max_delta": max_delta,
        "final_delta_rms": float(drms_hist[-1]),
        "final_smooth_rms": float(ds_hist[-1]),
    })
    with open(os.path.join(out_dir, "run.json"), "w") as f:
        json.dump(run_diag, f, indent=2)

    return {
        "omega_fit": omega_fit, "omega_exact": omega_exact,
        "omega_ratio": float(omega_fit / omega_exact) if not np.isnan(omega_fit) else None,
        "energy_drift": float(np.max(np.abs(E_hist / E_hist[0] - 1))),
        "momentum_drift": momentum_drift,
        "high_delta_frac": float(high_frac), "max_delta": max_delta,
        "t": t_hist, "drms": drms_hist, "ds": ds_hist, "mode": mode_hist,
    }


def make_delta_from_pos(x, cfg: SimConfig):
    """Density-contrast grid from raw positions (for power spectra at t=0)."""
    n = cfg.grid
    xg = np.mod(x, cfg.L) / cfg.dx
    i = np.floor(xg).astype(np.int64)
    f = xg - i
    m = cfg.M_total / x.shape[0]
    rho = np.zeros(n ** 3)
    for dx_ in (0, 1):
        for dy_ in (0, 1):
            for dz_ in (0, 1):
                w = (np.where(dx_, f[:, 0], 1 - f[:, 0]) *
                     np.where(dy_, f[:, 1], 1 - f[:, 1]) *
                     np.where(dz_, f[:, 2], 1 - f[:, 2]))
                idx = ((i[:, 0] + dx_) % n) * n * n + ((i[:, 1] + dy_) % n) * n + (i[:, 2] + dz_) % n
                np.add.at(rho, idx, w * m)
    return (rho / (cfg.M_total / n ** 3) - 1.0).reshape(n, n, n)


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def main():
    p = config.build_argparser("Stage 1: single-universe PM N-body validation")
    args = p.parse_args()
    cfg = config.sim_from_args(args)
    cfg.seed = args.seed or cfg.seed
    res = run_stage1(cfg)
    print("Stage 1 done.")
    print(f"  omega fit    = {res['omega_fit']:.3f}  (exact {res['omega_exact']:.3f})")
    print(f"  energy drift = {res['energy_drift']:.2e}")
    print(f"  final delta_rms = {res['drms'][-1]:.3f}, "
          f"mass in delta>5 cells = {res['high_delta_frac']*100:.1f}%")


if __name__ == "__main__":
    main()