"""Recalibrate the Gate-2 coupling control after the 1/dx^3 bulk fix."""
from __future__ import annotations

import math
import os

import numpy as np

from config import SimConfig, BulkConfig
from pm import PMBox, make_delta_from_pos
import stage3

cfg = SimConfig(grid=32, nside=16, dt=0.02, delta_rms=0.08, seed=42, n_snap=4)


def bragg_ratio(delta, nside=16):
    n = delta.shape[0]
    dh = np.fft.fftn(delta)
    kp = min(int(nside), n // 2)
    f = np.fft.fftfreq(n) * n
    KX, KY, KZ = np.meshgrid(f, f, f, indexing="ij")
    km = np.sqrt(KX ** 2 + KY ** 2 + KZ ** 2)
    shell = (km > 0.7 * kp) & (km < 1.3 * kp)
    shell &= ~(((np.abs(KX) > 0.9 * kp) & (np.abs(KY) < 1) & (np.abs(KZ) < 1)) |
               ((np.abs(KY) > 0.9 * kp) & (np.abs(KX) < 1) & (np.abs(KZ) < 1)) |
               ((np.abs(KZ) > 0.9 * kp) & (np.abs(KX) < 1) & (np.abs(KY) < 1)))
    peak = float(abs(dh[kp, 0, 0]) ** 2)
    bg = float(np.median(np.abs(dh[shell]) ** 2)) + 1e-30
    return peak / bg


def smoothed_var(delta, r=5):
    n = delta.shape[0]
    x = np.arange(n)
    X, Y, Z = np.meshgrid(x, x, x, indexing="ij")
    g = np.exp(-0.5 * ((X - n // 2) ** 2 + (Y - n // 2) ** 2
                       + (Z - n // 2) ** 2) / r ** 2)
    k = np.fft.fftn(g)
    d = np.fft.fftn(delta)
    return float(np.var(np.fft.ifftn(d * k).real))


for gamma in (0.0, 0.002, 0.005, 0.01, 4.0):
    b = BulkConfig(nz=8, z_sep=0.3, k_warp=3.0, coupling_strength=gamma,
                   pad_efolds=4.0)
    base = f"out/probe5_coup_{gamma:g}"
    diag = stage3.run_coupled(cfg, b, seed_b=1042, out_base=base,
                              n_steps=60, save_figs=False, tag=f"c{gamma:g}")
    out = {}
    for u_ in ("A", "B"):
        snaps = sorted(f for f in os.listdir(os.path.join(base, f"run{u_}"))
                       if f.startswith("snap_") and f.endswith(".npz"))
        with np.load(os.path.join(base, f"run{u_}", snaps[-1])) as z:
            x = z["x"].astype(float)
        d = make_delta_from_pos(x, cfg)
        out[u_] = (bragg_ratio(d), smoothed_var(d))
    h = np.load(os.path.join(base, "coupling_history.npz"))
    kb, Pu = h["kbins"], h["Pu"]
    p1 = Pu[np.argmin(np.abs(kb - 1))]
    p16 = Pu[np.argmin(np.abs(kb - 16))]
    print(f"gamma={gamma:6.2f} u_rms={diag['u_rms_final']:.3e} "
          f"A=({out['A'][0]:.3f},{out['A'][1]:.6f}) "
          f"B=({out['B'][0]:.3f},{out['B'][1]:.6f}) "
          f"P16/P1={p16 / p1:.3e} corr={diag['cross_corr_final']:+.4f}")
