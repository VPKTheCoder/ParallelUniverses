"""Blind B-only reconstruction of an external tidal tensor.

This program is deliberately standalone.  It reads exactly one file,
``blind.npz``, and uses only NumPy.  The blind file contains the observed
relative orbit of B's planet about B's star, the initial relative state, the
time step and ``mu = G (m_star + m_planet)``.  It contains no source-universe
positions, no masses of the source universe, no coupling and no label.

Estimator (fixed in ``GATE5_PREREGISTRATION.md``):

1. integrate the isolated Kepler orbit from ``(d0, v0)`` with the same
   velocity-Verlet staggering and time step, giving ``d_K(t)``;
2. form the residual ``r = d_obs - d_K``;
3. for each in-plane symmetric tensor component ``xx, yy, xy`` integrate the
   linearized relative-orbit equation

       delta_ddot = J_K(t) delta_d + T_j d_K(t),   delta_d(0)=delta_v(0)=0,

   with ``J_K`` the Jacobian of the isolated Kepler acceleration;
4. least-squares fit ``r_xy = sum_j c_j B_j,xy`` and report
   ``T_rec = sum_j c_j T_j``, ``A_rec = ||T_rec||_F``.

No rescaling, clipping or regression against the coupling is performed.  The
program writes ``predictions.csv`` and its SHA256 digest; the digest is frozen
before any unblinding step runs.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import os

import numpy as np


BLIND_KEYS = {"id", "d", "d0", "v0", "dt", "mu"}
BASIS = ("xx", "yy", "xy")

_T_XX = np.array([[1.0, 0.0], [0.0, 0.0]])
_T_YY = np.array([[0.0, 0.0], [0.0, 1.0]])
_T_XY = np.array([[0.0, 1.0], [1.0, 0.0]])
_T_BASIS = {"xx": _T_XX, "yy": _T_YY, "xy": _T_XY}


def kepler_accel(d, mu):
    """Newtonian relative acceleration ``-mu d / |d|^3``."""
    r2 = float(d @ d)
    r = np.sqrt(r2)
    return -mu * d / (r2 * r)


def kepler_jacobian(d, mu):
    """Jacobian of :func:`kepler_accel` with respect to ``d`` (2x2)."""
    r2 = float(d @ d)
    r = np.sqrt(r2)
    return -mu * (np.eye(2) / r ** 3 - 3.0 * np.outer(d, d) / r ** 5)


def integrate_isolated(d0, v0, dt, n_samples, mu):
    """Velocity-Verlet relative orbit with ``n_samples`` samples."""
    d = np.array(d0[:2], dtype=float, copy=True)
    v = np.array(v0[:2], dtype=float, copy=True)
    out = np.empty((n_samples, 2), dtype=float)
    out[0] = d
    a = kepler_accel(d, mu)
    for i in range(1, n_samples):
        v = v + 0.5 * dt * a
        d = d + dt * v
        a = kepler_accel(d, mu)
        v = v + 0.5 * dt * a
        out[i] = d
    return out


def integrate_basis(dk, dt, tensor, mu):
    """Linear response to a constant external tensor, zero initial state."""
    n = dk.shape[0]
    dx = np.zeros(2)
    dv = np.zeros(2)
    out = np.empty((n, 2), dtype=float)
    out[0] = dx
    a = kepler_jacobian(dk[0], mu) @ dx + tensor @ dk[0]
    for i in range(1, n):
        dv = dv + 0.5 * dt * a
        dx = dx + dt * dv
        a = kepler_jacobian(dk[i], mu) @ dx + tensor @ dk[i]
        dv = dv + 0.5 * dt * a
        out[i] = dx
    return out


def estimate_tensor(d_obs, d0, v0, dt, mu):
    """Return recovered in-plane tensor, amplitude and diagnostics.

    Parameters
    ----------
    d_obs : (N,3) observed relative separation.
    d0, v0 : (3,) initial relative state.
    dt : scalar time step.
    mu : scalar ``G (m_star + m_planet)``.
    """
    d_obs = np.asarray(d_obs, dtype=float)
    if d_obs.ndim != 2 or d_obs.shape[1] != 3:
        raise ValueError(f"d_obs must be (N,3), got {d_obs.shape}")
    if np.max(np.abs(d_obs[:, 2])) > 1e-12:
        raise ValueError("observed orbit is not planar in z; estimator is 2D")
    n = d_obs.shape[0]
    dk = integrate_isolated(d0, v0, dt, n, mu)
    residual = (d_obs[:, :2] - dk).reshape(-1)

    basis = []
    for name in BASIS:
        b = integrate_basis(dk, dt, _T_BASIS[name], mu)
        basis.append(b.reshape(-1))
    design = np.stack(basis, axis=1)

    coeff, _, rank, _ = np.linalg.lstsq(design, residual, rcond=None)
    if rank < 3:
        raise RuntimeError(f"tidal basis is rank deficient (rank={rank})")
    fit = design @ coeff
    rms_res = float(np.sqrt(np.mean(residual ** 2)))
    rms_fit = float(np.sqrt(np.mean((residual - fit) ** 2)))
    cond = float(np.linalg.cond(design))

    tensor = (coeff[0] * _T_XX + coeff[1] * _T_YY + coeff[2] * _T_XY)
    amplitude = float(np.linalg.norm(tensor, "fro"))
    return {
        "T_rec": tensor,
        "A_rec": amplitude,
        "cond": cond,
        "rms_residual": rms_res,
        "rms_after_fit": rms_fit,
        "rank": rank,
        "n_samples": n,
    }


def load_blind(path):
    """Load and validate the blind file; reject any extra key."""
    with np.load(path, allow_pickle=False) as z:
        keys = set(z.files)
        if keys != BLIND_KEYS:
            raise ValueError(
                f"blind file keys {sorted(keys)} != {sorted(BLIND_KEYS)}")
        out = {k: z[k] for k in z.files}
    return out


def reconstruct(blind):
    """Reconstruct every case in a loaded blind dict."""
    ids = np.atleast_1d(blind["id"])
    d = np.asarray(blind["d"], dtype=float)
    d0 = np.asarray(blind["d0"], dtype=float)
    v0 = np.asarray(blind["v0"], dtype=float)
    dt = float(blind["dt"])
    mu = float(blind["mu"])
    if d.ndim != 3 or d0.shape != (len(ids), 3) or v0.shape != (len(ids), 3):
        raise ValueError(
            f"bad shapes: id={ids.shape}, d={d.shape}, "
            f"d0={d0.shape}, v0={v0.shape}")
    rows = []
    for k, case_id in enumerate(ids):
        r = estimate_tensor(d[k], d0[k], v0[k], dt, mu)
        rows.append({
            "id": str(case_id),
            "n_samples": r["n_samples"],
            "A_rec": r["A_rec"],
            "Txx_rec": float(r["T_rec"][0, 0]),
            "Tyy_rec": float(r["T_rec"][1, 1]),
            "Txy_rec": float(r["T_rec"][0, 1]),
            "cond": r["cond"],
            "rms_residual": r["rms_residual"],
            "rms_after_fit": r["rms_after_fit"],
        })
    return rows


def write_predictions(rows, path, sha_path):
    fields = ["id", "n_samples", "A_rec", "Txx_rec", "Tyy_rec", "Txy_rec",
              "cond", "rms_residual", "rms_after_fit"]
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for row in rows:
            w.writerow(row)
    digest = hashlib.sha256(open(path, "rb").read()).hexdigest()
    with open(sha_path, "w") as f:
        f.write(digest + "\n")
    return digest


def main():
    p = argparse.ArgumentParser(
        description="Blind B-only tidal-tensor reconstruction")
    p.add_argument("--blind", default="out/gate5/blind.npz")
    p.add_argument("--out", default="out/gate5/predictions.csv")
    p.add_argument("--sha", default="out/gate5/predictions.sha256")
    args = p.parse_args()

    blind = load_blind(args.blind)
    rows = reconstruct(blind)
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    digest = write_predictions(rows, args.out, args.sha)
    print(f"wrote {args.out} ({len(rows)} cases)")
    print(f"sha256 {digest}")


if __name__ == "__main__":
    main()
