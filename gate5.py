"""Gate 5 case generator for the blind B-only tidal reconstruction.

Protocol: `GATE5_PREREGISTRATION.md`.  This module builds the 48 pre-registered
cases, runs the coupled orbital model with the exact periodic screened-5D
kernel, and writes:

    out/gate5/blind.npz   id, d, d0, v0, dt, mu          (reconstructor input)
    out/gate5/truth.npz   id, gamma, A_true, T_true       (unblinding only)

The blind file contains **no** A state, no gamma, and no truth.  The
reconstructor (`gate5_reconstruct.py`) is a separate numpy-only program.

The geometry randomization is the pre-registered one: translate A so its star
is 0.35-0.55 from B's star, rotate A's planets about A's star, rotate B's
relative orbit about B's star.  A rigid translation in the periodic box is a
physical re-sampling of the A-B separation.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import time

import numpy as np

from config import OrbitConfig
from pairbulk import PairBulk
import nbody


G = 0.25
K_WARP = 3.0
Z_SEP = 0.3
DT = 1e-4
A_ORBIT = 0.06
E_ORBIT = 0.25
M_STAR = 1.0
M_PLANET = 2e-4
MU = G * (M_STAR + M_PLANET)
L = 1.0

# Case order is shuffled before ids are assigned, so an id does not encode the
# gamma set.  The permutation seed is written to generation.json (never to the
# blind file).  This was fixed before any blind data file was written: the
# first attempt stopped after two cases, before run_all reached its save step.
ID_PERMUTATION_SEED = 20261103

# Pre-registered sets (GATE5_PREREGISTRATION.md section 4).
CASE_SETS = [
    ("null", 0.00, list(range(5000, 5016))),
    ("weak", 0.05, list(range(6000, 6008))),
    ("mid", 0.10, list(range(6100, 6108))),
    ("strong", 0.25, list(range(6200, 6208))),
    ("explore_0.5", 0.50, list(range(6300, 6304))),
    ("explore_1.0", 1.00, list(range(6400, 6404))),
]


def period() -> float:
    return 2.0 * math.pi * math.sqrt(A_ORBIT ** 3 / (G * (M_STAR + M_PLANET)))


def _rot_xy(v, phi):
    """Rotate an array (...,3) about z through the origin of its x-y plane."""
    c, s = math.cos(phi), math.sin(phi)
    out = np.array(v, float, copy=True)
    x, y = out[..., 0].copy(), out[..., 1].copy()
    out[..., 0] = c * x - s * y
    out[..., 1] = s * x + c * y
    return out


def _rotate_planets_about_star(U, phi):
    """Rotate every non-star body about body 0, preserving relative orbits."""
    d = U._min_image(U.x - U.x[0])
    v = U.v - U.v[0]
    d, v = _rot_xy(d, phi), _rot_xy(v, phi)
    U.x = np.mod(U.x[0] + d, U.L)
    U.v = U.v[0] + v


def _translate(U, delta):
    U.x = np.mod(U.x + np.asarray(delta, float), U.L)


def tidal_tensor_2x2(pb, x0, xs, ms, gamma, h=1e-4):
    """In-plane Jacobian of gamma * external acceleration at x0 (2x2)."""
    T = np.zeros((3, 3))
    for j in range(3):
        xp = np.array(x0, float)
        xm = np.array(x0, float)
        xp[j] += h
        xm[j] -= h
        ap = pb.force(xp[None, :], xs, ms)[0]
        am = pb.force(xm[None, :], xs, ms)[0]
        T[:, j] = (ap - am) / (2.0 * h)
    T = 0.5 * (T + T.T)
    return gamma * T[:2, :2]


def make_case(pb, seed, gamma):
    """Build one pre-registered case; returns blind row + truth row."""
    rng = np.random.default_rng(seed)
    s = rng.uniform(0.35, 0.55)
    theta = rng.uniform(0.0, 2.0 * math.pi)
    phi_A = rng.uniform(0.0, 2.0 * math.pi)
    phi_B = rng.uniform(0.0, 2.0 * math.pi)

    cfg = OrbitConfig(dt=DT)
    UA = nbody.build_universe_a(cfg)
    UB = nbody.build_universe_b(cfg)

    # Place A's star at the pre-registered separation/direction from B's star.
    x_b = UB.x[0].copy()
    target_a = x_b + np.array([s * math.cos(theta), s * math.sin(theta), 0.0])
    _translate(UA, target_a - UA.x[0])
    _rotate_planets_about_star(UA, phi_A)

    # Rotate B's relative orbit; B's star is unchanged.
    d0 = UB._min_image(UB.x[1] - UB.x[0])
    v0 = UB.v[1] - UB.v[0]
    d0, v0 = _rot_xy(d0, phi_B), _rot_xy(v0, phi_B)
    UB.x[1] = np.mod(UB.x[0] + d0, UB.L)
    UB.v[1] = UB.v[0] + v0

    T_true = tidal_tensor_2x2(pb, UB.x[0], UA.x, UA.m, gamma)
    A_true = float(np.linalg.norm(T_true, "fro"))

    n_steps = int(round(period() / DT))
    res = nbody.run_pair_exact(UA, UB, pb, cfg, n_steps=n_steps,
                               snap_every=1, control_B=False, gamma=gamma)
    xB = res["xB"]
    d = xB[:, 1, :] - xB[:, 0, :]
    d = d - L * np.round(d / L)

    return dict(
        d=d, d0=np.asarray(d0), v0=np.asarray(v0),
        dt=DT, mu=MU, gamma=gamma,
        A_true=A_true, T_true=T_true,
        s=s, theta=theta, phi_A=phi_A, phi_B=phi_B,
    )


def run_all(outdir="out/gate5", pb=None, verbose=True):
    os.makedirs(outdir, exist_ok=True)
    if pb is None:
        pb = PairBulk(L=L, nimg=5)
    rows = []
    t0 = time.time()
    n_total = sum(len(seeds) for _, _, seeds in CASE_SETS)
    k = 0
    for name, gamma, seeds in CASE_SETS:
        for seed in seeds:
            r = make_case(pb, seed, gamma)
            r["set"] = name
            r["seed"] = seed
            rows.append(r)
            if verbose:
                print(f"[{k + 1:2d}/{n_total}] {name:12s} seed={seed} "
                      f"gamma={gamma:4.2f} s={r['s']:.3f} "
                      f"A_true={r['A_true']:.4e} "
                      f"({time.time() - t0:.0f}s)", flush=True)
            k += 1

    # Opaque ids: shuffle the case order so id does not encode the gamma set.
    perm_rng = np.random.default_rng(ID_PERMUTATION_SEED)
    order = perm_rng.permutation(len(rows))
    rows = [rows[i] for i in order]
    for k, r in enumerate(rows):
        r["id"] = f"c{k:03d}"

    ids = np.array([r["id"] for r in rows])
    d = np.stack([r["d"] for r in rows])
    d0 = np.stack([r["d0"] for r in rows])
    v0 = np.stack([r["v0"] for r in rows])
    assert d.shape[1] == len(rows[0]["d"])
    np.savez(os.path.join(outdir, "blind.npz"),
             id=ids, d=d, d0=d0, v0=v0,
             dt=np.array(DT), mu=np.array(MU))
    np.savez(os.path.join(outdir, "truth.npz"),
             id=ids,
             gamma=np.array([r["gamma"] for r in rows]),
             A_true=np.array([r["A_true"] for r in rows]),
             T_true=np.stack([r["T_true"] for r in rows]),
             s=np.array([r["s"] for r in rows]),
             theta=np.array([r["theta"] for r in rows]))
    meta = {
        "protocol": "GATE5_PREREGISTRATION.md",
        "n_cases": len(rows),
        "dt": DT, "mu": MU, "period": period(),
        "sets": {name: {"gamma": g, "seeds": seeds}
                 for name, g, seeds in CASE_SETS},
        "id_permutation_seed": ID_PERMUTATION_SEED,
        "wall_s": time.time() - t0,
        "blind_keys": ["id", "d", "d0", "v0", "dt", "mu"],
    }
    with open(os.path.join(outdir, "generation.json"), "w") as f:
        json.dump(meta, f, indent=2)
    print(f"wrote {outdir}/blind.npz ({len(rows)} cases), truth.npz, "
          f"generation.json in {time.time() - t0:.0f}s")
    return rows


def main():
    p = argparse.ArgumentParser(description="Gate 5 blind case generator")
    p.add_argument("--outdir", default="out/gate5")
    args = p.parse_args()
    run_all(args.outdir)


if __name__ == "__main__":
    main()
