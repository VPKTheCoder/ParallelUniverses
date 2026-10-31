"""Driver: counterfactual two-body pair coupled through a scalar bulk wave.

Runs the A/B star-planet pair with and without bulk coupling (gamma=1, 4)
for a few full B-orbits, and reports:
  * apsidal precession of the B planet (coupled vs isolated control),
  * the maximum deviation of the coupled trajectory from the isolated one,
  * energy conservation.

Writes a JSON digest into results/.
"""

from __future__ import annotations

import json
import math
import time

import numpy as np

import nbody
from bulk import BulkSolver
from config import OrbitConfig, BulkConfig


def one_run(gamma, n_orbits=6.0, snap_every=1, log=None) -> dict:
    cfg = OrbitConfig()
    log = log or (lambda *a: None)
    NB = BulkConfig(nz=6, z_sep=0.3, k_warp=3.0, pad_efolds=4.0,
                    coupling_strength=gamma)
    T = 2 * math.pi * math.sqrt((0.06 ** 3) / (cfg.G * (cfg.mass_star + 2e-4)))
    steps_total = max(int(n_orbits * T / cfg.dt), 8)
    bulk = BulkSolver(cfg.grid, cfg.dx, NB.nz, NB.z_sep, NB.k_warp,
                      G=cfg.G, gamma=gamma, pad_efolds=NB.pad_efolds)
    UA, UB = nbody.build_universe_a(cfg), nbody.build_universe_b(cfg)
    log(f"gamma={gamma}: integrating {steps_total} steps ({(steps_total*cfg.dt/T):.1f} B-orbits)")
    t0 = time.time()
    res = nbody.run_pair(UA, UB, bulk, cfg, n_steps=steps_total,
                         control_B=True)
    wall = time.time() - t0
    log(f"  ...done in {wall:.0f}s")

    sp = cfg.dt * steps_total / max(len(res["t"]) - 1, 1)
    ser_c = nbody.periapsis_series(res["xB"][:, 1, :], res["xB"][:, 0, :], sp, L=cfg.L)
    ser_i = nbody.periapsis_series(res["xB_iso"][:, 1, :], res["xB_iso"][:, 0, :], sp, L=cfg.L)
    om_c, st_c = nbody.precession_per_orbit(ser_c)
    om_i, st_i = nbody.precession_per_orbit(ser_i)

    # minimum-image deviation (periodic-correct trajectory distance)
    _d = (res["xB"] - res["xB_iso"]) - cfg.L * np.round((res["xB"] - res["xB_iso"]) / cfg.L)
    dev = float(np.abs(_d).max())
    xB, t = res["xB"], res["t"]

    def tot_E(xp, vp, m):
        m = np.asarray(m, dtype=float)
        K = np.sum(vp * vp * m[None, :, None], axis=(-1, -2)) * 0.5
        PE = np.zeros(len(xp))
        for i in range(xp.shape[1]):
            for j in range(i + 1, xp.shape[1]):
                d = (xp[:, i] - xp[:, j]) - cfg.L * np.round((xp[:, i] - xp[:, j]) / cfg.L)
                r = np.linalg.norm(d, axis=-1)
                r[r == 0] = np.inf
                PE -= cfg.G * m[i] * m[j] / r
        return K + PE

    E = tot_E(res["xA"], res["vA"], [1.0, 2e-4, 1e-4]) + tot_E(res["xB"], res["vB"], [1.0, 2e-4])
    Eb_binding = cfg.G * 1.0 * 2e-4 / (2 * 0.06)        # B pair binding energy
    dE = float(np.max(np.abs(E - E[0])) / Eb_binding)
    dE_abs = float(np.max(np.abs(E - E[0])) / abs(E[0]))

    omega_b_eccentric_deg = [float(math.degrees(a)) for a in ser_c["theta"]]

    return {
        "gamma": gamma,
        "orbits": n_orbits,
        "steps": steps_total,
        "wall_s": round(wall, 1),
        "prec_coupled_deg_orbit": om_c,
        "prec_iso_deg_orbit": om_i,
        "delta_omega_deg_orbit": om_c - om_i,
        "max_dev": dev,
        "dE_rel": dE,
        "dE_abs": dE_abs,
        "xB": xB.tolist(), "t": t.tolist(),
        "xB_iso": res["xB_iso"].tolist(),
        "peri_snap_idx": ser_c["i"].tolist(),
        "omega_deg": omega_b_eccentric_deg,
    }


if __name__ == "__main__":
    import os
    os.makedirs("results", exist_ok=True)
    all_res = []
    for g in (0.0, 4.0):
        r = one_run(g, n_orbits=6, snap_every=1,
                    log=lambda s: print(s, flush=True))
        print(f"gamma={r['gamma']}: prec_coupled={r['prec_coupled_deg_orbit']:+.4f} "
              f"deg/orb, iso={r['prec_iso_deg_orbit']:+.4f}, "
              f"dl_omega={r['delta_omega_deg_orbit']:+.4f} dev={r['max_dev']:.3e} "
              f"wall={r['wall_s']}s dE_rel={r['dE_rel']:.1e}",
              flush=True)
        all_res.append(r)
        with open("results/demo_coupled.json", "w") as f:
            json.dump(all_res, f, indent=2)
    print("wrote results/demo_coupled.json")