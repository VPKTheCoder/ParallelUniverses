"""Gate 4 measurement probe: what is actually observable?

The old Gate-4 test used max |xB - xB_iso|, but the bulk force on B is
dominated by A's star monopole, which accelerates B's star and planet almost
equally: that is a *common-mode* box displacement, not an orbital signature.
The physical observable is the change of B's internal relative orbit

    d_B(t) = x_planet(t) - x_star(t),

compared with the isolated control.  This probe measures both, plus the
precession shift and the joint energy including U_cross, before any tolerance
is written down.
"""
from __future__ import annotations

import math
import os

import numpy as np

from config import OrbitConfig, BulkConfig
from bulk import BulkSolver
import nbody


def minimg(d, L=1.0):
    return d - L * np.round(d / L)


def make_bulk(cfg, gamma):
    b = BulkConfig(nz=6, z_sep=0.3, k_warp=3.0, pad_efolds=4.0,
                   coupling_strength=gamma)
    return BulkSolver(cfg.grid, cfg.dx, b.nz, b.z_sep, b.k_warp,
                      G=cfg.G, gamma=gamma, pad_efolds=b.pad_efolds)


def cross_accel_decomposition(cfg, gamma):
    """At t=0: cross acceleration on each B body from A, split into the
    common mode (mean over B) and the differential (star vs planet)."""
    UA = nbody.build_universe_a(cfg)
    UB = nbody.build_universe_b(cfg)
    UA.deposit(); UB.deposit()
    bulk = make_bulk(cfg, gamma)
    uBA = bulk.field(UA.rho, "A", "B")
    a = UB.gather_positions(bulk.accel_field(uBA))
    common = 0.5 * (a[0] + a[1])
    diff = a[1] - a[0]
    return a, common, diff


def joint_energy(cfg, xA, vA, xB, vB, bulk, workers):
    UA, UB = workers
    UA.x, UA.v = np.array(xA, float), np.array(vA, float)
    UB.x, UB.v = np.array(xB, float), np.array(vB, float)
    EA = UA.energy()
    EB = UB.energy()
    rA = UA.deposit()
    rB = UB.deposit()
    uAB = bulk.field(rB, "B", "A")
    uBA = bulk.field(rA, "A", "B")
    Uc = 0.5 * (float(np.sum(rA * uAB)) + float(np.sum(rB * uBA)))
    return EA + EB + Uc, EA, EB, Uc


def run_one(cfg, gamma, n_orbits, a=0.06, e=0.25):
    P = 2 * math.pi * math.sqrt(a ** 3 / (cfg.G * (cfg.mass_star + 2e-4)))
    n_steps = int((n_orbits + 0.5) * P / cfg.dt)
    bulk = make_bulk(cfg, gamma)
    UA0, UB0 = nbody.build_universe_a(cfg), nbody.build_universe_b(cfg)
    res = nbody.run_pair(UA0, UB0, bulk, cfg, n_steps=n_steps,
                         snap_every=1, control_B=True)

    xA, vA = res["xA"], res["vA"]
    xB, vB = res["xB"], res["vB"]
    xBi = res["xB_iso"]

    # relative orbits
    d_c = minimg(xB[:, 1, :] - xB[:, 0, :], cfg.L)
    d_i = minimg(xBi[:, 1, :] - xBi[:, 0, :], cfg.L)
    dd = minimg(d_c - d_i, cfg.L)

    # old, common-mode-dominated observable
    box_dev = minimg(xB - xBi, cfg.L)

    # precession (interpolated apsides)
    ser_c = nbody.periapsis_series(xB[:, 1, :], xB[:, 0, :], cfg.dt, L=cfg.L)
    ser_i = nbody.periapsis_series(xBi[:, 1, :], xBi[:, 0, :], cfg.dt, L=cfg.L)
    om_c, sc = nbody.precession_per_orbit(ser_c)
    om_i, si = nbody.precession_per_orbit(ser_i)

    # joint energy at a subset of snapshots
    sub = np.arange(0, len(xA), max(1, len(xA) // 180))
    if sub[-1] != len(xA) - 1:
        sub = np.append(sub, len(xA) - 1)
    workers = (nbody.build_universe_a(cfg), nbody.build_universe_b(cfg))
    E, EA, EB, Uc = [], [], [], []
    for i in sub:
        e_tot, ea, eb, uc = joint_energy(cfg, xA[i], vA[i], xB[i], vB[i],
                                        bulk, workers)
        E.append(e_tot); EA.append(ea); EB.append(eb); Uc.append(uc)
    E, EA, EB, Uc = map(np.asarray, (E, EA, EB, Uc))
    scale = abs(EA[0]) + abs(EB[0]) + abs(Uc[0])
    dE = float(np.max(np.abs(E - E[0])) / scale)

    return {
        "gamma": gamma, "P": P, "steps": n_steps,
        "box_dev": float(np.abs(box_dev).max()),
        "rel_dev": float(np.abs(dd).max()),
        "rel_dev_rms": float(np.sqrt(np.mean(np.sum(dd ** 2, axis=1)))),
        "prec_c": om_c, "prec_i": om_i, "prec_std_c": sc,
        "delta_prec": om_c - om_i,
        "E_drift": dE,
        "Uc0": float(Uc[0]),
        "scale": float(scale),
        "t": res["t"],
        "d_c": d_c, "d_i": d_i, "dd": dd,
    }


def main():
    cfg = OrbitConfig(dt=1e-4)
    print("cross-acceleration decomposition at t=0 (B bodies from A):")
    print(" gamma    |a_star|     |a_planet|   |common|     |differential|")
    for g in (0.25, 0.5, 1.0, 2.0):
        a, c, dd = cross_accel_decomposition(cfg, g)
        print(f"{g:6.2f}  {np.linalg.norm(a[0]):.6e}  {np.linalg.norm(a[1]):.6e}"
              f"  {np.linalg.norm(c):.6e}  {np.linalg.norm(dd):.6e}")

    print("\norbital runs, 2.5 periods, dt=1e-4:")
    rows = []
    for g in (0.0, 0.25, 0.5, 1.0, 2.0):
        r = run_one(cfg, g, n_orbits=2)
        rows.append(r)
        print(f" gamma={g:5.2f} box_dev={r['box_dev']:.3e} "
              f"rel_dev={r['rel_dev']:.3e} rel_rms={r['rel_dev_rms']:.3e} "
              f"prec_c={r['prec_c']:+.5f} prec_i={r['prec_i']:+.5f} "
              f"dprec={r['delta_prec']:+.5f} dE={r['E_drift']:.2e} "
              f"Uc0={r['Uc0']:.4e}")

    gs = np.array([r["gamma"] for r in rows[1:]])
    for key in ("rel_dev", "box_dev"):
        ys = np.array([r[key] for r in rows[1:]])
        coef = np.polyfit(gs, ys, 1)
        pred = np.polyval(coef, gs)
        ss_res = float(np.sum((ys - pred) ** 2))
        ss_tot = float(np.sum((ys - ys.mean()) ** 2))
        r2 = 1 - ss_res / ss_tot if ss_tot > 0 else float("nan")
        print(f"\n{key}: slope={coef[0]:.3e} intercept={coef[1]:.3e} "
              f"R2={r2:.8f}")
        print("  y/gamma:", np.round(ys / gs, 6))

    ys = np.array([r["delta_prec"] for r in rows[1:]])
    coef = np.polyfit(gs, ys, 1)
    pred = np.polyval(coef, gs)
    r2 = 1 - float(np.sum((ys - pred) ** 2)) / float(np.sum((ys - ys.mean()) ** 2))
    print(f"\ndelta_prec: slope={coef[0]:.3e} intercept={coef[1]:.3e} R2={r2:.6f}")
    print("  y/gamma:", np.round(ys / gs, 6))

    # save the overlay data
    os.makedirs("out/gate4", exist_ok=True)
    np.savez("out/gate4/probe_overlay.npz",
             t=rows[0]["t"],
             **{f"d_c_g{r['gamma']:g}": r["d_c"] for r in rows},
             **{f"d_i_g{r['gamma']:g}": r["d_i"] for r in rows},
             **{f"dd_g{r['gamma']:g}": r["dd"] for r in rows})
    print("\nwrote out/gate4/probe_overlay.npz")


if __name__ == "__main__":
    main()
