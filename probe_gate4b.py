"""Gate 4 probe 2: grid convergence and genuinely physical signatures.

Observables that are *not* box common-mode:
  * apsidal precession shift of B's relative orbit (secular, linear in gamma),
  * change of the osculating semi-major axis and eccentricity of B's
    relative orbit (phase-independent orbital elements),
  * joint energy drift including U_cross, as a function of deposit grid.

The old metric max|xB-xB_iso| is retained only for comparison; it is linear
because it measures the common-mode box displacement, not the orbit.
"""
from __future__ import annotations

import math
import time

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


def elements(d, v, mu):
    r = np.linalg.norm(d, axis=1)
    vsq = np.sum(v * v, axis=1)
    eps = 0.5 * vsq - mu / r
    a = -mu / (2 * eps)
    h = np.cross(d, v)
    h2 = np.sum(h * h, axis=1)
    e = np.sqrt(np.maximum(1 + 2 * eps * h2 / mu ** 2, 0.0))
    return a, e


def joint_energy(cfg, xA, vA, xB, vB, bulk, workers):
    UA, UB = workers
    UA.x, UA.v = np.array(xA, float), np.array(vA, float)
    UB.x, UB.v = np.array(xB, float), np.array(vB, float)
    EA, EB = UA.energy(), UB.energy()
    rA, rB = UA.deposit(), UB.deposit()
    uAB = bulk.field(rB, "B", "A")
    uBA = bulk.field(rA, "A", "B")
    Uc = 0.5 * (float(np.sum(rA * uAB)) + float(np.sum(rB * uBA)))
    return EA + EB + Uc, EA, EB, Uc


def run_one(cfg, gamma, n_orbits=3, a=0.06, e=0.25, energy_every=20):
    P = 2 * math.pi * math.sqrt(a ** 3 / (cfg.G * (cfg.mass_star + 2e-4)))
    n_steps = int((n_orbits + 0.5) * P / cfg.dt)
    bulk = make_bulk(cfg, gamma)
    UA0, UB0 = nbody.build_universe_a(cfg), nbody.build_universe_b(cfg)
    res = nbody.run_pair(UA0, UB0, bulk, cfg, n_steps=n_steps,
                         snap_every=1, control_B=True)
    xA, vA = res["xA"], res["vA"]
    xB, vB, xBi, vBi = res["xB"], res["vB"], res["xB_iso"], res["vB_iso"]

    d_c = minimg(xB[:, 1, :] - xB[:, 0, :], cfg.L)
    d_i = minimg(xBi[:, 1, :] - xBi[:, 0, :], cfg.L)
    v_c = np.gradient(d_c, cfg.dt, axis=0)
    v_i = np.gradient(d_i, cfg.dt, axis=0)
    mu = cfg.G * (cfg.mass_star + 2e-4)
    a_c, e_c = elements(d_c, v_c, mu)
    a_i, e_i = elements(d_i, v_i, mu)

    dd = minimg(d_c - d_i, cfg.L)
    box_dev = minimg(xB - xBi, cfg.L)

    ser_c = nbody.periapsis_series(xB[:, 1, :], xB[:, 0, :], cfg.dt, L=cfg.L)
    ser_i = nbody.periapsis_series(xBi[:, 1, :], xBi[:, 0, :], cfg.dt, L=cfg.L)
    om_c, sc = nbody.precession_per_orbit(ser_c)
    om_i, si = nbody.precession_per_orbit(ser_i)

    sub = np.arange(0, len(xA), energy_every)
    if sub[-1] != len(xA) - 1:
        sub = np.append(sub, len(xA) - 1)
    workers = (nbody.build_universe_a(cfg), nbody.build_universe_b(cfg))
    E, EA, EB, Uc = [], [], [], []
    for i in sub:
        et, ea, eb, uc = joint_energy(cfg, xA[i], vA[i], xB[i], vB[i],
                                      bulk, workers)
        E.append(et); EA.append(ea); EB.append(eb); Uc.append(uc)
    E, EA, EB, Uc = map(np.asarray, (E, EA, EB, Uc))
    scale = abs(EA[0]) + abs(EB[0]) + abs(Uc[0])
    dE = float(np.max(np.abs(E - E[0])) / scale)

    return dict(gamma=gamma, grid=cfg.grid, P=P, dE=dE,
                Uc0=float(Uc[0]), scale=float(scale),
                n_peri=len(ser_c["i"]),
                prec_c=om_c, prec_i=om_i, dprec=om_c - om_i,
                prec_std=sc,
                rel_dev=float(np.abs(dd).max()),
                rel_rms=float(np.sqrt(np.mean(np.sum(dd ** 2, axis=1)))),
                box_dev=float(np.abs(box_dev).max()),
                da_max=float(np.abs(a_c - a_i).max()),
                de_max=float(np.abs(e_c - e_i).max()),
                a_c=a_c, a_i=a_i, e_c=e_c, e_i=e_i)


def fit(gs, ys):
    coef = np.polyfit(gs, ys, 1)
    pred = np.polyval(coef, gs)
    ss_res = float(np.sum((ys - pred) ** 2))
    ss_tot = float(np.sum((ys - ys.mean()) ** 2))
    r2 = 1 - ss_res / ss_tot if ss_tot > 0 else float("nan")
    return coef, r2


def main():
    print("=== grid convergence of joint energy, gamma=1, 2.5 periods ===")
    for grid in (8, 16, 32):
        cfg = OrbitConfig(grid=grid, dt=1e-4)
        t0 = time.time()
        r = run_one(cfg, 1.0, n_orbits=2, energy_every=40)
        print(f"grid={grid:3d} dE={r['dE']:.3e} Uc0={r['Uc0']:.4e} "
              f"rel_dev={r['rel_dev']:.3e} box_dev={r['box_dev']:.3e} "
              f"wall={time.time() - t0:.1f}s")

    print("\n=== physical signatures, grid=32, 3.5 periods ===")
    cfg = OrbitConfig(grid=32, dt=1e-4)
    rows = []
    for g in (0.0, 0.25, 0.5, 1.0, 2.0):
        t0 = time.time()
        r = run_one(cfg, g, n_orbits=3, energy_every=40)
        rows.append(r)
        print(f"g={g:5.2f} n_peri={r['n_peri']} "
              f"prec={r['prec_c']:+.5f} (iso {r['prec_i']:+.5f}) "
              f"dprec={r['dprec']:+.6f} da={r['da_max']:.3e} "
              f"de={r['de_max']:.3e} rel={r['rel_dev']:.3e} "
              f"box={r['box_dev']:.3e} dE={r['dE']:.3e} "
              f"wall={time.time() - t0:.0f}s")

    gs = np.array([r["gamma"] for r in rows[1:]])
    print("\nlinearity (excluding gamma=0):")
    for key in ("dprec", "da_max", "de_max", "rel_dev", "box_dev", "dE"):
        ys = np.array([r[key] for r in rows[1:]])
        coef, r2 = fit(gs, ys)
        print(f"  {key:8s} slope={coef[0]:+.4e} intercept={coef[1]:+.4e} "
              f"R2={r2:.6f}  y/g={np.round(ys / gs, 6)}")

    np.savez("out/gate4/probe2.npz",
             gammas=np.array([r["gamma"] for r in rows]),
             **{f"{k}_g{r['gamma']:g}": np.asarray(r[k])
                for r in rows for k in ("a_c", "a_i", "e_c", "e_i")
                if k in r})
    print("\nwrote out/gate4/probe2.npz")


if __name__ == "__main__":
    main()
