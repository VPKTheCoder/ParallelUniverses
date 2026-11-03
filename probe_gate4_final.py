"""Gate 4 final measurements, using the production exact-kernel path.

Run after `pairbulk.py` and `nbody.run_pair_exact` exist.  Every number this
prints is a candidate for a Gate 4 tolerance; nothing is fitted to a plot.
"""
from __future__ import annotations

import math
import os
import time

import numpy as np

from config import OrbitConfig
from pairbulk import PairBulk
import nbody


def minimg(d, L=1.0):
    return d - L * np.round(d / L)


def elements(d, v, mu):
    r = np.linalg.norm(d, axis=1)
    vsq = np.sum(v * v, axis=1)
    eps = 0.5 * vsq - mu / r
    a = -mu / (2 * eps)
    h = np.cross(d, v)
    h2 = np.sum(h * h, axis=1)
    e = np.sqrt(np.maximum(1 + 2 * eps * h2 / mu ** 2, 0.0))
    return a, e


def run_one(pb, gamma, n_orbits=3, dt=1e-4, a=0.06):
    cfg = OrbitConfig(dt=dt)
    UA = nbody.build_universe_a(cfg)
    UB = nbody.build_universe_b(cfg)
    P = 2 * math.pi * math.sqrt(a ** 3 / (cfg.G * (cfg.mass_star + 2e-4)))
    n_steps = int((n_orbits + 0.5) * P / dt)
    t0 = time.time()
    res = nbody.run_pair_exact(UA, UB, pb, cfg, n_steps=n_steps,
                               snap_every=1, control_B=True, gamma=gamma)
    xA, vA, xB, vB = res["xA"], res["vA"], res["xB"], res["vB"]
    xBi, vBi = res["xB_iso"], res["vB_iso"]

    d_c = minimg(xB[:, 1, :] - xB[:, 0, :])
    d_i = minimg(xBi[:, 1, :] - xBi[:, 0, :])
    dd = minimg(d_c - d_i)
    box = minimg(xB - xBi)

    mu = cfg.G * (cfg.mass_star + 2e-4)
    vc = np.gradient(d_c, dt, axis=0)
    vi = np.gradient(d_i, dt, axis=0)
    ac, ec = elements(d_c, vc, mu)
    ai, ei = elements(d_i, vi, mu)

    ser_c = nbody.periapsis_series(xB[:, 1, :], xB[:, 0, :], dt, L=cfg.L)
    ser_i = nbody.periapsis_series(xBi[:, 1, :], xBi[:, 0, :], dt, L=cfg.L)
    om_c, sc = nbody.precession_per_orbit(ser_c)
    om_i, si = nbody.precession_per_orbit(ser_i)

    q = max(1, int(0.25 * P / dt))
    UAe = nbody.build_universe_a(cfg)
    UBe = nbody.build_universe_b(cfg)
    E = []
    for i in range(0, len(res["t"]), max(1, len(res["t"]) // 400)):
        UAe.x, UAe.v = xA[i], vA[i]
        UBe.x, UBe.v = xB[i], vB[i]
        E.append(UAe.energy() + UBe.energy()
                 + gamma * pb.energy(xA[i], xB[i], UB.m, UA.m))
    E = np.asarray(E)
    # scale at t=0 with the same formula
    UAe.x, UAe.v = xA[0], vA[0]
    UBe.x, UBe.v = xB[0], vB[0]
    E0 = (UAe.energy() + UBe.energy()
          + gamma * pb.energy(xA[0], xB[0], UB.m, UA.m))
    dE = float(np.max(np.abs(E - E[0])) / abs(E0))

    return dict(
        gamma=gamma, dt=dt, n_orbits=n_orbits, n_steps=n_steps,
        wall=time.time() - t0, t=res["t"],
        n_peri_c=len(ser_c["i"]), n_peri_i=len(ser_i["i"]),
        prec_c=om_c, prec_i=om_i, dprec=om_c - om_i,
        rel_early=float(np.abs(dd[:q]).max()),
        rel_max=float(np.abs(dd).max()),
        box_max=float(np.abs(box).max()),
        da_early=float(np.abs(ac[:q] - ai[:q]).max()),
        de_early=float(np.abs(ec[:q] - ei[:q]).max()),
        da_max=float(np.abs(ac - ai).max()),
        de_max=float(np.abs(ec - ei).max()),
        dE=dE, E0=E0,
        d_c=d_c, d_i=d_i, dd=dd, box=box,
    )


def fit(gs, ys):
    coef = np.polyfit(gs, ys, 1)
    pred = np.polyval(coef, gs)
    r2 = 1 - float(np.sum((ys - pred) ** 2)) / float(np.sum((ys - ys.mean()) ** 2))
    return coef, r2


def main():
    os.makedirs("out/gate4", exist_ok=True)
    t0 = time.time()
    pb = PairBulk()
    print(f"PairBulk built in {time.time() - t0:.1f}s "
          f"(nimg={pb.nimg}, table={len(pb.R)} points)")

    gammas = (0.0, 0.05, 0.1, 0.25, 0.5, 1.0)
    rows = []
    print("\n g      prec_c      dprec    rel_early   rel_max    box_max"
          "    da_early   de_early       dE    wall")
    for g in gammas:
        r = run_one(pb, g)
        rows.append(r)
        print(f"{g:4.2f} {r['prec_c']:+10.5f} {r['dprec']:+9.5f} "
              f"{r['rel_early']:.3e} {r['rel_max']:.3e} {r['box_max']:.3e} "
              f"{r['da_early']:.3e} {r['de_early']:.3e} {r['dE']:.3e} "
              f"{r['wall']:5.1f}s")

    gs = np.array([r["gamma"] for r in rows[1:]])
    print("\nlinear fits (gamma>0):")
    for key in ("rel_early", "rel_max", "box_max", "da_early", "de_early",
                "da_max", "de_max", "dprec", "dE"):
        ys = np.array([r[key] for r in rows[1:]])
        coef, r2 = fit(gs, ys)
        print(f"  {key:9s} slope={coef[0]:+.5e} intercept={coef[1]:+.3e} "
              f"R2={r2:.8f}  y/g={np.round(ys / gs, 6)}")

    weak = np.array([0.05, 0.1, 0.25])
    ys = np.array([r["dprec"] for r in rows[1:] if r["gamma"] in weak])
    coef, r2 = fit(weak, ys)
    print(f"\nweak-coupling precession (0.05..0.25): "
          f"slope={coef[0]:+.5f} intercept={coef[1]:+.5f} R2={r2:.6f}")

    print("\nenergy dt^2, gamma=1, 1.5 orbits:")
    eds, dts = [], []
    for dt in (2e-4, 1e-4, 5e-5):
        r = run_one(pb, 1.0, n_orbits=1, dt=dt)
        eds.append(r["dE"])
        dts.append(dt)
        print(f"  dt={dt:.0e} dE={r['dE']:.3e}  ({r['wall']:.1f}s)")
    print("  ratios", [eds[i] / eds[i + 1] for i in range(2)])

    np.savez("out/gate4/final.npz",
             gammas=np.array([r["gamma"] for r in rows]),
             t=np.asarray(rows[0]["t"]),
             energy_dt=np.asarray(dts), energy_dE=np.asarray(eds),
             **{f"{k}_g{r['gamma']:g}": np.asarray(r[k])
                for r in rows for k in ("d_c", "d_i", "dd", "box")})


if __name__ == "__main__":
    main()
