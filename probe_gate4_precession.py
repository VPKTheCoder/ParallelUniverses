"""Gate 4 audit: is the isolated-orbit precession real or a sampling artifact?

The local-minimum apsis angle is quantised: at pericentre r_p=0.045, v_p=2.635,
so one dt=1e-4 step sweeps dtheta = v_p/r_p*dt = 0.336 deg.  The measured
std of 0.17 deg/orbit is therefore the discretisation floor, not physics.

Here we (a) shrink dt and watch the measured precession, and (b) replace the
integer-sample pericentre angle with a quadratic-interpolated minimum, which
should reduce the quantisation error to O(dt^2).
"""
from __future__ import annotations

import math

import numpy as np

from config import OrbitConfig
import nbody


def run_isolated(cfg, n_orbits=3, a=0.06, e=0.25):
    U = nbody.build_universe_b(cfg)
    mstar, mp = U.m[0], U.m[1]
    P = 2 * math.pi * math.sqrt(a ** 3 / (cfg.G * (mstar + mp)))
    n_steps = max(200, int((n_orbits + 0.5) * P / cfg.dt))
    traj = np.zeros((n_steps, 3))
    for it in range(n_steps):
        a1 = U.direct_accel()
        U.v += 0.5 * cfg.dt * a1
        U.x = np.mod(U.x + cfg.dt * U.v, U.L)
        a2 = U.direct_accel()
        U.v += 0.5 * cfg.dt * a2
        d = U.x[1] - U.x[0]
        traj[it] = d - U.L * np.round(d / U.L)
    return traj, P


def minima_indices(r):
    idx = []
    for i in range(1, len(r) - 1):
        if r[i] < r[i - 1] and r[i] <= r[i + 1]:
            idx.append(i)
    return np.asarray(idx, dtype=int)


def integer_apsides(traj):
    r = np.linalg.norm(traj, axis=1)
    idx = minima_indices(r)
    d = traj[idx]
    theta = np.unwrap(np.arctan2(d[:, 1], d[:, 0]))
    return idx, r[idx], theta


def interpolated_apsides(traj, dt):
    """Quadratic fit to r(t) through each local minimum; apsis angle from a
    quadratic fit of the position vector, evaluated at the fitted t_min."""
    r = np.linalg.norm(traj, axis=1)
    idx = minima_indices(r)
    th, rr = [], []
    for i in idx:
        if i - 2 < 0 or i + 2 >= len(r):
            continue
        # fit r(t) locally; symmetric 5-point window
        tt = np.array([-2, -1, 0, 1, 2], float)
        c = np.polyfit(tt, r[i - 2:i + 3], 2)
        tmin = -c[1] / (2 * c[0]) if c[0] > 0 else 0.0
        # quadratic fit of each position component in the same window
        coeff = np.polyfit(tt, traj[i - 2:i + 3], 2)
        p = np.array([np.polyval(coeff[:, j], tmin) for j in range(3)])
        rr.append(float(np.linalg.norm(p)))
        th.append(float(math.atan2(p[1], p[0])))
    return np.unwrap(np.asarray(th)), np.asarray(rr)


def prec(theta):
    d = np.diff(theta)
    turn = np.arctan2(np.sin(d), np.cos(d))
    return float(np.degrees(np.mean(turn))), float(np.degrees(np.std(turn)))


print("dt        nsteps  integer_apsis          interpolated_apsis")
for dt in (2e-4, 1e-4, 5e-5, 2e-5, 1e-5):
    cfg = OrbitConfig(dt=dt)
    traj, P = run_isolated(cfg)
    _, _, th_i = integer_apsides(traj)
    th_q, _ = interpolated_apsides(traj, dt)
    mi, si = prec(th_i)
    mq, sq = prec(th_q)
    print(f"{dt:.0e}  {len(traj):6d}  {mi:+.5f} +/- {si:.5f}   "
          f"{mq:+.5f} +/- {sq:.5f}")

print("\nLRL-vector precession (robust continuous diagnostic), dt=1e-4")
cfg = OrbitConfig(dt=1e-4)
traj, P = run_isolated(cfg)
# finite-difference velocity from the stored relative trajectory
v = np.gradient(traj, cfg.dt, axis=0)
r = np.linalg.norm(traj, axis=1)
# two-body relative problem: mu = G*(mstar+mp)
U = nbody.build_universe_b(cfg)
mu = cfg.G * (U.m[0] + U.m[1])
h = np.cross(traj, v)
hm = np.linalg.norm(h, axis=1)
evec = np.cross(v, h) / mu - traj / r[:, None]
ang = np.unwrap(np.arctan2(evec[:, 1], evec[:, 0]))
# fit a line: e-vector angle drift per orbit
coef = np.polyfit(np.arange(len(ang)) * cfg.dt, ang, 1)
print("LRL angle drift deg/orbit:",
      math.degrees(coef[0]) * P, " residual rms deg:",
      math.degrees(np.std(ang - np.polyval(coef, np.arange(len(ang)) * cfg.dt))))
