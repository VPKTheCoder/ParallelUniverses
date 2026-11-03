"""Prototype: exact point-particle cross-brane force/energy for the orbital layer.

The coarse CIC mesh resolves the differential (tidal) force only to 30% at
grid 8 and 1.7% at grid 32.  With a handful of bodies the exact periodic
screened Green function is cheap, and it makes force and energy the same
radial function, so the joint energy is conserved by construction (up to the
time integrator).  This probe checks that before any code change.

Radial functions (same kernel as Gate 3, G=0.25, k_warp=3, z_sep=0.3):

    u(R) = -(G/pi) int_0^inf k^2 e^{-kappa z} sin(kR)/(kR) / kappa dk
    f(R) = -du/dR   (negative: attractive)

Periodic images n in [-N,N]^3, d = x_target - x_source + n L.
"""
from __future__ import annotations

import math

import numpy as np

from config import OrbitConfig
import nbody


G = 0.25
KW = 3.0
ZSEP = 0.3
L = 1.0


def build_table(rmin=0.002, rmax=8.0, nr=4000, nk=40001, chunk=100):
    R = np.linspace(rmin, rmax, nr)
    k = np.linspace(1e-6, 120.0, nk)
    kap = np.sqrt(k * k + KW * KW)
    pref = k * k * np.exp(-kap * ZSEP) / kap
    u = np.empty_like(R)
    f = np.empty_like(R)
    for lo in range(0, nr, chunk):
        r = R[lo:lo + chunk, None]
        u[lo:lo + chunk] = -(G / math.pi) * np.trapezoid(
            pref * np.sin(k * r) / (k * r), k, axis=1)
        f[lo:lo + chunk] = -(G / math.pi) * np.trapezoid(
            pref * (np.cos(k * r) * k * r - np.sin(k * r)) / (k * r * r),
            k, axis=1)
    return R, u, f


class PairBulk:
    def __init__(self, nimg=2, **kw):
        from scipy.interpolate import CubicSpline
        self.R, self.u, self.f = build_table(**kw)
        # Force and energy must be the *same* function: use the derivative of
        # a cubic spline through u, not a separately quadratured f.
        self.us = CubicSpline(self.R, self.u, extrapolate=True)
        self.fs = self.us.derivative()
        self.nimg = nimg
        offs = np.array([(i, j, l)
                         for i in range(-nimg, nimg + 1)
                         for j in range(-nimg, nimg + 1)
                         for l in range(-nimg, nimg + 1)], float) * L
        self.offs = offs

    def _interp(self, arr, r):
        return np.interp(r, self.R, arr)

    def _sep(self, xt, xs):
        """Minimum-image base separation plus periodic image offsets."""
        d = xt[:, None, :] - xs[None, :, :]
        d = d - L * np.round(d / L)                         # minimum image
        return d[:, :, None, :] + self.offs[None, None, :, :]

    def force(self, xt, xs, ms):
        """Acceleration on targets xt (Nt,3) from sources xs (Ns,3), masses ms."""
        d = self._sep(xt, xs)                               # (Nt,Ns,Ni,3)
        R = np.clip(np.linalg.norm(d, axis=-1), self.R[0], self.R[-1])
        fmag = -self.fs(R)                                  # -du/dR, attractive
        # force on target = m_source * f(R) * d/R
        vec = np.sum(fmag[..., None] * d / R[..., None]
                     * ms[None, :, None, None], axis=(1, 2))
        return vec

    def energy(self, xt, xs, ms, mt):
        d = self._sep(xt, xs)
        R = np.clip(np.linalg.norm(d, axis=-1), self.R[0], self.R[-1])
        u = self.us(R)
        return float(np.sum(u * mt[:, None, None] * ms[None, :, None]))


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


def run(cfg, pb, gamma, n_orbits=3, a=0.06):
    UA = nbody.build_universe_a(cfg)
    UB = nbody.build_universe_b(cfg)
    P = 2 * math.pi * math.sqrt(a ** 3 / (cfg.G * (cfg.mass_star + 2e-4)))
    n_steps = int((n_orbits + 0.5) * P / cfg.dt)
    dt = cfg.dt

    def accel(UA, UB):
        aA = UA.direct_accel() + gamma * pb.force(UA.x, UB.x, UB.m)
        aB = UB.direct_accel() + gamma * pb.force(UB.x, UA.x, UA.m)
        return aA, aB

    xA = np.zeros((n_steps, UA.x.shape[0], 3))
    vA = np.zeros_like(xA)
    xB = np.zeros((n_steps, UB.x.shape[0], 3))
    vB = np.zeros_like(xB)
    E = np.zeros(n_steps)
    aA, aB = accel(UA, UB)
    for it in range(n_steps):
        xA[it], vA[it] = UA.x.copy(), UA.v.copy()
        xB[it], vB[it] = UB.x.copy(), UB.v.copy()
        E[it] = (UA.energy() + UB.energy()
                 + gamma * pb.energy(UA.x, UB.x, UB.m, UA.m))
        UA.v += 0.5 * dt * aA
        UB.v += 0.5 * dt * aB
        UA.x = np.mod(UA.x + dt * UA.v, L)
        UB.x = np.mod(UB.x + dt * UB.v, L)
        aA, aB = accel(UA, UB)
        UA.v += 0.5 * dt * aA
        UB.v += 0.5 * dt * aB

    d_c = minimg(xB[:, 1, :] - xB[:, 0, :])
    # isolated control with the same integrator
    UC = nbody.build_universe_b(cfg)
    xi = np.zeros((n_steps, UC.x.shape[0], 3))
    a = UC.direct_accel()
    for it in range(n_steps):
        xi[it] = UC.x.copy()
        UC.v += 0.5 * dt * a
        UC.x = np.mod(UC.x + dt * UC.v, L)
        a = UC.direct_accel()
        UC.v += 0.5 * dt * a
    d_i = minimg(xi[:, 1, :] - xi[:, 0, :])

    ser_c = nbody.periapsis_series(xB[:, 1, :], xB[:, 0, :], dt, L=L)
    ser_i = nbody.periapsis_series(xi[:, 1, :], xi[:, 0, :], dt, L=L)
    om_c, _ = nbody.precession_per_orbit(ser_c)
    om_i, _ = nbody.precession_per_orbit(ser_i)

    # early-time relative displacement and element changes
    ds = minimg(d_c - d_i)
    q = max(1, int(0.25 * P / dt))
    vc = np.gradient(d_c, dt, axis=0)
    vi = np.gradient(d_i, dt, axis=0)
    mu = cfg.G * (cfg.mass_star + 2e-4)
    ac, ec = elements(d_c, vc, mu)
    ai, ei = elements(d_i, vi, mu)

    scale = abs(E[0])
    return dict(gamma=gamma, n_steps=n_steps,
                rel_early=float(np.abs(ds[:q]).max()),
                rel_max=float(np.abs(ds).max()),
                dprec=om_c - om_i, prec_c=om_c,
                da_early=float(np.abs(ac[:q] - ai[:q]).max()),
                de_early=float(np.abs(ec[:q] - ei[:q]).max()),
                da_max=float(np.abs(ac - ai).max()),
                de_max=float(np.abs(ec - ei).max()),
                dE=float(np.max(np.abs(E - E[0])) / scale),
                E0=float(E[0]),
                d_c=d_c, d_i=d_i, ds=ds, E=E)


def fit(gs, ys):
    coef = np.polyfit(gs, ys, 1)
    pred = np.polyval(coef, gs)
    r2 = 1 - float(np.sum((ys - pred) ** 2)) / float(np.sum((ys - ys.mean()) ** 2))
    return coef, r2


def main():
    import time
    t0 = time.time()
    pb = PairBulk()
    print("table built", time.time() - t0, "s; u(0.045)=",
          np.interp(0.045, pb.R, pb.u), "f=", np.interp(0.045, pb.R, pb.f))
    # compare with the earlier direct quadrature at r=0.25
    print("u(0.25)=", np.interp(0.25, pb.R, pb.u),
          "f(0.25)=", np.interp(0.25, pb.R, pb.f),
          "(direct: -0.277854029974, -1.299808135634)")

    cfg = OrbitConfig(dt=1e-4)
    rows = []
    for g in (0.0, 0.05, 0.1, 0.25, 0.5, 1.0):
        t0 = time.time()
        r = run(cfg, pb, g, n_orbits=3)
        rows.append(r)
        print(f"g={g:5.2f} rel_early={r['rel_early']:.3e} "
              f"rel_max={r['rel_max']:.3e} dprec={r['dprec']:+.5f} "
              f"da_early={r['da_early']:.3e} de_early={r['de_early']:.3e} "
              f"da={r['da_max']:.3e} de={r['de_max']:.3e} "
              f"dE={r['dE']:.2e} wall={time.time() - t0:.1f}s")

    gs = np.array([r["gamma"] for r in rows[1:]])
    print("\nlinearity:")
    for key in ("rel_early", "rel_max", "dprec", "da_early", "de_early",
                "da_max", "de_max"):
        ys = np.array([r[key] for r in rows[1:]])
        coef, r2 = fit(gs, ys)
        print(f"  {key:9s} slope={coef[0]:+.5e} intercept={coef[1]:+.3e} "
              f"R2={r2:.6f} y/g={np.round(ys / gs, 6)}")

    # energy dt convergence for gamma=1
    print("\nenergy dt convergence, gamma=1, 1.5 orbits:")
    for dt in (2e-4, 1e-4, 5e-5):
        c = OrbitConfig(dt=dt)
        r = run(c, pb, 1.0, n_orbits=1)
        print(f"  dt={dt:.0e} dE={r['dE']:.3e}")

    np.savez("out/gate4/exact_prototype.npz",
             gammas=np.array([r["gamma"] for r in rows]),
             **{f"d_c_g{r['gamma']:g}": r["d_c"] for r in rows},
             **{f"d_i_g{r['gamma']:g}": r["d_i"] for r in rows},
             **{f"ds_g{r['gamma']:g}": r["ds"] for r in rows})


if __name__ == "__main__":
    main()
