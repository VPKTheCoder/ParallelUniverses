"""Few-body orbital layer - the legible companion to the PM simulation.

A handful of named point masses per universe (a central star/black hole
plus a couple of planets) integrated by DIRECT N-body gravity with a
velocity-Verlet (leapfrog) step - the same integrator family as `pm.py`.

Two coupling paths exist:

  * `run_pair` (default, `cross=None`) deposits the few-body masses on a
    coarse CIC grid and uses `bulk.BulkSolver` + `attach_bulk_external`.
    This is the film/demo path.  It is illustrative: the coarse grid does
    not resolve the orbital tidal force (30.6% differential-force error at
    grid 8, 1.7% at grid 32, 0.55% at grid 64).
  * `run_pair_exact` (`cross=pairbulk.PairBulk`) evaluates the same screened
    5D Green function exactly for the few point masses by summing periodic
    images, with force = -du/dR of the same spline.  This is the Gate-4
    validation path, and it is the only path used for orbital claims.

Two universes, Universe A (star + 2 planets) and Universe B
(star + 1 planet), are integrated in lockstep; each planet's acceleration
is

    a = a_direct(own universe) + gamma * a_cross(other universe's masses).

Because the integrator is symplectic, an isolated orbit closes to high
precision, so any measured periastron precession in the coupled runs is
attributable to the bulk channel, not the integrator.  The experiment is
`nbody_demo.py`; this module provides the physics + validation:

  * `validate_two_body()` - isolated Kepler closure test (many periods),
  * `periapsis_series()` - quadrature-interpolated periastron passages and
                          apsidal angles,
  * `run_pair()`       - one coupled A|B run (+ optional isolated-B
                         control); mesh path by default, exact kernel when
                         `cross=pairbulk.PairBulk`,
  * `run_pair_exact()` - shorthand for the exact-kernel Gate-4 path.
"""

from __future__ import annotations

import math

import numpy as np

from config import OrbitConfig
from pm import attach_bulk_external


# ---------------------------------------------------------------------------
# initial universes (fixed format: star at 'O' with planets)
# ---------------------------------------------------------------------------


def kepler_orbit(mstar, mbody, a, e, phi0=0.0, G=0.25):
    """Return x (3,) and v (3,) of a two-body orbit at pericentre.

    a/e: semi-major axis and eccentricity; phi0 rotates the argument of
    pericentre.  Works for any G (defaults to the code-unit value).
    """
    mu = G * (mstar + mbody)
    rp = a * (1 - e)
    vp = math.sqrt(mu * (1 + e) / rp)
    x = np.array([rp, 0.0, 0.0])
    v = np.array([0.0, vp, 0.0])
    return _rot_z(phi0, x), _rot_z(phi0, v)


def _rot_z(phi, v):
    c, s = math.cos(phi), math.sin(phi)
    R = np.array([[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]])
    return R @ v


def build_universe_a(cfg: OrbitConfig, seed: int | None = None):
    """Universe A: star (m=1) + 2 planets on eccentric orbits."""
    mstar = cfg.mass_star
    names = ["star", "planet-1", "planet-2"]
    m = np.array([mstar, 2e-4, 1e-4])

    xs, vs = [], []
    xs.append(np.zeros(3)); vs.append(np.zeros(3))
    # inner: e=0.35, a=0.045 ; outer: e=0.10, a=0.095
    for a, e, ph, mp in ((0.045, 0.35, 2.1, 2e-4), (0.095, 0.10, 4.7, 1e-4)):
        x, v = kepler_orbit(mstar, mp, a, e, G=cfg.G)
        x = _rot_z(ph, x); v = _rot_z(ph, v)
        xs.append(x); vs.append(v)
    x = np.array(xs); v = np.array(vs)
    # centre the star (small offset so the pair's stars are not coincident
    # in projection, which also populates the low-k bulk modes).
    # NOTE: wrapped into [0, L) so no pair straddles the periodic edge
    # (previously a negative y tore the outer planet across the box,
    #  injecting a ~38% one-step energy error -- see instrument report).
    x[:, 0] += -0.12
    x[:, 1] += 0.08
    x = np.mod(x, cfg.L)
    return FewBodyUniverse(cfg, x, v, m, names, "A")


def build_universe_b(cfg: OrbitConfig, seed: int | None = None):
    """Universe B: star (m=1) + 1 planet (the detection subject)."""
    mstar = cfg.mass_star
    names = ["star", "planet-1"]
    m = np.array([mstar, 2e-4])
    xs, vs = [np.zeros(3)], [np.zeros(3)]
    x, v = kepler_orbit(mstar, m[-1], 0.06, 0.25, phi0=1.2, G=cfg.G)
    x = _rot_z(3.9, x); v = _rot_z(3.9, v)
    xs.append(x); vs.append(v)
    x = np.array(xs); v = np.array(vs)
    x[:, 0] += 0.15
    x[:, 1] += -0.10
    x = np.mod(x, cfg.L)
    return FewBodyUniverse(cfg, x, v, m, names, "B")


# ---------------------------------------------------------------------------
# the universe: direct N-body + coarse deposit (bulk source) + gather
# ---------------------------------------------------------------------------


class FewBodyUniverse:
    """One brane-universe: N point masses + bulk-source deposit on a grid.

    Duck-types the bits of `PMBox` that `attach_bulk_external` needs:
    `.n`, `.rho` (mass-per-cell grid) and `.gather_positions(f, x)`.
    """

    def __init__(self, cfg: OrbitConfig, x, v, m, names, tag="A"):
        self.cfg = cfg
        self.n = cfg.grid
        self.L = cfg.L
        self.dx = cfg.dx
        self.G = cfg.G
        self.x = np.asarray(x, dtype=float)
        self.v = np.asarray(v, dtype=float)
        self.m = np.asarray(m, dtype=float)
        self.names = list(names)
        self.tag = tag
        self.a = np.zeros_like(self.x)
        self.rho = None                 # refreshed deposit (bulk source)
        self.a_external = None          # attach_bulk_external slot (unused)

    # ------------------------------------------------------------ dynamics
    def _min_image(self, d):
        """Minimum-image separation for the periodic box (L)."""
        return d - self.L * np.round(d / self.L)

    def direct_accel(self, x=None):
        """N-body mutual gravity at positions `x` (default self.x).

        Uses the minimum-image convention so pairs straddling the
        periodic edge feel the short way round (previously the raw
        separation tore wrapped pairs apart).
        """
        if x is None:
            x = self.x
        d = x[:, None, :] - x[None, :, :]        # (N,N,3) separations
        d = self._min_image(d)
        r2 = np.einsum("ikj,ikj->ik", d, d)      # (N,N)
        r3 = np.sqrt(r2) ** 3
        r3[r3 == 0] = 1.0                        # self-separation: quotient 0
        return -self.G * np.einsum("k,ikj->ij", self.m, d / r3[:, :, None])

    def total_accel(self, x=None, cross=None):
        """Direct gravity plus (optional) bulk cross acceleration."""
        a = self.direct_accel(x if x is not None else self.x)
        if cross is not None:
            a = a + cross
        return a

    # ------------------------------------------------------- bulk plumbing
    def deposit(self):
        """CIC-deposit self.x onto the coarse grid; store self.rho."""
        n = self.n
        xg = np.mod(self.x, self.L) / self.dx
        i = np.floor(xg).astype(np.int64)
        f = xg - i
        rho = np.zeros(n ** 3)
        for dx_ in (0, 1):
            for dy_ in (0, 1):
                for dz_ in (0, 1):
                    w = (np.where(dx_, f[:, 0], 1 - f[:, 0]) *
                         np.where(dy_, f[:, 1], 1 - f[:, 1]) *
                         np.where(dz_, f[:, 2], 1 - f[:, 2])) * self.m
                    idx = ((i[:, 0] + dx_) % n) * n * n + \
                          ((i[:, 1] + dy_) % n) * n + \
                          ((i[:, 2] + dz_) % n)
                    np.add.at(rho, idx, w)
        self.rho = rho.reshape(n, n, n)
        return self.rho

    def gather_positions(self, f, x=None):
        """CIC-interpolate grid field f (n,n,n) or (n,n,n,K) at x (default
        self.x).  Returns (N,) or (N,3)."""
        if x is None:
            x = self.x
        n = self.n
        xg = np.mod(x, self.L) / self.dx
        i = np.floor(xg).astype(np.int64)
        fr = xg - i
        out_dim = f.ndim - 3
        flat = f.reshape(-1, f.shape[-1]) if out_dim else f.reshape(n ** 3)
        acc = np.zeros((x.shape[0], f.shape[-1]) if out_dim else x.shape[0])
        for dx_ in (0, 1):
            for dy_ in (0, 1):
                for dz_ in (0, 1):
                    w = (np.where(dx_, fr[:, 0], 1 - fr[:, 0]) *
                         np.where(dy_, fr[:, 1], 1 - fr[:, 1]) *
                         np.where(dz_, fr[:, 2], 1 - fr[:, 2]))
                    idx = ((i[:, 0] + dx_) % n) * n * n + \
                          ((i[:, 1] + dy_) % n) * n + \
                          ((i[:, 2] + dz_) % n)
                    acc += (w[:, None] * flat[idx]) if out_dim else (w * flat[idx])
        return acc

    def attach_bulk(self, bulk, other, src="B", dst="A"):
        """Reuse the PM coupling hook unchanged (thin adapter)."""
        return attach_bulk_external(self, bulk, other,
                                    src_brane=src, dst_brane=dst)

    # ----------------------------------------------------------- diagnostics
    def energy(self):
        """Kinetic + pairwise potential energy (minimum-image)."""
        K = 0.5 * np.sum(self.m * np.sum(self.v ** 2, axis=1))
        PE = 0.0
        for i in range(self.x.shape[0]):
            for j in range(i + 1, self.x.shape[0]):
                d = self._min_image(self.x[i] - self.x[j])
                r = float(np.linalg.norm(d))
                if r > 0:
                    PE -= self.G * self.m[i] * self.m[j] / r
        return K + PE

    def copy(self):
        c = FewBodyUniverse(self.cfg, self.x.copy(), self.v.copy(),
                            self.m.copy(), list(self.names), self.tag)
        c.a = self.a.copy()
        return c


# ---------------------------------------------------------------------------
# stepping + runs
# ---------------------------------------------------------------------------


def step_pair(UA, UB, dt):
    """One velocity-Verlet step of the coupled pair (cross forces symmetric)."""
    aA = UA.direct_accel() + UA.a_external(UA.x)
    aB = UB.direct_accel() + UB.a_external(UB.x)
    UA.a, UB.a = aA, aB
    UA.v += 0.5 * dt * aA
    UB.v += 0.5 * dt * aB
    UA.x = np.mod(UA.x + dt * UA.v, UA.L)
    UB.x = np.mod(UB.x + dt * UB.v, UB.L)
    # refresh both sources at the new time, then evaluate both cross forces
    UA.deposit(); UB.deposit()
    aA = UA.direct_accel() + UA.a_external(UA.x)
    aB = UB.direct_accel() + UB.a_external(UB.x)
    UA.a, UB.a = aA, aB
    UA.v += 0.5 * dt * aA
    UB.v += 0.5 * dt * aB


def step_pair_exact(UA, UB, cross, gamma, dt):
    """One velocity-Verlet step with the exact periodic pair kernel.

    Unlike `step_pair`, the cross force is evaluated from the current point
    positions; there is no mesh source to refresh.  Force and cross energy are
    the same tabulated kernel (`pairbulk.PairBulk`), so the joint energy is a
    true gradient pair.
    """
    aA = UA.direct_accel() + gamma * cross.force(UA.x, UB.x, UB.m)
    aB = UB.direct_accel() + gamma * cross.force(UB.x, UA.x, UA.m)
    UA.a, UB.a = aA, aB
    UA.v += 0.5 * dt * aA
    UB.v += 0.5 * dt * aB
    UA.x = np.mod(UA.x + dt * UA.v, UA.L)
    UB.x = np.mod(UB.x + dt * UB.v, UB.L)
    aA = UA.direct_accel() + gamma * cross.force(UA.x, UB.x, UB.m)
    aB = UB.direct_accel() + gamma * cross.force(UB.x, UA.x, UA.m)
    UA.a, UB.a = aA, aB
    UA.v += 0.5 * dt * aA
    UB.v += 0.5 * dt * aB


def run_pair(UA, UB, bulk, cfg: OrbitConfig, n_steps: int | None = None,
             n_snap: int | None = None, snap_every: int | None = None,
             control_B=False, cross=None, gamma: float = 1.0):
    """Integrate the coupled pair; optionally also run an isolated-B control.

    The default path (`cross=None`) uses the CIC mesh bulk adapter, as in the
    demo/film.  Passing a `pairbulk.PairBulk` as `cross` uses the exact
    periodic point-particle kernel instead: that is the path validated by
    Gate 4, because the coarse mesh does not resolve the orbital tidal force.

    Returns dict with 't' (snapshot times), 'xA','vA','xB','vB' (snapshot
    position histories, (n_snap+1, Nb, 3)) and 'xB_iso'/'vB_iso' if
    control_B.
    """
    n_steps = n_steps or cfg.n_steps
    if snap_every is None:
        snap_every = max(1, n_steps // (n_snap or cfg.n_snap))
    dt = cfg.dt

    UB0 = UB.copy()                     # pristine state for the control

    if cross is None:
        UA.deposit(); UB.deposit()
        extA = UA.attach_bulk(bulk, UB, src="B", dst="A")
        extB = UB.attach_bulk(bulk, UA, src="A", dst="B")
        UA.a_external, UB.a_external = extA, extB

        def step():
            step_pair(UA, UB, dt)
    else:
        def step():
            step_pair_exact(UA, UB, cross, gamma, dt)

    ts, xA, vA, xB, vB = [], [], [], [], []
    t = 0.0

    def record():
        ts.append(t)
        xA.append(UA.x.copy()); vA.append(UA.v.copy())
        xB.append(UB.x.copy()); vB.append(UB.v.copy())

    record()
    for it in range(n_steps):
        step()
        t += dt
        if it % snap_every == 0:
            record()

    xA = np.asarray(xA); vA = np.asarray(vA)
    xB = np.asarray(xB); vB = np.asarray(vB)

    out = {"t": np.asarray(ts), "xA": xA, "vA": vA, "xB": xB, "vB": vB}

    if control_B:
        # isolated B: same INITIAL state as the coupled run, no bulk,
        # same integrator (the "predicted" trajectory for the overlay)
        UC = UB0
        UC.deposit()
        UC.a_external = None
        tsi, xi, vi = [], [], []
        t = 0.0
        xi.append(UC.x.copy())
        vi.append(UC.v.copy())
        tsi.append(t)
        for it in range(n_steps):
            a1 = UC.direct_accel()
            UC.v += 0.5 * dt * a1
            UC.x = np.mod(UC.x + dt * UC.v, UC.L)
            a2 = UC.direct_accel()
            UC.v += 0.5 * dt * a2
            t += dt
            if it % snap_every == 0:
                tsi.append(t); xi.append(UC.x.copy()); vi.append(UC.v.copy())
        out["xB_iso"] = np.asarray(xi)
        out["vB_iso"] = np.asarray(vi)
    return out


def run_pair_exact(UA, UB, cross, cfg: OrbitConfig, **kw):
    """`run_pair` with the exact periodic pair kernel (Gate 4 path)."""
    return run_pair(UA, UB, None, cfg, cross=cross, **kw)


# ---------------------------------------------------------------------------
# metrics: periastron passages and apsidal precession
# ---------------------------------------------------------------------------


def periapsis_series(x_body, x_center, dt, L=1.0, interpolate=True):
    """Periastron passage times, radii and apsidal angles.

    x_body/x_center: (T,3) trajectories of planet and its star.
    Uses the minimum-image separation so box-edge wraps do not fake
    periastron passages.

    The apsis is *interpolated*, not read off the nearest sample.  At
    pericentre r_p=0.045, v_p=2.635, one dt=1e-4 step sweeps
    dtheta = v_p/r_p*dt = 0.336 deg, so an integer-sample apsis angle is
    quantised at the 0.3 deg level and cannot resolve the ~1e-3 deg/orbit
    integrator precession.  A local quadratic fit to r(t) locates t_min to
    O(dt^2), and a quadratic fit of each position component evaluates the
    apsis direction there.  Measured convergence (probe_gate4_precession.py):
    dt 2e-4 -> -5.13e-3, 1e-4 -> -1.29e-3, 5e-5 -> -3.2e-4, 2e-5 -> -5e-5
    deg/orbit (ratios 3.98, 4.03), i.e. a real dt^2 precession of the
    velocity-Verlet integrator.

    Returns dict: i (integer minima), t, r, theta at each apsis, plus the
    raw integer-sample values under ``raw_*``.
    """
    d_all = (x_body - x_center) - L * np.round((x_body - x_center) / L)
    r = np.linalg.norm(d_all, axis=1)
    # local minima with margin (reject end points)
    idx = []
    for i in range(1, len(r) - 1):
        if r[i] < r[i - 1] and r[i] <= r[i + 1]:
            idx.append(i)
    idx = np.asarray(idx, dtype=int)

    def _angle(d):
        th = np.arctan2(d[:, 1], d[:, 0])
        return np.unwrap(th)

    d_raw = d_all[idx] if len(idx) else np.zeros((0, 3))
    raw = {"i": idx, "t": idx.astype(float) * dt,
           "r": r[idx] if len(idx) else np.zeros(0),
           "theta": _angle(d_raw) if len(idx) else np.zeros(0)}
    if not interpolate or len(idx) < 2:
        return raw

    ts, rs, ths = [], [], []
    for i in idx:
        if i - 2 < 0 or i + 2 >= len(r):
            ts.append(i * dt); rs.append(float(r[i]))
            continue
        tt = np.array([-2.0, -1.0, 0.0, 1.0, 2.0])
        c = np.polyfit(tt, r[i - 2:i + 3], 2)
        tmin = -c[1] / (2.0 * c[0]) if c[0] > 0.0 else 0.0
        coeff = np.polyfit(tt, d_all[i - 2:i + 3], 2)
        p = np.array([np.polyval(coeff[:, j], tmin) for j in range(3)])
        ts.append((i + tmin) * dt)
        rs.append(float(np.linalg.norm(p)))
        ths.append(float(math.atan2(p[1], p[0])))
    theta = np.unwrap(np.asarray(ths)) if rs else np.asarray(ths)
    return {"i": idx, "t": np.asarray(ts), "r": np.asarray(rs),
            "theta": theta, "raw_i": raw["i"], "raw_t": raw["t"],
            "raw_r": raw["r"], "raw_theta": raw["theta"]}


def precession_per_orbit(series, n_between=1):
    """Apsidal precession in degrees per orbit from a periastron series.

    The apsidal-angle difference between successive periastron passages is
    measured modulo 2 pi (the smallest signed arc), so a perfectly closed
    ellipse scores zero without unwrap ambiguity.  Returns (mean, std).
    """
    if len(series["theta"]) < 3:
        return float("nan"), float("nan")
    dtheta = np.diff(series["theta"])
    turn = np.arctan2(np.sin(dtheta), np.cos(dtheta))   # (-pi, pi]
    return float(np.mean(turn) * 180.0 / math.pi), \
        float(np.std(turn) * 180.0 / math.pi)


# ---------------------------------------------------------------------------
# validation: isolated two-body closure
# ---------------------------------------------------------------------------


def validate_two_body(cfg: OrbitConfig, n_orbits: int = 12,
                      a: float = 0.06, e: float = 0.25,
                      tol_dr: float = 5e-5, tol_omega: float = 0.05):
    """Isolated two-body orbit: does the ellipse close?

    Runs star + planet for `n_orbits` with the same integrator; checks
    that the periastron distance drifts less than `tol_dr` (relative) and
    the apsidal angle advances less than `tol_omega` degrees per orbit
    (no spurious precession).  Returns (dr_frac, deg_per_orbit).
    """
    U = build_universe_b(cfg)
    mstar, mp = U.m[0], U.m[1]
    P = 2 * math.pi * math.sqrt(a ** 3 / (cfg.G * (mstar + mp)))
    # Run half a period beyond n_orbits: the orbit starts at pericentre, and
    # an endpoint at exactly n_orbits*P is excluded by the interior-minimum
    # test, leaving only n_orbits-1 passages.  The extra half period makes the
    # n_orbits-th pericentre interior, so precession is defined.
    n_steps = max(200, int((n_orbits + 0.5) * P / cfg.dt))

    U.a_external = None
    traj = np.zeros((n_steps, 3))
    for it in range(n_steps):
        a1 = U.direct_accel()
        U.v += 0.5 * cfg.dt * a1
        U.x = np.mod(U.x + cfg.dt * U.v, U.L)
        a2 = U.direct_accel()
        U.v += 0.5 * cfg.dt * a2
        d = U.x[1] - U.x[0]
        traj[it] = d - U.L * np.round(d / U.L)   # minimum-image relative vector

    ser = periapsis_series(traj, np.zeros((n_steps, 3)), cfg.dt)
    dr_frac = float(np.abs(ser["r"][-1] - ser["r"][0]) / ser["r"][0])
    om, om_std = precession_per_orbit(ser)
    ok_dr = dr_frac < tol_dr
    ok_om = abs(om) < tol_omega
    print(f"[nbody] two-body closure: {n_orbits} orbits "
          f"({n_steps} steps), periastron drift {dr_frac:.2e} "
          f"({'OK' if ok_dr else 'FAIL'}), "
          f"apsidal precession {om:+.5f} deg/orbit "
          f"(std {om_std:.1e}) {'OK' if ok_om else 'FAIL'}")
    assert ok_dr and ok_om, "isolated orbit does not close"
    return dr_frac, om


if __name__ == "__main__":
    cfg = OrbitConfig()
    validate_two_body(cfg)
