"""Shared configuration dataclasses and presets for the entire project.

Everything numeric is in *dimensionless code units*:

    box size     L = 1           (a periodic cube, side length 1)
    total mass   M_tot = 1   ->  mean density bar_rho = 1
    gravitation  G = 0.25

With G*bar_rho = 0.25 the Jeans/growing-mode angular frequency in this
static background is  omega = sqrt(4*pi*G*bar_rho) = sqrt(pi) ~ 1.772,
so one dimensionless time unit is roughly a free-fall/collapse time of the
perturbations.  The initial conditions set particle velocities to the
linearly-growing Jeans mode, x(t) = q + e^{omega t} psi, after which the
code runs plain Newtonian gravity (the "static box + Zel'dovich IC" toy).

These units are arbitrary and internal.  A mapping onto physical units is
documented in README.md and in config_code_units().
"""

from __future__ import annotations

from dataclasses import dataclass, field, asdict, replace
import argparse
import os

# ---------------------------------------------------------------------------
# Code-unit conventions
# ---------------------------------------------------------------------------


def config_code_units() -> dict:
    """Return a prose dict describing the code units (for headers/logging)."""
    return {
        "L": 1.0,
        "M_total": 1.0,
        "G": 0.25,
        "mean_density": 1.0,
        "jeans_omega": 1.7724539,  # sqrt(4*pi*G*rho_bar) in these units
        "note": "1 code time unit ~ one teenage-collapse/dynamical time",
    }


# ---------------------------------------------------------------------------
# Simulation config
# ---------------------------------------------------------------------------

@dataclass
class SimConfig:
    """Configuration for one 3D particle-mesh universe."""

    grid: int = 64          # PM density/potential grid cells per side
    nside: int = 32         # particle lattice side -> n_particles = nside**3
    L: float = 1.0          # box size (code units)
    G: float = 0.25         # gravitational constant
    M_total: float = 1.0    # total mass -> mean density rho_bar = M_total/L^3
    delta_rms: float = 0.05   # target rms density contrast of initial field
                            # (keep small: displacements << lattice spacing,
                            #  i.e. a "quiet start" so shot noise does not
                            #  mask the linear growth we validate against)
    pspec_slope: float = -2.0  # P(k) ~ k**slope for initial Zel'dovich field
    max_k_frac: float = 0.30   # cap initial power at 30% of Nyquist
    softening_cells: float = 0.60  # Gaussian k-space softening width (cells)
    dt: float = 0.02
    n_steps: int = 360
    seed: int = 101
    n_snap: int = 45        # number of evenly spaced snapshots to retain
    CIC: bool = True        # use cloud-in-cell (else NGP)

    @property
    def n_particles(self) -> int:
        return int(self.nside**3)

    @property
    def dx(self) -> float:
        return self.L / self.grid

    def validate(self) -> None:
        if self.grid < 8:
            raise ValueError("grid too small")
        if self.n_particles > self.grid**3:
            # More particles than cells would alias badly; warn (we allow CIC overlap)
            pass


# ---------------------------------------------------------------------------
# Bulk (extra-dimensional) config
# ---------------------------------------------------------------------------

@dataclass
class BulkConfig:
    """Config of the 5D "bulk" that couples the two brane-universes.

    The bulk is a small stack of Nz 3D layers between the two branes
    (the extra dimension only), never a dense 4D lattice.  The bulk field
    satisfies a screened-Poisson equation

        (d^2/dz^2 - (k_warp^2 + k_perp^2)) u = source

    whose single-brane Green function is exp(-sqrt(k_warp^2+k_perp^2) |z|),
    an exponential (Randall-Sundrum-style) attenuation with bulk distance.
    All of this is a toy/linearized analogy and is NOT a full GR treatment.
    """

    nz: int = 24           # number of bulk layers between the branes
    z_sep: float = 1.0     # bulk separation (code units)
    k_warp: float = 3.0    # RS-like warp curvature scale (screen scale)
    bulk_grid: int = 0     # if 0, use the same transverse grid as SimConfig
    coupling_strength: float = 1.0  # overall fudge scale (~1 would be the
                                    # honest zero-mode limit; scale for ~%)
    pad_efolds: float = 7.0  # Dirichlet walls this many e-folds of k_warp
                             # beyond each brane (accuracy vs. cost knob)

    @property
    def dz(self) -> float:
        """Layer thickness: the source layers sit inside the stack, spacing
        between the two brane planes = z_sep."""
        if self.nz < 3:
            raise ValueError("need nz>=3")
        return self.z_sep / (self.nz - 1)

    def brane_layers(self):
        """Layer indices where brane A and brane B mass sit."""
        return {"A": 0, "B": self.nz - 1}


# ---------------------------------------------------------------------------
# Few-body orbital demo config
# ---------------------------------------------------------------------------


@dataclass
class OrbitConfig:
    """Configuration for the few-body orbital demo (`nbody.py`).

    A tiny, legible companion to the PM layer: per universe a dominant
    central body plus a few planets, integrated by direct N-body forces.
    The masses are deposited on a coarse grid ONLY to feed, through the
    same `BulkSolver`, the inter-universe coupling; the planets themselves
    know nothing about the mesh (their motion is exact point-mass gravity).
    """

    grid: int = 8           # coarse deposit grid (must equal BulkSolver n)
    L: float = 1.0          # conjugate box size (the bulk picture lives here)
    G: float = 0.25
    mass_star: float = 1.0  # central body mass (planets are ~1e-4 of this)
    dt: float = 5e-5        # orbital integrator timestep
    n_steps: int = 12000    # total integration steps (a few orbits)
    n_snap: int = 240       # max trajectory samples kept for the movie
    seed: int = 7

    @property
    def dx(self) -> float:
        return self.L / self.grid

    def validate(self) -> None:
        if self.grid < 4 or self.grid > 256:
            raise ValueError("bulk deposit grid out of range")


ORBIT_PRESETS = {
    "demo": OrbitConfig(grid=8, dt=5e-5, n_steps=12000, n_snap=240),
    "check": OrbitConfig(grid=8, dt=2e-5, n_steps=24000, n_snap=300),
}


# ---------------------------------------------------------------------------
# Presets
# ---------------------------------------------------------------------------

PRESETS = {
    "debug": SimConfig(grid=64, nside=32, n_steps=320, n_snap=32, dt=0.01, delta_rms=0.08),
    "standard": SimConfig(grid=128, nside=64, n_steps=400, n_snap=16),
}

BULK_PRESETS = {
    "debug": BulkConfig(nz=8, z_sep=0.3, k_warp=3.0, pad_efolds=4.0),
    "standard": BulkConfig(nz=12, z_sep=0.4, k_warp=3.0, pad_efolds=4.0),
}


# ---------------------------------------------------------------------------
# Output layout
# ---------------------------------------------------------------------------

def outdir(*parts: str) -> str:
    """Return (and create) an output directory under the project root."""
    root = os.path.dirname(os.path.abspath(__file__))
    path = os.path.join(root, "out", *parts)
    os.makedirs(path, exist_ok=True)
    return path


def LOGO(cfg: SimConfig) -> str:
    return (
        f"grid={cfg.grid} nside={cfg.nside} N={cfg.n_particles} "
        f"dt={cfg.dt} steps={cfg.n_steps} seed={cfg.seed}"
    )


def omega_jeans(cfg: SimConfig) -> float:
    """Linear Jeans growth rate omega = sqrt(4*pi*G*bar_rho) for the
    (swallowed) mean field in a static box."""
    import math

    return math.sqrt(4 * math.pi * cfg.G * (cfg.M_total / cfg.L ** 3))


def build_argparser(description: str):
    p = argparse.ArgumentParser(description=description)
    p.add_argument("--preset", choices=list(PRESETS), default="debug")
    p.add_argument("--grid", type=int, default=None)
    p.add_argument("--nside", type=int, default=None)
    p.add_argument("--steps", type=int, default=None)
    p.add_argument("--dt", type=float, default=None)
    p.add_argument("--seed", type=int, default=None)
    p.add_argument("--n-snap", type=int, default=None)
    p.add_argument("--seed-b", type=int, default=None, help="seed for universe B")
    p.add_argument("--nz", type=int, default=None)
    p.add_argument("--zsep", type=float, default=None)
    p.add_argument("--kwarp", type=float, default=None)
    p.add_argument("--coupling", type=float, default=None)
    p.add_argument("--pad-efolds", type=float, default=None)
    p.add_argument("--animate", action="store_true", help="render MP4 frames")
    p.add_argument("--interactive", action="store_true")
    # few-body orbital demo
    p.add_argument("--o-preset", choices=list(ORBIT_PRESETS), default=None)
    p.add_argument("--o-steps", type=int, default=None)
    p.add_argument("--o-snap", type=int, default=None)
    p.add_argument("--o-dt", type=float, default=None)
    p.add_argument("--o-sweep", action="store_true",
                   help="nbody: sweep coupling strength")
    return p


def sim_from_args(a, preset_key="preset") -> SimConfig:
    base = PRESETS[a.preset]
    kwargs = {}
    for k, attr in (("grid", "grid"), ("nside", "nside"), ("n_steps", "steps"),
                    ("dt", "dt"), ("seed", "seed"), ("n_snap", "n_snap")):
        val = getattr(a, attr, None)
        if val is not None:
            kwargs[k] = val
    return replace(base, **kwargs)


def bulk_from_args(a, preset_key="preset"):
    base = BULK_PRESETS[a.preset]
    kwargs = {}
    for k, attr in (("nz", "nz"), ("z_sep", "zsep"), ("k_warp", "kwarp"),
                    ("coupling_strength", "coupling"), ("pad_efolds", "pad_efolds")):
        val = getattr(a, attr, None)
        if val is not None:
            kwargs[k] = val
    return replace(base, **kwargs)


def orbit_from_args(a):
    """OrbitConfig from CLI args (falls back to the demo preset)."""
    key = a.o_preset or "demo"
    base = ORBIT_PRESETS[key]
    kwargs = {}
    for k, attr in (("n_steps", "o_steps"), ("n_snap", "o_snap"), ("dt", "o_dt")):
        val = getattr(a, attr, None)
        if val is not None:
            kwargs[k] = val
    return replace(base, **kwargs)