# STATUS — Parallel Universes (reconstructed 2026-10-30)

This file records the state **as found**, not the state after repair. Gate 0 is
reconstruction only. Every physics claim below is marked as verified or
unverified.

## 1. Repository state

- No `.git` directory. `git log` fails: this is not a repository. There is no
  version history to inspect and no way to recover earlier states.
- No `tests/` directory, no `pytest.ini`/`pyproject.toml`, no CI config.
  **There is no automated test suite.** The only executable checks are
  `python bulk.py` (one-mode bulk unit test) and `python nbody.py`
  (isolated two-body closure). Both are `assert`-based scripts that print, not
  pytest tests.
- Python 3.14.6, NumPy 2.5.1, SciPy 1.18.0, Matplotlib 3.11.1, pytest 9.1.1.
- Files present: `config.py`, `pm.py`, `bulk.py`, `dual.py`, `stage3.py`,
  `nbody.py`, `driv_demo.py`, `animate.py`, `instrument.py`, `icecube_check.py`,
  `viz_demo.py`, `README.md`, `INSTRUMENT.md`, `docs/session-log.md`,
  `requirements.txt`, `out/`, `results/`.
- `requirements.txt` lists only numpy/scipy/matplotlib. `pytest` is installed
  on the machine but not declared.

## 2. What exists, by stage

| Stage | Status | Evidence |
|---|---|---|
| 1. Single PM universe | Code exists (`pm.py`), **but the force law is wrong** (see §5). All stage-1 outputs were produced with the wrong force. | `out/stage1/`, `run.json` |
| 2. Two isolated universes | Code exists (`dual.py`); outputs exist. | `out/stage2/` |
| 3. Coupled universes | Code exists (`stage3.py`); outputs exist. Built on the broken PM force and an unvalidated bulk coupling. | `out/stage3/` |
| 4. Movies | Code exists (`animate.py`); MP4s exist. Viewing layer only, no physics validation. | `out/stage2/movie.mp4`, `out/stage3/run/movie.mp4` |
| Orbital layer | **Exists** (`nbody.py`, `driv_demo.py`, `OrbitConfig`). It is a separate direct N-body integrator, not integrated into `stage3.py`. It reuses `attach_bulk_external`. | `nbody.py`, `results/demo_coupled.json` |
| 5. Blind single-brane detection | **Does not exist.** `instrument.py`'s "blind" test shuffles the *known* labels of two-brane runs and uses both A and B data. `INSTRUMENT.md` §10 itself says the single-brane inversion is missing. | `instrument.py`, `INSTRUMENT.md` |

## 3. Last working commands / outputs

- Newest artifact: `results/instrument_report.json`, UTC 2026-10-13T10:43:31Z,
  produced by the default `python instrument.py` (24 null trials, 1 orbit,
  92.1 s wall). The `.md` summary next to it was written at 10:15 and does not
  match the JSON timestamp; treat the JSON as the artifact.
- Stage 3 artifacts: `out/stage3/run/coupled.json`, 2026-08-08, 80 steps,
  grid 64, gamma 4.
- Stage 1 artifact: `out/stage1/run.json`, 2026-08-07, grid 64, nside 32,
  320 steps, dt 0.01.
- `python bulk.py` passes on 2026-10-30 (k=1 rel err 3.86e-6; k=4 7.62e-5).
- `python nbody.py` passes on 2026-10-30 (12 orbits, periastron drift
  9.59e-8, precession +0.00303 deg/orbit).

## 4. Units and cosmology

All quantities are **dimensionless code units**:

| Quantity | Value | Meaning |
|---|---|---|
| Box side `L` | 1 | periodic cube |
| Total mass `M_total` | 1 | `rho_bar = 1` |
| `G` | 0.25 | gravitational constant |
| Time | 1 code time | `omega = sqrt(4*pi*G*rho_bar) = sqrt(pi) = 1.77245` |
| Cosmology | **static, non-expanding** | no scale factor, no Hubble flow, no pressure |

Because the background is static, the analytic linear growth of a density mode
is **exponential**, `delta ∝ exp(omega t)`, with `omega = sqrt(4*pi*G*rho_bar)`.
The Zel'dovich displacement field and `v = omega*psi` are used as a quiet
initial condition for this static box. They are not a cosmological simulation.
This matters: an expanding-universe check (growth factor `D(a)`) would be the
wrong analytic target here.

The bulk is a separate, explicitly toy sector: a screened 5D Poisson field

    (d^2/dz^2 + d^2/dx^2 + d^2/dy^2 + d^2/dw^2 - k_warp^2) u = -4 pi G rho

solved on a 3D transverse grid plus `nz` discrete bulk layers. It is **not**
full Randall–Sundrum gravity and not 5D GR. `coupling_strength` (`gamma`) is a
free multiplier on the bulk source.

## 5. Gate 0 probe: the PM force is wrong

A single unit mass at the box centre, `grid=64`, was probed at radii
`r = 1,2,4,8,10` cells (positions `0.5 + r*dx` along x). The radial
acceleration is **positive** (repulsive) for a positive mass, and its
magnitude is `~0.015–0.022` of `G*M/r^2`:

| r [cells] | measured a_rad | Newtonian | ratio |
|---:|---:|---:|---:|
| 1 | +1.5746e+01 | -1.0240e+03 | -0.0154 |
| 2 | +5.6509e+00 | -2.5600e+02 | -0.0221 |
| 4 | +1.1255e+00 | -6.4000e+01 | -0.0176 |
| 8 | +2.5895e-01 | -1.6000e+01 | -0.0162 |
| 10 | +1.6249e-01 | -1.0240e+01 | -0.0159 |

Cause (verified by a scratch monkey-patch): in `PMBox.__init__`,
`green[good] = +4*pi*G/((2*pi)^2*k2) * window` has the **wrong sign** and is
missing a **1/dx** factor because `rho` is mass per cell, not mass density.
Multiplying the kernel by `-1/dx` gives:

| r [cells] | fixed a_rad | ratio to Newton |
|---:|---:|---:|
| 1 | -1.0078e+03 | 0.984 |
| 2 | -3.6166e+02 | 1.413 |
| 4 | -7.2031e+01 | 1.126 |
| 8 | -1.6573e+01 | 1.036 |
| 10 | -1.0399e+01 | 1.016 |

This is the **first failing gate**: Gate 1a. It explains the "grid-locked
lattice" movie: with repulsion and a 64x-too-weak force, the initial particle
lattice never collapses; the visible dots are the initial `nside=32` lattice,
and the "growth" is the initial velocity field coasting and then stalling.
This is an artifact, not physics. It must be fixed and every earlier result
re-run before Gate 2 can be interpreted.

## 6. Unverified claims currently in README/INSTRUMENT.md

These are **not** accepted until a pytest test with a stated numeric tolerance
passes:

- stage-1 growth rate `omega_fit/omega_exact ≈ 0.64–0.66` is called a "known
  systematic"; this is almost certainly the broken force, not a systematic.
- stage-3 total-energy drift including `U_cross` (~1.8e-3) and the claim that
  the cross channel is self-consistent.
- bulk transfer error <5% at only two wavenumbers (`k=1`, `k=4`); no
  many-k sweep, no `nz`/`z_sep`/`pad_efolds` convergence.
- "leak exactly linear in gamma" (tested at gamma = 0.5,1,2,4 with a
  zero-point forced through the origin).
- cross-correlation null floor `sigma ≈ 0.235` at `grid=16`, `nside=8` only.
- orbital `gamma_min ≈ 1.7e-6` (linear extrapolation, not an injection test).
- "blind" classification in `instrument.py` (label shuffle of two-brane runs,
  not a blind single-brane reconstruction).
- stage-2 independence and stage-3 "monotonic" correlation shift.

## 7. Labeled assumptions from the start

- **A1.** Static background, no expansion. Analytic growth target is
  `exp(sqrt(4*pi*G*rho_bar) t)`.
- **A2.** PM softening is a Gaussian k-space window with
  `softening_cells=0.6`; sub-2-cell forces are not expected to match `1/r^2`.
- **A3.** The bulk is a linear screened-Poisson toy, not RS gravity. The
  `coupling_strength` is a free parameter, not derived from a 5D metric.
- **A4.** The orbital layer uses direct point-mass gravity in a periodic box
  with minimum-image separation; it is a separate model, not a PM subgrid
  model.
- **A5.** All masses, lengths and times are code units; no physical mapping is
  claimed.

## 8. Next action

Gate 1a: fix the PM Green function, add pytest tests for force law,
anisotropy, two-body Kepler, momentum, zero mode, linear growth, and
convergence. Do not proceed to Gate 2 until Gate 1 passes. Re-run the Gate 0
checks (`bulk.py`, `nbody.py`) after the fix.
