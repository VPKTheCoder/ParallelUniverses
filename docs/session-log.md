# Session Work Log — Parallel Universes

Date: 2026-08-07

## What was done

Work this session covered the **5D bulk solver** (`bulk.py`) and the
**stage-3 two-universe coupling plumbing** in `pm.py`.

### 1. Bug found & fixed in `BulkSolver._solve1d`

- **Symptom:** the bulk unit test failed with a ~250x amplitude mismatch
  (`|u_B| obs 6.79  pred 3.9e4`).
- **Root cause:** the back-substitution loop reused a rolling scalar, so the
  routine returned `u[0]` (the near-boundary layer on the source side) instead
  of the requested destination brane layer.
- **Fix:** store the full solution vector and return `us[dl]` (`bulk.py:141`).
- **Also fixed:** the unit test's analytic prediction contained an erroneous
  `1/dz`; the discrete RHS already encodes the delta-plane, so the analytic
  amplitude is `(4 pi G / (2 kappa)) * sigma_hat * exp(-kappa z)` with no `dz`.
- **Verified:** unit test now passes at rel. error ~4e-6 (k=1), ~8e-5 (k=4);
  the high-k damping ratio matches the analytic prediction to 4 decimals —
  confirming the RS-style exponential bulk attenuation.
- **Sanity check:** the discrete Green's function matches the continuum
  analytic solution `u(z) = (4 pi G sigma / (2 kappa)) * exp(-kappa z)` to
  within the O((kappa*dz)^2) discretization error.

### 2. Stage-3 coupling plumbing added to `pm.py`

- `PMBox.gather_positions(f, x)` — CIC-interpolates a scalar `(n,n,n)` or
  vector `(n,n,n,K)` grid field at particle positions; protects `self.x`
  from mutation when probing arbitrary x (`pm.py:208`).
- `attach_bulk_external(box, bulk, box_src, src_brane, dst_brane)` — wires
  `box.a_external` to the bulk-mediated acceleration sourced by the partner
  universe's density grid (`box_src.rho`): deposits it, ships it across the
  screened bulk with `bulk.field()`, computes the transverse acceleration
  with `bulk.accel_field()`, and gathers it at `box`'s particles (`pm.py:225`).

### 3. Smoke test

- Ran a two-universe coupled run (grid=16) for 6 leapfrog steps:
  accelerations finite and well-behaved in both universes.
- `bulk.py`, `pm.py`, `config.py`, `dual.py` all pass `py_compile`.

## File map

| File | Content |
|------|---------|
| `bulk.py`    | 5D screened-Poisson bulk solver (batched 1D Thomas solve per transverse Fourier mode); unit test |
| `pm.py`      | Particle-mesh Newtonian PM code; stage-3 `gather_positions` + `attach_bulk_external` |
| `config.py`  | `SimConfig`, `BulkConfig` (bulk params: nz, z_sep, k_warp, coupling_strength), presets |
| `dual.py`    | Stage-2 two-interest parallel-universe driver (independent seeds) |

## API notes

```python
from bulk import BulkSolver
from pm import PMBox, attach_bulk_external, SimConfig

cfg   = SimConfig(grid=64, nside=32, n_steps=320, n_snap=32, dt=0.01, delta_rms=0.08)
bA    = PMBox(cfg, seed=1)
bB    = PMBox(cfg, seed=2)
bulk  = BulkSolver(cfg.grid, cfg.dx, nz=24, z_sep=1.0, k_warp=3.0, G=cfg.G)

attach_bulk_external(bA, bulk, bB, src_brane="B", dst_brane="A")
attach_bulk_external(bB, bulk, bA, src_brane="A", dst_brane="B")

# evolve both; each compute_accel() automatically includes the other side
bA.compute_accel()
bB.compute_accel()
```

## Physical motivation

This is the toy/sandbox part of the codebase. The bulk is an RS-style
extra dimension: a scalar potential propagates between two brane-universes
with a screened-Poisson decay `exp(-sqrt(k_perp^2 + k_warp^2) * z)`. High
spatial frequencies are attenuated hardest — the bulk acts as a low-pass
filter on the leaked gravitational "signal" — which is the effect stage 3
is designed to characterize.

## Stage 3 (completed)

**`stage3.py`** — coupled-universe driver:

- Both brane-universes evolve in lockstep (single velocity-Verlet on the
  joint system). Each box's force = internal PM gravity + the cross force
  `-grad_perp u` where `u` is the bulk field sourced by the partner brane's
  density (solved per step in both directions).
- Total energy includes `U_cross = 1/2 sum( rho_A u_B->A + rho_B u_A->B )`;
  global drift ~1e-3 over a demo run (grid 48, 120 steps) — the coupling
  is implemented self-consistently.
- Diagnostics: leaked-potential map on the partner brane, leak power
  spectrum vs the analytic `exp(-2 sqrt(k_perp^2 + k_warp^2) z_sep)`
  envelope (bulk = low-pass filter), A-B density cross-correlation, and a
  coupling-strength sweep.

Key parameter insight: with `z_sep = 1` every resolvable mode is saturated
(`k_perp z_sep ~ 6`).  Preset default moved to `z_sep = 0.3`, `nz = 8`,
`pad_efolds = 4` so the first few modes sit on the interesting part of the
filter curve.  Added `BulkConfig.pad_efolds` and `BulkSolver(pad_efolds=...)`.

Sweep result (grid 32, 40 steps): leak `u_rms` exactly linear in
`coupling_strength`; cross-correlation shifts monotonically away from the
isolated control.  Outputs under `out/stage3/`.

**README.md** written (modules, units, stages, running, results, caveats).

## Stage 4 (completed)

**`animate.py`** — movie rendering of saved runs (was declared in the CLI
as `--animate` but never implemented):

- `build_movie(runA_dir, runB_dir, out_path, ...)`: loads `snap_*.npz`
  snapshots written by `RunData.save()`, pre-bins 2D density projections,
  renders MP4 with ffmpeg (libx264), side-by-side for run pairs
  (stage-2/3 universes A | B).
- Wired `--animate` into `dual.py` and `stage3.py` (renders the movie of
  the run just produced).
- Rendered demos: `out/stage3/run/movie.mp4` and `out/stage2/movie.mp4`.

Also fixed along the way:

- **Stale-snapshot bug**: `RunData.save()` previously left old
  `snap_*.npz` files behind, so movies picked up frames from earlier runs.
  It now clears the snapshot files first (`pm.py`).
- Removed dead code in `pm.py`: leftover `shape_src` in
  `attach_bulk_external`, duplicate `_gather_probe` branch folded into
  `gather_positions`.