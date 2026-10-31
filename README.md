# Parallel Universes

Newtonian-limit toy model of two brane-universes coupled through a shared
(5th) dimension.  Everything is a deliberately small, didactic simulation
suite; the extra-dimensional physics is the only toy part and is
documented as such.

## What the model is

- **Two 3D universes (A and B)** live on two parallel 3-branes separated by
  a bulk distance `z_sep` in an extra dimension.
- Each universe is a periodic particle-mesh N-body box (Newtonian gravity,
  static-background cosmology, Zel'dovich initial conditions — a "quiet
  start" of linearly-growing Jeans modes).
- The brane masses are delta-plane sources of a **screened 5D Poisson**
  field in the bulk (Randall–Sundrum-style analogy):

      (d^2/dz^2 + d^2/dx^2 + d^2/dy^2 + d^2/dw^2 - k_warp^2) u = -4 pi G rho

  whose single-brane Green function decays as

      u ~ exp(-sqrt(k_perp^2 + k_warp^2) * z).

  This is *not* a full-GR treatment: it is a linearized toy whose point is
  the two qualitative effects of the extra dimension:

  1. **Exponential attenuation with bulk distance** (RS warp-like
     suppression of inter-universe interaction),
  2. **Low-pass filtering**: high spatial frequencies `k_perp` are damped
     hardest, so the "leaked" gravitational signal arriving on the partner
     brane is smoothed — the bulk acts as a spatial low-pass filter.

## Code units

    box size   L = 1         total mass  M_tot = 1   ->  bar_rho = 1
    G = 0.25   ->  Jeans/growing-mode angular frequency
    omega = sqrt(4 pi G bar_rho) = sqrt(pi) ~ 1.77
    (1 time unit ~ one dynamical/collapse time)

Physical mapping notes live in `config.py` (`config_code_units()`).

## Modules

| File          | Contents |
|---------------|----------|
| `config.py`   | `SimConfig`, `BulkConfig`, presets, code units, CLI arg parsing |
| `pm.py`       | Particle-mesh N-body box: Zel'dovich ICs, CIC, FFT Poisson, leapfrog, energy/mode diagnostics, stage-1 driver; stage-3 gather hooks |
| `dual.py`     | Stage 2: two independent universes (isolated control), independence check |
| `bulk.py`     | The 5D bulk solver (batched 1D Thomas solve per transverse Fourier mode); unit test vs analytic Green function |
| `stage3.py`   | Stage 3: two universes coupled through the bulk; velocity-Verlet on the joint system incl. `U_cross`; figures, sweep |
| `animate.py`  | Stage 4 (viewing): render MP4s of saved runs, side-by-side for run pairs |
| `docs/`       | Session work log |
| `out/`        | All run outputs (stage1, stage2, stage3, movies) |

## Stages

### Stage 1 — single-universe validation  (`python pm.py`)
Validates the PM code: total-energy and momentum conservation, growth of
the seeded large-scale mode against the exact Jeans rate `omega_exact`,
`delta_rms` growth, power spectra.  Output in `out/stage1/`.

### Stage 2 — two independent universes  (`python dual.py`)
Runs the same solver twice with different seeds, *no* coupling.  Checks the
two density fields are statistically uncorrelated (cross-correlation ~ 0).
These are the "isolated control" cases.  Output in `out/stage2/`.

### Stage 3 — coupled universes through the bulk  (`python stage3.py`)
Both universes evolve in lockstep; each sees the other's mass through the
bulk field (screened 5D Poisson).  The extra acceleration on each brane is

    a_cross = -grad_perp u(leaked from partner brane)

added to the internal Newtonian force.  The joint system is integrated with
one velocity-Verlet step; total energy including the cross term

    U_cross = 1/2 sum_cells ( rho_A * u_{B->A} + rho_B * u_{A->B} )

is monitored for conservation (validates the coupling is self-consistent).

Diagnostics (in `out/stage3/run/` and `out/stage3/sweep/`):

- **side_by_side.png** — final density projections of A and B plus the
  leaked potential field on B's brane,
- **coupling_diagnostics.png** — energy budget (total drift incl. U_cross),
  density cross-correlation A vs B over time, leak-potential rms, and the
  **leak power spectrum** with the analytic
  `exp(-2 sqrt(k_perp^2 + k_warp^2) z_sep)` envelope overlaid (the
  low-pass-filter signature of the extra dimension),
- **sweep/** — same pair of universes at several `coupling_strength`
  values: the leak amplitude scales linearly with the knob and the induced
  cross-correlation shifts monotonically.

### Stage 4 — movies  (`python animate.py`)
Renders MP4s from any saved run (pre-binned density projections, fixed
log-scale colorbar).  Pass `--runA` and `--runB` for a side-by-side pair:

    python animate.py --runA out/stage3/run/runA --runB out/stage3/run/runB \
                      -o out/stage3/movie.mp4 --fps 12

The stage drivers also accept `--animate` to render the movie for the run
they just produced (`python dual.py --animate`, `python stage3.py --animate`).
Requires `ffmpeg` on PATH.

## Running

    python pm.py --preset debug                 # stage 1
    python dual.py --preset debug --seed 101    # stage 2
    python stage3.py --preset debug             # stage 3 (coupled)
    python stage3.py --coupling 0.0             # isolated control, same seeds
    python stage3.py --sweep --steps 60 --grid 32   # coupling scan
    python animate.py --runA out/stage3/run/runA --runB out/stage3/run/runB -o stage3.mp4

Bulk tuning: `--nz`, `--zsep`, `--kwarp`, `--coupling`, `--pad-efolds`.

Notes on parameter choices:

- `z_sep` is measured against the *transverse* mode spacing.  On a unit
  box the lowest nonzero Fourier mode has `k_perp = 2 pi`, so with
  `z_sep = 1` every resolvable mode is deeply saturated
  (`k_perp z_sep ~ 6`) and the leak is negligible.  `z_sep ~ 0.3`
  (preset default) puts the first few modes inside the interesting part of
  the filter curve.
- `k_warp z_sep` sets the monopole leak efficiency; the default
  `3 * 0.3 = 0.9` gives `e^-0.9 ~ 0.4` for the monopole.
- `coupling_strength` (gamma) is an explicit knob in front of the bulk
  source; measured leak amplitude is linear in it.
- `pad_efolds` trades accuracy (Dirichlet-wall echoes) against cost.

## Results (current state of the demo, `out/stage3/`)

- Energy: total drift including `U_cross` ~ **1.8e-3** over 120 steps
  (grid 48) — the cross-channel conserves energy at the same level as the
  internal integrator.
- Leak scaling: `u_rms` is exactly linear in `coupling_strength`
  (1x → 2x → 4x gamma doubles the leak amplitude), confirming the bulk
  channel is a well-behaved linear filter.
- The leak power spectrum tracks the analytic `exp(-2 kappa z_sep)`
  envelope: high-k modes die exponentially — the extra dimension smooths
  the signal between universes.
- Density cross-correlation A–B remains near zero in the control and is
  only weakly displaced by the coupling at these leak levels: the warped
  bulk strongly suppresses inter-universe interaction (as expected).

## Caveats

- The bulk is a toy: linearized screened Poisson, not full
  five-dimensional general relativity; the warp scale is a hand-tuned
  screen.
- `bulk.BulkSolver` memory scales as `O(nz * n^2)` and time as
  `O(nz * n^2 * (n/2))` (per-layer batched Thomas); `grid=64` full runs
  are feasible but slow (~4 s/step with defaults).
- CIC forces, fixed timestep, static-box background — all standard PM toy
  choices; the physics conclusions here are qualitative.

## Reproducing

    pip install -r requirements.txt
    python pm.py --preset debug
    python dual.py --preset debug
    python stage3.py --preset debug
    python stage3.py --sweep --grid 32 --nside 32 --steps 40

All outputs land under `out/`.
# ParallelUniverses
