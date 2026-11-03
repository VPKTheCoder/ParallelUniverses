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

      (d^2/dz^2 + d^2/dx^2 + d^2/dy^2 + d^2/dw^2 - k_warp^2) u = +4 pi G rho

  The plus sign makes `u<0` for a positive mass, so `a = -grad u` is
  attractive.  The source on each brane is a delta plane; the solver applies
  the `1/dx^3` cell volume explicitly.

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
| `bulk.py`     | The 5D bulk solver (exact 1D z-Green function per transverse Fourier mode); unit test vs analytic Green function |
| `stage3.py`   | Stage 3: two universes coupled through the bulk; velocity-Verlet on the joint system incl. `U_cross`; figures, sweep |
| `nbody.py`    | Few-body orbital layer: two universes (A = star+2 planets, B = star+1 planet), exact direct N-body, interpolated apsides, mesh and exact-kernel drivers |
| `pairbulk.py` | Exact periodic point-particle kernel for the same screened 5D Green function (Gate 4), with force = spline derivative of the potential |
| `gate5.py`    | Gate 5 blind-case generator: pre-registered seeds, translated/rotated geometry, exact-kernel runs, blind/truth writers |
| `gate5_reconstruct.py` | Standalone NumPy-only blind reconstructor: reads only `{id,d,d0,v0,dt,mu}`, fits the in-plane tidal tensor, freezes the prediction digest |
| `gate5_analyze.py` | Gate 5 unblinding after digest verification; evaluates G5.1-G5.10 and writes `report.md` / `report.json` |
| `plot_gate5.py` | Gate 5 recovery figure from `report.json` |
| `animate.py`  | Movie renderer for saved runs, side-by-side for run pairs |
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

is monitored.  The production PM energy diagnostic is a **plateau** in `dt`,
not a clean `dt^2` (see `RESULTS.md`), so it bounds the error but does not by
itself demonstrate self-consistency.  The clean `dt^2` is demonstrated on a
bandlimited spectral-delta pair, where force and energy are an exact gradient
pair.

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

## Results (current state, 2026-11-03)

Gate 1, 2, 3, 4 and 5 are green under pytest:

```text
python -m pytest tests/test_gate1_pm.py tests/test_gate1_strict.py -q   # 15 passed, 778.56 s
python -m pytest tests/test_gate2_strict.py tests/test_gate2_lattice.py -q  # 11 passed, 133.50 s
python -m pytest tests/test_gate3_strict.py -q                          # 16 passed, 45.92 s
python -m pytest tests/test_gate4_strict.py -q                          # 13 passed, 248.89 s
python -m pytest tests/test_gate5_blind.py -q                           # 18 passed, 47.31 s
```

Combined Gate 1-4 rerun after the Gate 4 changes:

```text
python -m pytest tests/test_gate1_pm.py tests/test_gate1_strict.py \
  tests/test_gate2_strict.py tests/test_gate2_lattice.py \
  tests/test_gate3_strict.py tests/test_gate4_strict.py -x -q
# 55 passed in 1128.40 s (18:48)
```

Final combined Gate 1-5 run:

```text
python -m pytest tests/test_gate1_pm.py tests/test_gate1_strict.py \
  tests/test_gate2_strict.py tests/test_gate2_lattice.py \
  tests/test_gate3_strict.py tests/test_gate4_strict.py \
  tests/test_gate5_blind.py -x -q
# 73 passed in 934.77 s (15:34), out/all_gates_1to5_pytest.log
```

- **Bulk solver:** exact z-Green solve; many-k `k=1..8` matches the analytic
  transfer to `<=1.2e-12`; `nz` cancels analytically; `pad_efolds` controls
  the Dirichlet-wall error (`1.5e-2` at pad 1, `1.2e-12` at pad 6).
- **Cross force / energy:** the unit-mass pair at `r=0.25` matches the
  independent periodic image sum (`F=1.2070785104`, `U=-0.3582305772`) to
  `1.2e-9` / `1.9e-9`.  The production CIC force converges to it:
  `2.60e-3`, `1.14e-3`, `6.40e-4` at grids 32/48/64.
- **Reciprocity / momentum:** net cross force `2.99e-13`; joint momentum
  `9.73e-14` over 20 coupled steps.
- **Energy:** clean `dt^2` for the bandlimited spectral-delta pair
  (`6.487e-5`, `1.611e-5`, `4.019e-6`; ratios `4.028`, `4.006`).  The full
  production PM is a **plateau** (`1.7894e-4`, `1.7919e-4`, `1.7925e-4`),
  caused by the CIC-deposit / mesh-energy / central-difference-force mismatch.
  This is a labelled negative result; do not quote it as `dt^2`.
- **Leak scaling:** `u_rms` is exactly linear in `coupling_strength`.
- **Low-pass:** at the weak-coupling Gate-2 control the leaked field has
  `P_u(16)/P_u(1) = 6.53e-29`; the bulk cannot manufacture high-k power.
- **Film:** `manim/two_brane_film.mp4` (1920x1080, 60 fps, 39.70 s) shows the
  corrected equation, mode solution and measured orbit
  (`P=2.00199` vs nominal `2.023091`, `r=0.246305-0.250588`, relative energy
  drift `1.0025e-3`).  It is illustrative, not a detection.
- **Orbital signature (Gate 4):** with the exact periodic screened-5D kernel
  (`pairbulk.PairBulk`, force = `-du/dR` of the same spline), B's early
  relative orbit responds linearly in the coupling:
  `R^2=0.99999998`, intercept `0.0074%` of the `gamma=1` signal, peak
  `2.524e-4` at `gamma=1` (`0.42%` of the `0.06` orbit).  Early `Delta a`
  `R^2=0.99999952`, early `Delta e` `R^2=0.99999693`.  Joint energy including
  `U_cross` scales as `dt^2` (`2.228e-7, 5.569e-8, 1.392e-8`; ratios
  `4.0003, 4.0001`).  Strong-coupling precession is **not** linear: the weak
  fit predicts `+0.836 deg/orbit` at `gamma=1`, measured `-3.957`.  The CIC
  mesh differential force is wrong by `30.6%` at grid 8 and `0.55%` at grid
  64, so the orbital validation uses the exact kernel while the film stays
  illustrative.  `out/gate4/overlay.png` shows the isolated-vs-coupled
  relative orbit, the early-response collapse and the energy `dt^2`.
- **Blind B-only reconstruction (Gate 5):** 48 pre-registered cases (16 null,
  8 each at `gamma=0.05/0.10/0.25`, 4 each exploratory at `0.5/1.0`) were
  generated with the exact periodic kernel.  The standalone reconstructor saw
  only `{id,d,d0,v0,dt,mu}`, fitted the in-plane tidal block, and froze the
  prediction SHA256 before unblinding.  All ten criteria passed: null
  `A_thr=5.10e-11` (numerical floor); detection `8/8` at `gamma=0.05`, `0.10`
  and `0.25`; median `A_rec/A_true=0.9835, 0.9877, 0.9907`; pooled
  `R^2=0.998544`, slope `0.987171`, intercept `3.99e-3`; seed CV at `0.25`
  `0.0184`.  The exploratory `gamma=0.5/1.0` one-period tidal response stays
  linear (median ratios `0.9921`, `0.9830`), unlike the long-time precession
  in Gate 4.  A labelled diagnostic (not a pass criterion) gives median
  relative Frobenius errors of the individual 2x2 tensor components of
  `3.3-5.7%`, larger than the `0.9-1.7%` amplitude bias; the pre-registered
  target is the amplitude, not the components.  This measures an external
  tidal tensor, not the origin of the field.  `out/gate5/recovery.png` shows
  the recovery, ratios and fit residual.

Full tables, tolerances and the negative results are in `RESULTS.md`.


## Validated vs assumed

**Validated by automated pytest with stated tolerances** (see `RESULTS.md`
for every measured value):

- Stage-1 PM gravity: attraction, pair antisymmetry, force law vs periodic
  Ewald, grid/particle/dt convergence, momentum, zero mode, linear growth.
- Stage-2 diagnosis: the initial lattice is a `k=nside` IC artifact; the
  broken kernel is exactly `-dx` times the correct one; the corrected kernel
  erases the lattice for multiple seeds, amplitudes, grids and glass ICs;
  the bulk is low-pass (`P(16)/P(1)=6.5e-29` at weak coupling).
- Stage-3 bulk: many-k analytic transfer, exact-`nz` property, pad and
  `z_sep` convergence, `gamma` linearity/zero, attraction sign, reciprocity,
  joint momentum, cross force and energy vs an independent periodic image
  sum, and clean `dt^2` for the bandlimited force/energy pair.
- Gate-4 orbital layer: isolated closure and `dt^2` precession; `gamma=0`
  bitwise null; exact kernel vs the periodic image sum; early relative-orbit
  and osculating-element response linear in `gamma` (`R^2 > 0.99999`); weak
  precession linear; joint energy including `U_cross` at `dt^2`; the CIC
  differential-force negative result; A's planets bound at `gamma=1`.
- Gate-5 blind reconstruction: exact six-key blind schema and AST scan; a
  sandbox with no truth file; digest-gated unblinding; synthetic-tensor
  recovery to `1e-10`; null `A_thr=5.10e-11`; `8/8` detection at
  `gamma=0.05/0.10/0.25`; median ratios `0.9835/0.9877/0.9907`; pooled
  `R^2=0.998544`, slope `0.987171`; seed CV `0.0184`; 48/48 cases.  The
  tensor-component error is a labelled diagnostic only, not a pass criterion.

**Assumed, approximate, or explicitly not validated**:

- The bulk is a **screened 5D Poisson toy**, not Randall–Sundrum gravity or
  5D GR.  There is no metric, no radion, no 4D graviton zero mode, and hence
  **no 4D Newtonian limit**; the transfer is exponentially screened.  The
  measured `R(k)=toy/4D` quantifies this (screened: `0.351` at k=1 falling to
  `6.9e-6` at k=8; short-range: grows like `k_perp/2`, the 5D `1/r^3` force).
- `coupling_strength` (`gamma`) is a free knob, not derived from a warp
  factor or a brane tension.
- The cosmological background is static and non-expanding; there is no scale
  factor or Hubble flow.  The growth target is `exp(omega t)`, not `D(a)`.
- CIC deposition and central-difference forces are standard PM choices.  The
  production PM cross-channel energy is a plateau in `dt`, not `dt^2`; only
  the spectral-delta pair has a clean `dt^2` result.
- Gate 5's null floor (`5.10e-11`) is **numerical**, not observational noise:
  the blind cases have no measurement error.  The detection thresholds test
  the estimator's numerical floor, not a realistic telescope sensitivity.
- Gate 5 reconstructs only the **in-plane** `2x2` tidal block `{T_xx,T_yy,
  T_xy}`.  A planar orbit cannot constrain `T_zz`, `T_xz` or `T_yz`; the
  pre-registration was amended before data for this reason.  The truth is the
  static Jacobian at B's star, and the residual after the linear fit is
  `~0.2-2.3%` of the signal, so the static-tensor approximation is adequate at
  that level for `s in [0.35,0.55]`.
- Gate 5's pre-registered target is the amplitude `A=||T||_F`, not the
  individual components.  The component-level relative Frobenius error is a
  few percent (median `3.3-5.7%` across the positive sets), larger than the
  `0.9-1.7%` amplitude bias; it is reported as a labelled diagnostic and is
  not a pass criterion.
- Gate 5 measures an **external tidal field**, not its origin.  The field is
  degenerate with unseen mass in B or a modified-gravity term; the blind
  reconstruction does not identify universe A.  No detection is claimed.
- Gate 4's linear response is an **early-time / weak-coupling** statement.
  Strong-coupling precession and the full-period relative-orbit deviation are
  nonlinear and are reported as negative results, not fitted.  The orbital
  layer uses the exact point-particle kernel; the PM mesh does not resolve
  the tidal force at the percent level.
- The orbital `gamma` is the same free knob as the Stage-3 coupling; it is not
  derived from a warp factor or brane tension.  No orbital result is a
  detection.

## Caveats

- The bulk is a toy: linearized screened Poisson, not full
  five-dimensional general relativity; the warp scale is a hand-tuned
  screen.  It has no 4D graviton zero mode and therefore no 4D Newtonian
  limit.
- `bulk.BulkSolver` memory scales as `O(nz * n^2)` and time as
  `O(nz * n^2 * (n/2))` (per-layer exact Green solve); `grid=64` full runs
  are feasible but slow (~4 s/step with defaults).
- CIC forces, fixed timestep, static-box background — all standard PM toy
  choices; the physics conclusions here are qualitative.

## Reproducing

    pip install -r requirements.txt
    python pm.py --preset debug
    python dual.py --preset debug
    python stage3.py --preset debug
    python stage3.py --sweep --grid 32 --nside 32 --steps 40
    python -m pytest tests/test_gate4_strict.py -q
    python probe_gate4_final.py          # regenerate out/gate4/final.npz
    python plot_gate4.py                 # regenerate out/gate4/overlay.png
    python gate5.py                      # generate the 48 blind cases (~9 min)
    python gate5_reconstruct.py          # blind predictions + frozen SHA256
    python gate5_analyze.py              # unblind and evaluate G5.1-G5.10
    python plot_gate5.py                 # regenerate out/gate5/recovery.png
    python -m pytest tests/test_gate5_blind.py -q

All outputs land under `out/`.
