# STATUS — Parallel Universes (reconstructed 2026-10-30)

This file records the state **as found**, not the state after repair. Gate 0 is
reconstruction only. Every physics claim below is marked as verified or
unverified.

**Current status (2026-11-03):** Gates 0-5 are complete.  The combined
Gate 1-4 rerun is **55 passed in 1128.40 s**; Gate 5 is **18 passed in
47.31 s**; the final combined Gate 1-5 run is **73 passed in 934.77 s**
(`out/all_gates_1to5_pytest.log`).  The chronological sections below record
how the as-found state was repaired; the final Gate 5 record is at the end of
the file.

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

---

# Update 2026-10-31 — Gates 1 and 2 completed

This section is an append-only progress record.  The as-found history above is
preserved unchanged.

## Gate 1 — PASS

`tests/test_gate1_strict.py` (plus the weaker legacy `tests/test_gate1_pm.py`)
passes: **15 passed in 603.79 s** (`out/gate1_pytest.log`).  Tolerances and
measured values are tabulated in `RESULTS.md`.

Key outcomes:

- The fixed PM Green function is attractive and matches the periodic Ewald
  reference: axial error 10.23% at 4 cells falling to 1.06% at 20 cells;
  grid 64 and 128 agree within 0.05 percentage points at fixed cell radius.
- Direct Kepler: period error 9.0e-6, energy drift 4.4e-6, angular-momentum
  drift 5.3e-14 over 6 orbits.
- Leapfrog energy error on an eccentric orbit scales as dt² (halving ratios
  4.0015 and 4.0004).
- Momentum drift 4.2e-14; zero-mode force change 6.9e-12; self-force 2.8e-17.
- Linear growth matches `omega=sqrt(4*pi*G*rho_bar)` to 0.10% at k=1 and
  0.39% at k=2.
- Grid, particle-count and timestep convergence were varied separately.
- The ~25°/orbit PM precession in the small periodic box is **real Ewald
  dynamics**, not a CIC artifact: the Ewald force log-slope is n≈-2.13 and
  predicts 25.0° at a=0.2; PM grids 64/128 reproduce it to ~2–3°.

## Gate 2 — PASS

`tests/test_gate2_lattice.py tests/test_gate2_strict.py`: **11 passed in
102.99 s** (`out/gate2_all_pytest.log`).  `tests/test_gate2_strict.py` is the
authoritative quantitative suite (8 tests, 92.93 s).

Key outcomes:

- The lattice is an initial-condition artifact, not a gravitational
  structure.  At t=4 (grid 32, nside 16, seed 42), the corrected kernel
  lowers the Bragg ratio from 1.95e4 to 0.0407 and raises the smoothed
  variance to 2.479; the exact pre-fix kernel (`-dx` times the correct
  kernel) leaves the Bragg ratio at 414.8 and the smoothed variance at
  0.0204.
- The separation holds for seeds 10/42/101, amplitudes 0.01–0.15, grids
  32/64, nside 16/32, and lattice-vs-glass ICs.
- A density-relaxed glass has Bragg 0.524 and smoothed variance 6.7e-7,
  versus 1.95e4 and 6.37e-4 for the lattice.  Raw variance is dominated by
  shot noise and is not a reliable lattice diagnostic at nside < grid.
- Bulk coupling gamma=0 vs 4 changes same-universe Bragg peaks by <0.02%
  and the smoothed variance by <1e-5 relative; the bulk is low-pass and
  does not create the artifact.  (Superseded 2026-11-02: after the bulk
  `1/dx^3` normalization fix, `gamma=4` is strong coupling; see the Gate 3
  update below for the recalibrated weak-coupling control.)
- **Diagnostic bug fixed:** `pm.power_spectrum` binned against normalized
  `np.fft.fftfreq(n)` rather than integer cycles/box, so only k=1 was
  populated.  It now uses `fftfreq(n)*n` and includes the Nyquist shell.
- **Legacy test corrected:** `tests/test_gate2_lattice.py` had reconstructed
  the broken kernel with softening `0.6*dx` instead of `0.6` cells.  It now
  uses the exact `-dx * green_correct`.  It remains a smoke test; the strict
  suite is authoritative.

## Still unverified / next

- Gate 3: audit `bulk.py` and `tests/test_gate3_bulk.py`; many-k, nz/z_sep/
  pad convergence, reciprocity, joint momentum, joint energy including the
  cross term with dt scaling, and an analytic cross-brane force.
- Gate 3 must also fix the stage-3 energy normalization: the printed
  `dE/E0` divides by an initial energy near zero.  At gamma=0, the absolute
  energy change is ~1.7e-4 while the printed relative drift is 14.
- Gate 4: orbital signature and coupling scaling.
- Gate 5: pre-registration, true B-only blind reconstruction, null controls,
  injection-recovery.  No such test exists yet.

---

# Update 2026-11-02 — Gate 3 completed; Gate 2 control recalibrated

This section supersedes the "Still unverified" list above for Gates 1–3.

## Bulk sign and normalization repair

The bulk solver had two independent errors:

1. **Sign.**  The RHS of the screened Poisson equation was negative, which made
   a positive mass repel.  It is now
   `(d_z^2 + grad_perp^2 - k_warp^2) u = +4*pi*G*rho*delta(z-z_b)`, so `u<0`
   and the force is attractive.
2. **Cell volume.**  The inverse discrete transform was not divided by `dx^3`,
   so the physical potential was too small by `n^3`.  `BulkSolver.field` now
   divides by `dx^3`.

The exact 1D z-Green function is retained.  Because the source and destination
sit on the brane layers, `nz` cancels analytically; `pad_efolds` is the
convergence knob.  Verified: many-k `k=1..8` relative error `<=1.2e-12`; pad
errors `1.5e-2, 1.3e-4, 1.4e-6, 1.3e-8, 1.2e-12`; `z_sep` law to `1e-15`.

## Gate 3 — PASS (16 tests, 45.92 s)

`python -m pytest tests/test_gate3_strict.py -q` -> **16 passed in 45.92 s**.
The stale `tests/test_gate3_bulk.py` was removed (pre-fix normalization, wrong
predicted sign, invalid `O(dz^2)` expectation).

Highlights:

- Cross force and energy match the independent periodic image sum
  (`F=1.2070785104`, `U=-0.3582305772`) to `1.2e-9` and `1.9e-9`.
- Production CIC force converges to the image sum: grid 32/48/64 errors
  `2.60e-3 / 1.14e-3 / 6.40e-4`.
- Reciprocity `2.99e-13`; joint momentum `9.73e-14`; cross-energy symmetry
  `<1e-14`.
- **Clean `dt^2`:** bandlimited spectral-delta pair, drift `6.487e-5`,
  `1.611e-5`, `4.019e-6` at dt `0.02/0.01/0.005`, ratios `4.028`, `4.006`.
- **Negative result:** production PM drift is a plateau
  `1.7894e-4, 1.7919e-4, 1.7925e-4` (ratio `1.0017`), not `dt^2`.  The cause
  is the CIC-deposit / mesh-energy / central-difference-force mismatch, the
  same limitation as the Stage-1 PM diagnostic.  The test asserts the plateau
  so it cannot be quietly mistaken for convergence.
- **RS differences quantified:** the toy has no 4D Newtonian limit; screened
  `R(k)` is `0.351, 0.127, 6.3e-3, 6.9e-6`, while the short-range regime grows
  like `k_perp/2` (5D `1/r^3`).  It is a screened 5D toy, not RS gravity.

## Gate 2 control recalibrated

After the `1/dx^3` fix, `gamma=4` is no longer a perturbation: the cross
acceleration is `1.14x` the internal acceleration and the box collapses
(A Bragg `190 -> 2.35`).  The old "identical dynamics at gamma=4" control was
therefore invalid, not a failure of the lattice diagnosis.

The control is now defined by `a_cross_rms/a_internal_rms < 1e-3`, which
selects `gamma=0.002` (measured `5.68e-4`).  At that coupling the same-universe
Bragg, smoothed variance and projection peaks change by `0.05–0.61%`
(tolerance 1%), and the leaked field itself satisfies
`P_u(16)/P_u(1) = 6.53e-29 < 1e-10`.  Full Gate 2 rerun: **11 passed in
133.50 s**.

## Gate 1 rerun

`python -m pytest tests/test_gate1_pm.py tests/test_gate1_strict.py -q`
-> **15 passed in 778.56 s** (2026-11-02, after the Stage-3 changes).

## Snapshot and energy diagnostic fixes

- `stage3.run_coupled` now forces a final snapshot, so the last saved state is
  the true `t_final` (verified: n_steps=37, n_snap=4 -> last snapshot at
  `t=0.7400000095` vs `t_final=0.7400000000`).
- Total-energy drift uses the positive scale
  `E_scale = KA0+KB0+|PEA0|+|PEB0|+|Uc0|`; the legacy `dE/E0` key is kept but
  documented as cancellation-prone.  A joint-momentum diagnostic was added.

## Film

`manim/two_brane_film.mp4`: 1920x1080, 60 fps, 39.70 s, 3.9 MB.  Corrected
bulk equation and mode solution; measured orbit `P=2.00199` vs nominal
`2.023091`, `r=0.246305–0.250588`, relative energy drift `1.0025e-3`.  The
film is illustrative and makes no detection claim.

## Still unverified / next

- **Gate 4:** orbital signature with a star and planets per universe, isolated
  vs coupled overlay, and a measurable signature that scales with coupling.
  `tests/test_gate4_orbital.py` exists but has an unaudited failing test
  (`test_orbital_energy_conservation`).
- **Gate 5:** pre-registration before running, true B-only blind
  reconstruction, nulls, injection-recovery, seed variance, thresholds, and a
  code-level guarantee that A cannot leak into the reconstruction.  No such
  test exists yet.
- The production PM cross-channel energy diagnostic remains a plateau; do not
  claim `dt^2` for it.  A production-consistent force/energy pair would be a
  code change, not a tolerance change.

## Gate 4 - PASS (2026-11-03)

`python -m pytest tests/test_gate4_strict.py -q` -> **13 passed in 248.89 s**.
Every tolerance was frozen from `probe_gate4_precession.py`,
`probe_gate4_force.py`, `probe_gate4.py`, `probe_gate4b.py`,
`probe_gate4_exact.py` and `probe_gate4_final.py` before the suite ran.

### What was wrong with the legacy Gate-4 test

`tests/test_gate4_orbital.py` failed its closure test at `-0.068 +/- 0.17
deg/orbit`.  The orbit was fine; the *measurement* was quantised.  At
pericentre `r_p=0.045`, `v_p=2.635`, one `dt=1e-4` step sweeps
`dtheta = 0.336 deg`, so the nearest-sample apsis angle has a `0.34 deg`
floor.  `periapsis_series` now fits `r(t)` quadratically and evaluates the
position at the fitted minimum: measured `-1.29e-3 deg/orbit` at `dt=1e-4`,
and halving `dt` quarters it (`-5.13e-3, -1.29e-3, -3.21e-4`; ratios
`3.99, 4.01`).  The tolerance was not changed to hide the failure.

The legacy linearity test used `max|xB - xB_iso|`, which is the common-mode
displacement of B driven by A's star monopole: at `gamma=1` it is `13.6x`
the relative-orbit signal.  The legacy energy test used `driv_demo.tot_E`,
which omits `U_cross`; the measured no-cross drift is `0.26659` versus
`5.57e-8` with the cross term, a factor `4.79e6`.  The file was removed and
superseded; both traps are now measured by tests.

### Discretisation change

The CIC mesh does not resolve the differential (tidal) force across the
`0.06` orbit.  Against the exact periodic image sum at `t=0`, the relative
error is `30.6%` at grid 8, `8.2%` at grid 16, `1.69%` at grid 32 and `0.55%`
at grid 64.  Gate 4 therefore uses `pairbulk.PairBulk`, the same screened 5D
Green function as `BulkSolver` evaluated exactly for a few point masses:
periodic images `[-5,5]^3`, cubic-spline `u(R)`, force = `-du/dR` of the same
spline.  At `r=0.25` the kernel matches the independent image sum to
`2.13e-7` in force and `4.00e-8` in energy; `nimg=5` vs `6` differs by
`1.30e-7`.  The film/demo mesh path is unchanged and remains illustrative.

`nbody.py` gained `step_pair_exact`, `run_pair_exact`, and
`run_pair(..., cross=..., gamma=...)`; the control path returns `vB_iso`.

### Final measurements

- Isolated closure: drift `3.96e-11`, precession `-1.286e-3 deg/orbit`.
- `gamma=0` null: `0.0` (bitwise).
- Early relative orbit: `R^2=0.99999998`, intercept/signal `7.44e-5`,
  `y/gamma=2.52e-4`; at `gamma=1` peak `2.524e-4` = `0.42%` of the orbit.
- Early `Delta a`: `R^2=0.99999952`, intercept/signal `3.69e-4`.
- Early `Delta e`: `R^2=0.99999693`, intercept/signal `9.24e-4`.
- Weak precession: `0.02210, 0.04376, 0.08485` at `gamma=0.025,0.05,0.1`;
  slope `0.8345`, intercept `0.00156`, `R^2=0.999824`.
- Joint energy, `gamma=1`: `2.228e-7, 5.569e-8, 1.392e-8` at
  `dt=2e-4,1e-4,5e-5`; ratios `4.0003, 4.0001`.  `U_cross(0)=-0.2783098`,
  `E(0)=-0.2794132`.
- A's planets stay bound at `gamma=1` (planet-1 `r=0.0293-0.0606`,
  planet-2 `r=0.0855-0.1061`).

### Negative results (asserted, not hidden)

1. Precession is nonlinear beyond weak coupling.  The weak fit predicts
   `+0.836 deg/orbit` at `gamma=1`; measured `-3.9574`, deviation `4.79`.
2. Full-period `max|d_B-d_B,iso|` is not linear in `gamma`: `y/gamma` runs
   `6.2e-3 -> 3.9e-3 -> 1.33e-2` over `gamma=0.05..1`.
3. The coarse mesh cannot support a percent-level orbital claim
   (`30.6%` differential-force error at grid 8, `0.55%` at grid 64).

### Artifacts

- `tests/test_gate4_strict.py` (13 tests, authoritative).
- `pairbulk.py`; `nbody.py` exact driver.
- `out/gate4/final.npz` (regenerated with the true time axis); the previous
  file had `t` accidentally set to the `d_c` array.
- `out/gate4/overlay.png` from `plot_gate4.py`: relative orbit isolated vs
  coupled, early-response collapse, energy `dt^2`.
- `out/gate4_pytest.log`, `out/gate4_final.log`.

### Next

Gate 5 has not started: pre-registration must be written before any blind
B-only reconstruction runs.  It needs a code-level guarantee that A cannot
leak into the reconstruction, nulls, injection-recovery, seed variance and
thresholds.  No production PM `dt^2` claim is made.


## Gate 5 - PASS (2026-11-03)

`python -m pytest tests/test_gate5_blind.py -q` -> **18 passed in 47.31 s**.
This supersedes the "Gate 5 has not started" note above.

### Protocol and blindness

- `GATE5_PREREGISTRATION.md` fixed before any blind file: 48 cases, seeds,
  in-plane estimator, G5.1-G5.10.
- Pre-data corrections recorded in the file: `T_zz` is unobservable from a
  planar orbit, so the target is the 2x2 block; the self-gravity Jacobian
  `J_K(t)` was added to the linearized response; A is translated to
  `s in [0.35,0.55]` rather than rotated about the box centre.
- The first generation attempt was stopped after two null cases, before
  `run_all` wrote any file, because ids were assigned in set order and would
  leak the `gamma` label.  The generator now shuffles the case order with
  seed 20261103 (logged only in `generation.json`), and the production run
  started from scratch.  No blind file existed during the first attempt and
  no criterion was evaluated on it.
- Blind file keys are exactly `{id,d,d0,v0,dt,mu}`; 48 cases, 1848 samples
  each.  The reconstructor is standalone NumPy, run in a sandbox containing
  only its source and `blind.npz`; an AST test forbids source symbols and
  imports, and an extra-key blind file is rejected at runtime.
- Predictions SHA256
  `07ee7b9fb2a56422a395dd31181625b8f75f381800d60bd8f0429b7e5b223955`
  was frozen before `truth.npz` was opened.  A tampered prediction is
  refused (tested).

### Measurements

- Null: `A_thr=5.101576e-11`; max null `5.157374e-11`; 1/16 exceed
  (percentile definition).
- Detection `8/8` at `gamma=0.05`, `0.10` and `0.25`.
- Median `A_rec/A_true`: `0.983491`, `0.987665`, `0.990711`.
- Pooled fit: `R^2=0.998544`, slope `0.987171`, intercept `3.991003e-3`.
- Seed CV at `gamma=0.25`: `0.018396`.
- Exploratory `gamma=0.5`: median `0.992135` (range `0.987835-1.028509`);
  `gamma=1.0`: median `0.982975` (range `0.967084-1.006798`).
- 48/48 cases, all finite, condition numbers `<100`.
- Diagnostic (not a pass criterion): median relative Frobenius error of the
  full 2x2 tensor `3.2514e-2, 4.7034e-2, 4.0845e-2, 3.7049e-2, 5.7029e-2`
  at `gamma=0.05,0.10,0.25,0.50,1.0`; maxima
  `9.6102e-2, 9.8339e-2, 6.1392e-2, 1.0843e-1, 8.9353e-2`.  Component
  errors are larger than the amplitude bias; the pre-registered target is
  the amplitude.

### Test failure found and fixed

The first strict Gate 5 run was `16 passed, 1 failed`: `test_g5_10` requested
`n_samples` from the report, but `gate5_analyze.py` omitted that column when
building the case rows.  This was a reporting-schema omission, not a physics
failure.  The analyzer now carries `n_samples`; the rerun was **18 passed in
47.31 s**.  No threshold, prediction or physics module was changed.

### Negative results / limitations

1. The null floor is numerical (absolute-vs-relative leapfrog), not
   observational noise; the cases contain no measurement error.  The
   detection thresholds are not a realistic sensitivity claim.
2. Only the in-plane 2x2 tidal block `{T_xx,T_yy,T_xy}` is observable.
   `T_zz`, `T_xz` and `T_yz` multiply zero for the planar orbit.
3. The truth is the static Jacobian at the initial star position.  The
   residual after the linear fit is `~0.2-2.3%` of the signal; the recovery
   bias is measured, not hidden.  No time-dependent tensor is fitted.
   Individual tensor components are recovered only to a median `3.3-5.7%`
   relative Frobenius error (diagnostic, not a pass criterion), worse than
   the `0.9-1.7%` amplitude bias.
4. The origin of the field is not identified.  The external quadrupole is
   degenerate with unseen mass in B or a modified-gravity term; a full pass
   is not evidence for universe A.

### Artifacts

- `gate5.py`, `gate5_reconstruct.py`, `gate5_analyze.py`, `plot_gate5.py`,
  `tests/test_gate5_blind.py`.
- `out/gate5/{blind.npz,truth.npz,generation.json,predictions.csv,`
  `predictions.sha256,report.md,report.json,recovery.png}`.
- Logs: `out/gate5_generation.log`, `out/gate5_reconstruct.log`,
  `out/gate5_analyze.log`, `out/gate5_pytest.log`.
- Audit hashes: preregistration
  `cb352a82544acafa2951b299ee7184f807edd32136db3629295d1cecf4a19d0b`
  (mtime 18:20:43, before `blind.npz` at 18:35:48); blind
  `4d501d835139bfe7f29746f40d43f30afe350f94e1c4cea83a3f799c77427d9f`;
  truth `426b1e06633ad75a18d13a57696a3586dff7d0524c41e816291c792f06391927`;
  predictions `07ee7b9fb2a56422a395dd31181625b8f75f381800d60bd8f0429b7e5b223955`.
- Combined Gate 1-4 rerun after the Gate 4 changes: **55 passed in
  1128.40 s** (`out/all_gates_pytest.log`).
- Final combined Gate 1-5 run: **73 passed in 934.77 s** (15:34),
  `out/all_gates_1to5_pytest.log`.

### Audit trail: commit and tag

The pre-registration, Gate 5 code, tests, documentation and the frozen Gate 5
artifacts are committed together and tagged `gate5-prereg`.  The commit and
tag were created **after** the blind run.  They preserve the exact bytes and
the hash chain, but they are not an independent trusted timestamp: the only
evidence that the pre-registration preceded the blind file is the recorded
file mtime (2026-11-03 18:20:43, before `blind.npz` at 18:35:48), and mtimes
are not cryptographic.  A trusted timestamp would require an external
timestamping service or a public push; no such timestamp is claimed here.

### Next

No further gate is defined.  The validated claims stop at the behavior of
this toy model.  The production PM `dt^2` claim remains withheld, and the
Gate 5 identifiability limitation is open.  The next honest step would be an
independent observable that breaks the external-tide/unseen-mass degeneracy,
not a stronger claim from the same data.
