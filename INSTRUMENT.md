# Null-Test Instrument: from toy multiverse to calibrated science

## 1. The honest headline

**This code cannot prove parallel universes exist. Nothing in `out/`,
`results/`, or any simulation output changes that.** Existence is an
empirical claim about our universe. It is settled by observation, not by
integrating a toy forward model twice.

What the Oct 2026 research test did was the opposite of hype: it turned
the repo from a *demo* into a *null-test instrument* — a device with a
measured false-positive rate, a calibration curve, a systematic-error
budget, blind tests, and pre-registered falsifiability criteria. That is
what a real scientific instrument is.

## 2. Hypotheses (pre-registered)

- **H0 (null):** two 3D Newtonian boxes are independent (`gamma = 0`).
  Any measured A–B correlation is finite-volume noise + integrator error.
- **H1 (toy braneworld):** the boxes couple through a screened 5D bulk

      (d²/dz² − k_perp² − k_warp²) u = −4πGγ σ ,   a_cross = −∇_perp u

  with transfer `exp(−√(k_perp²+k_warp²)·z_sep)` (RS-style low-pass filter).

H1 is deliberately a toy (linearized, static box, no GR, no expansion).
Its value is as a **template**: *if* a warped extra dimension leaked
gravity this way, this is the shape of the signal (smooth, low-pass,
linear in γ), and this is how far below the noise floor it sits.

## 3. Test statistics + null distributions

| Statistic | Null (H0) measurement | Coupled (γ=4) | Verdict |
|---|---|---|---|
| PM density cross-correlation r | 0.021 ± 0.235 (24 trials, grid16), 3σ = +0.727 | +0.115 (grid32, 40 steps) | **no detection** (0.4σ) |
| Leak rms u_rms vs γ | 0 exactly at γ=0 | linear, R² = 1.000000, slope 5.25e-05 | channel is a clean linear filter |
| Bulk transfer vs analytic | rel err 3.9e-06 (k=1), 7.6e-05 (k=4); working-point ratio err 3.2e-04 | — | **calibrated** (<5% criterion) |
| Orbital max-dev coupled−isolated | exactly 0.0 at γ=0 (deterministic) | 2.33e-03 box units (1 orbit, γ=4) | **resolved** |
| Orbital energy dE/\|E\| (γ=0) | 1.1e-05 | — | controlled (<5e-3 criterion) |
| PM energy drift | 4.3e-02 (grid32/60 steps); stage-1 1.9e-02 (grid64/320) | 2.6e-02 incl. U_cross | systematic, reported not hidden |
| PM momentum drift | 2.7e-16 | — | machine precision (CIC symmetry) |
| Growth rate ω_fit/ω_exact | 0.64 (mesh softening + saturation) | — | known systematic, reported |

The PM correlation null floor (σ ≈ 0.24) is the key number the original
README buried: `r ≈ +0.04` in stage-2/3 was always **0.2σ noise**, and the
sweep "monotonic shift" was far below it. The instrument now states this
up front. The warped bulk suppresses the signal by design (e^−0.9 ≈ 0.4
monopole, much worse at high k) — the honest result is a null.

## 4. Blind tests (the instrument must not fool itself)

- **Orbital blind:** γ ∈ {0, 4} shuffled with seed 12345, rule
  "coupled iff max_dev > 1e-9" → **2/2 correct**. γ=0 gives bit-identical
  trajectories (dev = 0.0); γ=4 gives 2.3e-03.
- **PM blind:** rule "coupled iff r > null 3σ" → correctly **not**
  triggered (r = +0.115 < 0.727). Calling that a detection would have been
  a textbook false positive. The instrument refuses.

## 5. Sensitivity

- Orbital: γ_min ≈ 1.7e-06 (linear extrapolation of dev to numerical noise).
  The few-body channel resolves leaks 6 orders below the PM box.
- PM box: γ_min > 4 at grid32/40 steps. No density-correlation detection
  is possible at the preset leak level — longer evolution / larger boxes /
  stacked realizations would be needed, and the report says so.

## 6. Bugs fixed (load-bearing)

1. **Periodic-boundary tear (critical).** `build_universe_a/b` left bodies
   at negative coordinates; the integrator wraps with `mod(·,L)` but
   `direct_accel()` used raw separations. Universe A's outer planet
   straddled y=0 → +38% one-step energy jump, demo `dE/Eb = 1.35`.
   Fixed: minimum-image convention everywhere + mod-wrapped ICs.
   Post-fix γ=0: `dE/|E| = 1.1e-05`.
2. `FewBodyUniverse.energy()` never worked (broadcast error for any N).
   Rewritten as explicit minimum-image i<j sum.
3. `driv_demo.tot_E()` used wrong A-masses and no minimum image. Fixed;
   now reports `dE/Eb` and `dE/|E|`.
4. `viz_demo.py` called undefined `load()` → `main()`; now handles
   single-entry JSON.
5. `periapsis_series()` had no minimum image (edge wraps faked
   periastrons) + empty-index dtype crash. Fixed.

## 7. What proof would actually require

1. A **predicted anomaly in our universe** (not in the box): e.g.
   low-pass leakage in short-range inverse-square tests, black-hole
   ringdown echoes, or CMB large-angle correlations matching the
   `exp(−2κz_sep)` template — derived *before* looking at the data.
2. **Independent replication** with blind analysis and a controlled
   false-positive rate (the procedure in `instrument.py`, not the toy).
3. **Ruling out mundane causes**: systematics budget larger than the
   signal kills the claim (as the PM channel demonstrates on itself).
4. This repo's role in that future would be **template bank + null test**,
   never the evidence itself.

Run it: `python instrument.py --trials 24 --orbits 1.0`
(covers all of the above in ~90 s; see `results/instrument_report.json/.md`).

## 8. Addendum: 3-orbit baseline (Oct 13 background run)

`run_orbital_pair(γ, 3.0)` with dt=1e-4:

- γ=0: 2 peri passages coupled / 2 isolated, dev = 0.0, dE/|E| = 1.1e-05.
  Precession undefined (needs ≥3 passages) — statistic correctly returns
  null instead of a number.
- γ=4: 3 passages coupled / 2 isolated, coupled ω = +0.36 deg/orbit,
  dev = 1.55e-02 (6.7× the 1-orbit value — signal accumulates),
  dE/|E| = 0.22 (open system: orbital E excludes bulk cross-energy, so
  drift is expected and is not an integrator failure).

Lesson: trajectory deviation is the robust short-baseline statistic;
apsidal precession needs ≥4–6 orbits plus dense sampling before Δω is
quotable. The instrument reports NaN rather than manufacturing a
detection — that restraint is the point.

## 9. Addendum: IceCube scale-mapping (Oct 13, `icecube_check.py`)

Nobel 2026 (Halzen, IceCube, astrophysical neutrinos) tested ADD-type
micron-scale dims via neutrino matter effects and found nothing:
R < 0.17 µm (99% CL, arXiv:2608.29746); sterile search blank since 2016.

Mapping z_sep = 0.3 code units to meters for assumed box sizes S:

- S = 1 µm → z_sep = 3.0e-07 m (only mapping near the bound —
  but a galaxy PM box at sub-micron scale is meaningless),
- S = 1 m → z_sep = 0.3 m (~6 orders above the bound),
- S = 100 Mpc → z_sep = 9.3e23 m (~30 orders above it).

Different physics (neutrino oscillations vs gravity-only toy with no
neutrino sector), different scales, null result. IceCube neither proves
nor can be proven by this toy. `scale_map()` in `icecube_check.py`
records this non-applicability explicitly rather than hiding it.

## 10. Deep think: the observability paradox (Oct 13, gamma-scan verified)

Three new measurements (1 orbit, dt=1e-4, `run_orbital_pair`):

| γ | dev (box units) | ratio per doubling | dE/\|E\| |
|---|---|---|---|
| 0 | 0.0 | — | 1.1e-05 |
| 0.5 | 2.93e-04 | — | 7.3e-04 |
| 1.0 | 5.86e-04 | 2.00× | 2.3e-03 |
| 2.0 | 1.169e-03 | 2.00× | 7.7e-03 |
| 4.0 | 2.328e-03 | 1.99× | 2.8e-02 |

End-to-end chain: γ → u_rms slope 5.25e-05 (R² = 1.0) → dev slope
5.83e-04 (R² = 0.99999). The detector is linear; dE scales ~γ²,
confirming the drift is the untracked cross-energy (open system),
not integrator failure.

The hard problem this exposes — the reason no simulation here can ever
be "proof":

1. **Every detection statistic in this repo cheats: it observes both
   branes.** r needs A and B densities; dev and Δω need the isolated
   control trajectory. We inhabit (at most) one brane. From inside B,
   a bulk pull from A is degenerate with (a) unseen mass in our own
   box, (b) modified gravity, (c) systematics. No two-brane statistic
   is observable. This is not a technicality; it is the blocking issue.
2. **The degeneracy breaker is spectral, and it exists.** A hidden
   point mass in our box carries full high-k power; a bulk source at
   z_sep arrives low-passed as exp(−√(k²+k_w²)·z_sep). The falsifiable
   single-brane prediction is therefore a *ghost source*: coherent
   large-scale acceleration with no visible counterpart AND a deficit
   of small-scale power matching that kernel — not just "extra pull."
   `stage3.py` already plots leak P(k) vs this envelope; what is missing
   is the blind single-brane inversion (fit visible masses → residual
   field → kernel test). That inversion is the next build, not more
   two-brane runs.
3. **Noise floors are channel-asymmetric, honestly.** PM box: deaf at
   γ ≤ 4 (signal 0.4σ vs finite-volume floor σ ≈ 0.24). Orbital:
   sensitive to γ ~ 1e-06 *in a universe containing nothing else* —
   no GR (Mercury's 43″/century would bury it), no sibling planets, no
   stellar quadrupole. Real-world sensitivity is orders worse; quoting
   1.7e-06 as a physical reach would be dishonest, so it is labeled a
   numerical floor only.
4. **What remains before any reality claim:** (i) single-brane blind
   inversion with the kernel test; (ii) joint energy including U_int in
   `run_pair` (dE ~ γ² shows exactly what is untracked); (iii) a physical
   scale + neutrino sector, else IceCube-class bounds stay
   non-applicable by construction. Until then the repo is what it now
   honestly is: a calibrated template bank and null-test trainer.
