# RESULTS — gate-by-gate validation

This file records only claims backed by an automated pytest test with a
stated tolerance, plus explicitly labelled limitations.  The as-found state
and its repair history are in `STATUS.md`.

Reference machine: Python 3.14.6, NumPy 2.5.1, SciPy 1.18.0, pytest 9.1.1.
All runs are deterministic from the logged seeds; no parameter was tuned to
make a plot look right.

## Units and analytic target

| Quantity | Value |
|---|---:|
| Box side `L` | 1 |
| Total mass `M_total` | 1 (`rho_bar=1`) |
| `G` | 0.25 |
| Static-box growth rate | `omega = sqrt(4*pi*G*rho_bar) = 1.7724539` |
| Cosmology | static, non-expanding; no scale factor, no Hubble flow |

The analytic linear target is **exponential** growth `delta ~ exp(omega t)`,
not a cosmological growth factor `D(a)`.  The bulk is a screened-Poisson toy,
not Randall–Sundrum gravity or 5D GR.

## Gate 1 — single PM universe (coupling OFF)

Command:

```text
python -m pytest tests/test_gate1_pm.py tests/test_gate1_strict.py -q
```

Result: **15 passed in 778.56 s** on the last full rerun (2026-11-02, after
the Stage-3 changes; the first run before those changes was 603.79 s).  The
strict file `tests/test_gate1_strict.py` is authoritative; the legacy file is a
weaker smoke test and is superseded where it overlaps.

| Test | Tolerance | Measured | Result |
|---|---|---|---|
| Attraction sign / pair antisymmetry | `|a(+r)+a(-r)|/|a| < 1e-12` | `1.2e-14` | PASS |
| Softening, 0.5 / 1 / 2 cells axis / 2 cells diagonal | ratios `<0.25`, `<0.65`, `1.0–1.5`, `0.7–1.1` | `0.074`, `0.594`, `1.306`, `0.873` | PASS |
| PM vs periodic Ewald force, 4–20 cells | axial 12, 7, 4, 3, 2.5, 1.8, 1.5 %; diagonal 2.5, 1.2, 0.8, 0.6, 0.5 % | max axial 10.23 % at 4 cells; diagonal 1.40 % at 6.93 cells | PASS |
| Force direction alignment | `>0.9999` | `1.0000` | PASS |
| Grid independence at fixed cell radius, 64 vs 128 | difference `<0.003` | `<0.0005` | PASS |
| Direct Kepler period (6 orbits) | rel. error `<1e-4` | `9.02e-6` | PASS |
| Direct Kepler energy drift | `<1e-5` | `4.38e-6` | PASS |
| Direct Kepler angular momentum | `<1e-12` | `5.30e-14` | PASS |
| PM orbit vs periodic Ewald, grid 64 | `|P_az/P_Ew-1|<2%`, precession within 6°, period ratio within 3%, dL<1%, dE<3% | `1.0124`, `25.59°` vs `27.99°`, `1.0558` vs `1.0777`, dL `0.526%`, dE `1.80%` | PASS |
| PM orbit vs periodic Ewald, grid 128 | same | `1.0109`, `23.53°` vs `26.71°`, `1.0521` vs `1.0742`, dL `0.168%`, dE `1.82%` | PASS |
| Leapfrog energy error, eccentric e=0.3 | halving ratio `3.8–4.2`, fine-dt dE `<2e-5` | ratios `4.0015`, `4.0004`; dE `1.699e-5` | PASS |
| Momentum drift, 20 steps | `|dP|/(m sqrt(N) v_rms) < 1e-12` | `4.22e-14` | PASS |
| Zero-mode force change | `<1e-10` relative | `6.9e-12` | PASS |
| Potential mean / self-force | `<1e-12` / `<1e-12` of `Gm/dx^2` | `8e-20` / `2.8e-17` | PASS |
| Single-mode growth, k=1 | `|omega_fit/omega-1|<1%`, residual `<1e-3` | `0.101%`, residual `4.05e-5` | PASS |
| Single-mode growth, k=2 | same | `0.394%`, residual `1.63e-4` | PASS |
| Grid convergence, nside=64, dt=0.02 | strict decrease; grid 128 error `<1e-3` | `2.495e-3`, `7.499e-4`, `3.028e-4` | PASS |
| Particle convergence, grid=64 | strict decrease; nside=64 error `<1e-2` | `21.17`, `7.437`, `2.458`, `3.47e-4` | PASS |
| Timestep convergence, grid=nside=64 | strict decrease; finest `<1e-3` | `7.50e-4`, `6.29e-4`, `5.99e-4` | PASS |

### Gate 1 interpretation and limitations

- The PM solver uses **tinfoil (zero-mean) periodic boundary conditions**, so
  the correct force reference is the periodic **Ewald** sum, not non-periodic
  Newton.  At `r=0.2` Ewald itself is `3.75%` weaker than non-periodic Newton
  because of periodic images.
- At fixed separation in **grid cells**, the PM force error is almost
  grid-independent: the discretization error is a property of the kernel, not
  of physical resolution.  The axial error falls from `10.23%` at 4 cells to
  `1.06%` at 20 cells.
- A circular orbit in this small periodic box genuinely precesses by
  ~25°/orbit: the Ewald force has log-slope `n≈-2.13`, which predicts
  `24.98°` at `a=0.2`.  This is **not** a CIC artifact; grid 64 and 128
  reproduce it to ~2–3°.
- The direct Kepler test uses `nbody.build_universe_b`, whose COM launch
  velocities are correct.  The legacy `v_star=-m_p v0/m_star` launch has a
  `0.1%` period bias but passes because it does not assert the period.  The
  strict test asserts the period.
- Leapfrog energy error on a circular orbit scales as `dt^4` through a
  leading-order cancellation; the `dt^2` scaling is demonstrated on an
  eccentric orbit with an analytic central force.

## Gate 2 — lattice artifact diagnosis and fix

Commands:

```text
python -m pytest tests/test_gate2_lattice.py tests/test_gate2_strict.py -q
```

Result: **11 passed in 133.50 s** on the last full rerun (2026-11-02).  The
strict file alone is 8 tests in ~126 s.

### What the pattern is

The initial Zel'dovich ICs sample a **regular particle lattice** (`nside`
particles per side).  Its density field has a Bragg peak at
`k = nside` cycles/box.  The initial projection therefore shows a regular dot
pattern even with the correct force.  That is an **initial-condition
artifact**, not a gravitationally generated structure.

The original kernel was repulsive and smaller by a factor `dx`
(`green_broken = -dx * green_correct`).  The repulsion prevented collapse, so
the initial lattice survived, and the diagnostic then mistook it for physics.
With the corrected attractive kernel, gravitational collapse erases the
lattice.  This causal statement is what Gate 2 tests.

### Self-inflicted diagnostic bug found and fixed

`pm.power_spectrum` binned integer wavenumbers against `np.fft.fftfreq(n)`,
which returns cycles **per sample** (0–0.5), not cycles per box.  Only the
`k=1` bin was ever populated.  Fixed by multiplying by `n`, and the Nyquist
shell is now included (`k=1..n/2`).  A regression test puts a `k=4` cosine in
the `k=4` bin and requires all other bins `<1e-20`.

### Measurements

**Main causal run** — grid 32, nside 16, dt 0.02, 200 steps (`t=4`), seed 42,
delta_rms 0.08:

| Kernel | Bragg ratio t=0 | Bragg ratio t=4 | smoothed variance t=0 → t=4 | raw variance growth |
|---|---:|---:|---:|---:|
| correct | 1.947e4 | `4.07e-2` | `6.37e-4 → 2.479` | `197.5` |
| exact broken (`-dx`) | 1.947e4 | `4.148e2` | `6.37e-4 → 2.040e-2` | `9.27` |

Tolerances: fixed bragg `<3`, broken bragg `>10`, broken/fixed `>100`;
fixed smoothed variance `>1`, broken `<0.1`, ratio `>20`; fixed raw growth
`>20`, broken `<20`.  All have at least a ~2× margin from the measured
extreme except the deliberately coarse variance bounds.

**Seed and amplitude controls** (same grid, 6 distinct cases):

| Case | Fixed bragg | Broken bragg | Fixed svar | Broken svar |
|---|---:|---:|---:|---:|
| seed 10, amp 0.08 | `3.75e-2` | `1.726e3` | `2.601` | `2.99e-2` |
| seed 42, amp 0.08 | `4.07e-2` | `414.8` | `2.479` | `2.04e-2` |
| seed 101, amp 0.08 | `1.829` | `25.45` | `2.866` | `3.54e-2` |
| seed 42, amp 0.01 | `0.120` | `4.317e4` | `3.868` | `3.29e-4` |
| seed 42, amp 0.02 | `1.99` | `9.897e3` | `3.796` | `1.31e-3` |
| seed 42, amp 0.15 | `2.25e-2` | `39.12` | `2.624` | `6.72e-2` |

Tolerances: fixed bragg `<3`, broken bragg `>10`, fixed svar `>1`, broken
svar `<0.1`.  The artifact is not a single-seed or single-amplitude
coincidence.

**Grid / particle-count controls** (t=2, 100 steps; `k=nside` is at the grid
Nyquist for the first and third rows, sub-Nyquist for the second):

| grid | nside | Fixed bragg | Broken bragg | Fixed svar | Broken svar |
|---:|---:|---:|---:|---:|---:|
| 32 | 16 | `0.307` | `104.7` | `0.555` | `1.08e-2` |
| 64 | 16 | `1.363` | `2.629e4` | `0.794` | `1.59e-2` |
| 64 | 32 | `0.197` | `2.042e3` | `0.796` | `1.59e-2` |

Tolerances: fixed bragg `<3`, broken `>10`, fixed svar `>0.2`, broken
`<0.1`, broken/fixed `>50`.

**Lattice vs glass IC** (grid 32, nside 16, 8 density-relaxation iterations):

| IC | Bragg | 2D projection peak | raw variance | smoothed variance |
|---|---:|---:|---:|---:|
| lattice t=0 | `1.947e4` | `37.50` | `0.168` | `6.37e-4` |
| glass t=0 | `0.524` | `1.876` | `1.244` | `6.74e-7` |
| glass t=4 (correct kernel) | `6.84` | — | — | `9.9e-2` |

The glass has **larger raw variance** than the lattice because at
`nside < grid` raw variance is dominated by particle shot noise.  This is why
the diagnosis uses smoothed variance and the Bragg peak, not raw variance
alone.  The glass is a density-relaxed toy, not a molecular-dynamics glass.

**P(k)** (grid 64, nside 16, t=2, binned power):

| Field | Peak bin | Peak value | `P(16)/P_max` |
|---|---:|---:|---:|
| initial | `k=16` | `9.00e-4` | `1.0` |
| correct kernel, final | `k=1` | `3.21e-2` | `7.3e-3` |
| broken kernel, final | `k=16` | `4.77e-4` | `1.0` |

The initial peak/off-peak median is `33` in the spherical shell average; the
axis ratio is `1.87e4`.  The correct kernel moves the maximum to low `k` and
lowers `P(16)` by a factor `3.1` absolutely, while the broken kernel keeps
`k=16` dominant.  The smoothed variance is `0.794` (correct) vs `0.0159`
(broken).

**Bulk coupling off/on** (grid 32, nside 16, 60 steps; A seed 42, B seed
1042).  This control was **recalibrated** after the bulk `1/dx^3` normalization
fix.  Before the fix, `gamma=4` was a negligible perturbation; after it, the
cross acceleration at `gamma=4` is `1.14x` the internal acceleration and the
box collapses (A Bragg `190 -> 2.35`).  That is ordinary gravitational collapse,
not a high-k bulk artifact, but it invalidates the old "identical dynamics"
control.  The control is now defined before running by

```text
a_cross_rms / a_internal_rms < 1e-3   ->   gamma = 0.002  (measured 5.68e-4),
```

which is the weak-coupling regime where a "same dynamics" statement is
meaningful.  Measured at the true final snapshot `t=1.20`:

| gamma | `u_rms` final | A bragg | B bragg | A svar | B svar | A proj | B proj |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | `0` | `190.104` | `197.417` | `91353.65` | `105579.40` | `1.4619` | `1.5232` |
| 0.002 | `4.258e-4` | `190.329` | `197.909` | `91401.38` | `105627.65` | `1.4666` | `1.5139` |

Tolerance: same-universe Bragg, smoothed variance and projection peak change
by `<1%`; measured changes are `0.05–0.61%`.  The direct low-pass statement is
tested on the leaked field itself: `P_u(16)/P_u(1) = 6.53e-29 < 1e-10`.  The
bulk is a low-pass channel and cannot manufacture high-k power.

The gamma=0 row is one step later than the old table (`t=1.20` instead of
`1.18`) because the snapshot writer now forces the true final state; that is
why its Bragg values differ from the old record even though the dynamics are
the same.  This test intentionally does **not** claim coupled energy
conservation; that is a Gate 3 question, and the gamma=0 scale-normalized
energy ratio is meaningless because the initial total energy is near-cancelling.

### Runtime

| Case | Wall time |
|---|---:|
| strict Gate 2 suite (8 tests) | `~126 s` |
| legacy Gate 2 smoke tests (3 tests) | `~1.5 s` |
| combined suite (11 tests, last rerun) | `133.50 s` |
| grid 32, nside 16, 200 steps | `~1–3 s` per run |
| grid 64, nside 16, 100 steps | `~7–10 s` per run |
| grid 64, nside 32, 100 steps | `~11–16 s` per run |
| coupling weak pair (2 × 60 steps, grid 32) | `~8 s` total |

Runtime is logged as a diagnostic, not used as a physics pass/fail criterion.

## Gate 3 — two universes coupled through the bulk

Command:

```text
python -m pytest tests/test_gate3_strict.py -q
```

Result: **16 passed in 45.92 s** (2026-11-02).  The legacy
`tests/test_gate3_bulk.py` was **removed**: it used the pre-fix `1/dx`
normalization, predicted the wrong potential sign in its force test, and
expected `O(dz^2)` convergence from an exact z-Green solver that is
`nz`-independent by construction.  Its replacement is authoritative.

### What is solved

For each transverse Fourier mode the bulk equation

```text
(d_z^2 + grad_perp^2 - k_warp^2) u = +4*pi*G*rho*delta(z-z_b)
```

has the exact 1D Green function

```text
G(z,z') = sinh(kappa z_<) sinh(kappa (Lz-z_>)) / (kappa sinh(kappa Lz)),
kappa = sqrt(k_perp^2 + k_warp^2),
```

with Dirichlet walls `pad_efolds` beyond each brane.  The source and
destination are on the brane layers, so the discrete `dz` cancels: **`nz` is
not a convergence knob**; `pad_efolds` is.  The inverse transform carries a
`1/dx^3` cell volume, which was missing before the fix.

### Bulk solver tests

| Test | Tolerance | Measured | Result |
|---|---|---|---|
| Many-k transfer, k=1..8 | relative `<1e-10` | max `1.19e-12` (k=1), `8.9e-15` (k=8) | PASS |
| Sign of the potential | `Re u_hat(k) < 0` | negative for all k | PASS |
| Low-pass ordering | `u(k=4) < u(k=1)` | yes | PASS |
| `nz` independence, 8/16/24/32/48 | relative `<1e-12` | `~1e-15` | PASS |
| Pad convergence, pad 1/2/3/4/6 vs 8 | `<3e-2`, `<3e-4`, `<5e-6`, `<5e-8`, `<1e-10` | `1.478e-2`, `1.319e-4`, `1.407e-6`, `1.251e-8`, `1.186e-12` | PASS |
| `z_sep` 0.3/0.6/1/2/4 | relative `<1e-10` | `<=9.9e-16` | PASS |
| Attenuation ratio between separations | relative `<1e-12` | `~1e-15` | PASS |
| `gamma=0` | exactly zero | `max|u| = 0.0` | PASS |
| `gamma` linearity, 0.2..1e4 | relative `<1e-12` | machine precision | PASS |
| Point-source sign | `u<0`, `a_x(+8dx)<0` | `u=-6.4e-1`, `a_x=-4.8158` | PASS |
| Pair antisymmetry | `|a_A+a_B|/|a_A| < 1e-12` | `<1e-15` | PASS |
| Mode force amplitude k=1/2/4 | relative `<1e-12` | `1.2e-15`, `3.2e-16`, `8.5e-14` | PASS |

### Cross-brane force and energy

Analytic reference: the real-space **periodic image sum** of the exact
screened Green function, evaluated once by radial quadrature.  Convergence of
the unit-mass pair at `r=0.25`, `z_sep=0.3`, `k_warp=3`:

| Images `|n|<=N` | `F_x` | `U` |
|---:|---:|---:|
| 4 | `1.207078774978` | `-0.358230245859` |
| 5 | `1.207078522525` | `-0.358230562072` |
| 6 | `1.207078511161` | `-0.358230576532` |
| 7 | `1.207078510419` | `-0.358230577198` |

| Test | Tolerance | Measured | Result |
|---|---|---|---|
| Spectral-delta `F_x` vs image sum | relative `<1e-7` | `1.2070785118` vs `1.2070785104`, `1.2e-9` | PASS |
| Spectral-delta `U` vs image sum | relative `<1e-7` | `-0.3582305765` vs `-0.3582305772`, `1.9e-9` | PASS |
| Production CIC force, grid 32/48/64 | `<3e-3`, decreasing, grid 64 `<1e-3` | `2.597e-3`, `1.142e-3`, `6.399e-4` | PASS |
| Reciprocity `|F_A+F_B|/|F_A|` | `<1e-10` | `2.99e-13` | PASS |
| Cross-energy symmetry | `<1e-10` | `<1e-14` | PASS |
| Joint momentum drift, 20 steps | `<1e-10` | `9.73e-14` | PASS |

The production CIC force is **not exact**: it has a `6.4e-4` relative error at
grid 64 (and `2.6e-3` at grid 32).  That is the CIC + central-difference
discretization, not the bulk solve; the spectral-delta test isolates the bulk
and matches the analytic image sum to `1e-9`.

### Joint energy: one clean `dt^2` result and one negative result

**Clean `dt^2` (spectral-delta pair).**  A bandlimited (spectral-delta) source
with the exact spectral gradient makes the force and the cross energy an exact
gradient pair.  At fixed `T=0.5`:

| `dt` | drift `|dE|/E_scale` |
|---:|---:|
| 0.02 | `6.487e-5` |
| 0.01 | `1.611e-5` |
| 0.005 | `4.019e-6` |

Ratios `4.028`, `4.006`; tolerance `[3.6, 4.4]` and `drift(0.005) < 1e-5`.
PASS.  **This is the only Gate-3 `dt^2` claim.**

**Negative result (production PM).**  The full production cross channel —
CIC deposit, mesh cross energy, central-difference force, CIC gather — gives
at fixed `T=0.4`:

| `dt` | drift `|dE|/E_scale` |
|---:|---:|
| 0.02 | `1.7894e-4` |
| 0.01 | `1.7919e-4` |
| 0.005 | `1.7925e-4` |

`drift(0.005)/drift(0.02) = 1.0017`.  This is a **plateau, not `dt^2`**.  The
test asserts the plateau (`1.7e-4 < drift < 1.9e-4`, ratio `>0.99`) so the
negative result is pinned rather than hidden.  Cause: the CIC deposit / mesh
potential / central-difference gather is not one exact gradient pair.  The same
limitation is visible in the Stage-1 PM energy diagnostic (`7.50e-4`,
`6.29e-4`, `5.99e-4` for the same dt sequence), so this is not a new bulk bug
and it is not evidence against the coupling.

Including `U_cross` is not optional: `U_cross(t=0) = -0.212796`, and removing
it changes the drift by a factor `1.905`.  Removing it hides the cross-channel
discretization error rather than fixing anything.

### Labelled RS differences (quantified, not asserted away)

The 4D Newtonian transfer for the same source is `4*pi*G/k_perp^2`; the toy
transfer is `4*pi*G/(2*kappa) * exp(-kappa*z_sep)`, so

```text
R(k) = toy/4D = k_perp^2 exp(-kappa z_sep) / (2 kappa).
```

| Regime | `R(k=1)` | `R(2)` | `R(4)` | `R(8)` |
|---|---:|---:|---:|---:|
| screened, `z_sep=0.3`, `k_warp=3` | `0.3511` | `0.1267` | `6.286e-3` | `6.899e-6` |
| short-range, `z_sep=0.01`, `k_warp=0.1` | `2.950` | `5.541` | `9.774` | `15.20` |

Both match the formula to `<1e-10`.  In the screened regime the transfer is
suppressed and decreases with `k`; in the short-range regime it grows like
`k_perp/2 = pi*k`, the 5D `1/r^3` force.  **There is no 4D Newtonian limit**:
this toy has no massless graviton zero mode.  A real RS model would recover 4D
Newtonian gravity from its zero mode at large distances; this model does not
and is never claimed to.

### Film (illustrative only)

`manim/two_brane_film.mp4`: 1920x1080, 60 fps, 39.70 s, 3.9 MB.  It shows the
corrected bulk equation (sign `+`, `1/dx^3`), the mode solution, the force and
energy, and the measured orbit:

| Quantity | Value |
|---|---:|
| `F_0` | `1.205699` |
| `v_0` | `0.388217` |
| nominal period `pi*R_0/v_0` | `2.023091` |
| measured period | `2.00199` |
| measured radius range | `0.246305–0.250588` |
| relative energy drift | `1.0025e-3` |

The film's force arrows point toward the *other brane's projected position*
(the in-plane force), not through the bulk.  The film is not a detection and
makes no claim about real parallel universes.

## Gate 4 - orbital layer (exact periodic kernel)

Command:

```text
python -m pytest tests/test_gate4_strict.py -q
```

Result: **13 passed in 248.89 s** (2026-11-03).  The legacy
`tests/test_gate4_orbital.py` was removed; its linearity test measured the
common-mode displacement of B (A's monopole moving B's whole system) and its
energy test used `driv_demo.tot_E`, which omits `U_cross`.  Both are
documented below as measured traps, not as passing claims.

The orbital layer uses `pairbulk.PairBulk`, the exact periodic image sum of
the same screened 5D Green function solved by `bulk.BulkSolver`, with the
force taken from the derivative of the same cubic-spline potential.  With a
handful of bodies this is cheap; the CIC mesh is not accurate enough (last
row of the table).  Parameters: `G=0.25`, `k_warp=3`, `z_sep=0.3`,
`nimg=5`, `dt=1e-4`; universe A is star + 2 planets, universe B is star + 1
planet; B's orbit is `a=0.06`, `e=0.25`.

| Test | Tolerance | Measured | Result |
|---|---|---|---|
| Isolated B closure over 3 periods | drift `<1e-4`, `|prec|<0.05` deg/orbit | drift `3.96e-11`; precession `-1.286e-3` deg/orbit | PASS |
| Isolated precession `dt^2` | halving ratios in `[3.5,4.5]` | `-5.129e-3, -1.286e-3, -3.209e-4` deg/orbit at `dt=2e-4,1e-4,5e-5`; ratios `3.99, 4.01` | PASS |
| `gamma=0` null | `max|xB-xB_iso| < 1e-15` | `0.0` (bitwise) | PASS |
| Kernel vs periodic image sum, `r=0.25` | force `<1e-6`, energy `<1e-7` | force `2.13e-7`; energy `4.00e-8`; Newton sum `1.6e-15`; force/energy gradient `<1e-8` | PASS |
| Early relative orbit vs `gamma` | `R^2>0.99999`, intercept `<1e-3` of signal | `R^2=0.99999998`; intercept/signal `7.44e-5`; `y/gamma=2.52e-4` | PASS |
| Early `Delta a` vs `gamma` | `R^2>0.99999`, intercept `<1e-3` | `R^2=0.99999952`; intercept/signal `3.69e-4` | PASS |
| Early `Delta e` vs `gamma` | `R^2>0.9999`, intercept `<2e-3` | `R^2=0.99999693`; intercept/signal `9.24e-4` | PASS |
| Common-mode control | `com_max/rel_max > 10` at `gamma=1` | `rel_max=1.333e-2`, `com_max=1.811e-1`, ratio `13.6` | PASS |
| Weak-coupling precession | `R^2>0.999`, intercept `<3%` | `dprec=0.02210, 0.04376, 0.08485` at `gamma=0.025,0.05,0.1`; slope `0.8345`, intercept `0.00156` (1.8%), `R^2=0.999824` | PASS |
| Strong-coupling precession is nonlinear | deviation from weak fit `>2` deg/orbit | `gamma=1`: `dprec=-3.9574` vs linear prediction `+0.8360`; deviation `4.79` | PASS (negative result) |
| Joint energy `dt^2`, `gamma=1` | ratios in `[3.6,4.4]` | `2.228e-7, 5.569e-8, 1.392e-8` at `dt=2e-4,1e-4,5e-5`; ratios `4.0003, 4.0001` | PASS |
| Cross term required | without/with drift ratio `>1e4` | `U_cross(0)=-0.2783098`, `E(0)=-0.2794132`; with `5.57e-8`, without `0.26659`; ratio `4.79e6` | PASS |
| CIC mesh differential force is inadequate | grid-8 `>20%`, grid-32 `>1%`, monotone | relative errors `30.6%, 8.2%, 1.69%, 0.55%` at grids `8/16/32/64`; exact kernel `nimg=5` vs `6` differs by `1.30e-7` | PASS (negative result) |
| A's planets remain bound, `gamma=1` | `0.5a<r<1.5a`, `e<0.9` | planet-1 `r=0.0293-0.0606` around `a=0.045`, `e_max=0.350`; planet-2 `r=0.0855-0.1061` around `a=0.095`, `e_max=0.126` | PASS |

**What is actually observable.**  The early relative orbit
`d_B = x_planet - x_star` responds linearly: at `gamma=1` its peak deviation
over the first quarter period is `2.524e-4`, i.e. `0.42%` of the `0.06` orbit
radius.  The change of osculating `a` and `e` is also linear at early times.
This is the model's measurable signature; it is not a detection.

**Negative results (kept, not fitted away).**

1. **Precession is linear only for `gamma <= 0.1`.**  The weak fit predicts
   `+0.836` deg/orbit at `gamma=1`; the measured shift is `-3.957`, a sign
   flip and a factor `4.7` away.  The linear-response claim is therefore
   restricted to early times / weak coupling; no strong-coupling fit is
   claimed.
2. **Full-period `max|d_B-d_B,iso|` is not linear in `gamma`.**  `y/gamma`
   falls from `6.2e-3` at `gamma=0.05` to `3.9e-3` at `gamma=0.5`, then rises
   to `1.33e-2` at `gamma=1`.  Only the early window is clean.
3. **The CIC mesh cannot support a percent-level orbital claim.**  Its
   differential (tidal) force is wrong by `30.6%` at grid 8, `1.7%` at grid
   32 and `0.55%` at grid 64.  That is why Gate 4 uses the exact kernel; the
   film/demo still uses the mesh and is labelled illustrative.

The film and the orbital layer are separate discretizations of the same toy;
neither is a claim about real parallel universes.  The exact kernel is still
the **screened 5D Poisson toy**, not Randall-Sundrum gravity or 5D GR: no
metric, no radion, no 4D graviton zero mode, hence no 4D Newtonian limit.

## Gate 5 - blind B-only tidal reconstruction

Commands:

```text
python gate5.py
python gate5_reconstruct.py
python gate5_analyze.py
python -m pytest tests/test_gate5_blind.py -q
```

Result: **18 passed in 47.31 s** (2026-11-03).  Generation of the 48
pre-registered cases took 555 s.  This is not a detection of another
universe; it measures an external tidal tensor from B-only data and does not
identify the field's origin.

Final combined Gate 1-5 run: **73 passed in 934.77 s** (15:34),
`out/all_gates_1to5_pytest.log`.

### Protocol

The binding protocol is `GATE5_PREREGISTRATION.md`, written and amended
before any blind file existed.  The case sets are fixed: 16 null (seeds
5000-5015), 8 at `gamma=0.05` (6000-6007), 8 at `0.10` (6100-6107), 8 at
`0.25` (6200-6207), and 4 each exploratory at `0.5` (6300-6303) and `1.0`
(6400-6403).  A is translated so its star is `s in [0.35,0.55]` from B's
star; A's planets and B's orbit are rotated.  Case ids are shuffled before
assignment, so the id does not encode the `gamma` set.

The blind file contains exactly `{id,d,d0,v0,dt,mu}`.  The reconstructor is a
standalone NumPy program run in a sandbox containing only its own source and
`blind.npz`; an AST test rejects source-universe symbols and imports, and a
runtime check rejects any extra key.  It writes `predictions.csv` plus a
SHA256 digest.  `gate5_analyze.py` verifies that digest *before* opening
`truth.npz`; a tampered prediction is refused (tested).

Audit hashes (SHA256): pre-registration
`cb352a82544acafa2951b299ee7184f807edd32136db3629295d1cecf4a19d0b`
(mtime 18:20:43, before the blind file at 18:35:48); blind
`4d501d835139bfe7f29746f40d43f30afe350f94e1c4cea83a3f799c77427d9f`;
truth `426b1e06633ad75a18d13a57696a3586dff7d0524c41e816291c792f06391927`;
predictions
`07ee7b9fb2a56422a395dd31181625b8f75f381800d60bd8f0429b7e5b223955`.

Estimator: integrate the isolated Kepler orbit from `(d0,v0)`, form
`r=d_obs-d_K`, integrate the linearized relative-orbit equation
`delta_ddot = J_K(t) delta_d + T_j d_K(t)` for the three in-plane tensor
components, fit by OLS, and report `A_rec=||T_rec||_F`.  The truth is the
in-plane Jacobian of the external acceleration at B's star, evaluated at the
initial position.  `T_zz`, `T_xz` and `T_yz` are not observable from a planar
orbit and are excluded.

### Criteria and measurements

| # | Criterion | Tolerance | Measured | Result |
|---|---|---|---|---|
| G5.1 | blind schema + AST scan | exact six keys; no source symbols | schema and sandbox tests clean | PASS |
| G5.2 | null sensitivity | `A_thr < 0.02` | `A_thr=5.101576e-11` | PASS |
| G5.3 | null false positives | `<=1/16`, max null `<0.05` | `1/16`; max `5.157374e-11` | PASS |
| G5.4 | detection at `gamma=0.25` | `>=7/8` | `8/8` | PASS |
| G5.5 | detection at `gamma=0.10` | `>=6/8` | `8/8` | PASS |
| G5.6 | bias at `gamma=0.25` | median ratio `[0.85,1.15]` | `0.990711` | PASS |
| G5.7 | bias at `gamma=0.10` | median ratio `[0.80,1.20]` | `0.987665` | PASS |
| G5.8 | pooled linearity `(0.10,0.25)` | `R^2>0.95`, slope `[0.85,1.15]`, `abs(b)<0.02` | `R^2=0.998544`, slope `0.987171`, `b=3.991003e-3` | PASS |
| G5.9 | seed variance at `gamma=0.25` | `CV < 0.20` | `0.018396` | PASS |
| G5.10 | no silent exclusion | `48/48` | `48/48` | PASS |

Note: G5.3's `<=1/16` clause is implied by defining `A_thr` as the 95th
percentile; the non-trivial null test is the absolute `max null < 0.05`
clause.  Both are reported rather than presenting the percentile clause as an
independent detection result.

Detection and recovery:

| Set | Detected | Median `A_rec/A_true` |
|---|---:|---:|
| `gamma=0.05` | 8/8 | 0.983491 |
| `gamma=0.10` | 8/8 | 0.987665 |
| `gamma=0.25` | 8/8 | 0.990711 |
| `gamma=0.50` (exploratory) | 4/4 | 0.992135 (range 0.987835-1.028509) |
| `gamma=1.00` (exploratory) | 4/4 | 0.982975 (range 0.967084-1.006798) |

### Interpretation

The blind observer recovers the external in-plane tidal amplitude with
median ratios `0.983-0.991` (bias `0.9-1.7%`) and seed-to-seed scatter `1.8%`
at `gamma=0.25`.
The pooled slope is `0.987` and `R^2=0.9985`; the small intercept
`3.99e-3` is the residual numerical floor.  The residual after the linear fit
is `~0.2-2.3%` of the measured residual (`out/gate5/recovery.png`, panel c),
so the static-tensor approximation is adequate at that level for this
geometry.

The exploratory `gamma=0.5/1.0` sets are **not** pass criteria, but their
one-period tidal ratios remain near unity (`0.9921`, `0.9830`).  This is not
in conflict with Gate 4: the tidal response is a small forced perturbation
over one orbit (external acceleration is `~1.7%` of the internal orbital
acceleration even at `gamma=1`), while the precession nonlinearity is a
secular effect accumulated over many orbits.

### Diagnostic: tensor components (not a pass criterion)

The pre-registered target is the amplitude `A = ||T||_F`, not the individual
tensor components.  For transparency, the relative Frobenius error
`||T_rec - T_true||_F / ||T_true||_F` is reported separately and is not used
to pass or fail any criterion:

| `gamma` | n | median relative error | max relative error |
|---:|---:|---:|---:|
| 0.05 | 8 | `3.2514e-2` | `9.6102e-2` |
| 0.10 | 8 | `4.7034e-2` | `9.8339e-2` |
| 0.25 | 8 | `4.0845e-2` | `6.1392e-2` |
| 0.50 (exploratory) | 4 | `3.7049e-2` | `1.0843e-1` |
| 1.00 (exploratory) | 4 | `5.7029e-2` | `8.9353e-2` |

The amplitude is recovered better than the components because, to first
order, only the projection of the tensor error along `T_true` changes
`||T_rec||_F`; the amplitude bias is therefore not a bound on component-level
accuracy.  Component-level errors are a few percent and must not be quoted as
if they were the `0.9-1.7%` amplitude bias.  The pytest diagnostic
`test_tensor_component_error_diagnostic` checks consistency with the per-case
predictions and broad sanity bounds; it does not gate Gate 5.

### Negative results and limitations (kept, not hidden)

1. **The null floor is numerical, not observational.**  `A_thr=5.10e-11` is
   set by the difference between the absolute-coordinate leapfrog used to
   generate the cases and the relative-coordinate leapfrog used by the
   reconstructor, not by measurement noise.  The detection thresholds
   therefore test the estimator's numerical floor, not a realistic
   observational sensitivity.
2. **Only the in-plane `2x2` block is reconstructed.**  `T_zz`, `T_xz` and
   `T_yz` multiply zero for a planar orbit and are not observable.  The
   pre-registration was amended for this before data existed.
3. **The truth is a static tensor at the initial star position.**  The real
   external field varies over the orbit; the measured recovery bias and the
   residual fraction quantify the resulting model error.  No time-dependent
   tensor is fitted.  The amplitude is recovered to `0.9-1.7%`, but the
   individual tensor components only to a median `3.3-5.7%`; that component
   table is a diagnostic, not a pass criterion.
4. **The origin of the field is not identified.**  An external quadrupole is
   degenerate with unseen mass in B or a modified-gravity term.  A full pass
   only says the amplitude is recoverable under the stated model
   assumptions; it is not evidence for universe A.
5. **The `gamma=0.5/1.0` sets are exploratory.**  They use the same
   one-period estimator and are reported for context, not as a linearity or
   detection claim.

Artifacts: `out/gate5/blind.npz`, `truth.npz`, `generation.json`,
`predictions.csv`, `predictions.sha256`, `report.md`, `report.json`,
`recovery.png`; logs `out/gate5_generation.log`, `out/gate5_reconstruct.log`,
`out/gate5_analyze.log`, `out/gate5_pytest.log`.  Per-case seeds are printed
in generation order in `out/gate5_generation.log`; `generation.json` records
the set/seed lists and the id-permutation seed.  The blind file intentionally
contains no seed.

## Open questions

1. **Gate 5 identifiability.**  A B-only observer sees an external tidal
   field, not the label `gamma` or the source.  Under this toy's assumptions
   the field is degenerate with unseen mass in B or a modified-gravity term.
   Gate 5 recovers the in-plane amplitude under the stated assumptions; it
   does not identify A.  An independent signature would be needed to break
   the degeneracy.
2. **Strong-coupling orbital dynamics.**  Precession changes sign by
   `gamma=1` and the full-period relative deviation is nonlinear.  There is
   no analytic model for this regime, so no extrapolation is claimed.
3. **Production PM `dt^2`.**  The PM cross-channel energy remains a plateau
   because the CIC force and the mesh energy are not one discrete object.
   A production-consistent force/energy pair would be a code change, not a
   tolerance change.
4. **Mesh orbital coupling.**  The exact-kernel orbital results do not
   validate the CIC orbital path used by the film; that path is labelled
   illustrative because its differential force is 30.6% wrong at grid 8.
5. **4D limit.**  The bulk has no 4D graviton zero mode, so there is no
   Newtonian limit to match at large separation.  Any "detection" template
   built from this toy is a screened-Poisson template, not an RS template.

## Gate status at this record

| Gate | Status | Evidence |
|---|---|---|
| 0 — reconstruct as found | complete | `STATUS.md` §§1–8 |
| 1 — single-universe physics | **PASS** | 15 pytest tests; table above |
| 2 — lattice artifact diagnosis | **PASS** | 11 pytest tests; table above |
| 3 — bulk many-k / conservation / reciprocity | **PASS (with one labelled negative energy result)** | 16 pytest tests in `tests/test_gate3_strict.py`; `dt^2` on the spectral-delta pair, plateau on production PM |
| 4 - orbital signature | **PASS (with two labelled negative results: strong-coupling precession nonlinearity, coarse-mesh differential-force error)** | 13 pytest tests in `tests/test_gate4_strict.py`; exact periodic kernel, early response `R^2=0.99999998`, joint energy `dt^2` `4.0003/4.0001` |
| 5 - blind single-brane reconstruction | **PASS (with labelled limitations: in-plane only, numerical null floor, origin not identified)** | 18 pytest tests in `tests/test_gate5_blind.py`; 48/48 cases, `A_thr=5.10e-11`, median ratio `0.9907` at `gamma=0.25`, pooled slope `0.9872` |

Final combined Gate 1-5 run: **73 passed in 934.77 s** (15:34),
`out/all_gates_1to5_pytest.log`.

## Known limitations / negative results

1. **PM force is not accurate at small radii.**  At 4 cells the axial error is
   10.2%; at 2 cells it is only marginally resolved.  Quantitative claims
   start at 4 cells and use Ewald as the reference.
2. **Periodic-box precession is physical, not a bug.**  The ~25°/orbit
   precession at `a=0.2` is a real consequence of periodic images; it should
   not be quoted as a measurement of GR precession.
3. **Production PM energy is not `dt^2`.**  At fixed final time the full PM
   cross channel plateaus at `~1.79e-4`; the plateau is `dt`-independent at the
   `0.2%` level.  This is the CIC deposit / mesh energy / central-difference
   force mismatch, also present in the Stage-1 PM diagnostic.  The Gate-3
   `dt^2` claim applies only to the consistent spectral-delta pair.
4. **The bulk is 5D-only, not RS gravity.**  It has no metric, no radion and no
   4D graviton zero mode, so it has no 4D Newtonian limit; the transfer is
   exponentially screened.  `R(k)` in Gate 3 quantifies both facts.
5. **The production cross force is only `6.4e-4` accurate at grid 64** relative
   to the periodic image sum (`2.6e-3` at grid 32).  This is the CIC +
   central-difference error, not the bulk solve.
6. **The glass IC is a toy.**  It is a density-relaxed random field, not an
   MD glass or a cosmologically motivated IC.
7. **The film is illustrative, not a detection.**  It shows the toy model's
   measured orbit and labels the static box, the screened bulk and the absence
   of any detection claim.
8. **No claim about real parallel universes.**  Every statement here is about
   the behavior of this toy model.
9. **Orbital response is linear only at early times / weak coupling.**
   Strong-coupling precession changes sign (`-3.96` deg/orbit at `gamma=1`
   against a `+0.84` linear prediction); the full-period relative-orbit
   deviation is likewise nonlinear.  Only the first quarter period and the
   osculating-element changes are claimed linear.
10. **The orbital layer uses an exact point-particle kernel, not the PM
    mesh.**  The CIC differential force is wrong by `30.6%` at grid 8 and
    `0.55%` at grid 64; a percent-level orbit on the mesh would measure the
    deposit.  The film/demo still uses the mesh and is illustrative.
11. **Gate 5's null floor is numerical.**  `A_thr=5.10e-11` comes from the
    absolute-vs-relative leapfrog difference, not from observational noise.
    The blind cases contain no measurement error, so the detection thresholds
    are not a realistic sensitivity claim.
12. **Gate 5 is in-plane only.**  `T_zz`, `T_xz` and `T_yz` multiply zero for
    the planar B orbit and are not recoverable.  Only the `2x2` block
    `{T_xx,T_yy,T_xy}` is measured.
13. **Gate 5 does not identify the source.**  The recovered external
    quadrupole is degenerate with unseen mass in B or a modified-gravity
    term.  A full pass is not evidence that universe A exists.
