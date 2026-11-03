# Gate 5 pre-registration: blind B-only tidal reconstruction

**Status:** written 2026-11-03, before any Gate 5 blind case was generated or
run.  Gate 4 is closed (13 pytest tests, see `RESULTS.md`).  This file fixes
the protocol, the seed sets, the reconstruction estimator and every pass/fail
threshold.  It must not be edited after `out/gate5/blind.npz` exists; any
correction is appended as a dated addendum and the original criteria remain
binding.

## 1. Scope and claim

This is **not** a detection of parallel universes and not a claim that
universe A exists.  The target is an *external tidal tensor* at B's star,
reconstructed from B-only data.  The reconstruction is deliberately
degenerate: an external tidal field could be produced by another brane, by
unseen mass inside B, or by a modified-gravity term.  Gate 5 tests whether the
field amplitude can be recovered blindly and with a controlled false-positive
rate; it does not test the origin of the field.

The model is the Gate-4 orbital toy: two universes, A = star + 2 planets and
B = star + 1 planet, coupled through the exact periodic screened-5D kernel
(`pairbulk.PairBulk`, `G=0.25`, `k_warp=3`, `z_sep=0.3`, `nimg=5`,
`dt=1e-4`).  The bulk is a screened 5D Poisson toy, not Randall-Sundrum
gravity; there is no metric and no 4D graviton zero mode.

## 2. What the reconstructor is allowed to see

For each case the blind file contains exactly:

| Key | Shape | Meaning |
|---|---|---|
| `id` | scalar string | opaque case identifier |
| `d` | `(N,3)` | B's relative separation `x_planet - x_star`, minimum image |
| `d0` | `(3,)` | initial relative separation (B-only measurement) |
| `v0` | `(3,)` | initial relative velocity (B-only measurement) |
| `dt` | scalar | time step |
| `mu` | scalar | `G*(m_star+m_planet)` (masses assumed known) |

No A positions, no A masses, no `gamma`, no isolated-control trajectory, no
truth tensor, and no random seed are present.  `gate5_reconstruct.py` asserts
this key set at load time.

The observer is assumed to know Newtonian gravity, `G`, and B's two masses.
The observer does **not** know A's mass distribution or the coupling.

## 3. Reconstruction estimator (fixed before running)

**Pre-run correction (2026-11-03, before any Gate 5 case exists).**  B's
relative orbit lies in the `z=0` plane, so `d_z=0` and the `T_zz` column
multiplies zero.  `T_zz` is therefore not observable from this orbit and must
not be part of the target.  The reconstruction fits the **in-plane** symmetric
tidal block `{T_xx, T_yy, T_xy}` only, and `A = ||T_2x2||_F =
sqrt(T_xx^2 + T_yy^2 + 2 T_xy^2)`.  The truth uses the same 2x2 block.  This
correction was made before generating any case; no Gate-5 number existed when
it was written.

**Second pre-run correction (2026-11-03, before any Gate 5 case exists).**  The
first draft of step 3 omitted the self-gravity Jacobian `J_K(t)`, leaving only
`delta_ddot = T_j d_K(t)`.  That is not the linear response of a Kepler orbit:
the external tide acts on a relative coordinate whose own gravitational
gradient is the same order in `T`.  The corrected equation includes
`J_K(t) delta_d`, so a static injected tensor is recovered exactly (to
linear order) by construction.  This is a correctness fix, not a threshold
change, and it was made before generating any case.

1. Integrate the isolated two-body orbit from `(d0, v0)` with velocity-Verlet
   at the same `dt` for the observed number of samples, using `mu`.  This
   gives `d_K(t)`.
2. Form the residual `r(t) = d_obs(t) - d_K(t)`.
3. For each of the three in-plane symmetric components
   `T_j in {xx, yy, xy}`, integrate the linearized relative-orbit equation
   with zero initial conditions:
   `delta_ddot = J_K(t) delta_d + T_j d_K(t)`,
   `delta_d(0)=0`, `delta_v(0)=0`, where
   `J_K(t) = -mu [I/|d_K|^3 - 3 d_K d_K^T/|d_K|^5]` is the Jacobian of the
   isolated Kepler acceleration along the baseline.  The same leapfrog
   (kick-drift-kick) staggering as the isolated integration is used.  Store
   `B_j(t)`.
4. Solve `r_xy(t) = sum_j c_j B_j,xy(t)` by ordinary least squares over all
   times and the two in-plane components.  Set `T_rec = sum_j c_j T_j` and
   `A_rec = ||T_rec||_F` over the 2x2 block.
5. Report `A_rec` and the three components.  No post-hoc rescaling, clipping
   or regression against `gamma` is allowed.

The truth used only after unblinding is the in-plane Jacobian of the external
acceleration at B's star,
`T_true = grad_x [gamma * PairBulk.force(x, A.x, A.m)]`, symmetrized and
restricted to x-y, and `A_true = ||T_true||_F`.  It is evaluated at the
initial B-star position.  The static-tensor approximation over one B-period
is part of the model; its bias is measured by the injection-recovery slope,
not hidden.

## 4. Cases, seeds and blinding

Geometry randomization (per case, `numpy.random.default_rng(seed)`):

- `s ~ U[0.35, 0.55]` and `theta ~ U[0,2*pi)`: place A's star at
  `x_Bstar + s*(cos theta, sin theta, 0)` by translating all of A.  The
  periodic box makes a rigid translation of A physically equivalent to a
  different A-B separation; the range keeps `d_orbit/s <= 0.17`, so the
  linear-tensor model is not applied in a close-encounter regime.
- `phi_A ~ U[0,2*pi)`: rotate A's two planets about A's star in x-y.
- `phi_B ~ U[0,2*pi)`: rotate B's relative orbit about B's star in x-y.

The separation is deliberately bounded: a rotation about the box centre can
bring A's star within 0.03 of B's star, where the linear tidal expansion is
not valid.  This is a pre-run protocol choice, not a post-hoc cut: every
translated case with `s in [0.35,0.55]` is kept, with no exclusions.

Case sets (fixed before running):

| Set | gamma | cases | seeds |
|---|---|---|---|
| Null | 0.0 | 16 | 5000-5015 |
| Injection weak | 0.05 | 8 | 6000-6007 |
| Injection mid | 0.10 | 8 | 6100-6107 |
| Injection strong | 0.25 | 8 | 6200-6207 |
| Exploratory nonlinear | 0.50 | 4 | 6300-6303 |
| Exploratory nonlinear | 1.00 | 4 | 6400-6403 |

All cases use one full B-period (`N = round(P/dt)`, `P` from `a=0.06`), the
same `mu`, and the exact kernel.  The exploratory `gamma=0.5,1.0` sets are
reported but are **not** part of the pass criteria; Gate 4 already showed
that strong coupling is nonlinear.

Blind procedure:

1. `gate5_blind.py` generates all 48 cases and writes
   `out/gate5/blind.npz` (allowed keys only) and `out/gate5/truth.npz`
   (`id`, `gamma`, `A_true`, `T_true`).  The truth file is not opened by the
   reconstruction process.
2. `gate5_reconstruct.py` reads only `blind.npz`, reconstructs `T_rec` for
   every `id`, and writes `out/gate5/predictions.csv`.  It runs in a separate
   process; its source is checked by an AST test for forbidden symbols
   (`gamma`, `xA`, `A.x`, `PairBulk`, `build_universe_a`, `truth`).
3. The SHA256 of `predictions.csv` is written to
   `out/gate5/predictions.sha256` before `truth.npz` is opened.
4. `gate5_analyze.py` joins the frozen predictions to the truth and applies
   the criteria below.  The join is the first time `gamma` or A enters the
   analysis.

Any crash or missing case is a Gate-5 failure, not a reason to drop the case.

## 5. Pre-registered pass/fail criteria

Let `A_thr` be the 95th percentile of the 16 null `A_rec` values.

| # | Criterion | Threshold |
|---|---|---|
| G5.1 | Blind file contains no A/gamma/truth | exact key set `{id,d,d0,v0,dt,mu}`; AST scan clean |
| G5.2 | Null sensitivity | `A_thr < 0.02` |
| G5.3 | Null false positives | at most 1 of 16 null cases has `A_rec > A_thr` (percentile definition); all `A_rec < 0.05` |
| G5.4 | Detection at `gamma=0.25` | at least 7 of 8 cases have `A_rec > A_thr` |
| G5.5 | Detection at `gamma=0.10` | at least 6 of 8 cases have `A_rec > A_thr` |
| G5.6 | Recovery bias at `gamma=0.25` | median `A_rec/A_true` in `[0.85, 1.15]` |
| G5.7 | Recovery bias at `gamma=0.10` | median `A_rec/A_true` in `[0.80, 1.20]` |
| G5.8 | Linearity (pooled `gamma=0.10,0.25`) | fit `A_rec = s A_true + b`: `R^2 > 0.95`, `s in [0.85,1.15]`, `|b| < 0.02` |
| G5.9 | Seed variance at `gamma=0.25` | `std(A_rec/A_true)/mean < 0.20` |
| G5.10 | No silent exclusion | 48/48 cases present in predictions and report |

`gamma=0.05` detection rate is reported but not required; it is below the
pre-registered sensitivity target.  The exploratory `gamma=0.5,1.0` ratios
are reported to show the nonlinear breakdown, not to pass a linearity test.

## 6. What would falsify the Gate-5 claim

The claim "a B-only observer can reconstruct the external tidal amplitude
under the stated assumptions" is falsified if G5.2-G5.9 fail.  In that case
the result is reported as a negative result with the measured null floor and
bias; no threshold is loosened and no case is dropped.

Even a full pass does **not** establish that the field comes from another
brane.  The allowed statement is: "under the model assumptions, the external
tidal tensor is recoverable from B-only data to the stated accuracy; its
origin is not identified."  Any stronger statement would require an
independent signature that distinguishes A from unseen mass or modified
gravity, which this toy does not have.

## 7. Development cases (not blind)

Code mechanics may be debugged on a development set with seeds `9000-9003`
and `gamma=0.15`.  Development results are reported separately and are never
pooled with the blind sets.  No threshold in section 5 may be changed after
seeing development results; if the estimator is changed, the change and its
reason are appended here before the blind run, and the blind run uses the
final estimator only.
