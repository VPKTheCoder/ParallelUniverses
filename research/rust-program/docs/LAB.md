# The Lab: A Test You Can Actually Run

`pu lab` is a pre-registered, data-ready test of the parent repository's
screened-fifth-dimension transfer. It is the part of the program that is
meant to meet real measurements.

## The model

The two-brane toy of the parent repository predicts a transverse Fourier
transfer

```text
T(k; m, z) = exp(-sqrt(k^2 + m^2) * z)
```

where `m` is the warp/screening mass and `z` the brane separation. `m` and `z`
enter only through `sqrt(k^2 + m^2) * z`, which is exactly the kind of
degeneracy a real measurement has to break.

## What the test does

```sh
pu lab                          # synthetic benchmark, default grid, 500 permutations
pu lab --seed 7 --noise 0.02    # explicit
pu lab --grid coarse --perms 50 --injections 8
pu lab --data my_ratios.csv     # real measurements
```

Each run:

1. **Freezes a pre-registration block** before the fit: model, search box, k
   samples, noise model, H0/H1, statistic, permutation scheme, decision rule,
   power criterion, injection seeds, an FNV-1a fingerprint of the exact
   `(k, y, sigma)` records, and a SHA-256 commitment to the whole block.
2. **Fits** `(m, z)` by a coarse scan over the box followed by three local
   refinement rounds.
3. **Permutation test**: shuffle the flat-model residuals across `k`, refit,
   and compare the improvement in chi-square with the observed one. No
   Gaussian p-value approximation is used.
4. **Profiles** each parameter (Delta chi-square = 1) by minimizing over the
   other, and reports the Fisher errors, correlation and condition number.
5. **Injection-recovery**: repeats the fit on independent noisy datasets,
   with `z` free and with `m` fixed, to measure power.

Output on this machine with the defaults (`seed 7`, 2% noise):

```text
best fit           m = 3.000850  z = 0.300756
chi2               10.685050  (dof 6)
permutation p      0.0020  (500 permutations)
profile 68%        m [2.9562, 3.0500]  z [0.2994, 0.3017]
Fisher             sigma_m = 0.0572  sigma_z = 0.0017  corr = -0.751  cond = 2647.8
injections (20):   z free     median 0.3006  [0.2980, 0.3027]  width 0.0047
                   z fixed m  median 0.3005  [0.2989, 0.3016]  width 0.0027
decision           screening signature detected (p < 0.01)
```

The benchmark truth is `m=3, z=0.3`. The point is not that the fit agrees
with the truth (the data were generated from it): it is that the pipeline
quantifies how well `z` is measured, how much worse `m` is, and what the null
would look like.

## Real data

Format: one record per line, `k, ratio, sigma`, with `#` comments:

```text
# k   measured force/potential ratio   uncertainty
1.0   0.387   0.008
2.0   0.301   0.006
4.0   0.135   0.004
6.0   0.071   0.003
10.0  0.044   0.003
```

`ratio` is a measured brane-to-brane force or potential ratio at transverse
wavenumber `k`; `sigma` is its uncertainty. The parser rejects non-finite or
non-positive values and fewer than three points. The benchmark truth is only
used for injections; it is never used to fit file data. Any real dataset can
be fed in without changing the code, which is the sense in which this is a
real-world test rather than another thought experiment.

Good candidate measurements: short-range gravity residuals expressed as a
Fourier-space ratio, projected cross-brane tidal amplitudes, or any
normalized transfer measurement with quoted errors.

## Real-data Yukawa null test

`pu lab --experiment yukawa` is a secondary analysis of the published Lee
2020 Fourier-Bessel table (66 signed Yukawa amplitudes with 1-sigma errors,
range 5-8900 um), bundled with attribution in
`crates/pu-lab/data/lee2020_table11_4.csv`. It reports the null
chi-square, the inverse-variance weighted mean amplitude with its z-score, a
one-sided 95% upper bound and pull counts. `--data FILE` accepts another
`lambda_um, alpha, sigma` CSV.

This analysis is **not** pre-registered and does **not** test the brane model:
the table constrains a Yukawa-like fifth force, and mapping the screened-5D
transfer onto that parameterization is a separate research task. Provenance
and the other datasets found on the web are in `paper/DATA-SOURCES.md`.

## CSL force-noise cross-check

`pu lab --experiment csl` reimplements the homogeneous-sphere CSL force-noise
calculation of the CSL reproducibility benchmark v0.2 (Zenodo record 24383179,
CC-BY-4.0 text / MIT code) and compares it with the five published sphere
anchors (Zheng et al., Phys. Rev. Research 2, 013057 (2020)). It computes the
geometric factor `K(R/rC)` with a stable series branch for `R/rC < 0.05`, the
force PSD in both one- and two-sided conventions, the exclusion curve and the
heating rate, plus an independent second implementation via Zheng et al.'s
diffusion constant `eta`.

All five anchors pass the source's 30% tolerance (maximum deviation 8.66%),
and the computed values agree with the benchmark's reference table to better
than `1e-9` relative. The cantilever and LISA adapters are not ported.

## What is not claimed

- The included data are synthetic. No detection is claimed, and none of the
  catalog's families is thereby supported.
- The pre-registration commitment is SHA-256, but there is no trusted
  timestamp or third-party data custody. A real blind protocol needs both, as
  the parent repository's Gate 5 notes.
- `m` is much less identifiable than `z` in this k range; the Fisher
  condition number and the wider `m` profile are the honest measure of that.
- The search box, priors and power criterion are declared analysis choices.

## Reproduce

```sh
cargo test -p pu-lab      # 34 unit tests
cargo run --release -p pu-cli -- lab
```
