# Data Sources Found on the Web

Search date: 2026-12-18. The web-search tool was unavailable in this
workspace (HTTP 402, payment required), so the web was queried directly
through public APIs: arXiv, Crossref, OpenAlex, Zenodo, DataCite and GitHub.
Every item below was read back from a metadata service; nothing is cited from
memory. HEPData was unreachable (Cloudflare challenge).

## Verified data assets

| Asset | Where | Files / size | License | What it is | Status |
|---|---|---|---|---|---|
| Lee 2020 Fourier-Bessel inverse-square-law table | Zenodo 24887689 (bundle), `data/lee2020_table11_4_signed.json` | 18 KB JSON, 66 rows | CC-BY-4.0 | Signed Yukawa amplitude `alpha_hat` and 1-sigma error at 66 ranges `lambda = 5-8900 um` | **Ingested** (`pu lab --experiment yukawa`) |
| Eöt-Wash 2020 95% CL short-range gravity curves | Zenodo 24887689, `data/exact_experimental_curves.json` | 16 KB JSON | CC-BY-4.0 | Digitized `(separation um, alpha)` exclusion curves from Lee 2020 and others | Comparison only; an exclusion curve is not a measurement |
| Axion/dark-photon haloscope exclusions | Zenodo 5550511 | 2 x 3.15 MB MAT + 20 KB Python | CC-BY-4.0 | Exclusion curves for ADMX, HAYSTAC, RBF and UF converted to dark-photon limits | Needs a MAT reader |
| MADMAX dark-photon open data | Zenodo 15062769 | 10.5 MB HDF5 | CC-BY-4.0 | Limit, power excess, filtered excess, lineshape, boost factor, combined and grand spectra | Needs an HDF5 reader |
| CSL force-noise benchmark kit | Zenodo 24383179 | 0.8 MB ZIP | CC-BY-4.0 text, MIT code | Anchor points, LISA Pathfinder comparison inputs and expected results for a CSL force-noise calculator | Could validate a CSL implementation |
| Planck PR4 dark-photon screening maps | Zenodo 23572447 | 2 x 384 MB FITS | see record | Full-sky component maps | Out of scope (large, not a direct test) |

## Verified code repositories (not data)

| Repository | What it is |
|---|---|
| `HALO-DM/FOX` | Axion-haloscope analysis pipeline; starts from **simulated** power spectra, not released data |
| `CaryRock/Mirror-Neutron-Density-Evolution` | Fortran implementation of mirror-neutron density evolution |
| `bsafdi/axionMultiPhysics` | Finite-element simulation for axion detectors |
| `andrea0292/Wiregrid_Haloscope` | Code, data and paper source for a wire-grid plasma haloscope |
| `axiondarkmatterexperiment/ADMX-MLDenoise-test` | ADMX denoising experiments |

## What was ingested

The Lee 2020 table is the only asset with a complete, machine-readable
measurement table that fits an existing analysis. It was extracted to
`crates/pu-lab/data/lee2020_table11_4.csv` (with provenance comments) and is
bundled into the binary. `pu lab --experiment yukawa` performs:

- a null test `alpha = 0`: `chi2 = sum((alpha/sigma)^2)` with `dof = 66`;
- an inverse-variance weighted mean of the signed amplitude and its z-score;
- a one-sided 95% upper bound on a constant amplitude;
- pull counts above 2 and 3 sigma.

Measured on the bundled table (release binary):

```text
null chi2          69.06  (dof 66; chi2/dof 1.05)
weighted mean      alpha = -3.585e-3 +/- 1.158e-3  (z = -3.10)
95% upper bound    alpha < -1.681e-3  (one-sided, constant amplitude)
pulls              |pull| > 2: 0   |pull| > 3: 0
```

Reading: the overall null is consistent with zero, while the inverse-variance
mean is 3.1 sigma negative. That z is **not** a discovery: the 66 amplitudes
are correlated outputs of one experiment, and the weighted mean assumes
independence. The sign is opposite to an attractive Yukawa force, so it is
more plausibly a correlation or systematic than new physics. The chi-square
null test is the robust statement.

The table's origin is J. G. Lee, E. G. Adelberger, T. S. Cook, S. M.
Fleischer and B. R. Heckel, "New Test of the Gravitational 1/r² Law at
Separations down to 52 μm", Phys. Rev. Lett. 124, 101101 (2020),
DOI 10.1103/PhysRevLett.124.101101 (metadata verified via OpenAlex).

This is a **secondary analysis of published data**, not a new experiment and
not pre-registered. It does not test the brane model; the table constrains a
Yukawa-like fifth force, and mapping the screened-5D transfer onto that
parameterization is a separate research task.

## What could not be found

- Raw mirror-neutron oscillation counts or spectra in a machine-readable
  release.
- Brane-to-brane force ratios as a function of transverse wavenumber (the
  exact input the transfer test wants).
- Raw collapse-model noise traces; only benchmark summaries and published
  bounds.
- Simulation data for brane/multiverse models from other groups.

## Recommended next moves

1. Ask the Lee/Adelberger group or the Eöt-Wash collaboration for the
   underlying Fourier coefficients rather than the fitted Yukawa table; that
   would be a genuine `k, ratio, sigma` input.
2. Write a minimal MAT or HDF5 reader (or export once to CSV) for the
   haloscope releases, then add an axion/dark-photon analyzer.
3. Use the CSL benchmark to validate a Rust CSL force-noise implementation
   before adding a collapse experiment.
4. Treat the Planck maps as out of scope until there is a specific CMB
   statistic to compute.
