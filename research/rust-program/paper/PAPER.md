# A Structured, Memory-Bounded Research Program for Parallel-Universe Hypotheses

> **Superseded:** the LaTeX manuscript in `paper/latex/PAPER.tex` (compiled as `paper/latex/PAPER.pdf`) is the authoritative version. This Markdown draft is kept for history and may contain stale counts.

**Authors:** Vansh Khadse  
**Date:** December 2026  
**Code:** `research/rust-program` in the Parallel Universes repository  
**Status:** Technical report draft. Not peer reviewed. Produced by an AI research agent for human review.

---

## Abstract

Multiverse research is fragmented across braneworld gravity, inflationary cosmology, quantum foundations, hidden-sector particle physics, and quantum cosmology. We present a structured research program, implemented as a zero-dependency Rust workspace, that turns this fragmentation into an explicit, reproducible hypothesis space. The catalog contains **1000 distinct hypotheses** formed from 25 research families, 8 model variants per family, and 5 probe channels. A bounded-concurrency coordinator investigates these as logical research tasks; for a full 1000-task run it has a measured peak heap of **33,607 bytes**, an analytic budget of 33,152 bytes, four 256 KiB virtual worker stacks, and a wall time of **2.2 ms** on the test machine. A pre-registered identifiability test for the parent project's screened-fifth-dimension transfer fits `(m, z)` with a permutation null, profile likelihood, Fisher diagnostics, and injection-recovery power; on a synthetic benchmark it recovers `m = 3.0009`, `z = 0.3008` (truth 3, 0.3), rejects a flat null at `p = 0.002`, and quantifies a strong `m`--`z` degeneracy (condition number 2648). A 3D atlas renders **918 unique scenes** after retiring **82** entries on documented grounds, with each scene available as a static SVG and an interactive rotatable viewer. Five independent domain reviews rank decoherence/quantum Darwinism as the most scientifically viable family, hidden-sector frameworks next, and measure-limited multiverse proposals well below them. We claim no detection and no evidence for any universe beyond our own.

**Keywords:** multiverse, braneworld, hypothesis catalog, pre-registration, reproducibility, Rust, scientific visualization

## Significance

The question "is there another universe?" is often posed as philosophy, but its scientific versions are concrete: extra dimensions, hidden sectors, inflationary bubbles, and the branching structure of quantum mechanics. Progress is slow because the hypotheses are numerous, the data are scarce, and claims are hard to reproduce. This work builds a complete, auditable pipeline: a catalog of 1000 hypotheses, a coordinator that runs in tens of kilobytes, a pre-registered statistical test that accepts real measurements, a curated visual atlas, and an independent viability ranking. It reports no discovery. Its value is the opposite of a prize claim: it makes clear what evidence would be needed and refuses to manufacture that evidence from heuristics.

---

## 1. Introduction

"Parallel universes" is not one theory but a collection of frameworks that differ in what kind of otherness they propose: other regions of one spacetime, other post-inflationary bubbles, other branches of a wavefunction, other sectors coupled feebly to ours, or other vacua in a landscape [1]. The parent repository of this work studies a toy two-brane model in which two 3D universes interact through a screened fifth dimension [2, 3, 4, 5, 28]. That model, like the wider literature, raises a methodological problem: the hypothesis space is enormous, the observational handles are weak, and it is easy to generate more theories than one can assess.

We address that problem as an engineering and scientific-integrity problem rather than a speculation problem. The contributions are:

1. **A compact hypothesis catalog.** 25 families x 8 variants x 5 probes = 1000 unique hypotheses with stable ids, stored as 20-byte records and streamed from static tables.
2. **A bounded coordinator.** Fixed-capacity queues, admission control, bounded top-K, deterministic output, and no `unsafe`; 33.6 KiB measured peak heap for 1000 tasks.
3. **A pre-registered test.** A data-ready identifiability analysis for the screened transfer, with a frozen plan, permutation null, profile likelihood, Fisher diagnostics, and injection recovery.
4. **A curated 3D atlas.** 918 surviving hypotheses rendered as unique 3D SVGs and interactive viewers, with 82 entries retired on documented grounds.
5. **An explicit viability synthesis.** Five independent reviews of the 25 families, reported with their disagreements and without using the catalog's heuristic scores as evidence.

The epistemic stance is the parent repository's: no simulation here can demonstrate that parallel universes exist, priors are heuristics, and negative results are first-class.

> **Box 1. What would count as a discovery.**
> A prize-caliber claim for a multiverse hypothesis would need, at minimum:
>
> 1. A pre-registered observable and analysis, frozen before unblinding, with a cryptographic commitment and independent data custody.
> 2. Real measurements with a full systematic-uncertainty budget, not synthetic data.
> 3. A five-sigma effect after the look-elsewhere correction, replicated by an independent experiment.
> 4. A specific model prediction matching the measured range, amplitude and sign, rather than a family flexible enough to absorb any null.
> 5. A source identification that breaks the degeneracy between the new physics and unseen conventional mass or modified gravity.
>
> This program satisfies none of these fully. It has a pre-registration mechanism (not cryptographic), one secondary analysis of real data, no detection, and an explicitly degenerate model. It is infrastructure for a future claim, not the claim.

## 2. System overview

The workspace is dependency-free (standard library only) and forbids `unsafe` in its libraries.

| Crate | Role |
|---|---|
| `pu-core` | Theory records, 25-family catalog, scoring, top-K, memory budget |
| `pu-coord` | Bounded queue, admission slots, binary sink, coordinator |
| `pu-lab` | Pre-registered screened-transfer test |
| `pu-site` | Static research site generator |
| `pu-viz` | Software 3D renderer, family templates, curation, atlas |
| `pu-cli` | The `pu` binary and hand-written argument parsing |

The release profile is size-oriented (`opt-level = "s"`, LTO, one codegen unit); the stripped binary is 273.5 KiB.

## 3. The hypothesis catalog

### 3.1 Construction

Each hypothesis is a triple `(family, variant, probe)` with id

```text
id = family * 40 + variant * 5 + probe
```

- **Families (25)** are research frameworks: RS1 and RS2 warped branes [2, 3], DGP [4], ekpyrotic/cyclic [5, 19], Everett many-worlds [6], de Broglie--Bohm [7], GRW collapse [8], string landscape [9, 34], eternal inflation [10, 29], bubble nucleation [11, 12, 33], conformal cyclic cosmology [13, 14], holographic multiverse [15, 35], mirror matter [16], twin Higgs [17], dark-sector copies [18], bouncing cosmology [19], no-boundary wavefunction [20, 30], superspace quantum cosmology [21], black-hole baby universes [31, 32], decoherence/quantum Darwinism [22], thick-brane stacks [23], axion landscape [24], vacuum decay [11, 25], anthropic measure [26, 27], and the parent project's interacting braneworld [28].
- **Variants (8)** are model refinements inside a family, ordered from canonical to more speculative.
- **Probes (5)** ask for the signature in a gravitational, cosmological, quantum, particle, or tabletop channel; each family supplies its own observable phrase per channel.

The compact record is 20 bytes (`u16` id, four `u8` tags, three `f32` weights). Descriptions are formatted on demand from `&'static str` tables, so enumerating all 1000 theories allocates nothing. If materialized, the catalog is 20,000 bytes.

### 3.2 Scoring

The triage score is explicitly a work-ordering heuristic:

```text
score = prior * testability * (1 + information gain) / cost tier
```

The family prior decays 4% per variant index; information gain falls from 0.9 to 0.2; testability and cost depend only on the probe channel. Buckets are A (>= 0.40), B (>= 0.25), C (>= 0.12), D. **None of these numbers is measured**, and the score is not a viability ranking: cheap tabletop probes dominate it. Section 7 uses an independent assessment instead.

## 4. Coordination and memory

### 4.1 Pipeline

```text
submitter: admission slot -> bounded work queue
workers:   pop -> 24-byte result -> bounded result queue
collector: pop -> top-K heap + sorted result buffer -> sink
```

- `BoundedQueue<T>` is a pre-filled ring buffer behind one mutex and two condition variables. `closed` is guarded by the same mutex as the data, which removes the classic check-then-wait lost-wakeup race.
- Admission slots bound tasks in flight independently of queue capacity. A slot is released by the worker that finishes the task, through an RAII guard that also fires on panic.
- The collector sorts results by unique theory id before checksumming and writing, so worker count, admission limit, and completion order cannot change the output bytes.

### 4.2 Bounded records

| Record | Bytes |
|---|---:|
| `Theory` | 20 |
| `TheoryResult` | 24 |
| `Ranked` (top-K entry) | 8 |
| Task id | 2 |

For 1000 tasks, 4 workers, 32 slots, top-K 16, 8 KiB sink buffer: heap budget **33,152 B**; measured peak **33,607 B** (counting global allocator); worker stacks 1.00 MiB virtual (4 x 256 KiB rather than Rust's 2 MiB default); full run **2.2 ms** with peak in-flight 32 and checksum `0x70944fea15f9941f`. The 100-task default keeps laptop runs smaller; `--all` covers the catalog.

"Agents" in this paper are **logical research tasks**, not LLM calls or OS threads. Real subagent concurrency in this environment is a handful; three to five were used for independent reviews.

## 5. Curation and the 3D atlas

### 5.1 Retirement

Of 1000 hypotheses, **82 are retired** from the visual atlas and **918 kept**. Retirement means a documented defect, not proof that a framework is false:

| Grounds | Meaning | Examples |
|---|---|---|
| Incoherent | undefined model or category error | quantum suicide as a research line; brane-grafted Bohm/collapse/decoherence variants |
| Non-observable | nothing measurable could report it | instantaneous influence (no-signalling); joint two-brane energy (bookkeeping) |
| Excluded | specific model excluded by data or pathology | exact mirror sector (BBN/N_eff); DGP self-accelerating branch (scalar ghost) |
| Framework mismatch | variant belongs to another framework | string gas cosmology or swampland constraints as landscape vacua |

Merely speculative or hard-to-test entries are not retired. An independent catalog review found no pseudoscientific family; it flagged overlapping families and probe phrases that name theoretical targets rather than observables, which are reported rather than hidden.

### 5.2 Rendering

`pu-viz` implements a software 3D pipeline: perspective projection with a per-family camera, painter's-algorithm depth sorting, and SVG output of polygons, lines, and circles. Each family has its own visual grammar parameterized by variant and probe; the probe channel adds mode rings, expansion arrows, an interference trace, particle tracks, or a detector ring. The drawings are **schematic**, not numerical simulations.

Every scene's primitive geometry is fingerprinted. Tests assert that all 918 scenes are unique, every SVG is well formed with finite coordinates, each interactive viewer's encoded primitive counts round-trip to its scene, retired ids have no files, and two generations are byte-identical.

Each hypothesis also has an interactive canvas viewer (drag, arrow keys, double-click reset, auto-rotate respecting reduced motion). In-browser smoke checks on two viewers confirmed no site console errors, 18,955 and 49,120 non-background pixels drawn, keyboard rotation changing the image, and correct `aria-pressed` toggling.

The atlas occupies about 51.6 MB and regenerates in seconds. Its gallery offers search, family/probe filters, and a **frontier sort** by `information gain x (1 - testability)`: the hardest but most informative corner, the opposite of the cheap-probe bias of the triage score. The frontier sort is a navigation heuristic, not a prediction of breakthroughs.

## 6. A pre-registered test of the screened transfer

### 6.1 Model and protocol

The parent model predicts the transverse Fourier transfer

```text
T(k; m, z) = exp(-sqrt(k^2 + m^2) * z)
```

with screening mass `m` and brane separation `z`.

**Proposition 1 (low-k degeneracy).** At `k = 0` the transfer is `T = exp(-m z)`, so any two pairs with the same product `m z` are exactly indistinguishable in the monopole. For small `k`, `sqrt(k^2 + m^2) = m + k^2/(2m) + O(k^4)`, hence `T = exp(-m z) exp(-(z/2m) k^2 + O(k^4))`. A finite `k` window therefore identifies the combinations `(m z, z/m)`, not `(m, z)`, and the second is measured only through the `k^2` term.

*Proof.* Set `k = 0` in the transfer and expand the square root to second order. The Fisher condition number in Section 6.2 quantifies how weakly the second combination is measured.

Both parameters enter only through `sqrt(k^2 + m^2) z`, so identifiability is the scientific question. `pu lab` performs:

1. **Pre-registration**: model, search box, k samples, noise model, H0 (flat) / H1 (transfer), statistic, permutation scheme, decision rule, power criterion, injection seeds, data fingerprint. The fingerprint is FNV-1a: it detects drift but is not a cryptographic commitment.
2. **Fit**: coarse scan plus three local refinement rounds.
3. **Permutation null**: shuffle flat-model residuals across `k`, refit, and compare Delta chi-square; no Gaussian p-value approximation.
4. **Profile likelihood** (Delta chi-square = 1) with the other parameter minimized, plus Fisher errors, correlation, and condition number.
5. **Injection recovery** with `z` free and with `m` fixed.

Real data enter as `k, ratio, sigma` CSV records, where `ratio` is a measured brane-to-brane force or potential ratio at wavenumber `k`. The benchmark truth is used only for injections.

### 6.2 Benchmark results

Synthetic benchmark: `m = 3`, `z = 0.3`, 2% relative noise, seed 7, 500 permutations, 20 injections.

| Quantity | Value |
|---|---|
| Best fit | `m = 3.0009`, `z = 0.3008` |
| chi-square (dof 6) | 10.685 |
| Permutation p | 0.0020 |
| Profile 68% | `m [2.956, 3.050]`, `z [0.2994, 0.3017]` |
| Fisher | `sigma_m = 0.0572`, `sigma_z = 0.0017`, corr `-0.751`, condition 2647.8 |
| Injection width, `z` free | 0.0047 |
| Injection width, `m` fixed | 0.0027 |

The large Delta chi-square is dominated by the poor flat null and is not evidence. The informative results are the identifiability numbers: `z` is measured twenty to thirty times better than `m`, and the two are strongly correlated. The benchmark data are synthetic and generated from the model, so **no detection is claimed**.

A separate, non-pre-registered analysis of real data is available as `pu lab --experiment yukawa`. It ingests the published Lee 2020 Fourier-Bessel table [36] of 66 signed Yukawa amplitudes with uncertainties. The null test gives chi-square/dof = 1.05; the inverse-variance mean is `-3.585e-3 +/- 1.158e-3` (z = -3.10), but that significance assumes independent errors while the 66 amplitudes are correlated outputs of one experiment, and the sign is opposite to an attractive Yukawa force. The robust statement is the null test. This analysis does not test the brane transfer.

![Profile likelihood of the screened transfer](figures/transfer_profile.svg)

**Figure 1.** Profile likelihood in the `(m, z)` plane for the synthetic benchmark (bands: Delta chi-square = 1, 4, 9; cross: best fit). The elongated shape is the `m`-`z` degeneracy of Proposition 1; the narrow vertical extent is the well-measured `z`. Regenerate with `pu lab --figure figures/transfer_profile.svg`.

## 7. Scientific viability

Five independent reviewers assessed disjoint family groups on empirical contact, falsifiability, theoretical consistency, experimental activity, and literature standing. They were instructed not to use the catalog's heuristic weights. Scores are 0--5 and **not calibrated across groups**; only within-group orderings are meaningful.

| Group | Most viable | Score | Principal liability |
|---|---|---:|---|
| Quantum foundations | Decoherence / quantum Darwinism [22] | 5.0 | mechanism, not evidence for other universes |
| Hidden sectors | Dark-sector copies [18] | 4.5 | umbrella, not falsifiable as a whole |
| Extra dimensions | RS1 warped brane [2] | 4.0 | null LHC and gravity results absorb variant space |
| Early universe / multiverse | Bouncing cosmology [19] | 3.4 | bounce instabilities, tensor bounds |
| Quantum cosmology | Superspace quantum cosmology [21] | 2.6 | predictions only in truncations |

Globally, the decoherence cluster is the most scientifically viable family; the most viable hypothesis that actually posits another universe or sector is dark-sector physics as a framework (with twin Higgs [17] the sharpest single model and mirror matter [16] the most directly lab-falsifiable). Eternal inflation [10] and the string landscape [9] rank low on falsifiability despite their prominence; conformal cyclic cosmology [13, 14] is lowest among the cosmology families, and black-hole baby universes [31, 32] lowest overall. These are assessments, not measurements.

## 8. Reproducibility

All outputs are deterministic. The workspace has **85 passing tests** (CLI 10, coordinator 15, allocator 1, catalog 17, lab 29, site 3, atlas 10) and a clean `clippy`. Key commands:

```sh
cargo test --workspace
cargo run --release -p pu-cli -- verify
cargo run --release -p pu-cli -- rank --all
cargo run --release -p pu-cli -- lab --data <file.csv>
cargo run --release -p pu-cli -- lab --figure figures/transfer_profile.svg
cargo run --release -p pu-cli -- lab --experiment yukawa
cargo run --release -p pu-cli -- site --out site
cargo run --release -p pu-cli -- viz --out viz
```

## 9. Limitations and threats to validity

1. **Heuristic priors.** The catalog's priors, testability, information gain, and cost are subjective; they order work and nothing else.
2. **Combinatorial catalog.** The 1000 entries are 25 real frameworks crossed with refinements and probes, not 1000 independently invented theories. Families overlap (Everett/decoherence, bubble nucleation/vacuum decay, thick-brane stack/interacting braneworld).
3. **Probe quality.** Some probe phrases name theoretical targets or measure problems rather than observables. That is information about testability, but it weakens the claim that every entry is an empirical hypothesis.
4. **Synthetic laboratory data.** The transfer test demonstrates a pipeline; it has not been applied to a real measurement.
5. **Weak commitment.** The pre-registration fingerprint is FNV-1a, not a cryptographic hash, and there is no trusted timestamp or third-party data custody.
6. **Schematic visualization.** The 3D scenes illustrate structure; they do not solve the models.
7. **Subjective viability.** Reviewer scores are judgments with small samples and no cross-group calibration.
8. **Authorship.** This draft was produced by an AI agent and has not been peer reviewed by humans.

### Claim audit

| Claim | Status |
|---|---|
| 1000 unique hypotheses | supported by the catalog tests |
| 33.6 KiB peak heap for 1000 tasks | supported by the allocator measurement |
| deterministic result bytes | supported by byte comparison across configurations |
| `p = 0.002` screening detection | **not evidence**: synthetic benchmark generated from the model |
| references are real | metadata verified; their scientific claims were not re-derived |
| most viable family | a subjective assessment, not a measurement |
| 82 retirements | curation judgments with stated grounds, not proofs of falsehood |

## 10. Next steps

The immediate priorities are: obtain a real dataset for `pu lab`; harden the blind protocol with a SHA-256 commitment and third-party custody; add further pre-registered experiments (mirror-neutron oscillation, axion haloscope power, collapse heating); apply the catalog review's label fixes; encode viability assessments as provenance-tracked metadata; and integrate lab and atlas into the site. A detailed, prioritized roadmap with success criteria is in `paper/NEXT-STEPS.md`.

## References

1. M. Tegmark, "Parallel Universes", arXiv:astro-ph/0302131 (2003).
2. L. Randall and R. Sundrum, "A Large Mass Hierarchy from a Small Extra Dimension", arXiv:hep-ph/9905221 (1999).
3. L. Randall and R. Sundrum, "An Alternative to Compactification", arXiv:hep-th/9906064 (1999).
4. G. Dvali, G. Gabadadze and M. Porrati, "4D Gravity on a Brane in 5D Minkowski Space", arXiv:hep-th/0005016 (2000).
5. J. Khoury, B. A. Ovrut, P. J. Steinhardt and N. Turok, "The Ekpyrotic Universe: Colliding Branes and the Origin of the Hot Big Bang", arXiv:hep-th/0103239 (2001).
6. H. Everett, "\"Relative State\" Formulation of Quantum Mechanics", Rev. Mod. Phys. 29, 454 (1957). https://doi.org/10.1103/RevModPhys.29.454
7. D. Bohm, "A Suggested Interpretation of the Quantum Theory in Terms of \"Hidden\" Variables. I", Phys. Rev. 85, 166 (1952). https://doi.org/10.1103/PhysRev.85.166
8. G. C. Ghirardi, A. Rimini and T. Weber, "Unified dynamics for microscopic and macroscopic systems", Phys. Rev. D 34, 470 (1986). https://doi.org/10.1103/PhysRevD.34.470
9. L. Susskind, "The Anthropic Landscape of String Theory", arXiv:hep-th/0302219 (2003).
10. A. H. Guth, "Eternal inflation and its implications", arXiv:hep-th/0702178 (2007).
11. S. Coleman, "Fate of the false vacuum: Semiclassical theory", Phys. Rev. D 15, 2929 (1977). https://doi.org/10.1103/PhysRevD.15.2929
12. S. Coleman and F. De Luccia, "Gravitational effects on and of vacuum decay", Phys. Rev. D 21, 3305 (1980). https://doi.org/10.1103/PhysRevD.21.3305
13. V. G. Gurzadyan and R. Penrose, "Concentric circles in WMAP data may provide evidence of violent pre-Big-Bang activity", arXiv:1011.3706 (2010).
14. I. K. Wehus and H. K. Eriksen, "A search for concentric circles in the 7-year WMAP temperature sky maps", arXiv:1012.1268 (2010).
15. J. Garriga and A. Vilenkin, "Holographic Multiverse", arXiv:0809.4257 (2008).
16. R. Foot, "Mirror dark matter", arXiv:0706.2694 (2007).
17. Z. Chacko, H.-S. Goh and R. Harnik, "The Twin Higgs: Natural Electroweak Breaking from Mirror Symmetry", arXiv:hep-ph/0506256 (2005).
18. M. J. Strassler and K. M. Zurek, "Echoes of a Hidden Valley at Hadron Colliders", arXiv:hep-ph/0604261 (2006).
19. R. Brandenberger and P. Peter, "Bouncing Cosmologies: Progress and Problems", arXiv:1603.05834 (2016).
20. J. B. Hartle and S. W. Hawking, "Wave function of the Universe", Phys. Rev. D 28, 2960 (1983). https://doi.org/10.1103/PhysRevD.28.2960
21. A. Ashtekar, T. Pawlowski and P. Singh, "Quantum Nature of the Big Bang", arXiv:gr-qc/0602086 (2006).
22. W. H. Zurek, "Decoherence, einselection, and the quantum origins of the classical", Rev. Mod. Phys. 75, 715 (2003). https://arxiv.org/abs/quant-ph/0105127
23. O. DeWolfe, D. Z. Freedman, S. S. Gubser and A. Karch, "Modeling the fifth dimension with scalars and gravity", arXiv:hep-th/9909134 (1999).
24. D. J. E. Marsh, "Axion Cosmology", arXiv:1510.07633 (2015).
25. G. Degrassi et al., "Higgs mass and vacuum stability in the Standard Model at NNLO", arXiv:1205.6497 (2012).
26. S. Weinberg, "Anthropic Bound on the Cosmological Constant", Phys. Rev. Lett. 59, 2607 (1987). https://doi.org/10.1103/PhysRevLett.59.2607
27. G. W. Gibbons and N. Turok, "The Measure Problem in Cosmology", arXiv:hep-th/0609095 (2006).
28. P. Brax, C. van de Bruck and A.-C. Davis, "Brane World Cosmology", arXiv:hep-th/0404011 (2004).
29. A. Vilenkin, "Birth of inflationary universes", Phys. Rev. D 27, 2848 (1983). https://doi.org/10.1103/PhysRevD.27.2848
30. A. Vilenkin, "Quantum creation of universes", Phys. Rev. D 30, 509 (1984). https://doi.org/10.1103/PhysRevD.30.509
31. J. Ambjørn, J. Barkley, T. Budd and R. Loll, "Baby Universes Revisited", arXiv:1110.3998 (2011).
32. L. Smolin, "The status of cosmological natural selection", arXiv:hep-th/0612185 (2006).
33. M. Kleban, "Cosmic Bubble Collisions", arXiv:1107.2593 (2011).
34. R. Bousso and J. Polchinski, "Quantization of Four-form Fluxes and Dynamical Neutralization of the Cosmological Constant", arXiv:hep-th/0004134 (2000).
35. J. M. Maldacena, "The Large N Limit of Superconformal Field Theories and Supergravity", arXiv:hep-th/9711200 (1997).
36. J. G. Lee, E. G. Adelberger, T. S. Cook, S. M. Fleischer and B. R. Heckel, "New Test of the Gravitational 1/r² Law at Separations down to 52 μm", Phys. Rev. Lett. 124, 101101 (2020). https://doi.org/10.1103/PhysRevLett.124.101101

## Appendix A: The 25 families

| # | Family | Domain | Prior |
|---:|---|---|---:|
| 0 | RS1 warped brane | extra dimensions | 0.55 |
| 1 | RS2 warped brane | extra dimensions | 0.50 |
| 2 | DGP braneworld | extra dimensions | 0.45 |
| 3 | Ekpyrotic cyclic universe | early universe | 0.55 |
| 4 | Everett many-worlds | quantum foundations | 0.60 |
| 5 | de Broglie-Bohm pilot wave | quantum foundations | 0.35 |
| 6 | GRW spontaneous collapse | quantum foundations | 0.30 |
| 7 | String landscape | multiverse | 0.50 |
| 8 | Eternal inflation | multiverse | 0.55 |
| 9 | Bubble-nucleation multiverse | multiverse | 0.50 |
| 10 | Conformal cyclic cosmology | multiverse | 0.25 |
| 11 | Holographic multiverse | multiverse | 0.30 |
| 12 | Mirror matter | hidden sectors | 0.35 |
| 13 | Twin Higgs | hidden sectors | 0.35 |
| 14 | Dark-sector copies | hidden sectors | 0.40 |
| 15 | Bouncing cosmology | early universe | 0.45 |
| 16 | No-boundary wavefunction | quantum cosmology | 0.30 |
| 17 | Superspace quantum cosmology | quantum cosmology | 0.25 |
| 18 | Black-hole baby universes | multiverse | 0.20 |
| 19 | Decoherence and quantum Darwinism | quantum foundations | 0.45 |
| 20 | Thick-brane stack | extra dimensions | 0.45 |
| 21 | Axion landscape | particle cosmology | 0.35 |
| 22 | Vacuum decay | particle cosmology | 0.30 |
| 23 | Anthropic measure | multiverse | 0.40 |
| 24 | Interacting braneworld | extra dimensions | 0.50 |
