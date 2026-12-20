# The 1000-Hypothesis Catalog

## Construction

The catalog is a structured hypothesis space, not 1000 unrelated essays:

```text
1000 = 25 families x 8 variants x 5 probe channels
id   = family * 40 + variant * 5 + probe
```

- **Family**: a research framework (warped branes, DGP, eternal inflation,
  many-worlds, ...).
- **Variant**: a model refinement inside that family, ordered from the
  canonical formulation (index 0) to more speculative refinements (index 7).
- **Probe channel**: what signature the hypothesis would leave in
  `gravitational`, `cosmological`, `quantum`, `particle`, or `tabletop`
  measurements. Each family supplies its own observable phrase per channel.

Every `(family, variant, probe)` triple appears exactly once. Uniqueness is
checked on the id-free semantic description, not on the display string, so
the embedded id cannot satisfy it trivially. `pu verify` and
`catalog::tests::exactly_one_thousand_unique_hypotheses` check the counts:
40 per family, 125 per variant index, 200 per probe channel.

## Families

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

Family 24 is the parent repository's own screened-5D two-brane toy, included
as one framework among many rather than privileged.

## Weights

All weights are **heuristic ordering devices**, declared as such in
`catalog.rs` and `score.rs`:

```text
prior(family, variant) = family_prior * (1 - 0.04 * variant)
info_gain(variant)     = 0.9 - 0.1 * variant
testability(probe)     = [0.80, 0.70, 0.55, 0.75, 0.90]
cost_tier(probe)       = [3, 2, 3, 4, 1]

score = prior * testability * (1 + info_gain) / cost_tier
```

Triage buckets: `A` priority >= 0.40, `B` promising >= 0.25, `C` watch
>= 0.12, otherwise `D` park. Thresholds are a display convention; changing
them does not change the ranking.

The priors are subjective plausibility judgements, the testability and cost
factors are keyed only on the probe channel, and none of these numbers are
measured. A high rank means "cheap, testable, plausible enough to look at
first", nothing more.

## Extending

Add an entry to `FAMILIES` with exactly 8 variants and 5 probes. The catalog
size is `FAMILY_COUNT * 8 * 5`; the shipped tests assert the current 25-family
/ 1000-hypothesis configuration, so changing the family count requires
updating those assertions (deliberately, not silently).

## Known limitations (independent audit)

`docs/CATALOG-REVIEW.md` is an adversarial review written by a separate
subagent. It passes every mechanical invariant but makes three fair points:

- Several families overlap heavily (Everett vs decoherence, bubble nucleation
  vs vacuum decay, thick-brane stack vs the interacting braneworld). These are
  different explanatory commitments, not duplicates, but the overlap is real.
- Some probe phrases name a theoretical target or a measure problem rather
  than a direct observable. That is itself information about how testable a
  hypothesis is; rewording would not create an observable.
- Conformal cyclic cosmology is fringe: its prior is low, and its claimed CMB
  circles and Hawking points are disputed, not established.

The priors remain subjective heuristics. Nothing in this catalog is evidence
for any universe.
