# Catalog Review: the 1000-hypothesis parallel-universe catalog

Independent audit of `crates/pu-core/src/catalog.rs` and `crates/pu-core/src/theory.rs`
(plus `lib.rs`, `score.rs` and `pu-cli/src/main.rs` for how the catalog is consumed).
No code or tests were modified.

Date: 2026-12-17.

## 1. Method

- Read `catalog.rs` (773 lines) and `theory.rs` (80 lines) in full.
- Checked the structural invariants against the Rust type system and the index
  arithmetic, not against comments.
- Ran the existing verification paths:
  - `pu verify` (release binary): printed `PASS`, 1000 hypotheses / 1000 unique ids /
    1000 unique descriptions / 40 per family / `[125; 8]` per variant / `[200; 5]` per probe.
  - `cargo test -p pu-core`: 16 tests, all passed.
- Ran an independent parser over `catalog.rs` (PowerShell regex) to count families and
  strings per family and to look for cross-family string duplicates, which the in-repo
  tests do not check.
- Spot-checked the id layout through the CLI: `pu show 40` -> family index 1 (RS2),
  variant 1 of 8, probe 1 of 5; `pu show 999` -> family index 24 (Interacting braneworld),
  variant 8 of 8, probe 5 of 5.

## 2. Mechanical invariants

| # | Invariant | How it is enforced / verified | Result |
|---|-----------|-------------------------------|--------|
| 1 | Exactly 25 families | `FAMILIES: [FamilySpec; FAMILY_COUNT]` with `FAMILY_COUNT = 25` (`theory.rs:11`) is a compile-time array length; independent parse found 25 `FamilySpec` blocks; `pu verify` reports 25-family layout | **PASS** |
| 2 | Each family has exactly 8 variants and 5 probes | `FamilySpec.variants: [&'static str; VARIANT_COUNT]` and `.probes: [&'static str; PROBE_COUNT]` (`catalog.rs:42-43`), with `VARIANT_COUNT = 8`, `PROBE_COUNT = 5`; the independent parse found 8/5 for all 25 families | **PASS** |
| 3 | Ids are the dense linear range 0..999 with `id = family*40 + variant*5 + probe` | `Theory::index` (`theory.rs:34-38`) is mixed-radix `family*(8*5) + variant*5 + probe`; `theory_from_index` (`catalog.rs:617-624`) is its exact div/mod inverse; the `ids_are_dense_and_ordered` test asserts `t.id == i` for every enumerated theory; `pu verify` reports 1000 unique ids; CLI spot checks at 40 and 999 match | **PASS** |
| 4 | Composed display descriptions are unique | `Display` embeds the zero-padded id (`catalog.rs:659`), so distinct ids force distinct strings; `audit()` collects descriptions into a `HashSet` and `pu verify` reports 1000 unique | **PASS** (but see caveat 2) |
| 5 | Coverage is 40 per family, 125 per variant index, 200 per probe channel | Combinatorial consequence of 25 x 8 x 5 over a bijective index; `pu verify` prints `[125, ...]` (8 entries) and `[200, ...]` (5 entries) and 40 per family | **PASS** |

### Caveats found while verifying

1. `CatalogStats.per_family` is misnamed as a check: `audit()` only increments it for
   `t.family == 0` (`catalog.rs:698-700`), so it verifies family 0 has 40 entries and says
   nothing about the other 24. The 40-per-family figure is still correct by construction,
   but the runtime check is weaker than its name suggests.
2. Description uniqueness is guaranteed by the id prefix, not by the semantic content.
   The catalog can (and does) contain identical family/variant/probe text under different
   ids. The independent parse found three exact cross-family duplicates:
   - variant `false vacuum with gravity` in **Bubble-nucleation multiverse** and **Vacuum decay**
   - probe `bubble-wall gravitational waves` in **Bubble-nucleation multiverse** and **Vacuum decay**
   - probe `Boltzmann-brain suppression` in **Eternal inflation** and **Anthropic measure**

   Near-duplicates also exist, e.g. `record redundancy in the environment` (Everett) vs
   `redundancy of records in the environment` (Decoherence), and
   `mirror sector on its own brane` (Mirror matter) vs `dark sector on its own brane`
   (Dark-sector copies).

## 3. The weights are declared heuristics (not science)

`catalog.rs:8-10` and `25-35`, `score.rs:1-11` and the CLI help state that:

- family `prior` values are **subjective plausibility weights** (hand-set, 0.20-0.60,
  with no stated derivation),
- `testability` and `cost_tier` are keyed **only on the probe channel** (5 values each),
- `info_gain` is keyed **only on the variant index** (linear decay 0.9 -> 0.2),
- the score is `prior * testability * (1 + info_gain) / cost_tier`, clamped to `[0, 1]`,
  and the triage thresholds are a display convention.

This review therefore treats all priors, testability, information-gain and cost numbers
as ordering heuristics only. They are not evidence for or against any hypothesis and are
not assessed as scientific claims. One structural observation is still worth recording:
because each factor depends on a single index, the ranking is essentially
`prior(family) x f(variant) x g(probe)`; it cannot distinguish two variants of the same
family beyond their position in the list.

## 4. Scientific assessment of the labels

**Overall verdict.** All 25 families are recognizable research directions with roots in
the literature, and none is pseudoscience in the strict sense. The distribution skews
toward the program's theme (7 multiverse + 5 extra-dimension families, plus a recurring
brane motif even inside quantum-foundations families), which is defensible for a
parallel-universe program. The two real quality problems are (a) several family pairs
that overlap or duplicate each other, and (b) a substantial minority of "probe" phrases
that are theoretical desiderata, measure problems or model inputs rather than
observables.

| # | Family | Domain | Recognizable? | Standing | Overlaps | Notes |
|---|--------|--------|---------------|----------|----------|-------|
| 0 | RS1 warped brane | extra dimensions | Yes | High | RS2 (shared root, distinct model) | Variant `Planck-scale extra dimension` fits ADD/RS2 better than RS1 |
| 1 | RS2 warped brane | extra dimensions | Yes | High | RS1 | Probe `4D Planck mass from the AdS volume` is a derivation, not an observable |
| 2 | DGP braneworld | extra dimensions | Yes | High | - | vDVZ tension is a theoretical problem, only indirectly observational |
| 3 | Ekpyrotic cyclic universe | early universe | Yes | High | Bouncing cosmology | `mirage cosmology` and `brane-gas mediation` are real brane/string-cosmology concepts |
| 4 | Everett many-worlds | quantum foundations | Yes | High (foundations) | Decoherence and quantum Darwinism (heavy) | `quantum suicide` is pop-science, not a research line |
| 5 | de Broglie-Bohm pilot wave | quantum foundations | Yes | Medium | - | Three variants graft brane jargon onto pilot-wave theory |
| 6 | GRW spontaneous collapse | quantum foundations | Yes | High (experimental program) | - | `objective collapse at brane collisions` is a brane graft |
| 7 | String landscape | multiverse | Yes | High | Eternal inflation, Anthropic measure (thematic) | 3 of 5 probes are theoretical structure, not observables |
| 8 | Eternal inflation | multiverse | Yes | High | String landscape, Anthropic measure | 4 of 5 probes are not observables |
| 9 | Bubble-nucleation multiverse | multiverse | Yes | High | Vacuum decay (exact string duplicates) | Same Coleman-De Luccia physics as Vacuum decay |
| 10 | Conformal cyclic cosmology | multiverse | Yes | Fringe (published, disputed) | - | Penrose proposal; the "circles"/"Hawking points" claims are contested. Not pseudoscience, but the weakest evidential standing here |
| 11 | Holographic multiverse | multiverse | Yes | Speculative | - | `holographic dark energy` is a different topic (phenomenological DE model) |
| 12 | Mirror matter | hidden sectors | Yes | High | Twin Higgs, Dark-sector copies | Classic dark-matter candidate |
| 13 | Twin Higgs | hidden sectors | Yes | High | Mirror matter, Dark-sector copies | `naturalness of the Higgs mass` is not an observable |
| 14 | Dark-sector copies | hidden sectors | Yes (category) | High | Mirror matter, Twin Higgs | The name overpromises "copies": several variants are generic dark sectors |
| 15 | Bouncing cosmology | early universe | Yes | High | Ekpyrotic cyclic universe | `ekpyrotic bounce` sits inside a family that is itself ekpyrotic-adjacent |
| 16 | No-boundary wavefunction | quantum cosmology | Yes | High | Superspace quantum cosmology | 4 of 5 probes are not observables |
| 17 | Superspace quantum cosmology | quantum cosmology | Yes | Medium | No-boundary wavefunction | Wheeler-DeWitt content appears in both families |
| 18 | Black-hole baby universes | multiverse | Yes | Speculative | Bubble nucleation (thematic) | Literature-backed (Smolin, Farhi-Guth-Guven), but highly speculative |
| 19 | Decoherence and quantum Darwinism | quantum foundations | Yes | High | Everett many-worlds (heavy) | Near-identical probes to Everett |
| 20 | Thick-brane stack | extra dimensions | Yes | Medium | Interacting braneworld (heavy) | Multi-brane gravity is real; the probe set is nearly the same as family 24 |
| 21 | Axion landscape | particle cosmology | Yes | High | - | Cleanest family: all 5 probes are observables |
| 22 | Vacuum decay | particle cosmology | Yes | High | Bubble-nucleation multiverse (exact duplicates) | Higgs metastability is a mainstream topic |
| 23 | Anthropic measure | multiverse | Yes (methodology) | High in the measure-problem literature | Eternal inflation, String landscape | A family of measures, not one physical theory; 4 of 5 probes are not observables |
| 24 | Interacting braneworld | extra dimensions | Partial | In-house flavored | Thick-brane stack (heavy) | Reads like the program's own two-brane model rather than a named framework; `joint two-brane energy` is not an observable |

No family is misnamed at the level of "points at something that is not a research
direction". The three weakest labels are `Interacting braneworld` (non-standard name,
overlaps family 20), `Dark-sector copies` (too specific a name for a generic category)
and `Superspace quantum cosmology` ("superspace" here is Wheeler's space of geometries,
easily confused with supersymmetry).

## 5. Flags

### 5.1 Family-level duplication / overlap

- **Everett many-worlds (4) vs Decoherence and quantum Darwinism (19).** Heavy overlap:
  Everett contains `branching from decoherence`, `decoherent histories formulation` and
  `quantum Darwinism of records`; family 19 is essentially decoherence + Darwinism.
  Their probes are near-identical (`record redundancy in the environment` vs
  `redundancy of records in the environment`). One of the two should be re-scoped.
- **Bubble-nucleation multiverse (9) vs Vacuum decay (22).** Exact duplicate strings:
  variant `false vacuum with gravity`, probe `bubble-wall gravitational waves`. Same
  underlying tunneling physics; only the framing (population vs metastability) differs.
- **Thick-brane stack (20) vs Interacting braneworld (24).** Nearly the same physics:
  `cross-brane tidal force` vs `two-brane tidal coupling`, `screened 5D transfer
  exp(-sqrt(k^2+m^2) z)` vs `leaked-field spectrum exp(-2 sqrt(k^2+m^2) z)`,
  `short-range gravity from the stack` vs `short-range force from the bulk zero mode`.
- **No-boundary wavefunction (16) vs Superspace quantum cosmology (17).** Both quantum
  cosmology; `Wheeler-DeWitt superspace` (16) and `Wheeler-DeWitt equation` (17) are the
  same machinery. The proposals differ (boundary condition vs general quantization), but
  the boundary is fuzzy.
- **Bouncing cosmology (15) vs Ekpyrotic cyclic universe (3).** `ekpyrotic bounce` and
  `bounce from a brane collision` duplicate the ekpyrotic family's own content.
- **Boltzmann-brain suppression** is the same probe in Eternal inflation (8) and
  Anthropic measure (23) - measure-problem content, not an observable in either place.

### 5.2 Probe phrases that are not observables

Judged against the catalog's own stated intent (`catalog.rs:5-6`: probes ask what
signature a variant would leave in measurements). Of 125 probe slots, **35 are clearly
not observables** (theoretical virtues, measure problems, naturalness, derivations,
conceptual statements or model inputs) and about **15 more are borderline** (a mechanism
or a transfer function that is only indirectly accessible). Roughly 75 of 125 are clean
observables.

| Family | Probe (index) | Why flagged |
|--------|---------------|-------------|
| RS1 warped brane | `bulk fermion mass hierarchies across the brane` (3) | Model-building input, not a measurement |
| RS2 warped brane | `4D Planck mass from the AdS volume` (2) | Consistency relation / derivation |
| Ekpyrotic cyclic universe | `red tensor tilt with no trans-Planckian modes` (0) | Second half is a theoretical virtue; only the tilt is observable |
| de Broglie-Bohm | `instantaneous brane-position influence` (3) | Unobservable by no-signalling construction, and brane-grafted |
| String landscape | `discretuum of vacuum energies` (0), `tunneling suppression between vacua` (1), `distribution of cosmological constants` (2) | Theoretical structure / statistical measure |
| Eternal inflation | `fractal bubble geometry` (0), `globally infinite volume measure problem` (1), `Boltzmann-brain suppression` (2), `distribution of graceful exit` (4) | Global geometry and measure problems |
| Bubble-nucleation multiverse | `distribution of vacua after tunneling` (3) | Statistical distribution, not a signature |
| Conformal cyclic cosmology | `no trans-Planckian problem` (2), `entropy budget across aeons` (4) | Theoretical virtue / bookkeeping |
| Holographic multiverse | `boundary entropy accounting` (0), `non-locality of bulk observables` (2), `CFT operator spectrum of the multiverse` (3), `Page curve in a closed universe` (4) | Theoretical consistency statements |
| Twin Higgs | `naturalness of the Higgs mass` (1) | Fine-tuning is not a measurement |
| No-boundary wavefunction | `initial condition for inflation` (1), `probability distribution of vacuum energy` (2), `no past boundary in the CMB` (3), `minisuperspace wavefunction` (4) | The wavefunction and its measure are not directly observable |
| Superspace quantum cosmology | `avoidance of the Big Bang singularity` (0), `inflation from quantum cosmology` (1), `sharp predictions in minisuperspace` (2), `wavefunction interference in superspace` (4) | Theoretical outcomes; `sharp predictions` is also vague |
| Black-hole baby universes | `coupling-constant distribution` (1) | Not directly observable |
| Decoherence and quantum Darwinism | `apparent collapse without collapse` (2), `classicalization of brane positions` (4) | Conceptual statement / brane graft |
| Anthropic measure | `probability of the CMB temperature` (1), `coupling-constant distributions` (2), `Boltzmann-brain suppression` (3), `typicality of our Hubble volume` (4) | Measure statements; `probability of the CMB temperature` is additionally vague |
| Interacting braneworld | `joint two-brane energy` (2) | Bookkeeping quantity |

Borderline (indirect readout, defensible but not a direct observable): `warped-to-4D
transfer suppressed as exp(-k z)` (RS1), `van Dam-Veltman-Zakharov tension` (DGP),
`adiabatic perturbations from a contracting phase` (Ekpyrotic), `branch weights from
environment entanglement` (Everett), `subquantum relaxation to the Born rule` (Bohm),
`decoherence beyond quantum mechanics` and `mass-density collapse in the CMB` (GRW),
`holographic entanglement spectrum` (Holographic multiverse), `tensor perturbations
through the bounce` and `pre-Big-Bang black-hole remnants` (Bouncing), `anisotropy
suppression` (Superspace), `screened 5D transfer` and `bulk scalar profile on the brane`
(Thick-brane stack), `metastability of the current vacuum` (Vacuum decay), `prediction
for the dark-energy density` (Anthropic measure), `leaked-field spectrum` and `blind
tidal-tensor reconstruction` (Interacting braneworld).

### 5.3 Variants that are incoherent with their family

- **de Broglie-Bohm:** `Bohmian trajectories in a brane gas`, `Bohmian field theory in
  the bulk`, `contextuality of brane positions` - brane jargon with no intrinsic place
  in pilot-wave theory; they read as cross-products of the program's brane theme rather
  than research lines.
- **Everett many-worlds:** `quantum suicide thought experiment` - a philosophical
  thought experiment, not a model refinement.
- **RS1 warped brane:** `Planck-scale extra dimension` - RS1 is the two-brane hierarchy
  model with a warped dimension; a Planck-scale flat extra dimension belongs to ADD or
  RS2.
- **Holographic multiverse:** `holographic dark energy` - a phenomenological
  dark-energy model, not a multiverse variant.
- **Decoherence and quantum Darwinism:** `pointer states in a brane gas` - brane graft.
- **GRW spontaneous collapse:** `objective collapse at brane collisions` - brane graft
  (gravitationally induced collapse is legitimate; brane collisions are speculative).
- **Interacting braneworld:** `blind tidal-tensor reconstruction` is phrased as an
  analysis method rather than a physical signature (`blind` in particular).

## 6. Recommended label improvements (short list)

1. Rename family 14 `Dark-sector copies` -> `Dark sectors` (or `Hidden-sector dark
   matter`); most variants are not copies.
2. Rename family 24 `Interacting braneworld` -> `Coupled multi-brane gravity` (or mark
   it explicitly as the program's home model), and deduplicate it against `Thick-brane
   stack`.
3. Re-scope family 4: keep Everett-specific content (Born rule, branching, self-locating
   uncertainty) and move `decoherent histories`, `quantum Darwinism` and `branching from
   decoherence` into family 19; replace `quantum suicide` with e.g. `self-locating
   uncertainty in branching`.
4. Split families 9 and 22 by framing: 9 = cosmology of the post-tunneling multiverse,
   22 = metastability of our vacuum. Replace the exact duplicate strings
   (`false vacuum with gravity`, `bubble-wall gravitational waves`) and give Eternal
   inflation and Anthropic measure distinct Boltzmann-brain probes.
5. Replace the brane-grafted variants in families 5, 6, 19 and 17 with native ones
   (e.g. `relaxation to quantum equilibrium`, `collapse-noise spectrum`, `spectator
   records in cryogenic environments`).
6. Fix `Planck-scale extra dimension` in RS1 -> `TeV-scale warped dimension` (or
   `hierarchy from the warp factor`).
7. Where a probe is a theoretical target rather than a signature, either replace it with
   an observable or rename the field from `prediction` to `theoretical target`, e.g.
   No-boundary `no past boundary in the CMB` -> `low-l power suppression at the horizon
   scale`; Anthropic `typicality of our Hubble volume` -> `predicted distribution of the
   dark-energy density at observer scales`; Eternal inflation `globally infinite volume
   measure problem` -> `CMB bubble-collision statistics`.
8. Keep Conformal cyclic cosmology but annotate it as fringe, with its circle/Hawking-point
   probes marked as claimed-and-disputed rather than established.
9. If `per_family` is meant as a runtime invariant, make `audit()` count per family
   instead of only family 0 (code change, not part of this review).

## Remediation after this review

- **Item 9 fixed**: `CatalogStats::per_family` is now
  `[usize; FAMILY_COUNT]` and all 25 families report 40.
- Description uniqueness is now checked on the id-free
  `Theory::semantic_description`, so the embedded id cannot satisfy it
  trivially.
- RS1 variant 0 was renamed from `Planck-scale extra dimension` to
  `TeV-scale warped dimension`.
- The remaining label and observability suggestions are acknowledged as open
  limitations in `THEORY-CATALOG.md`; they were not silently applied.
