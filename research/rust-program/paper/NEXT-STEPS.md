# Next Steps

Priorities: **P0** blocks the program's scientific value; **P1** deepens it;
**P2** is infrastructure and reach. Each item states a first action and a
success criterion, so progress is checkable rather than aspirational.

## P0 - what makes this real

### 1. Obtain a real dataset for `pu lab`

**Why:** the transfer test currently runs on synthetic data. It is a pipeline
until it meets a measurement.
**First action:** find a public or collaboratable dataset of k-resolved
short-range gravity residuals (force or potential ratio with uncertainties),
or a cross-brane tidal amplitude. Convert it to the `k, ratio, sigma` format.
**Success criterion:** a frozen pre-registration followed by an analysis of
real data, with the result reported whether or not it favours the model.
**Risk:** no suitable public Fourier-space data exists; then the alternative
is to design a tabletop/atom-interferometry analysis with a collaborator.
**Progress:** a verified data inventory is now in `paper/DATA-SOURCES.md`.
The Lee 2020 table has been ingested (`pu lab --experiment yukawa`), but it is
a Yukawa-amplitude table, not the Fourier-space transfer input, so this item
stays open.

### 2. Harden the blind protocol

**Why:** the commitment is now SHA-256, but there is no custody and no trusted
timestamp.
**First action:** have a third party hold the data until the plan is frozen,
and record a trusted timestamp of the SHA-256 commitment.
**Success criterion:** an independent party can verify that the plan hash
predates the data release, without trusting this repository's mtimes.
**Done:** the FNV-1a block fingerprint was replaced by a SHA-256 commitment
(`pu-lab::sha256`, FIPS 180-4 with constants derived from primes).

### 3. Human review of the paper

**Why:** `paper/PAPER.md` is an AI-produced draft, not a peer-reviewed paper.
**First action:** have a physicist read the claims against `README.md`,
`STATUS.md` and the measured logs, and correct anything overstated.
**Success criterion:** every number in the paper is reproducible from a
command in Section 8, and a human co-author owns the claims.
**Then:** choose a venue - an internal technical report, a Zenodo preprint,
or a methods/software journal. Do not submit without human review.

### 4. Apply the catalog review's factual corrections

**Why:** the independent review found overlapping families and probe phrases
that are not observables.
**First action:** classify every probe as observable, indirect, or
theoretical; rewrite the theoretical ones or relabel them.
**Success criterion:** an observable-class field in the catalog, with the
review's findings either fixed or explicitly declined. Ids stay stable.

## P1 - deepen the science

### 5. Add more pre-registered experiments

Candidate order (each needs a verified formula and a data schema before code):

1. **Mirror-neutron oscillation** `n -> n'`: two-state probability with a
   mixing angle and a mass splitting; real beam/storage data exist. The
   magnetic-field response must be modelled or explicitly excluded.
2. **Axion haloscope power**: expected power versus frequency for a given
   coupling, cavity, field and density, compared with measured noise.
3. **Collapse-model heating**: GRW/CSL spontaneous heating and radiation
   rates against cryogenic and interferometric bounds.

**Success criterion:** each experiment has a pre-registration, a permutation
null, injection recovery, and at least one real-data ingestion path.

### 6. Encode the viability assessment as metadata

**Why:** the five reviews live in conversation and prose, not in the program.
**First action:** add a `status` (established / constrained / interpretation /
speculative / fringe) per family with a source and a confidence note.
**Success criterion:** the site shows the status with its provenance, and no
status is presented as a measurement.

### 7. Integrate lab and atlas into the site

**First action:** link the lab report and the atlas from `site/`, and put the
family's scene thumbnails on its family page.
**Success criterion:** every cross-link resolves in the site's link test, and
the site remains self-contained.

### 8. Test and performance hardening

- Fuzz the CSV parser with arbitrary bytes.
- Property-test top-K against a full sort for random inputs.
- Exercise the queue under `loom` for lost wakeups and slot leaks.
- Validate generated HTML with an external validator in CI.
- Decide whether the 51.6 MB atlas should be compressed: a binary primitive
  encoding would cut the viewer data substantially.
- Add a streaming coordinator mode (external sort) for task counts far above
  1000; today only the result buffer is O(tasks), at 24 bytes per task.

**Success criterion:** the new checks fail on a deliberately introduced bug.

## P2 - reach and durability

### 9. Open-science packaging

Add a license, a `CITATION.cff`, a Zenodo DOI for the generated artifacts, and
a short "how to reproduce the paper" notebook-style walkthrough.

### 10. Accessibility and portability

Audit the site and viewers with a screen reader and keyboard-only
navigation; check colour contrast in the SVG scenes; test on Linux and macOS
(the current measurements are Windows-only).

### 11. Scale the catalog only if it earns it

Adding families means updating `FAMILY_COUNT`, the 1000-entry assertions, the
site tests and the atlas tests. Do it only when a new family is genuinely
distinct and has verified references; otherwise deepen an existing one.

## Sequencing

```text
P0.2 blind protocol ─┐
P0.1 real data ──────┼─> P0.3 paper review ─> P1.7 site integration
P0.4 catalog fixes ──┘                     └─> P2.9 open science
P1.5 more experiments ────────────────────────┘
```

## What would reshape or stop the program

- **No real data source:** the lab remains a methods contribution, not an
  empirical one. Say so and stop calling it a test of nature.
- **Full `m`-`z` degeneracy on real data:** report it as a no-go for that
  observable and switch to an independent one (orbital precession, tidal
  tensor, or a tabletop force measurement).
- **A viability judgment that fails independent reproduction:** remove it
  from the site rather than defend it.
- **A catalog family that cannot be made observable after the probe audit:**
  mark it theoretical and exclude it from empirical rankings.
