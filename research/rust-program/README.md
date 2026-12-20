# Rust Research Program: 1000 Parallel-Universe Hypotheses

A zero-dependency Rust workspace that catalogs 1000 distinct, scientifically
plausible multiverse hypotheses and coordinates investigating them with
bounded concurrency and a small memory footprint.

It lives inside the existing `Parallel Universes` research repository and
inherits its epistemics: **no simulation here can prove that parallel
universes exist**, priors are heuristics, and negative results are
first-class.

## What this is, precisely

- **1000 hypotheses** = 25 research families x 8 model variants x 5 probe
  channels. Each triple has a stable id and a unique description. See
  [`docs/THEORY-CATALOG.md`](docs/THEORY-CATALOG.md).
- **A coordinator** that admits research tasks, runs them on a small worker
  pool, and keeps the top-K results. See
  [`docs/COORDINATION.md`](docs/COORDINATION.md).
- **A memory discipline**: 20-byte theory records, 24-byte result records,
  fixed-capacity queues, streaming I/O, 256 KiB worker stacks. See
  [`docs/MEMORY.md`](docs/MEMORY.md).

## What this is not

- **Not 1000 LLM subagents.** This environment can run a handful of real
  subagents concurrently; three were launched for independent review of this
  workspace. The coordinator's "agents" are *logical research tasks*: 100 by
  default, 1000 with `--all`. That is the honest version of the request, and
  it is also the efficient one.
- **Not evidence for any multiverse model.** The score orders work; it does
  not measure truth. The catalog is a structured hypothesis space, not 1000
  independently invented frameworks.

## Quick start

```sh
cd research/rust-program
cargo test --workspace          # 80 tests
cargo build --release

./target/release/pu verify
./target/release/pu catalog --limit 5
./target/release/pu show 42
./target/release/pu rank --agents 100 --workers 4 --top 8
./target/release/pu simulate --all --out out/full.bin
./target/release/pu report out/full.bin --top 8
./target/release/pu site --out site
./target/release/pu lab
./target/release/pu viz --out viz
./target/release/pu memory --agents 1000
```

Default run on a laptop: 100 logical agents, 4 workers, 32 in flight,
8 KiB sink buffer. `--all` covers the full catalog.

## Measured on this machine

Full 1000-task run, release build, 4 workers, 32 slots:

```text
tasks=1000 completed=1000 peak_in_flight=32 workers=4 slots=32 top_k=10 wall=4.2882ms
checksum=0x70944fea15f9941f bytes_written=24000 path=out\full.bin
```

Peak heap during that workload, measured with a counting global allocator in
`crates/pu-coord/tests/memory_peak.rs`:

```text
measured peak heap during a 1000-task run: 33607 bytes
```

The analytic budget is 33,152 bytes for the same configuration; the 455-byte
difference is allocator and thread bookkeeping. Worker stacks are 256 KiB of
*virtual* address space each (Rust's default stack is 2 MiB), not heap.

Release binary: 280,064 bytes (273.5 KiB), stripped, LTO, `opt-level = "s"`.

## Relationship to the parent repository

This is a triage and coordination layer over the hypothesis space. It does
not replace the validated numerical suite (PM N-body, bulk solver, orbital
and blind-reconstruction gates) documented in the repository root, and it
makes no new physics claim. It follows the existing Rust policy in
`research/realism/rust`: zero-dependency Rust, and no port without a measured
reason. Nothing outside `research/rust-program/` is modified.

## The generated site

`pu site --out site` writes 28 static pages plus two assets into `site/`:
an overview, the full 1000-row catalog with client-side filtering, a method
page, and one page per family with its 40 hypotheses and its references. It is
generated from the same Rust catalog, so the site cannot drift from the
program's data; the links, anchors, per-family counts and byte-for-byte
determinism are checked by `pu-site`'s tests.

References were verified against the arXiv API, Crossref and OpenAlex on
2026-12-17 (exact titles, author lists and years read back from the metadata
services). The site carries 38 citations across the 25 families plus a
general reading entry. Web search itself was unavailable on this workspace
(payment required), so the APIs were used directly.

## A test you can actually run

`pu lab` is a pre-registered identifiability test of the parent model's
screened-5D transfer `T(k) = exp(-sqrt(k^2+m^2) z)`. It freezes a plan (with a
fingerprint of the exact data), fits `(m, z)`, runs a permutation test against
a flat null, profiles both parameters, and measures injection-recovery power.
It reads real measurements from a `k, ratio, sigma` CSV, so actual data can be
analyzed without code changes.

```text
best fit           m = 3.000850  z = 0.300756
permutation p      0.0020  (500 permutations)
Fisher             sigma_m = 0.0572  sigma_z = 0.0017  corr = -0.751  cond = 2647.8
injections (20):   z free width 0.0047   z fixed m width 0.0027
decision           screening signature detected (p < 0.01)
```

The included data are synthetic; no detection is claimed. Details, data
format and limitations: [`docs/LAB.md`](docs/LAB.md).

## The 3D visual atlas

`pu viz` renders one 3D SVG per surviving hypothesis with a software 3D
pipeline written in Rust (perspective camera, painter's algorithm, no GPU and
no dependencies). Every hypothesis also gets an interactive, rotatable viewer,
and the atlas includes a filterable gallery and a 3D map of the hypothesis
space ([`viz/map.svg`](viz/map.svg)).

- 918 hypotheses illustrated and explorable; 82 retired with documented
  reasons (undefined models, non-observables, excluded models, framework
  mismatches).
- 33.2 MB of static SVGs plus 17.8 MB of interactive viewers; 15.5 s to
  regenerate.
- Every scene's geometry is unique (tested), every SVG is well formed with
  finite coordinates, viewer encodings round-trip, and generation is
  byte-deterministic.
- The gallery's "frontier" sort orders by `info_gain x (1 - testability)`:
  the hardest but most informative corner, not a prediction of breakthroughs.

Details: [`docs/VISUALIZATION.md`](docs/VISUALIZATION.md).

## Layout

| Path | Contents |
|---|---|
| `crates/pu-core/` | Compact theory records, the 25-family catalog, scoring, top-K, memory budget |
| `crates/pu-coord/` | Bounded queue, admission slots, binary sink, the coordinator |
| `crates/pu-lab/` | Pre-registered screened-transfer test: fitting, profile likelihood, permutation null, injection recovery |
| `crates/pu-site/` | Static site generator (HTML, CSS, JS assets) and its consistency tests |
| `crates/pu-viz/` | Software 3D renderer, 25 family scene templates, curation rules, gallery generator |
| `crates/pu-cli/` | The `pu` binary (hand-written argument parsing, no dependencies) |
| `site/` | Generated site (`pu site --out site`), committed for browsing |
| `viz/` | Generated 3D atlas (`pu viz --out viz`): 918 SVGs, 918 interactive viewers, map and gallery |
| `paper/` | Formal paper draft (`PAPER.md`) and prioritized roadmap (`NEXT-STEPS.md`) |
| `docs/` | Catalog, coordination and memory notes plus independent subagent reviews |

## Reproducing the numbers

```sh
cargo test -p pu-coord --test memory_peak -- --nocapture   # peak heap
cargo test --workspace                                    # all invariants
cargo run --release -- simulate --all --out out/full.bin
cargo run --release -- report out/full.bin
```

Determinism: the result stream is sorted by theory id before writing, so the
checksum is identical across worker counts and admission limits (asserted in
`result_is_deterministic_across_concurrency`).
