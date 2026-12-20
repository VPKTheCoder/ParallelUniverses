# The 3D Visual Atlas

`pu viz --out viz` renders one 3D SVG for every surviving hypothesis, an
interactive rotatable viewer for each, a gallery, and a 3D map of the
hypothesis space. It is a software 3D pipeline in Rust: no GPU, no browser
engine, no dependencies.

## What is drawn

Each family has its own visual grammar, parameterized by variant index and
probe channel:

- parallel grids are branes or sector layers;
- wire spheres are bubbles, horizons or hidden sectors;
- trees are branch structure for the quantum-foundations families;
- surfaces are potentials, bounces or conformal time;
- the probe channel adds a distinct overlay: mode rings (gravitational),
  expansion arrows (cosmological), an interference trace (quantum), particle
  tracks (particle), or a detector ring (tabletop).

The drawings are **schematic illustrations**, not numerical simulations. They
are meant to make the shape of each hypothesis navigable, not to compute it.

## Curation: 82 entries retired

"Retired" means the entry has a documented defect, not that a framework is
proven false. The four grounds are:

| Grounds | Meaning | Examples |
|---|---|---|
| incoherent | undefined model or category error | quantum suicide as a research line; brane-grafted Bohm/collapse/decoherence variants |
| non-observable | nothing measurable could report it | instantaneous influence (no-signalling); joint two-brane energy (bookkeeping) |
| excluded | the specific model is excluded by data or a known pathology | exact mirror sector (BBN/N_eff); DGP self-accelerating branch (scalar ghost) |
| framework mismatch | the variant belongs to another framework | string gas cosmology or swampland constraints as "landscape vacua" |

918 hypotheses remain; the retirement rules and reasons are listed in the
gallery page. Merely speculative or merely hard-to-test entries are **not**
retired.

## Rendering

`pu-viz` implements:

1. a perspective camera auto-framed to each scene's bounding sphere;
2. projection to a 720x540 viewport;
3. depth sorting (painter's algorithm);
4. SVG output of polygons, lines and circles.

Every scene's primitive geometry is fingerprinted; the test suite asserts that
all 918 scenes are unique, that every SVG is well formed, that no coordinate is
non-finite, that each viewer's encoded primitive counts round-trip to its
scene, that retired ids have no file, and that two generations are
byte-identical.

## Interactive viewers

Every kept hypothesis also gets `view-NNNN.html`, a self-contained page with a
canvas renderer: drag to rotate, arrow keys to rotate, double-click to reset,
and an auto-rotate toggle that respects `prefers-reduced-motion`.

The Rust generator writes the scene as a compact text encoding
(`p`/`l`/`q` records of coordinates, colors and opacities) into the page; the
shared `assets/viewer.js` parses it, projects it with the same perspective
camera as the SVG renderer, depth-sorts the primitives, and draws them with
Canvas 2D. The viewer assets are written once, not duplicated per page.

## Gallery

`viz/index.html` includes:

- a 3D map of the hypothesis space (family anchors on a Fibonacci sphere,
  members offset by variant and probe);
- search and family/probe filters over all cards;
- a **frontier** sort: `info_gain x (1 - testability)`, i.e. the hardest but
  most informative corner, the opposite of the cheap-probe bias in the triage
  score.

The frontier sort is a navigation heuristic. It does **not** predict a
breakthrough; it only makes the underexplored corner visible.

## Cost

| Quantity | Value |
|---|---:|
| Static SVGs | 918 |
| Interactive viewers | 918 |
| Disk | 33.2 MB of SVGs + 17.8 MB of viewers (51 MB) |
| Generation (release) | 15.5 s |
| Peak heap | one scene at a time; no SVG or page is retained after writing |

The only O(N) buffer is the gallery markup. Each scene is built, rendered,
written and dropped.

## Commands

```sh
pu viz --out viz              # full atlas
pu viz --out viz --limit 5    # smoke test
cargo test -p pu-viz          # invariants and determinism
```

## Browser verification

`view-0000.html` and `view-0280.html` were opened in the in-app browser:

- no console errors from the site (only the harness iframe warning);
- the canvas draws: 18,955 and 49,120 non-background pixels respectively,
  including 256 translucent quads in the landscape scene;
- arrow-key rotation changes the rendered image;
- the auto-rotate button toggles `aria-pressed` correctly.

These are smoke checks of the renderer, not measurements.

## Limits

- The colors and shapes are chosen for legibility, not measured from nature.
- The map's geometry is a navigation layout, not a claim that the hypothesis
  space has that metric.
- No visualization is evidence for any universe.
