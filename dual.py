"""Stage 2 - two independent universes in parallel (the "isolated" control).

Runs the exact same Stage-1 solver twice (universes A and B) with different
random seeds and *no coupling*.  Outputs two independent evolution histories
under out/stage2/runA and out/stage2/runB.  These are the "isolated" control
cases used later: Stage 3 compares coupled-B against isolated-B (runB).

Validation performed here:
  * both universes evolve correctly and independently,
  * the two density fields are statistically uncorrelated
    (cross-correlation of the density-contrast grids ~ 0),
  * same code path: identical energy-conservation behaviour.

Usage:
    python dual.py --seed 101 --seed-b 202
"""

from __future__ import annotations

import json
import math
import os

import numpy as np

import config
from config import SimConfig, outdir
from pm import PMBox, evolve, make_delta_from_pos
from animate import build_movie

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors


def load_snapshot_grid(delta_fields, cfg: SimConfig):
    """Density-contrast grids for all snapshots of a run (float64, grid**3)."""
    from pm import make_delta_from_pos
    return [make_delta_from_pos(x, cfg) for (t, x, v) in delta_fields]


def cross_correlation(dA, dB):
    """Pearson correlation between two density-contrast grids."""
    a = dA.ravel().astype(np.float64)
    b = dB.ravel().astype(np.float64)
    a = a - a.mean()
    b = b - b.mean()
    denom = np.sqrt((a ** 2).sum() * (b ** 2).sum())
    return float((a * b).sum() / denom) if denom > 0 else 0.0


def run_dual(cfg: SimConfig, seed_b: int | None = None, out_base: str | None = None,
             animate_only: bool = False):
    """Run universes A and B (isolated), save histories, print independence."""
    if seed_b is None:
        seed_b = cfg.seed + 1000
    if out_base is None:
        out_base = outdir("stage2")

    cfgA = config.replace(cfg, seed=cfg.seed)
    cfgB = config.replace(cfg, seed=seed_b)

    print("evolving universe A (isolated) ...")
    boxA = PMBox(cfgA, cfgA.seed)
    rdA = evolve(boxA, cfgA)
    rdA.save(os.path.join(out_base, "runA"))

    print("evolving universe B (isolated) ...")
    boxB = PMBox(cfgB, cfgB.seed)
    rdB = evolve(boxB, cfgB)
    rdB.save(os.path.join(out_base, "runB"))

    # ---- independence diagnostics ------------------------------------------
    corrs = []
    for (tA, xA, vA), (tB, xB, vB) in zip(rdA.snapshots, rdB.snapshots):
        dA = make_delta_from_pos(xA, cfgA)
        dB = make_delta_from_pos(xB, cfgB)
        corrs.append(cross_correlation(dA, dB))

    n_snap = len(rdA.snapshots)
    t_mid = rdA.snapshots[n_snap // 2][0]

    fig, axes = plt.subplots(1, 3, figsize=(15, 4.5))
    for ax, (tt, xx, vv), title in zip(
            axes, [rdA.snapshots[-1], rdB.snapshots[-1], rdB.snapshots[-1]],
            ("universe A", "universe B", "B (initial)")):
        h, xe, ye = np.histogram2d(xx[:, 0], xx[:, 1], bins=160,
                                   range=[[0, cfg.L], [0, cfg.L]])
        ax.imshow(h.T, origin="lower", extent=[0, 1, 0, 1],
                  norm=mcolors.LogNorm(vmin=max(h.max() / 1000, 1), vmax=h.max()),
                  cmap="magma")
        ax.set_title(f"{title}  t={tt:.2f}")
    axes[0].set_title(f"universe A  t={rdA.snapshots[-1][0]:.2f}")
    axes[1].set_title(f"universe B  t={rdB.snapshots[-1][0]:.2f}")
    axes[2].set_title(f"universe B  t={rdB.snapshots[0][0]:.2f}")
    fig.suptitle("Stage 2: independent universes (isolated control)")
    fig.tight_layout()
    fig.savefig(os.path.join(out_base, "side_by_side.png"), dpi=130)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(6, 4))
    ax.plot([s[0] for s in rdA.snapshots], corrs, "o-")
    ax.axhline(0, color="k", lw=0.5)
    ax.set_xlabel("t")
    ax.set_ylabel("cross-correlation of density fields A vs B")
    ax.set_title("Independence check: expectation ~ 0")
    fig.tight_layout()
    fig.savefig(os.path.join(out_base, "independence.png"), dpi=130)
    plt.close(fig)

    diag = {
        "seed_A": cfg.seed, "seed_B": seed_b,
        "cross_corr_initial": float(corrs[0]),
        "cross_corr_final": float(corrs[-1]),
        "cross_corr_absmax": float(np.max(np.abs(corrs))),
        "energy_drift_A": float(np.max(np.abs(rdA.E / rdA.E[0] - 1))),
        "energy_drift_B": float(np.max(np.abs(rdB.E / rdB.E[0] - 1))),
    }
    with open(os.path.join(out_base, "dual.json"), "w") as f:
        json.dump(diag, f, indent=2)

    print("\nStage 2 done.")
    print(f"  cross-correlation A-B density: initial {diag['cross_corr_initial']:+.3f}, "
          f"final {diag['cross_corr_final']:+.3f}, "
          f"max|.| {diag['cross_corr_absmax']:.3f}")
    print(f"  energy drift A={diag['energy_drift_A']:.2e}  B={diag['energy_drift_B']:.2e}")
    if animate_only:
        build_movie(os.path.join(out_base, "runA"),
                    os.path.join(out_base, "runB"),
                    os.path.join(out_base, "movie.mp4"), fps=8,
                    title="Independent universes A | B (stage 2)")
    return diag


def main():
    p = config.build_argparser("Stage 2: two independent universes (control)")
    args = p.parse_args()
    cfg = config.sim_from_args(args)
    seed_b = args.seed_b if args.seed_b is not None else cfg.seed + 1000
    run_dual(cfg, seed_b, animate_only=args.animate)


if __name__ == "__main__":
    main()