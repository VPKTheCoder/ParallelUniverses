"""Gate 5 figure: blind recovery of the external tidal amplitude.

Reads only ``out/gate5/report.json``.  The figure is illustrative of the
pre-registered protocol; it is not a detection and does not identify the
origin of the tidal field.

Panels:
  (a) recovered vs true in-plane tidal amplitude, with the 1:1 line, the null
      threshold A_thr, and the pre-registered detection sets;
  (b) per-case recovery ratio vs coupling, with medians and the pre-registered
      bias bands;
  (c) fraction of the measured residual left after the linear tidal fit, a
      model-adequacy diagnostic (strong coupling is exploratory).
"""
from __future__ import annotations

import json

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main():
    with open("out/gate5/report.json") as f:
        rep = json.load(f)
    cases = rep["cases"]
    a_thr = rep["a_thr"]

    gammas = sorted({r["gamma"] for r in cases})
    cmap = plt.get_cmap("viridis")
    colors = {g: cmap(i / max(len(gammas) - 1, 1))
              for i, g in enumerate(gammas)}

    fig, ax = plt.subplots(1, 3, figsize=(15.0, 4.6))

    # (a) recovered vs true ------------------------------------------------
    for g in gammas:
        rs = [r for r in cases if abs(r["gamma"] - g) < 1e-9]
        ax[0].scatter([r["A_true"] for r in rs], [r["A_rec"] for r in rs],
                      s=18, color=colors[g], label=f"$\\gamma={g:g}$",
                      alpha=0.85, edgecolors="none")
    lo = 0.0
    hi = max(max(r["A_true"] for r in cases),
             max(r["A_rec"] for r in cases)) * 1.05
    ax[0].plot([lo, hi], [lo, hi], "--", color="#4a5568", lw=1.0,
               label="1:1")
    ax[0].axhline(a_thr, color="#c0262d", lw=1.0, ls=":",
                  label=f"$A_{{\\rm thr}}$={a_thr:.2e}")
    ax[0].set_xlim(lo, hi)
    ax[0].set_ylim(lo, hi)
    ax[0].set_xlabel(r"true $A=\Vert T_{2\times2}\Vert_F$")
    ax[0].set_ylabel(r"recovered $A_{\rm rec}$")
    ax[0].set_title("(a) blind recovery, 48 cases")
    ax[0].legend(frameon=False, fontsize=7, loc="upper left")
    ax[0].grid(alpha=0.25, lw=0.5)

    # (b) ratio vs coupling ------------------------------------------------
    positive = [r for r in cases if r["gamma"] > 0]
    for i, g in enumerate(gammas):
        if g == 0:
            continue
        rs = [r for r in positive if abs(r["gamma"] - g) < 1e-9]
        x = np.full(len(rs), i, float) + np.linspace(-0.08, 0.08, len(rs))
        ax[1].scatter(x, [r["ratio"] for r in rs], s=18, color=colors[g],
                      alpha=0.85, edgecolors="none")
        if rs:
            med = float(np.median([r["ratio"] for r in rs]))
            ax[1].plot([i - 0.18, i + 0.18], [med, med], color="black",
                       lw=1.4)
    ax[1].axhline(1.0, color="#4a5568", lw=0.8, ls="--")
    ax[1].axhspan(0.85, 1.15, color="#4a5568", alpha=0.10, lw=0)
    ax[1].set_xticks(range(len(gammas)))
    ax[1].set_xticklabels([f"{g:g}" for g in gammas])
    ax[1].set_xlabel(r"$\gamma$")
    ax[1].set_ylabel(r"$A_{\rm rec}/A_{\rm true}$")
    ax[1].set_title("(b) recovery ratio; band = pre-registered $\\gamma=0.25$")
    ax[1].grid(alpha=0.25, lw=0.5)

    # (c) residual fraction after the linear fit ---------------------------
    for g in gammas:
        if g == 0:
            continue
        rs = [r for r in cases if abs(r["gamma"] - g) < 1e-9]
        frac = [r["rms_after_fit"] / r["rms_residual"] for r in rs
                if r["rms_residual"] > 0]
        x = np.full(len(frac), gammas.index(g), float)
        ax[2].scatter(x, frac, s=18, color=colors[g], alpha=0.85,
                      edgecolors="none")
    ax[2].set_yscale("log")
    ax[2].set_xticks(range(len(gammas)))
    ax[2].set_xticklabels([f"{g:g}" for g in gammas])
    ax[2].set_xlabel(r"$\gamma$")
    ax[2].set_ylabel(r"rms after fit / rms residual")
    ax[2].set_title("(c) linear-tidal model adequacy")
    ax[2].grid(alpha=0.25, lw=0.5, which="both")

    fig.suptitle("Gate 5: blind B-only tidal reconstruction in the two-brane "
                 "toy (illustrative, not a detection)", fontsize=10, y=1.02)
    fig.tight_layout()
    fig.savefig("out/gate5/recovery.png", dpi=160, bbox_inches="tight")
    print("wrote out/gate5/recovery.png")


if __name__ == "__main__":
    main()
