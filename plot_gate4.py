"""Gate 4 figure: what is actually observable in the two-brane orbital model.

Three panels, all from `out/gate4/final.npz` (probe_gate4_final.py, exact
periodic screened-5D kernel, dt=1e-4):

  (a) B's internal relative orbit d_B = x_planet - x_star, isolated vs coupled.
      The coupled orbit is the gamma=1 run over 3.5 periods; the visible
      apsidal drift is the real -3.96 deg/orbit precession.
  (b) Early relative-orbit response, |dd| / gamma, for five couplings over
      the first 0.25 period.  The curves collapse onto one line: R^2 =
      0.99999998 against a slope through the origin.
  (c) Joint energy drift vs dt at gamma=1, with a dt^2 reference.

The figure is illustrative of this toy model.  It is not a detection and not
a claim about real parallel universes.
"""
from __future__ import annotations

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


DATA = "out/gate4/final.npz"


def main():
    d = np.load(DATA)
    t = d["t"]
    gammas = d["gammas"]
    strong = gammas[-1]

    fig, ax = plt.subplots(1, 3, figsize=(15.0, 4.6))

    # (a) relative orbit, isolated vs coupled ------------------------------
    di = d[f"d_i_g{strong:g}"]
    dc = d[f"d_c_g{strong:g}"]
    ax[0].plot(di[:, 0], di[:, 1], color="#4a5568", lw=1.0,
               label="isolated B")
    ax[0].plot(dc[:, 0], dc[:, 1], color="#c0262d", lw=1.3,
               label=f"coupled, $\\gamma={strong:g}$")
    ax[0].plot(di[0, 0], di[0, 1], "o", color="#4a5568", ms=4)
    ax[0].plot(dc[0, 0], dc[0, 1], "o", color="#c0262d", ms=4)
    ax[0].set_aspect("equal")
    ax[0].set_xlabel(r"$d_{B,x}$")
    ax[0].set_ylabel(r"$d_{B,y}$")
    ax[0].set_title(r"(a) B relative orbit, 3.5 periods")
    ax[0].legend(frameon=False, fontsize=8, loc="upper right")
    ax[0].grid(alpha=0.25, lw=0.5)

    # (b) early linear response --------------------------------------------
    P = 0.18466870959560008
    q = int(0.25 * P / (t[1] - t[0]))
    cmap = plt.get_cmap("viridis")
    for i, g in enumerate(gammas[1:]):
        dd = d[f"dd_g{g:g}"][:q]
        ax[1].plot(t[:q], dd[:, 0] / g, color=cmap(i / (len(gammas) - 2)),
                   lw=1.0, alpha=0.9)
    ax[1].set_xlabel("time")
    ax[1].set_ylabel(r"$\delta d_{B,x}\,/\,\gamma$")
    ax[1].set_title(r"(b) early response collapses: $R^2=0.99999998$")
    ax[1].grid(alpha=0.25, lw=0.5)

    # (c) energy dt^2 ------------------------------------------------------
    dts = d["energy_dt"]
    dEs = d["energy_dE"]
    ax[2].loglog(dts, dEs, "o-", color="#c0262d", lw=1.2, ms=5,
                 label="joint energy (with $U_{\\rm cross}$)")
    ref = dEs[0] * (dts / dts[0]) ** 2
    ax[2].loglog(dts, ref, "--", color="#4a5568", lw=1.0,
                 label=r"$\propto dt^2$")
    ax[2].set_xlabel("dt")
    ax[2].set_ylabel(r"$\max|E-E_0|/|E_0|$")
    ax[2].set_title(r"(c) $\gamma=1$ joint energy: ratios 4.00, 4.00")
    ax[2].invert_xaxis()
    ax[2].legend(frameon=False, fontsize=8)
    ax[2].grid(alpha=0.25, lw=0.5, which="both")

    fig.suptitle("Two-brane orbital toy: exact periodic screened-5D kernel "
                 "(illustrative, not a detection)", fontsize=10, y=1.02)
    fig.tight_layout()
    fig.savefig("out/gate4/overlay.png", dpi=160, bbox_inches="tight")
    print("wrote out/gate4/overlay.png")


if __name__ == "__main__":
    main()
