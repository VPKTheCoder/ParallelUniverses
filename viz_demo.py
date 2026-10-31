"""Viz: coupled vs isolated B-planet trajectories from demo_coupled.json."""

from __future__ import annotations

import json

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from nbody import periapsis_series, precession_per_orbit


def main() -> None:
    data = json.load(open("results/demo_coupled.json", encoding="utf-8"))
    n = len(data)
    fig, axes = plt.subplots(1, max(1, n), figsize=(6.5 * max(1, n), 5.2), dpi=130)
    if n == 1:
        axes = [axes]

    for ax, r in zip(axes, data):
        xB = np.asarray(r["xB"])[:, :, :2]      # (n_snap, nb, xy)
        xI = np.asarray(r["xB_iso"])[:, :, :2]
        t = np.asarray(r["t"])
        star = xB[:, 0]; pl = xB[:, 1]; pli = xI[:, 1]
        ser = periapsis_series(
            xB[:, 1, :], xB[:, 0, :], np.median(np.diff(t)))
        peri = ser["i"]

        ax.plot(pl[:, 0], pl[:, 1], "-", lw=1.1, color="#b0171f",
                label="coupled (bulk, $\\gamma$=%g)" % r["gamma"])
        ax.plot(pli[:, 0], pli[:, 1], "--", lw=1.1, color="#1f77b4",
                label="isolated (control)")
        ax.scatter(star[0, 0], star[0, 1], s=90, marker="*", color="k", zorder=5)
        ax.scatter(pl[peri, 0], pl[peri, 1], s=26, color="k",
                   marker="o", zorder=4, label="periastron")
        ax.set_aspect("equal")
        ax.set_title("$\\gamma$=%g: $\\Delta\\omega$=%.4f$^\\circ$/orbit\n"
                     "max dev = %.2e" % (r["gamma"],
                     r["delta_omega_deg_orbit"], r["max_dev"]))
        ax.set_xlabel("x"); ax.set_ylabel("y")
        ax.legend(fontsize=8, loc="upper left")
        ax.grid(alpha=0.2)

    fig.tight_layout()
    fig.savefig("results/coupled_vs_isolated.png")
    print("saved results/coupled_vs_isolated.png")


if __name__ == "__main__":
    main()