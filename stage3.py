"""Stage 3 - two universes coupled through the 5D bulk.

The two brane-universes of Stage 2 (independent seeds, no coupling) now see
each other through the screened bulk field of `bulk.BulkSolver`:

    each box's acceleration = internal Newtonian gravity
                            + the acceleration leaked from the PARTNER's
                              density through the extra dimension.

Both particle sets are integrated with one velocity-Verlet step and the
total energy including the cross term U_cross = 1/2 sum_cells rho * u is
monitored for conservation.  The coupling strength (coupling_strength, aka
the bulk gamma) is a free knob.

Diagnostics here
----------------
  * leakage spectrum  u(k) on the receiving brane (the bulk is a low-pass
    filter:  high-k modes die as exp(-sqrt(k_perp^2 + k_warp^2) * z_sep))
  * density cross-correlation A <-> B vs time (0 in the isolated control,
    grows once the two universes talk through the bulk)
  * total-energy conservation with U_cross included
  * a coupling-strength sweep: correlation rises monotonically with the
    transparency of the bulk.

Usage
-----
    python stage3.py                 # coupled run
    python stage3.py --coupling 0.0  # isolated control (same seeds)
    python stage3.py --sweep         # coupling-strength scan
    python stage3.py --sweep --steps 60 --grid 32
"""

from __future__ import annotations

import json
import math
import os

import numpy as np

import config
from config import (SimConfig, BulkConfig, outdir, build_argparser,
                    sim_from_args, bulk_from_args)
from pm import (PMBox, RunData, make_delta_from_pos, delta_rms_grid,
                lowk_amplitude, power_spectrum)
from bulk import BulkSolver
from dual import cross_correlation
from animate import build_movie

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------


def deposit_mass(box):
    """Mass-per-cell grid (n,n,n) from the box at its current positions."""
    idxs, ws = box._cic()
    return box._deposit(idxs, ws)


def leakage_rms(u):
    """RMS of a leaked potential grid (coupling-strength monitor)."""
    return float(np.sqrt(np.mean(np.asarray(u) ** 2)))


def fit_omega(mode_hist, t_hist):
    """Return (omega, t0, t1) on the seeded large-scale growth window."""
    mode = np.asarray(mode_hist)
    if len(mode) < 4 or mode[0] <= 0:
        return float("nan"), float("nan"), float("nan")
    rel = mode / mode[0]
    win = (rel >= 1.02) & (rel <= 2.0)
    if win.sum() < 3:
        return float("nan"), float("nan"), float("nan")
    sl, _ = np.polyfit(t_hist[win], np.log(mode[win] / mode[0]), 1)
    return float(sl), float(t_hist[win][0]), float(t_hist[win][-1])


# ---------------------------------------------------------------------------
# a single coupled run
# ---------------------------------------------------------------------------


def run_coupled(cfg: SimConfig, bcfg: BulkConfig,
                seed_b: int | None = None,
                out_base: str | None = None,
                n_steps: int | None = None,
                save_figs=True, tag: str = "run",
                animate_only: bool = False):
    """Evolve two universes coupled by the bulk; save outputs under out_base.

    Returns a dict of diagnostics (combined energy drift, correlation
    growth, leak spectrum, u_rms history, per-universe fit values).
    """
    seed_b = seed_b if seed_b is not None else cfg.seed + 1000
    if out_base is None:
        out_base = outdir("stage3", tag)
    os.makedirs(out_base, exist_ok=True)

    cfgA = config.replace(cfg, seed=cfg.seed)
    cfgB = config.replace(cfg, seed=seed_b)

    bulk = BulkSolver(cfgA.grid, cfgA.dx, bcfg.nz, bcfg.z_sep, bcfg.k_warp,
                      G=cfgA.G, gamma=bcfg.coupling_strength,
                      pad_efolds=bcfg.pad_efolds)
    A = PMBox(cfgA, cfgA.seed)
    B = PMBox(cfgB, cfgB.seed)
    A.a_external = B.a_external = None      # cross force handled by us
    L = cfgA.L
    n = cfg.grid
    dt = cfgA.dt
    n_steps = n_steps or cfgA.n_steps
    n_snap = max(2, cfgA.n_snap)
    snap_every = max(1, n_steps // n_snap)
    smooth = max(5, cfg.grid // 8)

    # current-time coupling state (rho, leaked potential, cross acceleration)
    cur = {}

    def evaluate():
        cur["rhoA"] = deposit_mass(A)
        cur["rhoB"] = deposit_mass(B)
        cur["u_AB"] = bulk.field(cur["rhoB"], src="B", dst="A")  # A sees B
        cur["u_BA"] = bulk.field(cur["rhoA"], src="A", dst="B")  # B sees A
        cur["a_crossA"] = A.gather_positions(bulk.accel_field(cur["u_AB"]))
        cur["a_crossB"] = B.gather_positions(bulk.accel_field(cur["u_BA"]))

    def full_accel(box, cross):
        """Internal PM force plus the leaked cross acceleration."""
        return box.compute_accel() + cross

    # ---- histories ----------------------------------------------------------
    t_hist = []
    KA_hist, KB_hist, PEA_hist, PEB_hist = [], [], [], []
    Uc_hist, Et_hist = [], []
    P_hist = []
    drmA, drmB, dsA, dsB, modeA, modeB = [], [], [], [], [], []
    corr_hist, u_rms_hist = [], []
    snapA, snapB = [], []

    t_cur = 0.0

    def record(final: bool = False):
        # Histories are sampled every step, so the final forced record must
        # not append a duplicate time point.  Snapshots are separate.
        duplicate = bool(t_hist) and abs(t_hist[-1] - t_cur) < 1e-15
        KA = 0.5 * A.m * float(np.sum(A.v ** 2))
        KB = 0.5 * B.m * float(np.sum(B.v ** 2))
        PEA = 0.5 * float(np.sum(A.rho * A.phi))
        PEB = 0.5 * float(np.sum(B.rho * B.phi))
        Uc = 0.5 * (float(np.sum(cur["rhoA"] * cur["u_AB"]))
                    + float(np.sum(cur["rhoB"] * cur["u_BA"])))
        if not duplicate:
            KA_hist.append(KA); KB_hist.append(KB)
            PEA_hist.append(PEA); PEB_hist.append(PEB)
            Uc_hist.append(Uc)
            Et_hist.append(KA + KB + PEA + PEB + Uc)
            P_hist.append(A.momentum() + B.momentum())
            t_hist.append(t_cur)
            drmA.append(delta_rms_grid(A)); drmB.append(delta_rms_grid(B))
            dsA.append(delta_rms_grid(A, smooth=smooth))
            dsB.append(delta_rms_grid(B, smooth=smooth))
            modeA.append(lowk_amplitude(A.delta, cfgA))
            modeB.append(lowk_amplitude(B.delta, cfgB))
            corr_hist.append(cross_correlation(
                make_delta_from_pos(A.x, cfgA), make_delta_from_pos(B.x, cfgB)))
            u_rms_hist.append(0.5 * (leakage_rms(cur["u_AB"])
                                     + leakage_rms(cur["u_BA"])))
        # Keep the initial snapshot and every snap_every-th step.  Also force
        # a final snapshot: the old modulo condition could stop one step
        # short (e.g. n_steps=100, snap_every=5 records t=95 as the last).
        if (final or len(t_hist) % snap_every == 0) and \
                (not snapA or abs(snapA[-1][0] - t_cur) > 1e-15):
            snapA.append((t_cur, A.x.copy(), A.v.copy()))
            snapB.append((t_cur, B.x.copy(), B.v.copy()))

    # ---- velocity-Verlet integration ---------------------------------------
    evaluate()
    A.a = full_accel(A, cur["a_crossA"])
    B.a = full_accel(B, cur["a_crossB"])
    record()

    for _ in range(n_steps):
        A.v += 0.5 * dt * A.a
        B.v += 0.5 * dt * B.a
        A.x = np.mod(A.x + dt * A.v, L)
        B.x = np.mod(B.x + dt * B.v, L)
        t_cur += dt
        evaluate()
        B.a = full_accel(B, cur["a_crossB"])
        A.a = full_accel(A, cur["a_crossA"])
        A.v += 0.5 * dt * A.a
        B.v += 0.5 * dt * B.a
        record()

    # Force the final state into the snapshot series even when n_steps is not
    # a multiple of snap_every.
    record(final=True)

    t_hist = np.asarray(t_hist)
    KA_hist = np.asarray(KA_hist); KB_hist = np.asarray(KB_hist)
    PEA_hist = np.asarray(PEA_hist); PEB_hist = np.asarray(PEB_hist)
    Uc_hist = np.asarray(Uc_hist); Et_hist = np.asarray(Et_hist)
    P_hist = np.asarray(P_hist)
    drmA = np.asarray(drmA); drmB = np.asarray(drmB)
    dsA = np.asarray(dsA); dsB = np.asarray(dsB)
    modeA = np.asarray(modeA); modeB = np.asarray(modeB)
    corr_hist = np.asarray(corr_hist)
    u_rms_hist = np.asarray(u_rms_hist)
    wA = fit_omega(modeA, t_hist)
    wB = fit_omega(modeB, t_hist)

    # ---- per-universe RunData (same format as stage1/2) ----------------------
    rdA = RunData(cfgA, snapA, t_hist, KA_hist, PEA_hist,
                  KA_hist + PEA_hist, drmA, dsA, modeA, wA[0], wA[1], wA[2])
    rdB = RunData(cfgB, snapB, t_hist, KB_hist, PEB_hist,
                  KB_hist + PEB_hist, drmB, dsB, modeB, wB[0], wB[1], wB[2])
    rdA.save(os.path.join(out_base, "runA"))
    rdB.save(os.path.join(out_base, "runB"))

    # ---- diagnostics ---------------------------------------------------------
    gamma = bcfg.coupling_strength
    E0 = float(Et_hist[0])
    # A relative drift must not divide by an initial total energy that can be
    # near zero by cancellation (KA+PEA+KB+PEB+Uc can pass through zero).  Use
    # the sum of the absolute initial energy components as a positive scale.
    E_scale = float(KA_hist[0] + KB_hist[0] + abs(PEA_hist[0])
                    + abs(PEB_hist[0]) + abs(Uc_hist[0]))
    if not np.isfinite(E_scale) or E_scale <= 0.0:
        E_scale = 1.0
    drift_tot = float(np.max(np.abs(Et_hist - E0)) / E_scale)
    drift_tot_E0 = float(np.max(np.abs(Et_hist / E0 - 1.0))) if E0 != 0 else float("inf")
    drA = float(np.max(np.abs((KA_hist + PEA_hist)
                              - (KA_hist[0] + PEA_hist[0]))) / E_scale)
    drB = float(np.max(np.abs((KB_hist + PEB_hist)
                              - (KB_hist[0] + PEB_hist[0]))) / E_scale)

    # Joint momentum: both the internal PM forces and the (reciprocal) bulk
    # forces are pairwise, so the total should be conserved to roundoff.
    P_scale = float(np.sum(np.abs(P_hist[0]))) + 1e-30
    momentum_drift = float(np.max(np.linalg.norm(P_hist - P_hist[0], axis=1))
                           / P_scale)

    kbins, Pu = power_spectrum(cur["u_BA"])     # leak spectrum on B's brane
    diag = {
        "coupling_strength": gamma,
        "seed_A": cfg.seed, "seed_B": seed_b,
        "n_steps": n_steps, "t_final": float(t_hist[-1]),
        "energy_scale": E_scale,
        "energy_initial_total": E0,
        "energy_drift_internal_A": drA,
        "energy_drift_internal_B": drB,
        "energy_drift_total_with_Ucross": drift_tot,
        # Legacy key, now documented as a cancellation-prone ratio; do not
        # use it for a conservation claim.
        "energy_drift_total_over_E0": drift_tot_E0,
        "momentum_drift_joint": momentum_drift,
        "U_cross_initial": float(Uc_hist[0]),
        "U_cross_final": float(Uc_hist[-1]),
        "U_cross_min": float(np.min(Uc_hist)),
        "cross_corr_initial": float(corr_hist[0]),
        "cross_corr_final": float(corr_hist[-1]),
        "cross_corr_peak": float(np.max(np.abs(corr_hist))),
        "u_rms_initial": float(u_rms_hist[0]),
        "u_rms_final": float(u_rms_hist[-1]),
        "u_rms_peak": float(np.max(u_rms_hist)),
        "omega_A": wA[0], "omega_B": wB[0],
        "final_drms_A": float(drmA[-1]), "final_drms_B": float(drmB[-1]),
    }
    with open(os.path.join(out_base, "coupled.json"), "w") as f:
        json.dump(diag, f, indent=2)
    np.savez(os.path.join(out_base, "coupling_history.npz"),
             t=t_hist, K=KA_hist + KB_hist, PE=PEA_hist + PEB_hist,
             U_cross=Uc_hist, E_total=Et_hist,
             corr=corr_hist, u_rms=u_rms_hist, kbins=kbins, Pu=Pu)

    # ---- figures -------------------------------------------------------------
    if save_figs:
        _plot_run(out_base, cfg, t_hist, KA_hist, KB_hist, PEA_hist, PEB_hist,
                  Uc_hist, Et_hist, drmA, drmB, corr_hist, u_rms_hist,
                  cur["u_BA"], snapA, snapB, bcfg, gamma)

    print(f"[stage3 {tag}] gamma={gamma}  steps={n_steps}  grid={n}")
    print(f"  total-energy drift incl. U_cross : {drift_tot:.2e}")
    print(f"  cross-correlation A-B density    : "
          f"{diag['cross_corr_initial']:+.4f} -> {diag['cross_corr_final']:+.4f}")
    print(f"  leak potential rms               : {diag['u_rms_final']:.3e}")
    if animate_only:
        build_movie(os.path.join(out_base, "runA"),
                    os.path.join(out_base, "runB"),
                    os.path.join(out_base, "movie.mp4"), fps=8,
                    title=f"Coupled universes A | B through the bulk "
                          f"(gamma={gamma})")
    return diag


# ---------------------------------------------------------------------------
# figures
# ---------------------------------------------------------------------------


def _plot_run(out_base, cfg, t_hist, KA, KB, PEA, PEB, Uc, Et,
              drmA, drmB, corr, u_rms, u_leak, snapA, snapB, bcfg, gamma):
    """Side-by-side projections, energy budget, correlation and leak filter."""
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.5))
    for ax, snap, title in zip(axes, (snapA[-1], snapB[-1], None), ("universe A", "universe B", None)):
        if snap is None:
            break
        _, xx, _ = snap
        h, _, _ = np.histogram2d(xx[:, 0], xx[:, 1], bins=160,
                                 range=[[0, cfg.L], [0, cfg.L]])
        ax.imshow(h.T, origin="lower", extent=[0, 1, 0, 1],
                  norm=mcolors.LogNorm(vmin=max(h.max() / 1000, 1), vmax=h.max()),
                  cmap="magma")
        ax.set_title(f"{title}  t={t_hist[-1]:.2f}")
    axes[2].imshow(np.mean(u_leak, axis=1).T, origin="lower",
                   extent=[0, 1, 0, 1], cmap="cividis")
    axes[2].set_title(f"leaked potential u on B's brane  (rms={np.sqrt(np.mean(u_leak**2)):.2e})")
    fig.suptitle(f"Stage 3: universes coupled through the bulk (gamma={gamma})")
    fig.tight_layout()
    fig.savefig(os.path.join(out_base, "side_by_side.png"), dpi=130)
    plt.close(fig)

    fig, axes = plt.subplots(2, 2, figsize=(12, 8))
    ax = axes[0, 0]
    E_tot = KA + KB + PEA + PEB + Uc
    E_scale = KA[0] + KB[0] + abs(PEA[0]) + abs(PEB[0]) + abs(Uc[0])
    rel = (E_tot - E_tot[0]) / E_scale
    ax.plot(t_hist, rel, label="total incl. U_cross")
    rel_iA = ((KA + PEA) - (KA[0] + PEA[0])) / E_scale
    rel_iB = ((KB + PEB) - (KB[0] + PEB[0])) / E_scale
    ax.plot(t_hist, rel_iA, "--", alpha=0.6, label="universe A (internal)")
    ax.plot(t_hist, rel_iB, ":", alpha=0.6, label="universe B (internal)")
    ax.set_title(f"energy drift: total max|dE|/E_scale = {np.max(np.abs(rel)):.2e}")
    ax.set_xlabel("t"); ax.axhline(0, color="k", lw=0.5); ax.legend(fontsize=8)

    ax = axes[0, 1]
    ax.plot(t_hist, corr, "o-")
    ax.axhline(0, color="k", lw=0.5)
    ax.set_title("density cross-correlation A vs B (0 = isolated)")
    ax.set_xlabel("t"); ax.set_ylabel("Pearson r")

    ax = axes[1, 0]
    ax.plot(t_hist, u_rms, ".-", color="tab:red", label="leak potential rms")
    ax.set_yscale("log")
    ax.set_title("leak signal strength on the receiving brane")
    ax.set_xlabel("t"); ax.legend(fontsize=8)
    ax2 = ax.twinx()
    ax2.plot(t_hist, drmA, alpha=0.5, label="drms A")
    ax2.plot(t_hist, drmB, alpha=0.5, ls="--", label="drms B")
    ax2.set_yscale("log"); ax2.set_ylabel("delta_rms")

    ax = axes[1, 1]
    k, Pu = power_spectrum(u_leak)
    ax.loglog(k, Pu, ".-", label="leaked potential P(k)")
    ax.set_xlabel("k [cycles/box]"); ax.set_ylabel("P_u(k)")
    ax.set_title("bulk low-pass filter: high-k leaked modes suppressed")
    kperp = 2 * math.pi * k / cfg.L
    att = np.exp(-np.sqrt(kperp ** 2 + bcfg.k_warp ** 2) * bcfg.z_sep)
    ax.loglog(k, att ** 2 * (Pu[0] / att[0] ** 2) if att[0] > 0 else k,
              "--", color="k", label=r"$e^{-2\sqrt{k_\perp^2+k_w^2}\,z}$ (norm.)")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(out_base, "coupling_diagnostics.png"), dpi=130)
    plt.close(fig)


# ---------------------------------------------------------------------------
# coupling-strength sweep
# ---------------------------------------------------------------------------


def sweep(cfg: SimConfig, bcfg: BulkConfig, values=(0.0, 0.5, 1.0, 2.0, 4.0),
          seed_b: int | None = None, n_steps: int | None = None,
          out_base: str | None = None, save_figs=True):
    """Run the same pair of universes at several coupling strengths."""
    if out_base is None:
        out_base = outdir("stage3", "sweep")
    os.makedirs(out_base, exist_ok=True)

    rows = []
    for c in values:
        bc = config.replace(bcfg, coupling_strength=c)
        rows.append(run_coupled(cfg, bc, seed_b=seed_b, n_steps=n_steps,
                                out_base=os.path.join(out_base, f"coupling_{c:g}"),
                                save_figs=save_figs, tag=f"coupling_{c:g}"))

    if save_figs:
        fig, ax1 = plt.subplots(figsize=(7, 5))
        cs = [r["coupling_strength"] for r in rows]
        ax1.plot(cs, [r["cross_corr_final"] for r in rows], "o-", color="tab:blue",
                 label="final cross-correlation A-B")
        ax1.set_xlabel("coupling strength gamma")
        ax1.set_ylabel("cross-correlation (final)")
        ax1.axhline(0, color="k", lw=0.5)
        ax2 = ax1.twinx()
        ax2.plot(cs, [r["u_rms_final"] for r in rows], "s--", color="tab:red",
                 label="leak potential rms")
        ax2.set_ylabel("leak u rms", color="tab:red")
        ax2.set_yscale("log")
        lines1, labels1 = ax1.get_legend_handles_labels()
        lines2, labels2 = ax2.get_legend_handles_labels()
        ax1.legend(lines1 + lines2, labels1 + labels2, loc="center left", fontsize=9)
        ax1.set_title("Stage 3: the bulk channel is a tuning knob")
        fig.tight_layout()
        fig.savefig(os.path.join(out_base, "sweep.png"), dpi=130)
        plt.close(fig)

    with open(os.path.join(out_base, "sweep.json"), "w") as f:
        json.dump(rows, f, indent=2)
    print("\n[sweep] coupling -> cross-correlation final / u_rms final:")
    for r in rows:
        print(f"   gamma={r['coupling_strength']:>5.2f}  "
              f"corr={r['cross_corr_final']:+.4f}  "
              f"u_rms={r['u_rms_final']:.3e}")
    return rows


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def main():
    p = build_argparser("Stage 3: two universes coupled by a 5D bulk")
    p.add_argument("--sweep", action="store_true", help="coupling scan")
    args = p.parse_args()
    cfg = sim_from_args(args)
    bcfg = bulk_from_args(args)
    if args.sweep:
        sweep(cfg, bcfg, seed_b=args.seed_b, n_steps=args.steps)
    else:
        run_coupled(cfg, bcfg, seed_b=args.seed_b, n_steps=args.steps,
                    animate_only=args.animate)


if __name__ == "__main__":
    main()
