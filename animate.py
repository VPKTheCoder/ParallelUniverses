"""Stage 4 (viewing) - render animations of saved runs.

Reads the snapshot files written by `RunData.save()` (out/*/run*/snap_*.npz)
and renders an MP4 of the density evolution.  With two run directories the
universes are shown side-by-side (stage-2 pair, stage-3 coupled pair).

Usage:
    python animate.py --runA out/stage3/run/runA --runB out/stage3/run/runB \\
                      -o out/stage3/movie.mp4 --fps 12
    python animate.py --runA out/stage1 -o out/stage1/movie.mp4
"""

from __future__ import annotations

import argparse
import glob
import os

import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from matplotlib.animation import FFMpegWriter, FuncAnimation


# ---------------------------------------------------------------------------
# snapshot I/O and pre-binning
# ---------------------------------------------------------------------------


def load_snapshots(run_dir: str) -> list:
    """[(t, x(N,3))] ordered by time, from a RunData.save() directory."""
    files = sorted(glob.glob(os.path.join(run_dir, "snap_*.npz")),
                   key=lambda p: int(os.path.basename(p)[5:-4]))
    return [(float(d["t"]), d["x"]) for d in (np.load(f) for f in files)]


def _project(x, bins: int):
    """2D density projection (histogram) of a particle set -> (bins,bins)."""
    h, _, _ = np.histogram2d(x[:, 0], x[:, 1], bins=bins, range=[[0, 1], [0, 1]])
    return h


def build_movie(runA_dir: str, runB_dir: str | None,
                out_path: str, fps: int = 12, title: str = "",
                bins: int = 192, max_frames: int | None = None,
                dpi: int = 110):
    """Render an MP4 of one or two runs' density evolution."""
    snapsA = load_snapshots(runA_dir)
    if len(snapsA) < 2:
        raise ValueError(f"need >= 2 snapshots in {runA_dir}")

    runB = None
    if runB_dir:
        runB = load_snapshots(runB_dir)
        n_ = min(len(snapsA), len(runB))
        snapsA, runB = snapsA[:n_], runB[:n_]
    if max_frames and len(snapsA) > max_frames:
        step = max(1, len(snapsA) // max_frames)
        snapsA = snapsA[::step][:max_frames]
        if runB is not None:
            runB = runB[::step][:max_frames]

    bins = max(16, bins // 2 * 2)
    HA = [_project(x, bins) for _, x in snapsA]
    HB = [_project(x, bins) for _, x in runB] if runB else None
    top = float(max(h.max() for h in HA))
    if HB:
        top = max(top, float(max(h.max() for h in HB)))
    vmin = max(top / 1000.0, 1.0)

    if HB is not None:
        fig, axes = plt.subplots(1, 2, figsize=(10, 5))
    else:
        fig, axes = plt.subplots(figsize=(5, 5))
        axes = [axes]
    ims = []
    for ax in axes:
        ax.set_xticks([]); ax.set_yticks([])
        ims.append(ax.imshow(np.zeros((bins, bins)), origin="lower", cmap="magma",
                             norm=mcolors.LogNorm(vmin=vmin, vmax=top)))
    tA = np.array([t for t, _ in snapsA])
    tB = np.array([t for t, _ in runB]) if runB else None
    tint = axes[-1].text(0.99, 0.99, "", transform=axes[-1].transAxes,
                         ha="right", va="top", color="w", fontsize=11)
    fig.suptitle(title, fontsize=12)

    step_write = max(1, len(HA) // 240)          # cap movie length
    n_frames = (len(HA) + step_write - 1) // step_write

    def draw(i):
        i = min(i * step_write, len(HA) - 1)
        label = f"t = {tA[i]:.2f}"
        ims[0].set_array(HA[i].T)
        if HB is not None:
            ims[1].set_array(HB[i].T)
            label += f"     B: {tB[i]:.2f}"
        tint.set_text(label)
        return ims + [tint]

    anim = FuncAnimation(fig, draw, frames=n_frames, interval=30)
    writer = FFMpegWriter(fps=fps, codec="libx264", bitrate=-1,
                          extra_args=["-pix_fmt", "yuv420p",
                                      "-crf", "19",
                                      "-movflags", "+faststart"])
    anim.save(out_path, writer=writer, dpi=dpi)
    plt.close(fig)
    print(f"movie written: {out_path}  ({n_frames} frames, {fps} fps)")


def main():
    p = argparse.ArgumentParser(description="Render animation of saved runs")
    p.add_argument("--runA", required=True, help="run directory (snap_*.npz)")
    p.add_argument("--runB", default=None, help="optional second run directory")
    p.add_argument("-o", "--out", default="movie.mp4")
    p.add_argument("--fps", type=float, default=12)
    p.add_argument("--title", default="")
    p.add_argument("--bins", type=int, default=256)
    p.add_argument("--max-frames", type=int, default=None)
    args = p.parse_args()
    build_movie(args.runA, args.runB, args.out, fps=args.fps, title=args.title,
                bins=args.bins, max_frames=args.max_frames)


if __name__ == "__main__":
    main()
