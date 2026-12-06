"""Render a completed CCSN run as five synchronized polar maps and profiles.

Usage: python3 unit_test/animate_ccsn_polar.py RUN_DIRECTORY [--frames 360]
The polar radius is log10(r/r_inner); angles repeat the 1D spherical solution.
Only logged snapshots are used. Actual snapshot times are displayed, with no
interpolation in time. The existing CSV reader handles units and HII fractions.
"""
import argparse
import json
import os
from pathlib import Path
import sys

os.environ.setdefault("MPLCONFIGDIR", "/tmp/flare-polar-matplotlib")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.animation import FFMpegWriter
from matplotlib.colors import LogNorm, Normalize, TwoSlopeNorm
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from animate import check_grid, read_radial_grid, read_snapshot
from snapshot_io import snapshot_files


FIELDS = (("rho", "Density", "viridis"),
          ("vx", "Radial velocity", "RdBu_r"),
          ("p", "Pressure", "magma"),
          ("temperature", "Temperature", "inferno"),
          ("hplus_fraction", "H II fraction", "cividis"))
LABELS = (r"Density [g cm$^{-3}$]", r"Radial velocity [km s$^{-1}$]",
          r"Pressure [dyn cm$^{-2}$]", "Temperature [K]", r"$n_{\rm HII}/n_{\rm H,all}$")


def load_frames(root, count):
    state = json.loads((root / "progress.json").read_text())
    verification = json.loads((root / "verification.json").read_text())
    if state["status"] != "completed" or state.get("exit_code") != 0 or not verification["target_reached"]:
        raise ValueError("The simulation must complete and pass final verification before rendering")
    paths = snapshot_files(root / "output", "ccsn_mesa", root / "run.log")
    times = []
    for path in paths:
        metadata = {}
        with path.open() as stream:
            for line in stream:
                if not line.startswith("#"):
                    break
                key, value = line[1:].strip().split("=", 1)
                metadata[key] = value
        times.append(float(metadata["time"]) * float(metadata["unit_time"]))
    times = np.asarray(times)
    # Uniform physical-time sampling, nearest saved state, including both ends.
    targets = np.linspace(times[0], times[-1], count)
    indices = np.searchsorted(times, targets).clip(1, len(times) - 1)
    indices -= (targets - times[indices - 1] < times[indices] - targets)
    indices = np.unique(np.r_[0, indices, len(paths) - 1])
    snapshots = []
    for number, index in enumerate(indices):
        path = paths[index]
        step = int(path.stem.rsplit("_", 1)[1])
        snapshot = read_snapshot(path, step, cgs=True, fields=FIELDS)
        if snapshots:
            check_grid(snapshot, snapshots[0])
        snapshots.append(snapshot)
        if number % 60 == 0:
            print(f"Loading {number + 1}/{len(indices)}", flush=True)
    values = np.stack([s.values[:, 0, :] for s in snapshots])
    values[:, 1, :] /= 1e5  # cm/s -> km/s, retaining the sign.
    if np.any(values[:, (0, 2, 3), :] <= 0) or np.any((values[:, 4, :] < 0) | (values[:, 4, :] > 1)):
        raise ValueError("Nonpositive thermodynamics or HII fraction outside [0,1]")
    edges = read_radial_grid(root / "output/initial_envelope.csv", snapshots[0])
    return snapshots, values, edges, [str(paths[index]) for index in indices], len(paths)


def render(root, count, fps, preview):
    destination = root / "animations"
    destination.mkdir(exist_ok=True)
    snapshots, values, edges, sources, total_outputs = load_frames(root, count)
    radius = snapshots[0].x
    inner, outer = edges[0], edges[-1]
    extent = np.log10(outer / inner)
    model = json.loads((root / "output/model.json").read_text())
    surface = model["surface_radius_code"] * model["length_unit_cm"]
    # Sample piecewise-constant shells on a logarithmic radial display grid.
    # Profiles retain all original active cells; only map rasterization samples.
    map_edges = np.linspace(0, extent, 401)
    sample_radius = inner * 10**(0.5 * (map_edges[:-1] + map_edges[1:]))
    shell = np.searchsorted(edges, sample_radius, side="right") - 1
    if np.any((shell < 0) | (shell >= len(radius))):
        raise ValueError("Polar map samples fall outside active shells")
    angles = np.linspace(0, 2 * np.pi, 97)
    lo, hi = values.min(axis=(0, 2)), values.max(axis=(0, 2))
    norms = []
    for k in range(5):
        if k in (0, 2, 3):
            norms.append(LogNorm(10**np.floor(np.log10(lo[k])), 10**np.ceil(np.log10(hi[k]))))
        elif k == 1:
            norms.append(TwoSlopeNorm(vmin=min(float(lo[k]), -1), vcenter=0, vmax=max(float(hi[k]), 1)))
        else:
            norms.append(Normalize(0, 1))
    plt.rcParams.update({"font.size": 10, "axes.titlesize": 11, "axes.labelsize": 10,
                         "savefig.facecolor": "white", "axes.spines.top": False,
                         "axes.spines.right": False})
    fig = plt.figure(figsize=(13, 17), facecolor="white")
    grid = fig.add_gridspec(5, 3, width_ratios=(1.1, 0.045, 2.1),
                           left=0.07, right=0.975, bottom=0.075, top=0.87,
                           hspace=0.43, wspace=0.50)
    fig.text(0.5, 0.978, "CCSN MESA day 13 | Saha equilibrium", ha="center", fontsize=18, weight="bold")
    clock = fig.text(0.5, 0.952, "", ha="center", fontsize=13)
    fig.text(0.205, 0.923, "Polar maps | logarithmic radius", ha="center", weight="bold")
    fig.text(0.69, 0.923, "Radial profiles | logarithmic radius", ha="center", weight="bold")
    fig.text(0.5, 0.014,
             "1D spherical symmetry repeated in angle. Dashed: initial stellar surface. "
             "Gray profile: initial state.\n"
             "H II fraction = X(HII) / [X(H-) + X(HI) + X(HII)]. "
             "Fixed scales; nearest saved times, no time interpolation.",
             ha="center", fontsize=9, color="#444444")
    maps, lines = [], []
    tick_radii = 10.**np.arange(np.ceil(np.log10(inner)), np.floor(np.log10(outer)) + 1)
    theta = np.linspace(0, 2 * np.pi, 361)
    for k, (_, title, cmap) in enumerate(FIELDS):
        polar = fig.add_subplot(grid[k, 0], projection="polar")
        polar.grid(False)
        image = polar.pcolormesh(angles, map_edges, np.repeat(values[0, k, shell, None], 96, axis=1),
                                norm=norms[k], cmap=cmap, shading="flat", rasterized=True)
        polar.set_ylim(0, extent)
        polar.set_yticks(np.log10(tick_radii / inner),
                        [rf"$10^{{{int(np.log10(r))}}}$" for r in tick_radii], fontsize=7)
        polar.set_xticks(np.arange(4) * np.pi / 2, ["0°", "90°", "180°", "270°"], fontsize=8)
        polar.set_rlabel_position(30)
        polar.set_title(title, pad=13, weight="bold")
        polar.grid(color="#aaaaaa", alpha=0.5, linewidth=0.5)
        polar.plot(theta, np.full_like(theta, np.log10(surface / inner)),
                   "--", color="#44c8c0", lw=0.9)
        colorbar = fig.colorbar(image, cax=fig.add_subplot(grid[k, 1]))
        colorbar.ax.tick_params(labelsize=8)
        if k == 1:
            colorbar.set_ticks([norms[k].vmin, 0, norms[k].vmax])
        right = fig.add_subplot(grid[k, 2])
        right.plot(radius, values[0, k], color="#b5bec6", lw=0.9, alpha=0.85)
        line, = right.plot(radius, values[0, k], color="#007d93", lw=1.5)
        right.set_xscale("log")
        if k in (0, 2, 3):
            right.set_yscale("log")
            right.set_ylim(norms[k].vmin, norms[k].vmax)
        elif k == 4:
            right.set_ylim(-0.025, 1.025)
        else:
            pad = (hi[k] - lo[k]) * 0.07
            right.set_ylim(lo[k] - pad, hi[k] + pad)
            right.axhline(0, color="#999999", lw=0.6)
        right.set(xlim=(inner, outer), xlabel="Radius r [cm]", ylabel=LABELS[k])
        right.axvline(surface, color="#44aaa4", ls="--", lw=0.9)
        right.grid(alpha=0.2)
        maps.append(image)
        lines.append(line)

    def update(index):
        s = snapshots[index]
        clock.set_text(f"t = {s.time:,.1f} s  ({s.time / 86400:.3f} d)   |   "
                       f"step {s.step:,}   |   frame {index + 1}/{len(snapshots)}")
        for k, (image, line) in enumerate(zip(maps, lines)):
            image.set_array(np.repeat(values[index, k, shell, None], 96, axis=1))
            line.set_ydata(values[index, k])

    for index, name in ((0, "initial"), (len(snapshots) // 2, "middle"), (len(snapshots) - 1, "final")):
        update(index)
        fig.savefig(destination / f"ccsn_polar_{name}.png", dpi=100)
    if not preview:
        movie = destination / "ccsn_polar_profiles.mp4"
        writer = FFMpegWriter(fps=fps, codec="libx264",
                             extra_args=["-crf", "20", "-pix_fmt", "yuv420p", "-threads", "2", "-movflags", "+faststart"])
        with writer.saving(fig, str(movie), dpi=100):
            for index in range(len(snapshots)):
                update(index)
                writer.grab_frame()
                if index % 20 == 0 or index == len(snapshots) - 1:
                    print(f"Rendering {index + 1}/{len(snapshots)}", flush=True)
        print(f"Saved {movie}", flush=True)
    metadata = {"source_run": str(root), "total_saved_snapshots": total_outputs,
                "frames": len(snapshots), "fps": fps, "fields": [f[0] for f in FIELDS],
                "time_start_s": snapshots[0].time, "time_end_s": snapshots[-1].time,
                "radial_range_cm": [inner, outer], "polar_radius": "log10(r/r_inner)",
                "map_sampling": "400 radial bins x 96 angles; piecewise-constant original shells",
                "profile_sampling": "all active cells", "time_sampling": "nearest saved state to uniform physical times",
                "hii_definition": "X(HII)/(X(H-)+X(HI)+X(HII))",
                "limits": [{"field": FIELDS[k][0], "min": float(lo[k]), "max": float(hi[k])} for k in range(5)],
                "source_snapshots": sources,
                "frame_times_s": [s.time for s in snapshots], "frame_steps": [s.step for s in snapshots]}
    (destination / "animation_manifest.json").write_text(json.dumps(metadata, indent=2) + "\n")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("--frames", type=int, default=360)
    parser.add_argument("--fps", type=float, default=12)
    parser.add_argument("--preview", action="store_true", help="Render representative PNGs only")
    args = parser.parse_args()
    if args.frames < 2 or args.fps <= 0:
        parser.error("Require at least two frames and positive fps")
    render(args.run.resolve(), args.frames, args.fps, args.preview)
