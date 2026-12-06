"""Compare a completed FLARE Saha run with existing SNEC profile013 outputs.

This compares different physical setups, not a controlled solver benchmark.
Usage: python3 unit_test/compare_ccsn_saha_snec.py FLARE_RUN SNEC_DATA
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import sys

os.environ.setdefault("MPLCONFIGDIR", "/tmp/flare-polar-matplotlib")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from animate import read_snapshot, read_radial_grid
from animate_ccsn_polar import FIELDS, LABELS
from snapshot_io import snapshot_files


def read_xg_until(path, stop):
    times, frames, rows, current = [], [], [], None
    with path.open() as stream:
        for line in stream:
            if "Time =" in line:
                if rows:
                    times.append(current)
                    frames.append(np.array(rows))
                    if current >= stop:
                        break
                current = float(line.split("=", 1)[1])
                rows = []
            elif line.strip():
                rows.append([float(v.replace("D", "E")) for v in line.split()])
        else:
            if rows:
                times.append(current)
                frames.append(np.array(rows))
    result = np.array(frames)
    if not np.isfinite(result).all() or np.any(np.diff(times) <= 0):
        raise ValueError(f"Invalid or unordered SNEC output: {path}")
    return np.array(times), result


def load_snec(directory, stop):
    names = ("radius", "rho", "vel", "press", "temp", "H_2", "H_1")
    arrays = {name: read_xg_until(directory / f"{name}.xg", stop) for name in names}
    times, geometry = arrays["radius"]
    if times[-1] < stop:
        raise ValueError("SNEC output does not bracket the FLARE final time")
    for name, (t, a) in arrays.items():
        np.testing.assert_array_equal(t, times)
        np.testing.assert_array_equal(a[:, :, 0], geometry[:, :, 0])
    np.testing.assert_allclose(arrays["H_1"][1][:, :-1, 1] + arrays["H_2"][1][:, :-1, 1], 1, atol=1e-12)
    result = []
    for i, t in enumerate(times):
        r = geometry[i, :, 1]
        mass = geometry[i, :, 0]
        if np.any(np.diff(r) <= 0) or np.any(np.diff(mass) <= 0):
            raise ValueError("SNEC mass/radius grid is not increasing")
        # SNEC r and vel are on faces. Thermodynamic states are shell values;
        # the final passive point is not an active shell.
        v = arrays["vel"][1][i, :, 1]
        fields = np.array([arrays["rho"][1][i, :-1, 1], (v[:-1] + v[1:]) / 2,
                           arrays["press"][1][i, :-1, 1], arrays["temp"][1][i, :-1, 1],
                           arrays["H_2"][1][i, :-1, 1]])
        result.append(dict(t=float(t), r=r, m=mass, values=fields))
    return result


def interpolate_snec(frames, t):
    times = np.array([f["t"] for f in frames])
    j = int(np.searchsorted(times, t))
    if j == 0 or times[j] == t:
        return frames[j], [float(times[j])]
    a, b = frames[j - 1], frames[j]
    np.testing.assert_array_equal(a["m"], b["m"])
    weight = (t - a["t"]) / (b["t"] - a["t"])
    return dict(t=t, m=a["m"], r=(1 - weight) * a["r"] + weight * b["r"],
                values=(1 - weight) * a["values"] + weight * b["values"]), [a["t"], b["t"]]


def shock(frame):
    r = np.cbrt((frame["r"][:-1]**3 + frame["r"][1:]**3) / 2)
    v, p = frame["values"][1:3]
    drop = np.maximum(v[:-1] - v[1:], 0)
    mask = (v[:-1] > 1e7) & (p[:-1] > 1.1 * p[1:]) & (r[:-1] > frame["r"][0] * 1.06)
    if not mask.any():
        return None
    j = int(np.argmax(np.where(mask, drop, 0)))
    return {"radius_cm": float(frame["r"][j + 1]),
            "grid_bracket_cm": [float(r[j]), float(r[j + 1])],
            "enclosed_mass_g": float(frame["m"][j + 1])}


def volume_difference(a, b):
    left, right = max(a["r"][0], b["r"][0]), min(a["r"][-1], b["r"][-1])
    edges = np.unique(np.r_[left, right, a["r"], b["r"]])
    edges = edges[(edges >= left) & (edges <= right)]
    centers = (edges[:-1] + edges[1:]) / 2
    weight = np.diff(edges**3)  # 4*pi/3 cancels in each relative norm.
    aa = a["values"][:, np.searchsorted(a["r"], centers, side="right") - 1]
    bb = b["values"][:, np.searchsorted(b["r"], centers, side="right") - 1]
    return {FIELDS[k][0]: float(np.sum(np.abs(aa[k] - bb[k]) * weight) /
                                np.sum(np.abs(bb[k]) * weight)) for k in range(5)}


def sample_shell(frame, coordinate, target):
    """Return the containing shell, without interpolating across a shock."""
    edges = frame[coordinate]
    if not edges[0] <= target < edges[-1]:
        raise ValueError("Requested diagnostic point is outside the active shells")
    index = int(np.searchsorted(edges, target, side="right") - 1)
    return {"shell_index": index, "coordinate": coordinate, "target_cgs": target,
            "values_cgs": {field[0]: float(frame["values"][k, index])
                           for k, field in enumerate(FIELDS)}}


def main(root, snec):
    out = root / "snec_comparison"
    out.mkdir(exist_ok=True)
    state = json.loads((root / "progress.json").read_text())
    if state["status"] != "completed" or state.get("exit_code") != 0:
        raise ValueError("FLARE must have completed normally")
    model = json.loads((root / "output/model.json").read_text())
    solar_mass = model["mass_unit_g"]
    paths = snapshot_files(root / "output", "ccsn_mesa", root / "run.log")
    times = []
    for path in paths:
        with path.open() as stream:
            next(stream)
            times.append(float(next(stream).split("=")[1]) * model["time_unit_s"])
    times = np.array(times)
    reference = read_snapshot(paths[0], 0, cgs=True, fields=FIELDS)
    edges = read_radial_grid(root / "output/initial_envelope.csv", reference)
    volumes = 4 * np.pi / 3 * np.diff(edges**3)

    def flare_at(t):
        index = int(np.argmin(np.abs(times - t)))
        path = paths[index]
        s = read_snapshot(path, int(path.stem.rsplit("_", 1)[1]), cgs=True, fields=FIELDS)
        np.testing.assert_array_equal(s.x, reference.x)
        mass = model["core_mass_code"] * solar_mass + np.r_[0, np.cumsum(s.values[0, 0] * volumes)]
        return dict(t=s.time, r=edges, m=mass, values=s.values[:, 0], source=str(path))

    sf = load_snec(snec, times[-1])
    pairs = [(flare_at(s["t"]), s) for s in sf if 0 < s["t"] <= times[-1]]
    final = flare_at(times[-1])
    sfinal, bracket = interpolate_snec(sf, final["t"])
    reports = []
    for a, b in pairs + [(final, sfinal)]:
        sa, sb = shock(a), shock(b)
        reports.append({"flare_time_s": a["t"], "snec_time_s": b["t"],
                        "time_offset_s": a["t"] - b["t"], "flare_source": a["source"],
                        "snec_interpolated": b is sfinal, "flare_shock": sa, "snec_shock": sb,
                        "shock_radius_difference_percent": 100 * (sa["radius_cm"] / sb["radius_cm"] - 1) if sa and sb else None,
                        "flare_peak_velocity_km_s": float(a["values"][1].max() / 1e5),
                        "snec_peak_velocity_km_s": float(b["values"][1].max() / 1e5),
                        "outer_shell_samples": {
                            name: {"radius_1e14_cm": sample_shell(f, "r", 1e14),
                                   "mass_12_msun": sample_shell(f, "m", 12 * solar_mass)}
                            for name, f in (("flare", a), ("snec", b))},
                        "relative_volume_L1": volume_difference(a, b)})
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})

    def plot_pair(ax, a, b, k, mass=False):
        for f, label, color in [(a, "FLARE Saha", "#007d93"), (b, "SNEC Data_pA", "#d06521")]:
            coordinate = (f["m"][:-1] + f["m"][1:]) / (2 * solar_mass) if mass else np.cbrt((f["r"][:-1]**3 + f["r"][1:]**3) / 2)
            ax.plot(coordinate, f["values"][k] / (1e5 if k == 1 else 1), color=color, lw=1.2, label=label)
        if k in (0, 2, 3): ax.set_yscale("log")
        if k == 4: ax.set_ylim(-0.02, 1.02)
        if mass:
            ax.set_xlim(model["core_mass_code"], min(a["m"][-1], b["m"][-1]) / solar_mass)
        else:
            ax.set_xscale("log")
            ax.set_xlim(max(a["r"][0], b["r"][0]), min(a["r"][-1], b["r"][-1]))
        ax.set_ylabel(LABELS[k])
        ax.grid(alpha=0.2)

    chosen = [pairs[i] for i in (0, 2, 4)]
    fig, axes = plt.subplots(5, 3, figsize=(16, 15), layout="constrained")
    for col, (a, b) in enumerate(chosen):
        axes[0, col].set_title(f"SNEC t = {b['t']:,.1f} s\nFLARE t = {a['t']:,.1f} s")
        for k in range(5): plot_pair(axes[k, col], a, b, k)
        axes[-1, col].set_xlabel("Radius [cm]")
        axes[0, col].legend(fontsize=9)
    fig.suptitle("Existing-run comparison | different mass cuts, bomb deposition and radiation physics", fontsize=15)
    fig.savefig(out / "matched_profiles.png", dpi=120)
    plt.close(fig)

    fig, axes = plt.subplots(5, 2, figsize=(13, 16), layout="constrained")
    for k in range(5):
        for col in range(2): plot_pair(axes[k, col], final, sfinal, k, mass=bool(col))
    axes[0, 0].set_title("Common radial domain")
    axes[0, 1].set_title("Common enclosed-mass domain")
    for ax in axes[0]: ax.legend(fontsize=9)
    axes[-1, 0].set_xlabel("Radius [cm]")
    axes[-1, 1].set_xlabel(r"Enclosed mass [$M_\odot$]")
    fig.suptitle(f"t = {final['t']:,.0f} s | FLARE vs existing SNEC Data_pA\n"
                 f"SNEC linearly interpolated in time at fixed mass: {bracket[0]:,.1f}--{bracket[-1]:,.1f} s\n"
                 "Different physical setups; interpolation can smear the shock", fontsize=12)
    fig.savefig(out / "final_profiles.png", dpi=120)
    plt.close(fig)
    report = {"flare_run": str(root), "snec_data": str(snec), "final_snec_time_bracket_s": bracket,
              "solar_mass_for_both_coordinates_g": solar_mass,
              "initial_outer_shell_samples": {
                  name: {"radius_1e14_cm": sample_shell(f, "r", 1e14),
                         "mass_12_msun": sample_shell(f, "m", 12 * solar_mass)}
                  for name, f in (("flare", flare_at(0)), ("snec", sf[0]))},
              "shock_definition": "largest outward compressive cell-centered velocity drop, with pressure decrease >10%; grid bracket is not a statistical uncertainty",
              "norm_definition": "integral |FLARE-SNEC| dV / integral |SNEC| dV on union shell faces in common radial domain; different-setup discrepancy, not numerical error",
              "setups_differ": {"mass_cut_msun": [model["core_mass_code"], 1.502],
                                "injected_bomb_energy_erg": [model["injection_energy_erg"], 1.879726927227803e51],
                                "bomb_mass_parameter_msun": [model["injection_mass_code"], 0.1],
                                "radiation_transport": [False, True], "radioactive_nickel": [False, True],
                                "composition_smoothing": [False, True]},
              "file_sha256": {str(p): hashlib.sha256(p.read_bytes()).hexdigest()
                              for p in (snec / "parameters", snec / "info.dat", root / "parameters.txt")},
              "comparisons": reports}
    (out / "comparison.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({"output": str(out), "comparisons": reports}, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("flare_run", type=Path)
    parser.add_argument("snec_data", type=Path)
    args = parser.parse_args()
    main(args.flare_run.resolve(), args.snec_data.resolve())
