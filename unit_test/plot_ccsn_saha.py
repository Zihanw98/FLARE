"""Check completed CCSN Saha snapshots and plot the outer stellar envelope.

Run against the log manifest, including while a simulation is running. The
selection is a fixed Eulerian region of the original star, not a mass tracer.
Only snapshots whose completed writes have been logged are used.
"""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from snapshot_io import snapshot_files


def read(path):
    metadata = {}
    with path.open() as stream:
        for line in stream:
            if not line.startswith("#"):
                names = line.strip().split(",")
                break
            key, value = line[1:].strip().split("=", 1)
            metadata[key] = value
        data = np.loadtxt(stream, delimiter=",", ndmin=2)
    if data.shape[1] != len(names) or not np.isfinite(data).all():
        raise ValueError(f"Invalid snapshot: {path}")
    data = data[data[:, names.index("is_ghost")] == 0]
    return metadata, {name: data[:, i] for i, name in enumerate(names)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--log", type=Path, required=True)
    parser.add_argument("--outer-fraction", type=float, default=0.8)
    args = parser.parse_args()
    if not 0 < args.outer_fraction < 1:
        parser.error("--outer-fraction must lie between zero and one")
    model = json.loads((args.output / "model.json").read_text())
    grid = np.genfromtxt(args.output / "initial_envelope.csv", delimiter=",", names=True)
    files = snapshot_files(args.output, "ccsn_mesa", args.log)
    species = {s["name"]: s for s in json.loads(
        (Path(__file__).resolve().parents[1] / "tables/species.json").read_text())["species"]}
    surface = model["surface_radius_code"]
    first_meta, first = read(files[0])
    mask = ((grid["is_atmosphere"] == 0) & (first["x"] >= args.outer_fraction * surface))
    if not mask.any():
        raise ValueError("No stellar cells in the requested outer region")
    columns = {v: k.removesuffix("_name") for k, v in first_meta.items()
               if k.startswith("comp_") and k.endswith("_name")}
    hcols = [columns[n] for n in ("H-", "HI", "HII") if n in columns]
    hi, hii = columns["HI"], columns["HII"]
    rho_unit = model["density_unit_g_cm3"]
    energy_unit = model["pressure_unit_dyn_cm2"]
    velocity_unit = model["velocity_unit_cm_s"]
    mu_atomic, kb, ev = 1.66053906892e-24, 1.380649e-16, 1.602176634e-12
    radiation_constant = 4 * 5.670374419e-5 / 29979245800.0
    history, profiles = [], []
    for path in files:
        meta, data = read(path)
        if not np.array_equal(data["x"], first["x"]):
            raise ValueError("This diagnostic requires the original fixed mesh")
        fractions = np.array([data[c] for c in columns.values()])
        sum_error = float(np.max(np.abs(fractions.sum(axis=0) - 1)))
        if fractions.min() < -1e-12 or sum_error >= 1e-6:
            raise ValueError(f"Invalid mass fractions: {path}")
        temp = data["temperature"] * float(meta["unit_temperature"])
        rho = data["rho"] * rho_unit
        if min(temp.min(), rho.min(), data["p"].min()) <= 0:
            raise ValueError(f"Nonpositive state: {path}")
        kinetic = 0.5 * rho * (data["vx"] * velocity_unit) ** 2
        total = data["total_energy"] * energy_unit
        internal = np.where(total - kinetic > 1e-3 * np.maximum(np.abs(total), kinetic),
                            total - kinetic, data["internal_energy"] * energy_unit)
        ion = sum(rho * data[c] / (species[name]["A"] * mu_atomic)
                  * species[name]["energy_eV"] * ev for name, c in columns.items())
        rad = radiation_constant * temp ** 4
        thermal = internal - ion - rad
        gas_pressure = rho / data["mean_molecular_weight"] * kb / mu_atomic * temp
        closure = np.max(np.abs(internal - (gas_pressure / (data["gamma"] - 1) + ion + rad))
                         / np.maximum(np.abs(internal), np.finfo(float).tiny))
        if thermal.min() < 0 or closure > 2e-6:
            raise ValueError(f"Negative thermal energy or inconsistent EoS: {path}")
        hydrogen = sum(data[c] for c in hcols)
        fhi = data[hi][mask] / hydrogen[mask]
        fhii = data[hii][mask] / hydrogen[mask]
        weights = data["rho"][mask] * grid["volume"][mask] * hydrogen[mask]
        record = {
            "step": int(meta["step"]),
            "time_s": float(meta["time"]) * float(meta["unit_time"]),
            "mean_HI_fraction_of_H": float(np.average(fhi, weights=weights)),
            "mean_HII_fraction_of_H": float(np.average(fhii, weights=weights)),
            "min_HII_fraction_of_H": float(fhii.min()),
            "max_HII_fraction_of_H": float(fhii.max()),
            "min_thermal_energy_erg_cm3": float(thermal.min()),
            "max_relative_internal_energy_residual": float(closure),
            "max_composition_sum_error": sum_error,
            "total_mass_code": float(np.sum(data["rho"] * grid["volume"])),
        }
        history.append(record)
        profiles.append((fhi, fhii, temp[mask]))
    first_profile, last_profile = profiles[0], profiles[-1]
    times = np.array([h["time_s"] for h in history])
    summary = {
        "definition": "Fixed Eulerian stellar cells with r >= outer_fraction * initial surface radius; atmosphere excluded",
        "outer_fraction": args.outer_fraction,
        "stellar_cells_selected": int(mask.sum()),
        "fraction_denominator": "X(H-) + X(HI) + X(HII); reported means are weighted by hydrogen mass",
        "target_time_s": model["target_time_s"],
        "last_time_s": float(times[-1]),
        "target_reached": bool(times[-1] >= model["target_time_s"] * (1 - 1e-12)),
        "max_abs_delta_HI_fraction": float(np.max(np.abs(last_profile[0] - first_profile[0]))),
        "max_abs_delta_HII_fraction": float(np.max(np.abs(last_profile[1] - first_profile[1]))),
        "max_relative_mass_change": max(abs(h["total_mass_code"] / history[0]["total_mass_code"] - 1) for h in history),
        "history": history,
        "snapshots": [p.name for p in files],
    }
    dest = args.output / "diagnostics"
    dest.mkdir(exist_ok=True)
    (dest / "hydrogen_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    keys = list(history[0])
    np.savetxt(dest / "hydrogen_history.csv", [[h[k] for k in keys] for h in history],
               delimiter=",", header=",".join(keys), comments="")
    radius = first["x"][mask] / surface
    depth = (surface - first["x"][mask]) * model["length_unit_cm"]
    colors = ["#1268a8", "#e87524"]
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(2, 2, figsize=(12, 8), layout="constrained")
    for i, name in enumerate(("H I", "H II")):
        axes[0, 0].plot(radius, first_profile[i], "--", color=colors[i], alpha=0.65,
                        label=f"{name}, t = {times[0]:.4g} s")
        axes[0, 0].plot(radius, last_profile[i], color=colors[i],
                        label=f"{name}, t = {times[-1]:.4g} s")
        axes[0, 1].plot(depth, last_profile[i] - first_profile[i], color=colors[i], label=name)
        axes[1, 0].plot(times, [h[f"mean_{name.replace(' ', '')}_fraction_of_H"] for h in history],
                        "o-", ms=4, color=colors[i], label=name)
    axes[0, 0].set(yscale="log", ylabel="Fraction of all hydrogen", title="Outer-envelope ionization profile")
    axes[0, 0].legend(fontsize=8, loc="center left")
    axes[0, 1].set(ylabel="Final fraction minus initial fraction", title="Change near the stellar surface",
                   xlabel="Depth below initial surface [cm]", xscale="log", xlim=(depth.max(), depth.min()))
    axes[0, 1].ticklabel_format(axis="y", style="sci", scilimits=(0, 0))
    axes[0, 1].axhline(0, color="0.5", lw=0.6)
    axes[0, 1].legend()
    axes[1, 0].set(xlabel="Time after energy injection [s]", ylabel="Hydrogen-mass-weighted fraction",
                   yscale="log", title="Evolution in the selected outer region")
    axes[1, 0].legend()
    axes[1, 1].plot(radius, first_profile[2], "--", color="#666666", label="Initial")
    axes[1, 1].plot(radius, last_profile[2], color="#8e4ba2", label="Latest")
    axes[1, 1].set(ylabel="Temperature [K]", title="Temperature recovered from internal energy")
    axes[1, 1].legend()
    for ax in (axes[0, 0], axes[1, 1]):
        ax.set(xlabel=r"Radius / initial stellar radius", xlim=(args.outer_fraction, 1.0))
    for ax in axes.flat:
        ax.grid(alpha=0.2)
    fig.suptitle("CCSN MESA profile013 | Saha + Ionized_Radiative EoS\n"
                 f"{mask.sum()} stellar cells at r >= {args.outer_fraction:g} R*; atmosphere excluded; "
                 f"t = {times[-1]:.5g} / {model['target_time_s']:.5g} s", fontsize=13)
    fig.savefig(dest / "outer_hydrogen.png", dpi=180)
    fig.savefig(dest / "outer_hydrogen.pdf")
    plt.close(fig)
    print(json.dumps({k: v for k, v in summary.items() if k not in ("history", "snapshots")}, indent=2))
    print(f"Figure: {dest / 'outer_hydrogen.png'}")


if __name__ == "__main__":
    main()
