"""Merge the CCSN MESA profile with the existing CFL rule, retaining isotopes.

Density/pressure use volume weights; velocity and isotope fractions use rho*dV.
The EoS recovers temperature/energy from rho/P during initialization. This is
initial-condition remapping, not a checkpoint or a conservative energy restart.
"""
import argparse
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from merge_mesa_grid import merge_groups, prepare_profile, resample, shell_volumes
from plot_mesa_cfl import read_profile


def mass_weighted_fractions(profile, isotopes, weights, groups):
    fractions = np.array([profile[name] for name in isotopes]).T
    if not np.isfinite(fractions).all() or np.any(fractions < 0):
        raise ValueError("Invalid source isotope fractions")
    if np.max(np.abs(fractions.sum(axis=1) - 1)) >= 1e-6:
        raise ValueError("Active isotopes do not cover the source composition")
    return np.array([np.average(fractions[start:stop], axis=0,
                                weights=weights[start:stop]) for start, stop in groups])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("composition", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--min-dt", type=float, default=0.01)
    parser.add_argument("--reference", type=Path,
                        help="Optional existing merged diagnostic table to verify grouping")
    args = parser.parse_args()
    if args.output.exists():
        parser.error("Output already exists; use a fresh path")
    source = read_profile(args.source)
    data = prepare_profile(source)
    groups = merge_groups(data, args.min_dt)
    merged = resample(data, source["zone"], groups)
    isotopes = [line.split()[0] for line in args.composition.read_text().splitlines()
                if line.strip() and not line.lstrip().startswith("#")]
    if "h1" in isotopes and "prot" in source:
        isotopes.append("prot")
    if len(set(isotopes)) != len(isotopes):
        raise ValueError("Duplicate isotope entries")
    weights = data["rho_g_cm3"] * shell_volumes(data["r_inner_cm"], data["r_outer_cm"])
    fractions = mass_weighted_fractions(source, isotopes, weights, groups)
    starts = np.array([a for a, _ in groups])
    columns = {
        "zone": np.arange(1, len(groups) + 1), "mass": merged["M_Msun"],
        # Preserve retained outer faces exactly in the source logR representation.
        "logR": source["logR"][starts], "logT": np.log10(merged["T_K"]),
        "logRho": np.log10(merged["rho_g_cm3"]), "logP": np.log10(merged["P_dyn_cm2"]),
        "velocity": merged["v_cm_s"], "dr": merged["dr_cm"],
        "csound": np.array([np.max(source["csound"][a:b]) for a, b in groups]),
        **{name: fractions[:, k] for k, name in enumerate(isotopes)},
        "source_zone_first": merged["zone_first"], "source_zone_last": merged["zone_last"],
    }
    if args.reference:
        reference = np.genfromtxt(args.reference, names=True)
        if len(reference) != len(groups):
            raise ValueError("Grouping differs from the reference")
        for key in ("zone_first", "zone_last", "r_inner_cm", "r_outer_cm",
                    "rho_g_cm3", "P_dyn_cm2", "v_cm_s"):
            np.testing.assert_allclose(merged[key], reference[key], rtol=2e-14, atol=0)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("x") as stream:
        stream.write(f"1\nnum_zones\n{len(groups)}\n\n")
        stream.write(" ".join(str(k + 1) for k in range(len(columns))) + "\n")
        np.savetxt(stream, np.column_stack(list(columns.values())), fmt="%.17e",
                   header=" ".join(columns), comments="")
    # Validate the actual serialized profile, including geometry reconstructed by the reader.
    restored = read_profile(args.output)
    recovered = prepare_profile(restored)
    new_weights = recovered["rho_g_cm3"] * shell_volumes(
        recovered["r_inner_cm"], recovered["r_outer_cm"])
    before = np.array([np.dot(weights, source[name]) for name in isotopes])
    after = np.array([np.dot(new_weights, restored[name]) for name in isotopes])
    np.testing.assert_allclose(after, before, rtol=1e-10, atol=0)
    np.testing.assert_allclose(new_weights.sum(), weights.sum(), rtol=1e-10)
    momentum_error = abs(np.dot(new_weights, restored["velocity"])
                         - np.dot(weights, source["velocity"])) / np.dot(weights, np.abs(source["velocity"]))
    if momentum_error > 1e-10:
        raise ValueError("Radial momentum remapping failed")
    report = {
        "source": str(args.source.resolve()), "source_sha256": hashlib.sha256(args.source.read_bytes()).hexdigest(),
        "output_sha256": hashlib.sha256(args.output.read_bytes()).hexdigest(),
        "original_zones": len(weights), "merged_zones": len(groups),
        "minimum_diagnostic_dt_seconds_at_CFL1": args.min_dt,
        "same_grouping_as_reference": bool(args.reference), "isotope_columns": isotopes,
        "density_integrated_mass_relative_error": float(abs(new_weights.sum() / weights.sum() - 1)),
        "radial_momentum_error_relative_to_absolute_momentum": float(momentum_error),
        "isotope_mass_relative_errors": {name: float(abs(a / b - 1)) if b else 0.0
                                         for name, a, b in zip(isotopes, after, before)},
        "maximum_fraction_sum_error": float(np.max(np.abs(fractions.sum(axis=1) - 1))),
        "note": "rho/P volume averages; velocity/isotopes mass averages; no renormalization. EoS RhoP reinitializes thermal state; total/internal energy are not remapped.",
    }
    args.output.with_suffix(".provenance.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
