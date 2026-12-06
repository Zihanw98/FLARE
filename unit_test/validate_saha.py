#!/usr/bin/env python3
"""Compile the standalone Saha tests and compare with a 100-digit Decimal oracle.

Run from the repository root: python3 unit_test/validate_saha.py
Only Python's standard library and the project's C++ compiler are required.
"""
from __future__ import annotations

import argparse
import csv
from decimal import Decimal as D, localcontext
import json
from pathlib import Path
import shlex
import subprocess

ROOT = Path(__file__).resolve().parents[1]


def reference(row, species, constants):
    """Use direct, neutral-anchored populations at 100 digits, not log weights."""
    rho, temperature = D(row["rho"]), D(row["T"])
    nb = rho / constants["m_u"]
    kt = constants["k_B"] * temperature
    prefactor = 2 * (2 * constants["pi"] * constants["m_e"] * kt
                     / constants["h"] ** 2) ** D("1.5")
    groups = {}
    for i, sp in enumerate(species):
        groups.setdefault((sp["Z"], sp["A"]), []).append(i)
    data = []
    upper = D(0)
    for (_, mass), indices in groups.items():
        indices.sort(key=lambda i: species[i]["charge"])
        abundance = sum(D(row[f"initial_rho_{i}"]) for i in indices) / rho / mass
        if not abundance:
            continue
        neutral = next(j for j, i in enumerate(indices) if species[i]["charge"] == 0)
        factors = []
        for i, j in zip(indices, indices[1:]):
            lower, higher = species[i], species[j]
            chi = (higher["energy_eV"] - lower["energy_eV"]) * constants["eV"]
            factors.append(prefactor * higher["ground_weight"] / lower["ground_weight"]
                           * (-chi / kt).exp() / nb)
        data.append((abundance, indices, neutral, factors))
        upper += abundance * species[indices[-1]]["charge"]

    # For pure HI/HII there is an independent quadratic solution.
    if len(species) == 2:
        s = data[0][3][0]
        return 2 * s / (s + (s * s + 4 * s).sqrt())

    def charge_residual(y):
        positive, negative = D(0), D(0)
        for abundance, indices, neutral, factors in data:
            weights = [D(0)] * len(indices)
            weights[neutral] = D(1)
            for j in range(neutral, len(indices) - 1):
                weights[j + 1] = weights[j] * factors[j] / y
            for j in range(neutral - 1, -1, -1):
                weights[j] = weights[j + 1] * y / factors[j]
            total = sum(weights)
            for weight, i in zip(weights, indices):
                charge = abundance * species[i]["charge"] * weight / total
                if charge > 0:
                    positive += charge
                else:
                    negative -= charge
        return positive - negative - y

    low, high = D("1e-400"), upper
    assert charge_residual(low) > 0
    assert charge_residual(high) <= 0
    for _ in range(160):
        mid = (low * high).sqrt()
        if charge_residual(mid) > 0:
            low = mid
        else:
            high = mid
    return (low * high).sqrt()


def validate(directory):
    with (directory / "species.csv").open() as source:
        species = [{key: int(value) if key in {"A", "Z", "charge"} else D(value)
                    for key, value in row.items()} for row in csv.DictReader(source)]
    with (directory / "constants.csv").open() as source:
        constants = {key: D(value) for key, value in next(csv.DictReader(source)).items()}
    worst = {"relative_error": 0.0}
    count = 0
    with localcontext() as context, (directory / "states.csv").open() as source:
        context.prec = 100
        for row in csv.DictReader(source):
            expected = reference(row, species, constants)
            error = abs(D(row["Y_e"]) / expected - 1)
            if error > D("1e-8"):
                raise AssertionError(f"{directory.name}: rho={row['rho']}, T={row['T']}, "
                                     f"Ye={row['Y_e']}, reference={expected}, relative error={error}")
            if float(error) > worst["relative_error"]:
                worst = {"rho": float(row["rho"]), "temperature": float(row["T"]),
                         "actual": row["Y_e"], "reference": str(expected),
                         "relative_error": float(error)}
            count += 1
    return {"cases": count, "worst": worst}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cxx", default="g++")
    parser.add_argument("--build-dir", type=Path, default=ROOT / "unit_test/build/saha_validation")
    args = parser.parse_args()
    build = args.build_dir.resolve()
    build.mkdir(parents=True, exist_ok=True)
    includes = sorted({path.parent for path in (ROOT / "src").rglob("*.h")})
    command = shlex.split(args.cxx) + ["-std=c++17", "-O2", "-Wall", "-Wextra", "-pedantic",
        "-ffunction-sections", "-fdata-sections", "-Wl,--gc-sections", "-DHD_NDIM=1",
        f"-I{ROOT / 'src'}", f"-I{ROOT / 'third_party'}"] + [f"-I{path}" for path in includes]
    sources = [ROOT / path for path in ("unit_test/test_saha.cpp", "src/microphysics/ioniziation/saha.cpp",
        "src/microphysics/composition/species.cpp", "src/config/table.cpp", "src/utils/stringex.cpp",
        "src/physcon/unit.cpp", "src/utils/performance.cpp")]
    summary = {}
    for ncomp in (2, 3, 6, 9):
        directory = build / f"ncomp{ncomp}"
        directory.mkdir(exist_ok=True)
        binary = directory / "test_saha"
        subprocess.run(command + [f"-DHD_NCOMP={ncomp}"] + list(map(str, sources))
                       + ["-o", str(binary)], cwd=ROOT, check=True)
        subprocess.run([str(binary), str(directory)], cwd=ROOT, check=True)
        summary[str(ncomp)] = validate(directory)
        print(f"NCOMP={ncomp}: Decimal reference passed, max relative error "
              f"{summary[str(ncomp)]['worst']['relative_error']:.3e}", flush=True)
    (build / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(f"All {sum(item['cases'] for item in summary.values())} reference cases passed. "
          f"Summary: {build / 'summary.json'}")


if __name__ == "__main__":
    main()
