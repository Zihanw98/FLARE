"""Compare exact/frozen LTS and global RK2 over the same physical time.

Run fixtures stay under tests/CCSN_MESA_day13; this helper does not modify inputs.
"""
import argparse
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys

import numpy as np
from supervise_ccsn_saha import utc


def prepare(source, binary, target, seconds, frozen=False, integrator="lts_rk2"):
    target = target.resolve()
    target.mkdir()  # Never overwrite an earlier run.
    shutil.copytree(source / "inputs", target / "inputs")
    shutil.copy2(binary, target / "flare")
    parameters = (source / "parameters.txt").read_text().replace(str(source), str(target))
    meta = json.loads((source / "manifest.json").read_text())
    parameters = re.sub(r"(?m)^t_end\s*=.*$", f't_end = {seconds/meta["time_unit_seconds"]:.17g}', parameters)
    parameters = re.sub(r"(?m)^time_integrator\s*=.*$", f"time_integrator = {integrator}", parameters)
    parameters += f"\nlts_saha_frozen_predictor = {str(frozen).lower()}\n"
    (target / "parameters.txt").write_text(parameters)
    meta.update(run_directory=str(target), target_physical_seconds=seconds,
                created_utc=utc(), lts_saha_frozen_predictor=frozen, time_integrator=integrator,
                replaces_run=str(source), initialization="fresh merged MESA plus thermal bomb")
    meta["binary_sha256"] = hashlib.sha256((target / "flare").read_bytes()).hexdigest()
    meta["input_sha256"] = {str(path.relative_to(target)): hashlib.sha256(path.read_bytes()).hexdigest()
        for path in [target / "parameters.txt", *sorted((target / "inputs").glob("*"))] if path.is_file()}
    (target / "manifest.json").write_text(json.dumps(meta, indent=2) + "\n")
    return target


def snapshot(run):
    progress = json.loads((run / "progress.json").read_text())
    path = Path(progress["last_snapshot_check"]["file"])
    with path.open() as stream:
        for line in stream:
            if not line.startswith("#"):
                names = line.strip().split(",")
                break
        data = np.loadtxt(stream, delimiter=",")
    fields = {name: data[:, i] for i, name in enumerate(names)}
    active = fields["is_ghost"] == 0
    return {key: value[active] for key, value in fields.items()}


def compare(reference, candidate):
    a, b = snapshot(reference), snapshot(candidate)
    result = {}
    for key in ("rho", "p", "temperature", "total_energy", "internal_energy", "mean_molecular_weight"):
        result[key + "_max_relative_difference"] = float(np.max(np.abs(b[key]-a[key]) / np.abs(a[key])))
    result["composition_max_absolute_difference"] = max(float(np.max(np.abs(b[key]-a[key])))
        for key in a if key.startswith("comp_"))
    return result


def statistics(run):
    perf = json.loads((run / "performance.json").read_text())
    progress = json.loads((run / "progress.json").read_text())
    assert progress["status"] == "completed", progress
    return {"directory": str(run), "wall_seconds": perf["wall_seconds"],
            "advance_seconds": next(s["inclusive_seconds"] for s in perf["sections"] if s["name"] == "advance"),
            "counters": perf["counters"], "final_check": progress["last_snapshot_check"]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("binary", type=Path)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--seconds", type=float, default=0.1)
    parser.add_argument("--baseline-smoke", type=Path)
    parser.add_argument("--skip-rk2", action="store_true", help="Only compare the two LTS modes")
    args = parser.parse_args()
    args.directory.mkdir()
    results = {}
    specs = [("exact_lts", args.seconds, False, "lts_rk2"),
             ("frozen_lts", args.seconds, True, "lts_rk2"),
             ("exact_rk2", args.seconds, False, "rk2")]
    if args.skip_rk2:
        specs.pop()
    if args.baseline_smoke:
        specs.insert(0, ("exact_smoke", 0.001, False, "lts_rk2"))
    for name, seconds, frozen, method in specs:
        run = prepare(args.source.resolve(), args.binary.resolve(), args.directory / name,
                      seconds, frozen, method)
        print(f"Starting {name} to {seconds} physical seconds", flush=True)
        with (run / "supervisor.log").open("w") as log:
            subprocess.run([sys.executable, str(Path(__file__).with_name("supervise_ccsn_saha.py")), str(run)],
                           stdout=log, stderr=subprocess.STDOUT, check=True)
        results[name] = statistics(run)
        print(json.dumps(results[name]), flush=True)
        (args.directory / "summary.json").write_text(json.dumps(results, indent=2) + "\n")
    results["frozen_vs_exact"] = compare(args.directory / "exact_lts", args.directory / "frozen_lts")
    if not args.skip_rk2:
        results["rk2_vs_lts"] = compare(args.directory / "exact_lts", args.directory / "exact_rk2")
    if args.baseline_smoke:
        results["old_smoke"] = statistics(args.baseline_smoke)
        results["optimized_vs_old"] = compare(args.baseline_smoke, args.directory / "exact_smoke")
    (args.directory / "summary.json").write_text(json.dumps(results, indent=2) + "\n")
    print(json.dumps(results, indent=2), flush=True)


if __name__ == "__main__":
    main()
