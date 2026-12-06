"""Compare fine/merged CCSN grids on common coarse volumes; run serial pairs.

Before/after binaries use identical physics. For --snapshot, pass the same
snapshot driver twice; only the after run receives --merge-shells. CSV windows
are diagnostics, not production restart files. Indices below match the audited
case plan in thin_shell_merge.h.
"""
import argparse
import json
import math
from pathlib import Path
import statistics
import subprocess
import sys

import numpy as np
from benchmark_ccsn_saha import prepare, snapshot, statistics as run_statistics
from supervise_ccsn_saha import check_snapshot

MERGES = {90: 94, 590: 596, 596: 601}


def common_grid_comparison(before, after, geometry):
    a, b = snapshot(before), snapshot(after)
    groups = []
    first = 0
    while first < len(a["rho"]):
        last = MERGES.get(first, first+1)
        groups.append((first, last))
        first = last
    assert len(b["rho"]) == len(groups) == 2661
    volumes = geometry["volume"]
    weight = np.array([sum(volumes[s:e]) for s, e in groups])
    mapped = {}
    for key in ("rho", "p", "total_energy", "internal_energy", "temperature"):
        w = volumes*a["rho"] if key == "temperature" else volumes
        mapped[key] = np.array([np.average(a[key][s:e], weights=w[s:e]) for s, e in groups])
    differences = {}
    for key, ref in mapped.items():
        differences[key+"_max_relative"] = float(np.max(np.abs(b[key]-ref)/np.maximum(abs(ref),1e-300)))
        differences[key+"_volume_L1_relative"] = float(np.dot(weight,abs(b[key]-ref))/np.dot(weight,abs(ref)))
    hydrogen = sum(a[f"comp_{k}"] for k in (1, 2, 3))
    ionized = a["comp_3"]
    hmass = volumes*a["rho"]*hydrogen
    ref = np.array([np.sum(volumes[s:e]*a["rho"][s:e]*ionized[s:e])/sum(hmass[s:e]) for s,e in groups])
    actual = b["comp_3"]/sum(b[f"comp_{k}"] for k in (1,2,3))
    differences["HII_fraction_of_H_max_absolute"] = float(np.max(abs(actual-ref)))
    coarse_hmass = np.array([sum(hmass[s:e]) for s,e in groups])
    differences["HII_fraction_of_H_mass_L1_absolute"] = float(np.dot(coarse_hmass,abs(actual-ref))/sum(coarse_hmass))
    differences["note"] = "Conserved densities volume-averaged; P volume-average and T mass-average are profile diagnostics, not EoS remapping."
    return differences


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("before", type=Path)
    parser.add_argument("after", type=Path)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--snapshot", type=Path)
    parser.add_argument("--seconds", type=float, default=1.)
    parser.add_argument("--repeats", type=int, default=2)
    args = parser.parse_args()
    if args.seconds <= 0 or args.repeats < 1:
        parser.error("seconds and repeats must be positive")
    args.directory.mkdir()
    start = 0.
    if args.snapshot:
        meta = {}
        with args.snapshot.open() as stream:
            for line in stream:
                if not line.startswith("#"):
                    break
                key, value = line[1:].strip().split("=", 1)
                meta[key] = value
        start = float(meta["time"])*float(meta["unit_time"])
    geometry = np.genfromtxt(args.source/"output/initial_envelope.csv", delimiter=",", names=True)
    report = {"start_physical_seconds": start, "duration_physical_seconds": args.seconds,
              "serial_runs": True, "pairs": []}
    for repeat in range(args.repeats):
        pair = {}; runs = {}
        for label in (("before", "after") if repeat%2 == 0 else ("after", "before")):
            run = prepare(args.source.resolve(), getattr(args,label).resolve(),
                args.directory/f"{label}_{repeat+1}", start+args.seconds, True)
            runs[label] = run
            manifest = json.loads((run/"manifest.json").read_text())
            manifest["expected_active_cells"] = 2673 if label == "before" else 2661
            manifest["shell_merge_enabled"] = label == "after"
            if args.snapshot:
                manifest["initialization"] = "CSV timing window; optional conservative merge before timing"
                manifest["snapshot"] = str(args.snapshot.resolve())
            (run/"manifest.json").write_text(json.dumps(manifest,indent=2)+"\n")
            if args.snapshot:
                command = [str(run/"flare"),str(run/"parameters.txt"),str(args.snapshot.resolve()),"--main-loop"]
                if label == "after": command.append("--merge-shells")
            else:
                command = [sys.executable,str(Path(__file__).with_name("supervise_ccsn_saha.py")),str(run)]
            print("Starting",run.name,flush=True)
            (run/"command.json").write_text(json.dumps(command,indent=2)+"\n")
            with (run/"supervisor.log").open("w") as log:
                subprocess.run(command,cwd=run,stdout=log,stderr=subprocess.STDOUT,check=True)
            if args.snapshot:
                checks = [check_snapshot(run,f,manifest["expected_active_cells"])
                          for f in sorted((run/"output").glob("ccsn_mesa_*.csv"))]
                assert checks and math.isclose(checks[-1]["physical_time_seconds"],start+args.seconds,rel_tol=1e-12)
                (run/"snapshot_checks.json").write_text(json.dumps(checks,indent=2)+"\n")
                (run/"progress.json").write_text(json.dumps({"status":"completed","last_snapshot_check":checks[-1]},indent=2)+"\n")
            pair[label] = run_statistics(run)
            print(label,pair[label]["wall_seconds"],flush=True)
        pair["differences"] = common_grid_comparison(runs["before"],runs["after"],geometry)
        report["pairs"].append(pair)
        (args.directory/"comparison.json").write_text(json.dumps(report,indent=2)+"\n")
    before = statistics.median(x["before"]["wall_seconds"] for x in report["pairs"])
    after = statistics.median(x["after"]["wall_seconds"] for x in report["pairs"])
    report["medians"] = {"before_wall_seconds":before,"after_wall_seconds":after,"speedup":before/after}
    (args.directory/"comparison.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(report["medians"],indent=2),flush=True)


if __name__ == "__main__":
    main()
