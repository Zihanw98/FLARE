"""Serial before/after CCSN LTS timing with the same end time and input physics."""
import argparse
import hashlib
import json
import math
import shutil
from pathlib import Path
import statistics as stats
import subprocess
import sys

import numpy as np
from benchmark_ccsn_saha import prepare, statistics, snapshot, compare
from supervise_ccsn_saha import check_snapshot


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("before", type=Path)
    parser.add_argument("after", type=Path)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--seconds", type=float, default=1.0)
    parser.add_argument("--repeats", type=int, default=2)
    parser.add_argument("--snapshot", type=Path,
                        help="Use benchmark_lts_snapshot binaries for a later timing window")
    parser.add_argument("--main-loop", action="store_true",
                        help="Include advance_one_step and per-step output in snapshot timing")
    parser.add_argument("--after-performance-detail", action="store_true",
                        help="Profile the after snapshot binary in detail; use the same binary twice to measure timer overhead")
    args = parser.parse_args()
    if args.seconds <= 0 or args.repeats < 1:
        parser.error("seconds and repeats must be positive")
    if args.main_loop and not args.snapshot:
        parser.error("--main-loop requires --snapshot; full simulation binaries already time their main loop")
    if args.after_performance_detail and not args.snapshot:
        parser.error("--after-performance-detail requires --snapshot")
    args.directory.mkdir()
    start = 0.0
    if args.snapshot:
        metadata = {}
        with args.snapshot.open() as stream:
            for line in stream:
                if not line.startswith("#"):
                    break
                key, value = line[1:].strip().split("=", 1)
                metadata[key] = value
        start = float(metadata["time"]) * float(metadata["unit_time"])
    report = {"physical_seconds": args.seconds, "start_physical_seconds": start,
              "serial_runs": True, "snapshot_main_loop": args.main_loop,
              "after_performance_detail": args.after_performance_detail, "pairs": []}
    for repeat in range(args.repeats):
        for frozen in (False, True):
            mode = "frozen" if frozen else "equilibrium"
            pair = {"mode": mode, "repeat": repeat + 1}
            paths = {}
            order = ("before", "after") if repeat % 2 == 0 else ("after", "before")
            for label in order:
                run = prepare(args.source.resolve(), getattr(args, label).resolve(),
                              args.directory / f"{mode}_{repeat+1}_{label}", start+args.seconds, frozen)
                paths[label] = run
                # Both builds use the frozen table, even when their source trees
                # live elsewhere and the default __FILE__ fallback differs.
                (run / "tables").mkdir()
                shutil.copy2(run / "inputs/species.json", run / "tables/species.json")
                print(f"Starting {run.name}", flush=True)
                with (run / "supervisor.log").open("w") as log:
                    if args.snapshot:
                        meta = json.loads((run / "manifest.json").read_text())
                        meta.update(initialization="CSV timing window; rho*v and rho*X reconstructed, caches refreshed",
                                    snapshot=str(args.snapshot.resolve()),
                                    snapshot_sha256=hashlib.sha256(args.snapshot.read_bytes()).hexdigest())
                        (run / "manifest.json").write_text(json.dumps(meta, indent=2)+"\n")
                        command = [str(run / "flare"), str(run / "parameters.txt"), str(args.snapshot.resolve())]
                        if args.main_loop:
                            command.append("--main-loop")
                        if label == "after" and args.after_performance_detail:
                            command.append("--performance-detail")
                        (run / "command.json").write_text(json.dumps(command, indent=2)+"\n")
                        subprocess.run(command,
                                       cwd=run, stdout=log, stderr=subprocess.STDOUT, check=True)
                        files = sorted((run / "output").glob("ccsn_mesa_*.csv"))
                        assert files and (args.main_loop or len(files) == 1), files
                        checks = [check_snapshot(run, path, meta["expected_active_cells"]) for path in files]
                        (run / "snapshot_checks.json").write_text(json.dumps(checks, indent=2)+"\n")
                        check = checks[-1]
                        assert math.isclose(check["physical_time_seconds"], start+args.seconds, rel_tol=1e-12)
                        (run / "progress.json").write_text(json.dumps(
                            {"status": "completed", "last_snapshot_check": check}, indent=2)+"\n")
                    else:
                        subprocess.run([sys.executable, str(Path(__file__).with_name("supervise_ccsn_saha.py")),
                                        str(run)], stdout=log, stderr=subprocess.STDOUT, check=True)
                pair[label] = statistics(run)
                print(f'{run.name}: {pair[label]["wall_seconds"]:.3f} wall seconds', flush=True)
            a, b = snapshot(paths["before"]), snapshot(paths["after"])
            assert a.keys() == b.keys()
            pair["all_active_columns_identical"] = all(np.array_equal(a[k], b[k]) for k in a)
            pair["differences"] = compare(paths["before"], paths["after"])
            hcols = ("comp_1", "comp_2", "comp_3") # This CCSN fixture uses H-, HI, HII.
            pair["differences"]["HII_fraction_of_H_max_absolute_difference"] = float(np.max(np.abs(
                b["comp_3"] / sum(b[k] for k in hcols)
                - a["comp_3"] / sum(a[k] for k in hcols))))
            pair["speedup"] = pair["before"]["wall_seconds"] / pair["after"]["wall_seconds"]
            report["pairs"].append(pair)
            (args.directory / "comparison.json").write_text(json.dumps(report, indent=2) + "\n")
    report["medians"] = {}
    for mode in ("equilibrium", "frozen"):
        pairs = [p for p in report["pairs"] if p["mode"] == mode]
        before = stats.median(p["before"]["wall_seconds"] for p in pairs)
        after = stats.median(p["after"]["wall_seconds"] for p in pairs)
        report["medians"][mode] = {"before_wall_seconds": before, "after_wall_seconds": after,
                                    "speedup": before / after}
    (args.directory / "comparison.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report["medians"], indent=2), flush=True)


if __name__ == "__main__":
    main()
