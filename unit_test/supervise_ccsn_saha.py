"""Run one isolated CCSN Saha case, persist progress, and reap its solver on exit.

Usage: python3 unit_test/supervise_ccsn_saha.py /absolute/path/to/run
The directory must contain flare, parameters.txt, manifest.json, and inputs/species.json.
It must not contain a previous progress.json. No automatic restart is attempted.
"""
import argparse
import datetime
import fcntl
import json
import math
import os
from pathlib import Path
import re
import selectors
import signal
import subprocess
import time

import numpy as np


def utc():
    return datetime.datetime.now(datetime.timezone.utc).isoformat()


def save(path, value):
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")
    tmp.replace(path)


def check_snapshot(root, path, expected_cells):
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
        raise ValueError(f"Invalid snapshot values: {path}")
    fields = {name: data[:, i] for i, name in enumerate(names)}
    if np.count_nonzero(fields["is_ghost"] == 0) != expected_cells:
        raise ValueError("Wrong active-cell count")
    composition = {key.removesuffix("_name"): value for key, value in metadata.items()
                   if key.startswith("comp_") and key.endswith("_name")}
    species = {s["name"]: s for s in json.loads((root / "inputs/species.json").read_text())["species"]}
    fractions = np.array([fields[key] for key in composition])
    composition_error = float(np.max(np.abs(fractions.sum(axis=0) - 1)))
    if fractions.min() < -1e-12 or composition_error >= 1e-6:
        raise ValueError("Invalid composition in snapshot")
    mass, length, unit_time = (float(metadata[f"unit_{name}"]) for name in ("mass", "length", "time"))
    rho = fields["rho"] * mass / length**3
    temp = fields["temperature"] * float(metadata["unit_temperature"])
    if min(rho.min(), temp.min(), fields["p"].min(), fields["mean_molecular_weight"].min()) <= 0:
        raise ValueError("Nonpositive thermodynamic state")
    energy_unit = mass / (length * unit_time**2)
    kinetic = 0.5 * rho * (fields["vx"] * length / unit_time)**2
    total = fields["total_energy"] * energy_unit
    internal = np.where(total - kinetic > 1e-3 * np.maximum(np.abs(total), kinetic),
                        total - kinetic, fields["internal_energy"] * energy_unit)
    mu_atomic, kb, ev = 1.66053906892e-24, 1.380649e-16, 1.602176634e-12
    ion = sum(rho * fields[key] / (species[name]["A"] * mu_atomic)
              * species[name]["energy_eV"] * ev for key, name in composition.items())
    radiation = (4 * 5.670374419e-5 / 29979245800.0) * temp**4
    thermal = internal - ion - radiation
    recovered = rho * kb / (mu_atomic * fields["mean_molecular_weight"]) * temp / (fields["gamma"] - 1)
    residual = float(np.max(np.abs(internal - recovered - ion - radiation)
                           / np.maximum(np.abs(internal), np.finfo(float).tiny)))
    if thermal.min() < 0 or residual > 2e-6:
        raise ValueError("Negative thermal energy or inconsistent Saha EoS")
    return {"file": str(path), "step": int(metadata["step"]),
            "physical_time_seconds": float(metadata["time"]) * unit_time,
            "minimum_thermal_energy_erg_cm3": float(thermal.min()),
            "maximum_composition_sum_error": composition_error,
            "maximum_relative_internal_energy_residual": residual}


def run(root):
    root = root.resolve()
    # Keep this descriptor open throughout the run. Never start a second solver here.
    lock = (root / "supervisor.lock").open("a")
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    progress = root / "progress.json"
    if progress.exists():
        raise RuntimeError("Run directory already used; refusing to overwrite or restart")
    meta = json.loads((root / "manifest.json").read_text())
    unit, target = meta["time_unit_seconds"], meta["target_physical_seconds"]
    start = time.monotonic()
    state = {"status": "starting", "supervisor_pid": os.getpid(), "started_utc": utc(),
             "run_directory": str(root), "target_physical_seconds": target,
             "physical_time_seconds": 0.0, "step": 0}
    child = None
    stop_signal = None
    last_progress = start
    rate_sample = (start, 0.0, 0)
    last_save = 0.0
    last_log = 0.0

    def request_stop(number, _frame):
        nonlocal stop_signal
        stop_signal = number

    for number in (signal.SIGTERM, signal.SIGINT):
        signal.signal(number, request_stop)

    def persist():
        now = time.monotonic()
        state.update(updated_utc=utc(), elapsed_wall_seconds=now-start,
                     seconds_since_last_progress=now-last_progress)
        save(progress, state)

    def stop_solver():
        if child is not None and child.poll() is None:
            os.killpg(child.pid, signal.SIGTERM)
            try:
                child.wait(timeout=10)
            except subprocess.TimeoutExpired:
                os.killpg(child.pid, signal.SIGKILL)
                child.wait(timeout=10)

    pattern = re.compile(r"^step = (\d+), time = ([^,]+), dt = ([^,]+), active_cells = (\d+), "
                         r"rho = \[([^,]+), ([^\]]+)\], p = \[([^,]+), ([^\]]+)\], "
                         r"mass = ([^,]+), energy = ([^,]+), internal_energy = ([^,]+), "
                         r"dual_energy_correction = ([^,\s]+)(?:, csv = (.+))?$")
    persist()
    try:
        with (root / "run.log").open("x", buffering=1) as log:
            command = ["stdbuf", "-oL", "-eL", str(root / "flare"), "-par", str(root / "parameters.txt"),
                       "--performance-file", str(root / "performance.json")]
            child = subprocess.Popen(command, cwd=root, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                                     stderr=subprocess.STDOUT, start_new_session=True)
            state.update(status="running", solver_pid=child.pid, solver_command=command)
            persist()
            selector = selectors.DefaultSelector()
            selector.register(child.stdout, selectors.EVENT_READ)
            pending = b""
            eof = False
            while not eof:
                if stop_signal is not None:
                    state.update(status="stopping", stop_signal=stop_signal)
                    persist()
                    stop_solver()
                for key, _ in selector.select(timeout=10):
                    block = os.read(key.fd, 65536)
                    if not block:
                        eof = True
                        break
                    pending += block
                    while b"\n" in pending:
                        raw, pending = pending.split(b"\n", 1)
                        line = raw.decode("utf-8", errors="replace")
                        match = pattern.match(line)
                        now = time.monotonic()
                        if match:
                            step, physical = int(match[1]), float(match[2]) * unit
                            values = [float(match[k]) for k in range(3, 13)]
                            if not all(math.isfinite(x) for x in values) or not math.isfinite(physical):
                                raise ValueError("Nonfinite step diagnostics")
                            if step < state["step"] or physical < state["physical_time_seconds"]:
                                raise ValueError("Nonmonotonic progress")
                            if float(match[5]) <= 0 or float(match[7]) <= 0:
                                raise ValueError("Nonpositive density/pressure diagnostics")
                            state.update(step=step, physical_time_seconds=physical,
                                         completion_percent=100 * physical / target,
                                         last_step_physical_seconds=float(match[3]) * unit,
                                         last_diagnostic=line, last_progress_utc=utc(),
                                         density_min_code=float(match[5]), pressure_min_code=float(match[7]),
                                         dual_energy_correction_relative_to_total=abs(float(match[12]) / float(match[10])))
                            last_progress = now
                            if now - rate_sample[0] >= 60 and physical > rate_sample[1]:
                                rate = (physical - rate_sample[1]) / (now - rate_sample[0])
                                state.update(recent_physical_seconds_per_wall_second=rate,
                                             recent_steps_per_wall_second=(step-rate_sample[2]) / (now-rate_sample[0]),
                                             estimated_remaining_wall_seconds=max(0.0, target-physical) / rate)
                                with (root / "speed_history.jsonl").open("a") as history:
                                    history.write(json.dumps({"utc": utc(), "step": step,
                                        "physical_time_seconds": physical, "rate": rate}) + "\n")
                                rate_sample = (now, physical, step)
                            if match[13]:
                                path = root / match[13]
                                state["last_snapshot_check"] = check_snapshot(root, path, meta["expected_active_cells"])
                            if step <= 5 or match[13] or now - last_log >= 60:
                                log.write(line + "\n")
                                last_log = now
                        else:
                            log.write(line + "\n")
                if time.monotonic() - last_save >= 10:
                    persist()
                    last_save = time.monotonic()
            if pending:
                log.write(pending.decode("utf-8", errors="replace") + "\n")
            selector.close()
            child.stdout.close()
            state["exit_code"] = child.wait()
            if stop_signal is not None:
                state["status"] = "stopped"
            elif state["exit_code"] != 0:
                state["status"] = "failed"
            else:
                check = state.get("last_snapshot_check", {})
                reached = math.isclose(check.get("physical_time_seconds", -1), target, rel_tol=1e-12)
                state["status"] = "completed" if reached else "verification_failed"
                save(root / "verification.json", {"target_reached": reached, "final_snapshot": check})
    except Exception as error:
        state.update(status="supervisor_error", error=repr(error))
        raise
    finally:
        stop_solver()
        if child is not None:
            state["exit_code"] = child.poll()
        state["finished_utc"] = utc()
        persist()
        lock.close()
    return 0 if state["status"] == "completed" else 1


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    raise SystemExit(run(parser.parse_args().directory))
