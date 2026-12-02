#!/usr/bin/env python3
"""Compare a historical eos.cpp with the working EOS using the same build inputs.

Run from the repository root:
    python3 unit_test/compare_eos_refactor.py --phase unit
    python3 unit_test/compare_eos_refactor.py --phase cases

Only eos.cpp is replaced in the baseline library/executable. Existing test sources
come from --base-ref; test_eos also records the exact bits of every returned state.
Build products, logs, and the JSON report stay under unit_test/build/.
"""
import argparse
import hashlib
import json
from pathlib import Path
import re
import shlex
import shutil
import subprocess


ROOT = Path(__file__).resolve().parents[1]
EOS = "src/microphysics/eos/eos.cpp"
CASE = ROOT / "tests/EoS_Mixed_Ionized_1D"

TRACE = r'''
#include <cstdint>
#include <cstring>

static void traced_evaluate_eos(hd_core::Cell& cell, hd_microphysics::EoSInput input,
                               hd_microphysics::Equation_of_State model, double& pressure)
{
    const auto record = [&] {
        std::cout << "EOS_TRACE " << static_cast<int>(input) << ' '
                  << static_cast<int>(model);
        const auto bits = [](double value) {
            std::uint64_t word;
            static_assert(sizeof(word) == sizeof(value));
            std::memcpy(&word, &value, sizeof(word));
            std::cout << ' ' << std::hex << word << std::dec;
        };
        bits(pressure);
        for (double value : cell.U.data) bits(value);
        for (double value : {cell.gamma, cell.temperature, cell.n_baryon,
                             cell.Y_e_free, cell.Y_Ion, cell.n_e_free, cell.n_Ion,
                             cell.mean_molecular_weight, cell.dual_energy_correction})
            bits(value);
        std::cout << '\n';
    };
    try { hd_microphysics::evaluate_eos(cell, input, model, pressure); }
    catch (const std::exception& error)
    {
        std::cout << "EOS_EXCEPTION " << error.what() << '\n';
        record();
        throw;
    }
    record();
}
'''


def run(command, log, cwd=ROOT):
    result = subprocess.run([str(x) for x in command], cwd=cwd,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    log.parent.mkdir(parents=True, exist_ok=True)
    log.write_bytes(result.stdout)
    if result.returncode:
        raise RuntimeError(f"Command failed ({result.returncode}); see {log}")
    return result.stdout.decode()


def git_show(ref, path):
    return subprocess.check_output(["git", "show", f"{ref}:{path}"], cwd=ROOT)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def old_test(ref, name, directory):
    source = git_show(ref, f"unit_test/test_{name}.cpp").decode()
    if name == "eos":
        source = re.sub(r"\bevaluate_eos\(", "traced_evaluate_eos(", source)
        source = source.replace("namespace\n{", TRACE + "\nnamespace\n{", 1)
    path = directory / f"test_{name}.cpp"
    path.write_text(source)
    return path


def unit_comparison(ref, output, old_eos):
    configurations = [
        ("ndim1", 1, 0, ["eos", "cell_conversion", "nuclear", "initialization",
                          "implicit", "rk2", "lts_euler", "lts_rk2"]),
        ("ndim2_eos", 2, 2, ["eos", "cell_conversion", "implicit", "exact_eos"]),
    ]
    results = []
    for build_name, ndim, ncomp, names in configurations:
        build = ROOT / "unit_test/build" / build_name
        directory = output / build_name
        directory.mkdir(parents=True, exist_ok=True)
        run(["make", "-C", "unit_test", "-j2", f"NDIM={ndim}",
             f"CPPFLAGS=-DHD_NCOMP={ncomp}" if ncomp else "CPPFLAGS=",
             f"BUILD_DIR={build}", "TESTS=" + " ".join(names),
             *[build / f"test_{name}" for name in names]], directory / "current_build.log")
        settings = (build / ".build-settings").read_text().splitlines()
        compiler, archiver = shlex.split(settings[0]), shlex.split(settings[1])
        flags = shlex.split(settings[2]) + [f"-I{ROOT / 'unit_test'}"]
        link_flags = shlex.split(settings[3]) + shlex.split(settings[4])
        baseline_object = directory / "eos.o"
        run([*compiler, *flags, "-c", old_eos, "-o", baseline_object],
            directory / "baseline_eos_build.log")
        current_library = build / "libflare.a"
        baseline_library = directory / "libflare.a"
        shutil.copy2(current_library, baseline_library)
        members = subprocess.check_output([*archiver, "t", current_library]).decode().splitlines()
        if members.count("eos.o") != 1:
            raise RuntimeError("Expected exactly one eos.o archive member")
        run([*archiver, "rcs", baseline_library, baseline_object], directory / "archive.log")

        for name in names:
            source = old_test(ref, name, directory)
            logs = {}
            for version, library in [("baseline", baseline_library), ("current", current_library)]:
                # Unchanged existing tests already have current binaries from make.
                binary = build / f"test_{name}"
                if version == "baseline" or name == "eos":
                    binary = directory / f"{version}_{name}"
                    run([*compiler, *flags, source, library, *link_flags, "-o", binary],
                        directory / f"{version}_{name}_build.log")
                elif git_show(ref, f"unit_test/test_{name}.cpp") != (ROOT / f"unit_test/test_{name}.cpp").read_bytes():
                    raise RuntimeError(f"Working test_{name}.cpp differs from the baseline test")
                log = directory / f"{version}_{name}.log"
                text = run([binary, directory / f"{version}_{name}_data"], log)
                # Solver wall-clock measurements are not numerical results.
                logs[version] = re.sub(r"wall_s=\S+", "wall_s=<timing>", text)
            same = logs["baseline"] == logs["current"]
            result = {"configuration": build_name, "test": name, "both_passed": True,
                      "stdout_equal_excluding_wall_s": same,
                      "eos_bitwise_state_records": logs["current"].count("EOS_TRACE ")}
            results.append(result)
            print(json.dumps(result), flush=True)
    return results


def case_comparison(ref, output, old_eos):
    build = output / "production"
    current_binary = build / "current_flare"
    run(["make", "-f", "Makefile", "-j4", f"PROBLEM_DIR={CASE}",
         f"BUILD_DIR={build}", f"TARGET={current_binary}"], output / "production_build.log")
    settings = (build / ".flare-build-settings").read_text().splitlines()
    compiler = shlex.split(settings[0])
    flags = shlex.split(settings[1]) + shlex.split(settings[2])
    flags += shlex.split(settings[5]) + shlex.split(settings[6])
    link_flags = shlex.split(settings[3])
    libraries = shlex.split(settings[4])
    objects = shlex.split(settings[8])
    baseline_object = build / "baseline_eos.o"
    run([*compiler, *flags, "-c", old_eos, "-o", baseline_object], output / "production_baseline_eos.log")
    original_object = str(build / ".flare-framework-microphysics__eos__eos.o")
    if objects.count(original_object) != 1:
        raise RuntimeError("Expected exactly one EOS object in production build")
    objects[objects.index(original_object)] = str(baseline_object)
    baseline_binary = build / "baseline_flare"
    run([*compiler, *link_flags, *objects, *libraries, "-o", baseline_binary],
        output / "production_baseline_link.log")
    for version, binary in [("baseline", baseline_binary), ("current", current_binary)]:
        run(["python3", CASE / "check.py", "--exe", binary,
             "--output-root", output / "cases" / version], output / f"{version}_cases.log")

    baseline = output / "cases/baseline"
    current = output / "cases/current"
    # Compare every output file, including all emitted steps and cached thermo fields.
    before_files = {p.relative_to(baseline): p for p in baseline.glob("*/output/*") if p.is_file()}
    after_files = {p.relative_to(current): p for p in current.glob("*/output/*") if p.is_file()}
    if not before_files or before_files.keys() != after_files.keys():
        raise RuntimeError("Case output file sets differ or are empty")
    files = [{"path": str(key), "equal": before_files[key].read_bytes() == after_files[key].read_bytes(),
              "baseline_sha256": sha(before_files[key]), "current_sha256": sha(after_files[key])}
             for key in sorted(before_files)]
    result = {"both_case_checks_passed": True, "case_count": 9,
              "files_compared": len(files), "identical_files": sum(item["equal"] for item in files),
              "results_json_equal": (baseline / "results.json").read_bytes() == (current / "results.json").read_bytes(),
              "files": files}
    print(json.dumps({key: value for key, value in result.items() if key != "files"}), flush=True)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base-ref", default="HEAD")
    parser.add_argument("--phase", choices=["unit", "cases", "all"], default="all")
    parser.add_argument("--output", type=Path, default=ROOT / "unit_test/build/eos_refactor_equivalence")
    args = parser.parse_args()
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    ref = subprocess.check_output(["git", "rev-parse", args.base_ref], cwd=ROOT).decode().strip()
    old_eos = output / "baseline_eos.cpp"
    old_eos.write_bytes(git_show(ref, EOS))
    identity = {"baseline_commit": ref, "baseline_eos_sha256": sha(old_eos),
                "current_eos_sha256": sha(ROOT / EOS)}
    report_path = output / "report.json"
    report = json.loads(report_path.read_text()) if report_path.exists() else identity.copy()
    if any(report.get(key) != value for key, value in identity.items()):
        raise RuntimeError("Existing report is for different sources; choose a fresh --output directory")
    if args.phase in ("unit", "all"):
        report["unit_tests"] = unit_comparison(ref, output, old_eos)
        report_path.write_text(json.dumps(report, indent=2) + "\n")
    if args.phase in ("cases", "all"):
        report["cases"] = case_comparison(ref, output, old_eos)
        report_path.write_text(json.dumps(report, indent=2) + "\n")
    print(f"Report: {report_path}")
    if any(not item["stdout_equal_excluding_wall_s"] for item in report.get("unit_tests", [])):
        raise SystemExit("Unit test output differences found; inspect paired logs")
    if "cases" in report and (report["cases"]["identical_files"] != report["cases"]["files_compared"]
                              or not report["cases"]["results_json_equal"]):
        raise SystemExit("Case output differences found; inspect report.json")


if __name__ == "__main__":
    main()
