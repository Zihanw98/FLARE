"""Compare CCSN_Simple production output against pre-conservative-gravity Git code."""
import argparse
import concurrent.futures
import csv
import hashlib
import io
import json
from pathlib import Path
import re
import subprocess
import tarfile
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def run(command, cwd, log):
    with log.open('w') as stream:
        result = subprocess.run(command, cwd=cwd, stdout=stream, stderr=subprocess.STDOUT)
    if result.returncode:
        raise RuntimeError(f'{command[0]} failed ({result.returncode}); see {log}')


def compare(left, right):
    names_left = {p.relative_to(left) for p in left.rglob('*') if p.is_file()}
    names_right = {p.relative_to(right) for p in right.rglob('*') if p.is_file()}
    files = {}
    for name in sorted(names_left | names_right):
        a = (left / name).read_bytes() if name in names_left else None
        b = (right / name).read_bytes() if name in names_right else None
        files[str(name)] = {
            'identical': a == b, 'baseline_bytes': len(a) if a is not None else None,
            'current_bytes': len(b) if b is not None else None,
            'baseline_sha256': hashlib.sha256(a).hexdigest() if a is not None else None,
            'current_sha256': hashlib.sha256(b).hexdigest() if b is not None else None,
        }
    return {'byte_identical': all(v['identical'] for v in files.values()),
            'file_count': len(files), 'files': files}


def audit(out):
    case = ROOT / 'tests/CCSN_Simple'
    build = out / '.build_current'
    driver = ROOT / 'unit_test/check_spherical_gravity_energy.cpp'
    includes = sorted({p.parent for p in (ROOT / 'src').rglob('*.cpp')} - {ROOT / 'src/user'})
    obj = build / 'energy_audit_driver.o'
    run(['g++', '-O3', '-flto', '-std=c++17', '-Wall', '-Wextra', '-pedantic',
         '-include', str(case / 'user_config.h'), '-I' + str(case), '-I' + str(ROOT / 'third_party')]
        + ['-I' + str(p) for p in includes] + ['-c', str(driver), '-o', str(obj)],
        ROOT, out / 'audit_compile.log')
    objects = sorted(p for p in build.glob('.flare-*.o') if p.name != '.flare-framework-main.o')
    executable = out / 'gravity_energy_audit'
    run(['g++', '-flto', str(obj)] + list(map(str, objects)) + ['-o', str(executable)],
        ROOT, out / 'audit_link.log')
    base = (out / 'current_euler/parameters.txt').read_text()

    def evolve(label, kind, program, production=False):
        directory = out / label
        directory.mkdir(exist_ok=False)
        text = re.sub(r'^output_directory\s*=.*$', f'output_directory = {directory / "output"}', base, flags=re.M)
        text = re.sub(r'^gravity_type\s*=.*$', f'gravity_type = {kind}', text, flags=re.M)
        config = directory / 'parameters.txt'
        config.write_text(text)
        command = [str(program)] + (['-par'] if production else []) + [str(config)]
        with (directory / 'run.log').open('w') as log:
            result = subprocess.run(command, cwd=case, stdout=log, stderr=subprocess.STDOUT)
        print(f'{label}: exit={result.returncode}', flush=True)
        return label, result.returncode

    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
        jobs = [pool.submit(evolve, 'audit_old', 0, executable),
                pool.submit(evolve, 'audit_new', 1, executable),
                pool.submit(evolve, 'current_new_euler', 1, out / 'flare_current', True)]
        statuses = dict(job.result() for job in jobs)
    summary = {'exit_codes': statuses, 'audit_driver_sha256': hashlib.sha256(driver.read_bytes()).hexdigest()}
    for name in ['audit_old', 'audit_new']:
        directory = out / name / 'output'
        with (directory / 'energy_audit.csv').open() as stream:
            rows = list(csv.DictReader(stream))
        metadata = json.loads((directory / 'model.json').read_text())
        scale = metadata['injection_energy_code']
        unit_energy = metadata['injection_energy_erg'] / scale
        last = {k: float(v) for k, v in rows[-1].items()}
        summary[name] = {
            'steps': int(last['step']), 'time': last['time'], 'last': last,
            'injection_energy_code': scale, 'unit_energy_erg': unit_energy,
            'max_relative_balance': max(abs(float(r['balance_residual'])) for r in rows) / scale,
            'final_relative_balance': last['balance_residual'] / scale,
            'final_balance_erg': last['balance_residual'] * unit_energy,
            'max_raw_step_relative_residual': max(abs(float(r['raw_step_residual'])) for r in rows) / scale,
            'final_sync_energy_erg': last['sync_energy_added'] * unit_energy,
            'minimum_internal_from_total': min(float(r['min_internal_from_total']) for r in rows),
            'minimum_pressure': min(float(r['min_pressure']) for r in rows),
        }
        # Verify the diagnostic RHS evaluation did not perturb the production trajectory.
        production = out / ('current_euler' if name == 'audit_old' else 'current_new_euler') / 'output'
        mismatches = [str(p.relative_to(production)) for p in production.rglob('*') if p.is_file()
                      and (not (directory / p.relative_to(production)).exists()
                           or p.read_bytes() != (directory / p.relative_to(production)).read_bytes())]
        summary[name]['production_output_mismatches'] = mismatches
    (out / 'energy_summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    print(json.dumps(summary, indent=2), flush=True)
    if any(statuses.values()) or any(summary[name]['production_output_mismatches']
                                    for name in ['audit_old', 'audit_new']):
        raise SystemExit(1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--baseline', default='5dec4db')
    parser.add_argument('--jobs', type=int, default=3)
    parser.add_argument('--audit-only', action='store_true', help='Audit an existing compatibility run')
    args = parser.parse_args()
    out = args.output.resolve()
    if args.audit_only:
        audit(out)
        return
    out.mkdir(parents=True, exist_ok=False)
    case = ROOT / 'tests/CCSN_Simple'
    revision = subprocess.check_output(['git', 'rev-parse', args.baseline], cwd=ROOT, text=True).strip()
    snapshot = Path(tempfile.mkdtemp(prefix='flare-gravity-baseline-'))
    archive = subprocess.check_output(['git', 'archive', revision, 'src', 'third_party', 'Makefile',
                                       'tests/CCSN_Simple'], cwd=ROOT)
    with tarfile.open(fileobj=io.BytesIO(archive)) as stream:
        stream.extractall(snapshot, filter='data')
    old_case = snapshot / 'tests/CCSN_Simple'
    for name in ['user_problem.cpp', 'user_config.h', 'parameters.txt']:
        if (old_case / name).read_bytes() != (case / name).read_bytes():
            raise RuntimeError(f'Case input differs from baseline: {name}')
    provenance = {'baseline_commit': revision, 'baseline_source': str(snapshot),
                  'current_head': subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=ROOT, text=True).strip(),
                  'compiler': subprocess.check_output(['g++', '--version'], text=True).splitlines()[0],
                  'case': 'CCSN_Simple', 'case_inputs_match_baseline': True,
                  'source_sha256': {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
                                    for p in sorted((ROOT / 'src').rglob('*')) if p.is_file()}}
    (out / 'provenance.json').write_text(json.dumps(provenance, indent=2) + '\n')
    (out / 'worktree.patch').write_bytes(subprocess.check_output(['git', 'diff'], cwd=ROOT))

    def build(label, framework, problem):
        run(['make', '-f', str(framework / 'Makefile'), f'PROBLEM_DIR={problem}',
             f'BUILD_DIR={out / (".build_" + label)}', f'TARGET={out / ("flare_" + label)}',
             f'-j{args.jobs}'], framework, out / (label + '_build.log'))
        print(f'Built {label}', flush=True)

    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
        jobs = [pool.submit(build, 'baseline', snapshot, old_case),
                pool.submit(build, 'current', ROOT, case)]
        for job in jobs:
            job.result()

    base = (case / 'parameters.txt').read_text()

    def evolve(label, method):
        directory = out / f'{label}_{method}'
        directory.mkdir()
        text = re.sub(r'^time_integrator\s*=.*$', f'time_integrator = {method}', base, flags=re.M)
        text = re.sub(r'^output_directory\s*=.*$', f'output_directory = {directory / "output"}', text, flags=re.M)
        if label == 'current':
            text += '\ngravity_type = 0\n'
        config = directory / 'parameters.txt'
        config.write_text(text)
        run([str(out / ('flare_' + label)), '-par', str(config)], case, directory / 'run.log')
        print(f'Finished {label} {method}', flush=True)

    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
        jobs = [pool.submit(evolve, label, method) for method in ['rk2', 'euler']
                for label in ['baseline', 'current']]
        for job in jobs:
            job.result()
    report = {method: compare(out / f'baseline_{method}/output', out / f'current_{method}/output')
              for method in ['rk2', 'euler']}
    (out / 'compatibility.json').write_text(json.dumps(report, indent=2) + '\n')
    for method, result in report.items():
        print(f'{method}: {result["file_count"]} files; byte identical={result["byte_identical"]}', flush=True)
    if not all(result['byte_identical'] for result in report.values()):
        raise SystemExit(1)


if __name__ == '__main__':
    main()
