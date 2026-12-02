"""Snapshot-based KH byte comparison and CCSN_Simple LTS RK2 runs.

Run from any directory: python3 unit_test/validate_lts_rk2_gravity.py --output PATH
The baseline is Git HEAD; current files are copied before compilation.
"""
import argparse
import concurrent.futures
import hashlib
import io
import json
from pathlib import Path
import re
import shutil
import subprocess
import tarfile
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(command, cwd, log):
    with log.open('w') as stream:
        result = subprocess.run(command, cwd=cwd, stdout=stream, stderr=subprocess.STDOUT)
    if result.returncode:
        raise RuntimeError(f'exit {result.returncode}: {command}; see {log}')


def parameters(base, path, **changes):
    text = base.read_text()
    for key, value in changes.items():
        pattern = rf'^{key}\s*=.*$'
        line = f'{key} = {value}'
        if re.search(pattern, text, re.M):
            text = re.sub(pattern, line, text, flags=re.M)
        else:
            text += '\n' + line + '\n'
    path.write_text(text)


def compare(a, b):
    names = {p.relative_to(a) for p in a.rglob('*') if p.is_file()} | {
        p.relative_to(b) for p in b.rglob('*') if p.is_file()}
    files = {}
    for name in sorted(names):
        left, right = a / name, b / name
        files[str(name)] = dict(
            identical=left.exists() and right.exists() and left.read_bytes() == right.read_bytes(),
            baseline_sha256=sha(left) if left.exists() else None,
            current_sha256=sha(right) if right.exists() else None)
    return dict(byte_identical=bool(files) and all(f['identical'] for f in files.values()),
                file_count=len(files), files=files)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--refresh-current', action='store_true',
                        help='Archive previous current runs and rerun after local source changes')
    args = parser.parse_args()
    out = args.output.resolve()
    if args.refresh_current:
        provenance = out / 'provenance.json'
        if not provenance.exists():
            provenance = out / 'before_output_checks/provenance.json'
        metadata = json.loads(provenance.read_text())
        snapshots = Path(metadata['snapshots'])
        archive_runs = out / 'before_output_checks'
        if not archive_runs.exists():
            archive_runs.mkdir()
            for name in ('kh_current', 'ccsn_legacy', 'ccsn_conservative', 'audit_legacy',
                         'audit_conservative', 'provenance.json', 'worktree.patch'):
                path = out / name
                if path.exists():
                    shutil.move(path, archive_runs / name)
            shutil.copytree(snapshots / 'current/src', archive_runs / 'src_snapshot')
    else:
        out.mkdir(parents=True, exist_ok=False)
        snapshots = Path(tempfile.mkdtemp(prefix='flare-lts-validation-'))
    baseline, current = snapshots / 'baseline', snapshots / 'current'
    baseline.mkdir(exist_ok=True); current.mkdir(exist_ok=True)
    revision = subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=ROOT, text=True).strip()
    if not args.refresh_current:
        archive = subprocess.check_output(['git', 'archive', revision, 'src', 'third_party', 'Makefile'], cwd=ROOT)
        with tarfile.open(fileobj=io.BytesIO(archive)) as stream:
            stream.extractall(baseline, filter='data')
    for name in ('src', 'third_party'):
        # Preserve unchanged timestamps so a refresh only rebuilds changed files.
        for source in (ROOT / name).rglob('*'):
            target = current / source.relative_to(ROOT)
            if source.is_dir():
                target.mkdir(parents=True, exist_ok=True)
            elif not target.exists() or source.read_bytes() != target.read_bytes():
                shutil.copy2(source, target)
    shutil.copy2(ROOT / 'Makefile', current / 'Makefile')
    for tree in (baseline, current):
        for case in ('KH_2D', 'CCSN_Simple'):
            folder = tree / 'tests' / case
            folder.mkdir(parents=True, exist_ok=True)
            for name in ('user_config.h', 'user_problem.cpp', 'parameters.txt'):
                shutil.copy2(ROOT / 'tests' / case / name, folder / name)
            if case == 'KH_2D':
                shutil.copy2(ROOT / 'tests' / case / 'parameters_fast.txt', folder)
    metadata = dict(baseline_commit=revision, snapshots=str(snapshots),
                    compiler=subprocess.check_output(['g++', '--version'], text=True).splitlines()[0],
                    current_source_sha256={str(p.relative_to(current)): sha(p)
                                           for p in (current / 'src').rglob('*') if p.is_file()},
                    cxxflags='-O3 -flto -std=c++17 -Wall -Wextra -pedantic')
    (out / 'provenance.json').write_text(json.dumps(metadata, indent=2) + '\n')
    (out / 'worktree.patch').write_bytes(subprocess.check_output(['git', 'diff'], cwd=ROOT))

    def build(label, tree, case):
        run(['make', '-f', str(tree / 'Makefile'), f'PROBLEM_DIR={tree / "tests" / case}',
             f'BUILD_DIR={out / ("build_" + label)}', f'TARGET={out / ("flare_" + label)}', '-j2'],
            tree, out / f'build_{label}.log')
        print(f'BUILT {label}', flush=True)

    def evolve(label, executable, case, base, **settings):
        folder = out / label
        folder.mkdir()
        parameters(current / 'tests' / case / base, folder / 'parameters.txt',
                   time_integrator='lts_rk2', lts_max_levels=2,
                   output_directory=folder / 'output', **settings)
        run([str(out / executable), '-par', str(folder / 'parameters.txt')],
            current / 'tests' / case, folder / 'run.log')
        print(f'FINISHED {label}', flush=True)

    def kh(label, tree):
        build('kh_' + label, tree, 'KH_2D')
        evolve('kh_' + label, 'flare_kh_' + label, 'KH_2D', 'parameters_fast.txt',
               gravity_type=0, step_every=100)

    def ccsn():
        build('ccsn', current, 'CCSN_Simple')
        with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
            jobs = [pool.submit(evolve, 'ccsn_' + label, 'flare_ccsn', 'CCSN_Simple',
                                'parameters.txt', gravity_type=kind, step_every=100)
                    for label, kind in [('legacy', 0), ('conservative', 1)]]
            for job in jobs:
                job.result()

    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
        jobs = [pool.submit(kh, 'current', current), pool.submit(ccsn)]
        if not args.refresh_current:
            jobs.append(pool.submit(kh, 'baseline', baseline))
        for job in jobs:
            job.result()
    result = compare(out / 'kh_baseline/output', out / 'kh_current/output')
    (out / 'kh_compatibility.json').write_text(json.dumps(result, indent=2) + '\n')
    print(f'KH BYTE IDENTICAL={result["byte_identical"]}, files={result["file_count"]}', flush=True)
    if not result['byte_identical']:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
