"""Audit a run created by validate_lts_rk2_gravity.py, without editing src/."""
import argparse
import concurrent.futures
import csv
import json
from pathlib import Path
from validate_lts_rk2_gravity import ROOT, run, parameters, sha


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    out = args.output.resolve()
    metadata = json.loads((out / 'provenance.json').read_text())
    tree = Path(metadata['snapshots']) / 'current'
    case = tree / 'tests/CCSN_Simple'
    # Keep instrumented C++ sources under unit_test/ too.
    generated = ROOT / 'unit_test/build/lts_gravity_audit_20261202'
    generated.mkdir(parents=True, exist_ok=True)
    text = (tree / 'src/time/lts_rk2.cpp').read_text()
    text = '#include "lts_gravity_audit_hooks.h"\n' + text
    anchor = 'void LTSRK2Step::reset_attempt()\n{'
    assert text.count(anchor) == 1
    text = text.replace(anchor, anchor + '\n    lts_audit::reset();')
    anchor = '        if (left >= 0) pending_flux_integral_[left] -= integral;'
    assert text.count(anchor) == 1
    text = text.replace(anchor, '''        ++lts_audit::face_integrals.at(depth);
        if (left < 0) {
            lts_audit::gas_out -= integral[hd_core::ENERGY];
            lts_audit::mass_left += integral[hd_core::RHO];
        }
        if (right < 0) {
            lts_audit::gas_out += integral[hd_core::ENERGY];
            lts_audit::mass_right += integral[hd_core::RHO];
        }
''' + anchor)
    instrumented = generated / 'lts_rk2.cpp'
    instrumented.write_text(text)
    includes = sorted({p.parent for p in (tree / 'src').rglob('*.cpp')} - {tree / 'src/user'})
    common = ['g++', '-O3', '-flto', '-std=c++17', '-Wall', '-Wextra', '-pedantic',
              '-include', str(case / 'user_config.h'), '-I' + str(case),
              '-I' + str(ROOT / 'unit_test'), '-I' + str(tree / 'third_party')]
    common += ['-I' + str(p) for p in includes]
    sources = [instrumented, ROOT / 'unit_test/check_lts_gravity_energy.cpp']
    objects = []
    for source in sources:
        obj = generated / (source.stem + '.o')
        run(common + ['-c', str(source), '-o', str(obj)], ROOT, out / (source.stem + '_audit_build.log'))
        objects.append(obj)
    objects += sorted(p for p in (out / 'build_ccsn').glob('.flare-*.o')
                      if p.name not in ('.flare-framework-main.o', '.flare-framework-time__lts_rk2.o'))
    executable = out / 'lts_energy_audit'
    run(['g++', '-flto'] + list(map(str, objects)) + ['-o', str(executable)], ROOT, out / 'audit_link.log')

    def evolve(label):
        folder = out / ('audit_' + label)
        folder.mkdir(exist_ok=False)
        parameters(out / ('ccsn_' + label) / 'parameters.txt', folder / 'parameters.txt',
                   output_directory=folder / 'output')
        run([str(executable), str(folder / 'parameters.txt')], case, folder / 'run.log')
        print('AUDIT FINISHED ' + label, flush=True)
        rows = list(csv.DictReader((folder / 'output/energy_audit.csv').open()))
        model = json.loads((folder / 'output/model.json').read_text())
        scale = model['injection_energy_code']
        production = out / ('ccsn_' + label) / 'output'
        mismatches = [str(p.relative_to(production)) for p in production.rglob('*') if p.is_file()
                      and (not (folder / 'output' / p.relative_to(production)).exists()
                           or p.read_bytes() != (folder / 'output' / p.relative_to(production)).read_bytes())]
        return label, dict(
            last={key: float(value) for key, value in rows[-1].items()},
            max_relative_energy_residual=max(abs(float(r['balance_residual'])) for r in rows)/scale,
            final_relative_energy_residual=float(rows[-1]['balance_residual'])/scale,
            max_relative_mass_residual=max(abs(float(r['mass_residual'])) for r in rows)/model['envelope_mass_code'],
            max_abs_sync_energy=max(abs(float(r['sync_energy_added'])) for r in rows),
            min_density=min(float(r['min_density']) for r in rows),
            min_pressure=min(float(r['min_pressure']) for r in rows),
            production_mismatches=mismatches,
            face_integrals_by_level=[sum(int(r[f'level{d}_faces']) for r in rows) for d in range(3)])
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
        result = dict(pool.map(evolve, ['legacy', 'conservative']))
    result['diagnostics_sha256'] = {str(p.relative_to(ROOT)): sha(p) for p in
        [ROOT / 'unit_test/check_lts_gravity_energy.cpp', ROOT / 'unit_test/lts_gravity_audit_hooks.h', instrumented]}
    (out / 'energy_summary.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2), flush=True)
    if any(result[label]['production_mismatches'] for label in ('legacy', 'conservative')):
        raise SystemExit('Diagnostic instrumentation changed production output')


if __name__ == '__main__':
    main()
