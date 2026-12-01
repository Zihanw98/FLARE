#!/usr/bin/env python3
"""Audit completed Euler/SNEC comparisons and plot matched shock/profile diagnostics.

Uses the unchanged production Euler integrator. All new data go below --output.
Run compare_snec_thermal_bomb.py first with --integrator euler --gravity-type 1.
"""
import argparse
import concurrent.futures
import csv
import json
from pathlib import Path
import re
import subprocess
import numpy as np
import compare_snec_thermal_bomb as base

ROOT, CASE = base.ROOT, base.CASE
NAMES = ['snec_ideal','flare_exact','flare_hll','flare_exact_legacy','flare_hll_legacy']
LABELS = {'snec_ideal':'SNEC ideal', 'flare_exact':'FLARE Exact, conservative gravity',
          'flare_hll':'FLARE HLL, conservative gravity',
          'flare_exact_legacy':'FLARE Exact, legacy gravity',
          'flare_hll_legacy':'FLARE HLL, legacy gravity'}
COLORS = {'snec_ideal':'black','flare_exact':'#0072b2','flare_hll':'#d55e00',
          'flare_exact_legacy':'#0072b2','flare_hll_legacy':'#d55e00'}


def checked(cmd, cwd, log):
    with log.open('w') as stream:
        p=subprocess.run(list(map(str,cmd)),cwd=cwd,stdout=stream,stderr=subprocess.STDOUT)
    if p.returncode:
        raise RuntimeError(f'Command failed: {log}')


def audit(out):
    build=CASE/'.build'
    includes=sorted({p.parent for p in (ROOT/'src').rglob('*.cpp')}-{ROOT/'src/user'})
    obj=out/'energy_audit_driver.o'
    checked(['g++','-O3','-flto','-std=c++17','-Wall','-Wextra','-pedantic',
             '-include',CASE/'user_config.h','-I'+str(CASE),'-I'+str(ROOT/'third_party')]
            +['-I'+str(p) for p in includes]+['-c',ROOT/'unit_test/check_spherical_gravity_energy.cpp','-o',obj],
            ROOT,out/'audit_compile.log')
    objects=sorted(p for p in build.glob('.flare-*.o') if p.name!='.flare-framework-main.o')
    exe=out/'energy_audit'
    checked(['g++','-flto',obj]+objects+['-o',exe],ROOT,out/'audit_link.log')
    manifest=json.loads((out/'manifest.json').read_text())
    if base.source_hashes(ROOT/'src') != manifest['flare_sources']:
        raise RuntimeError('Framework differs from production manifest')
    names=[n for n in NAMES if n.startswith('flare') and n in manifest['results']]
    def evolve(name):
        work=out/('audit_'+name);work.mkdir(exist_ok=False)
        for file in ['initial_shells.dat','bomb.dat']:
            (work/file).symlink_to(out/name/file)
        text=(out/name/'parameters.txt').read_text()
        if not re.search(r'^time_integrator\s*=\s*euler\s*$',text,re.M):
            raise ValueError('Independent audit requires Euler')
        (work/'parameters.txt').write_text(text)
        checked([exe,'parameters.txt'],work,work/'run.log')
        with (work/'output/energy_audit.csv').open() as f:
            rows=list(csv.DictReader(f))
        result={
            'steps':int(rows[-1]['step']),'final_time_s':float(rows[-1]['time']),
            'max_abs_balance_over_bomb':max(abs(float(r['balance_residual'])) for r in rows)/base.ENERGY,
            'final_balance_over_bomb':float(rows[-1]['balance_residual'])/base.ENERGY,
            'injected_energy_over_bomb':float(rows[-1]['injected_energy'])/base.ENERGY,
            'boundary_energy_out_over_bomb':float(rows[-1]['boundary_energy_out'])/base.ENERGY,
            'sync_energy_added_over_bomb':float(rows[-1]['sync_energy_added'])/base.ENERGY,
            'min_internal_from_total':min(float(r['min_internal_from_total']) for r in rows),
            'min_pressure':min(float(r['min_pressure']) for r in rows),
        }
        mismatches=[]
        for p in sorted((out/name/'output').glob('*')):
            if not p.is_file():continue
            q=work/'output'/p.name
            if not q.exists() or p.read_bytes()!=q.read_bytes():mismatches.append(p.name)
        result['production_output_mismatches']=mismatches
        print(name,result,flush=True)
        return name,result
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
        results=dict(pool.map(evolve,names))
    (out/'comparison/energy_audit_summary.json').write_text(json.dumps(results,indent=2)+'\n')
    if any(r['production_output_mismatches'] for r in results.values()):
        raise RuntimeError('Audit trajectory differs from production')
    if base.source_hashes(ROOT/'src') != manifest['flare_sources']:
        raise RuntimeError('Framework source changed during audit')


def radial_l1(reference, other, outer):
    """Exact volume-weighted L1 for piecewise-constant profiles on union shell faces."""
    inner=max(reference['r'][0],other['r'][0])
    outer=min(outer,reference['r'][-1],other['r'][-1])
    faces=np.unique(np.r_[inner,outer,reference['r'],other['r']])
    faces=faces[(faces>=inner)&(faces<=outer)]
    middle=(faces[:-1]+faces[1:])/2
    weights=(faces[1:]-faces[:-1])*(faces[1:]**2+faces[1:]*faces[:-1]+faces[:-1]**2)
    indices=[np.searchsorted(f['r'],middle,side='right')-1 for f in [reference,other]]
    return {key:float(np.sum(weights*np.abs(other[key][indices[1]]-reference[key][indices[0]]))
                /np.sum(weights*np.abs(reference[key][indices[0]]))) for key in ['rho','v','p']}


def analyze(out):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    report=out/'comparison'
    summary=json.loads((report/'summary.json').read_text())
    manifest=json.loads((out/'manifest.json').read_text())
    names=[n for n in NAMES if n in summary]
    histories={n:np.genfromtxt(report/f'{n}_history.csv',delimiter=',',names=True) for n in names}
    frames={n:base.snec_frames(out/n) if n.startswith('snec') else base.flare_frames(out/n) for n in names}
    def value(name,t,key):
        h=histories[name];good=np.isfinite(h['shock_radius_cm'])
        if not np.any(good) or t<h['time_s'][good][0] or t>h['time_s'][good][-1]:return float('nan')
        return float(np.interp(t,h['time_s'][good],h[key][good]))
    times=[t for t in [1,3,10,30,100] if t<=manifest['t_end']]
    rows=[]
    for t in times:
        radius_ref=value('snec_ideal',t,'shock_radius_cm')
        for n in names:
            radius=value(n,t,'shock_radius_cm')
            rows.append([t,n,radius,100*(radius/radius_ref-1),value(n,t,'shock_mass_msun')])
    with (report/'shock_comparison.csv').open('w') as f:
        writer=csv.writer(f);writer.writerow(['time_s','run','shock_radius_cm','radius_vs_snec_percent','shock_mass_msun']);writer.writerows(rows)
    final_ref=summary['snec_ideal']['shock_radius_cm']
    norms={n:radial_l1(frames['snec_ideal'][-1],frames[n][-1],1.2*final_ref) for n in names if n!='snec_ideal'}
    speeds={n:(value(n,times[-1],'shock_radius_cm')-value(n,30,'shock_radius_cm'))/(times[-1]-30)
            for n in names if times[-1]>30}
    detail={'norm_definition':'Integral |f-F_snec| dV / integral |F_snec| dV on union radial faces, no shock alignment',
            'norm_outer_radius_cm':1.2*final_ref,'final_volume_weighted_profile_L1':norms,
            'mean_shock_speed_30_to_final_cms':speeds,'profiles':{}}
    fig,axes=plt.subplots(1,3,figsize=(15,4.8))
    for n in names:
        h=histories[n];good=np.isfinite(h['shock_radius_cm']);h=h[good]
        style='--' if n.endswith('legacy') else '-'
        alpha=.65 if n.endswith('legacy') else 1
        axes[0].plot(h['time_s'],h['shock_radius_cm']/1e10,style,color=COLORS[n],alpha=alpha,label=LABELS[n])
        axes[1].plot(h['time_s'],h['shock_mass_msun'],style,color=COLORS[n],alpha=alpha)
        if n!='snec_ideal':
            ref=np.array([value('snec_ideal',t,'shock_radius_cm') for t in h['time_s']])
            axes[2].plot(h['time_s'],100*(h['shock_radius_cm']/ref-1),style,color=COLORS[n],alpha=alpha)
    for ax,y in zip(axes,['Shock radius [1e10 cm]','Enclosed mass [Msun]','Radius difference from SNEC [%]']):
        ax.set(xlabel='Time [s]',ylabel=y);ax.grid(alpha=.2)
    axes[2].set_xlim(3,manifest['t_end']);axes[2].set_ylim(-6,6)
    axes[2].axhline(0,color='black',lw=.7)
    axes[0].legend(fontsize=7)
    fig.suptitle(f'CCSN thermal bomb | {manifest["model"]["active_cells"]} initial shells | FLARE Euler / SNEC ideal')
    fig.tight_layout();fig.savefig(report/'shock_comparison.png',dpi=180);plt.close(fig)
    # Show nearest saved frames, with their actual times in each legend.
    targets=[t for t in [10,30,100] if t<=manifest['t_end']]
    fig,axes=plt.subplots(3,len(targets),figsize=(5*len(targets),10),squeeze=False)
    for j,t in enumerate(targets):
        outer=1.25*value('snec_ideal',t,'shock_radius_cm')/1e10
        visible_values={'rho':[], 'p':[]}
        for n in ['snec_ideal','flare_exact','flare_hll']:
            f=min(frames[n],key=lambda f:abs(f['t']-t))
            detail['profiles'][f'{n}_{t}']=f['t']
            radius=np.cbrt((f['r'][:-1]**3+f['r'][1:]**3)/2)/1e10
            label=f'{LABELS[n]} ({f["t"]:.3f} s)'
            for i,key in enumerate(['rho','v','p']):
                y=f[key]/1e8 if key=='v' else f[key]
                axes[i,j].plot(radius,y,color=COLORS[n],label=label)
                if key!='v':
                    axes[i,j].set_yscale('log')
                    visible_values[key].extend(y[(radius<=outer)&(y>0)])
                axes[i,j].set_xlim(0,outer)
                axes[i,j].grid(alpha=.2)
        for i,key in [(0,'rho'),(2,'p')]:
            values=visible_values[key]
            axes[i,j].set_ylim(min(values)/1.5,max(values)*1.5)
        axes[0,j].set_title(f'Near {t:g} s');axes[0,j].legend(fontsize=6)
        axes[2,j].set_xlabel('Radius [1e10 cm]')
    for i,y in enumerate(['Density [g/cm3]','Velocity [1000 km/s]','Pressure [dyn/cm2]']):axes[i,0].set_ylabel(y)
    fig.tight_layout();fig.savefig(report/'profiles_over_time.png',dpi=180);plt.close(fig)
    (report/'profile_metrics.json').write_text(json.dumps(detail,indent=2)+'\n')
    if (report/'energy_audit_summary.json').exists():
        audits=json.loads((report/'energy_audit_summary.json').read_text())
        fig,axes=plt.subplots(1,2,figsize=(12,4.5))
        for n in names:
            if n not in audits:continue
            a=np.genfromtxt(out/('audit_'+n)/'output/energy_audit.csv',delimiter=',',names=True)
            ax=axes[1] if n.endswith('legacy') else axes[0]
            ax.plot(a['time'],a['balance_residual']/base.ENERGY,color=COLORS[n],label=LABELS[n])
        for ax,title in zip(axes,['Conservative gravity','Legacy gravity']):
            ax.set(title=title,xlabel='Time [s]',ylabel='(E + W - E0 - injected + boundary out) / bomb')
            ax.grid(alpha=.2);ax.legend(fontsize=7);ax.ticklabel_format(axis='y',style='sci',scilimits=(0,0))
        fig.tight_layout();fig.savefig(report/'energy_balance.png',dpi=180);plt.close(fig)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--audit',action='store_true')
    args=p.parse_args();out=args.output.resolve()
    if args.audit:audit(out)
    analyze(out)
