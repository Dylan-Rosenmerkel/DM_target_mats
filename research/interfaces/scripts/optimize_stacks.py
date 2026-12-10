"""Optimise SrSn2As2 -> Si stacks for charge collection with the charge-loss channels switched on.

Steps
1. Threshold scan: CCE of absorber | X versus the first abrupt step dE, for a clean interface and a misfit-relaxed one.
2. Stack search with grading: steps inside one alloy family cost no abrupt barrier (ifx.stack.search(graded=True)).
   Runs for Si(001) growth (the CCD) and, for comparison, Si(111) growth; every cubic layer shares the wafer orientation.
3. For the top stacks of each carrier, optimise three scenarios. All three include the losses: misfit traps from
   Matthews-Blakeslee relaxation, threading dislocations and WKB tunnelling.
     abrupt      thicknesses only
     engineered  + compositional grades at gradable interfaces + doping-gradient fields
     dipole      + doping interface dipoles <= 0.2 eV at abrupt interfaces (Capasso et al. 1985)
Writes results/opt_<target>.json and results/opt_<target>.md.

    python scripts/optimize_stacks.py [--target SrSn2As2] [--top 4] [--V 5] [--maxiter 20]
"""
import argparse
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from ifx import materials as M, optimize as O, stack as S, device1d as dd, lattice   # noqa: E402

RES = os.path.join(os.path.dirname(HERE), 'results')
SCEN = dict(abrupt=dict(allow_grading=False, allow_doping=False, max_dipole=0.0),
            engineered=dict(allow_grading=True, allow_doping=True, max_dipole=0.0),
            dipole=dict(allow_grading=True, allow_doping=True, max_dipole=0.2))


def threshold(by, target, T, V):
    A = by[target]
    rows = []
    for S_ in (4e2, 1e4, 7e5):
        for dE in (0.0, 0.02, 0.04, 0.06, 0.08, 0.10, 0.15, 0.20, 0.30):
            for car in ('e', 'h'):
                mu, m = (A.mu_e, A.me) if car == 'e' else (A.mu_h, A.mh)
                Ec, Ev = (A.Ec + dE, A.Ev) if car == 'e' else (A.Ec, A.Ev - dE)
                L = [dd.Layer('abs', 5, A.Ec, A.Ev, mu, 1e-6, m, A.eps), dd.Layer('X', 1, Ec, Ev, 1000, 1e-7, 0.3, 11.7)]
                r = dd.solve(L, car, T=T, V_drive=V, S_list=[S_], S_back=1e3)
                rows.append(dict(S=S_, dE=dE, carrier=car, cce=r.cce_absorber))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--target', default='SrSn2As2')
    ap.add_argument('--top', type=int, default=4)
    ap.add_argument('--V', type=float, default=5.0)
    ap.add_argument('--T', type=float, default=135.0)
    ap.add_argument('--maxiter', type=int, default=20)
    ap.add_argument('--absorber-um', type=float, default=5.0)
    a = ap.parse_args()
    mats = M.load()
    by = {m.name: m for m in mats}
    out = dict(threshold=threshold(by, a.target, a.T, a.V), runs=[], settings=vars(a))
    print('threshold scan done', flush=True)
    for orient in ('(001)', '(111)'):   # consistent growth orientation for every cubic layer (free mixing is unphysical)
        for car in ('e', 'h'):
            stacks, _ = S.search(mats, target=a.target, carrier=car, max_layers=3, graded=True, top=a.top,
                                 orientation=orient)
            mt = lattice.match(by[a.target], by['Si'])
            cands = [dict(layers=[a.target, 'Si'], steps=[dict(strain=mt['strain'] if mt else 0.05, vdw=False,
                                                                barrier=None, graded=False)])]
            cands += [dict(layers=s.layers, steps=s.steps) for s in stacks]
            for c in cands:
                names = c['layers']
                strains = [st.get('strain', 0.0) or 0.0 for st in c['steps']]
                vdws = [bool(st.get('vdw', False)) for st in c['steps']]
                first = c['steps'][0].get('barrier')
                for scen, kw in SCEN.items():
                    t0 = time.time()
                    d = O.optimise(by, names, carrier=car, strain_list=strains, vdw_list=vdws, absorber_um=a.absorber_um,
                                   T=a.T, V_drive=a.V, maxiter=a.maxiter, **kw)
                    bd = d.breakdown
                    row = dict(orientation=orient or 'any', carrier=car, stack=' / '.join(names), scenario=scen,
                               first_step_eV=first, cce=d.cce, thick_nm=[round(t * 1e3, 1) for t in d.thick_um[1:-1]],
                               grade_nm=[round(g * 1e3, 1) for g in d.grade_um],
                               decades={f'{k[0]}{k[1]}': round(v, 2) for k, v in d.decades.items()},
                               dipoles={str(k): round(v, 3) for k, v in d.extra.get('dipoles', {}).items()},
                               breakdown=bd, interfaces=d.extra.get('interfaces'), devices=d.extra.get('devices'),
                               seconds=round(time.time() - t0, 1))
                    out['runs'].append(row)
                    print(f"{row['orientation']:5s} {car} {row['stack']:50s} {scen:10s} CCE={d.cce:.3f} "
                          f"int={[round(x, 3) for x in bd.get('interfaces', [])]} bulk0={bd.get('bulk', [0])[0]:.3f} "
                          f"t={row['thick_nm']} g={row['grade_nm']} dip={row['dipoles']} ({row['seconds']} s)", flush=True)
                    json.dump(out, open(os.path.join(RES, f'opt_{a.target}.json'), 'w'), indent=1, default=float)
    write_md(out, a)


def write_md(out, a):
    L = [f"# Optimised stacks {a.target} -> Si, T = {a.T} K, V = {a.V} V, absorber {a.absorber_um} um\n",
         "## 1. How large may the first abrupt step out of the absorber be?\n",
         "CCE of absorber | X, where X sits dE higher for the carrier (5 V drive):\n",
         "| S at the interface (cm/s) | carrier | " + " | ".join(f"dE={x:.2f}" for x in sorted({r['dE'] for r in out['threshold']})) + " |",
         "|---|---|" + "---|" * len({r['dE'] for r in out['threshold']})]
    for S_ in sorted({r['S'] for r in out['threshold']}):
        for car in ('e', 'h'):
            rr = [r for r in out['threshold'] if r['S'] == S_ and r['carrier'] == car]
            L.append(f"| {S_:.0e} | {car} | " + " | ".join(f"{r['cce']:.3f}" for r in sorted(rr, key=lambda r: r['dE'])) + " |")
    L += ["\n## 2. Optimised stacks (losses on)\n",
          "int0 = recombination at the absorber/first-layer interface, bulk0 = in the absorber. "
          "Grades are per interface (0 = abrupt).\n",
          "| orientation | carrier | stack | first step (eV) | scenario | CCE | int0 | bulk0 | thick (nm) | grades (nm) | dipoles (eV) |",
          "|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in out['runs']:
        bd = r['breakdown']
        fs = '-' if r['first_step_eV'] is None else f"{r['first_step_eV']:.3f}"
        L.append(f"| {r['orientation']} | {r['carrier']} | {r['stack']} | {fs} | {r['scenario']} | {r['cce']:.3f} | "
                 f"{bd.get('interfaces', [0])[0]:.3f} | {bd.get('bulk', [0])[0]:.3f} | {r['thick_nm']} | {r['grade_nm']} | "
                 f"{r['dipoles'] or '-'} |")
    open(os.path.join(RES, f'opt_{a.target}.md'), 'w').write('\n'.join(L) + '\n')
    print('written', os.path.join(RES, f'opt_{a.target}.md'))


if __name__ == '__main__':
    main()
