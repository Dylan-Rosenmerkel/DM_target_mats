"""Interface pipeline driver: database -> pair screening -> stack search -> charge-collection model.

    python scripts/pipeline.py db                 # write results/materials_db.csv (all materials, edges, chi source)
    python scripts/pipeline.py pairs [--ref Si]   # every material against a reference: offsets, type, lattice match
    python scripts/pipeline.py stacks [--target SrSn2As2] [--carrier e|h|both] [--max-layers 3] [--max-strain 0.04]
    python scripts/pipeline.py cce   [--target SrSn2As2] [--carrier e]   # collection efficiency of the best stacks
    python scripts/pipeline.py all

Everything lands in research/interfaces/results/ (csv/json/md). Band offsets use the electron-affinity rule unless a DFT
offset exists in results/dft_offsets.json (dft/qe_offset.py), which then overrides the pair.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
RES = os.path.join(ROOT, 'results')

from ifx.materials import load, by_name, calibrate_butler_ginley      # noqa: E402
from ifx.align import offset, load_overrides                           # noqa: E402
from ifx.lattice import match                                          # noqa: E402
from ifx.stack import search                                           # noqa: E402
from ifx import device1d as dev                                        # noqa: E402


def mats():
    load_overrides(os.path.join(RES, 'dft_offsets.json'))
    return load()


def cmd_db(a):
    M = mats()
    off, rms, rows = calibrate_butler_ginley(M)
    with open(os.path.join(RES, 'materials_db.csv'), 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['name', 'struct', 'a_A', 'Eg_eV', 'chi_eV', 'chi_unc', 'chi_source', 'Ec_eV', 'Ev_eV', 'eps', 'vdw', 'note'])
        for m in M:
            w.writerow([m.name, m.struct, m.a, f'{m.Eg:.3f}', f'{m.chi:.3f}', f'{m.chi_unc or 0:.2f}', m.chi_source,
                        f'{m.Ec:.3f}', f'{m.Ev:.3f}', m.eps, m.vdw, m.note])
    with open(os.path.join(RES, 'butler_ginley_calibration.json'), 'w') as f:
        json.dump(dict(offset=off, rms=rms, rows=rows), f, indent=1)
    print(f'{len(M)} materials; Butler-Ginley calibration offset {off:+.2f} eV, rms {rms:.2f} eV over {len(rows)} rows')


def cmd_pairs(a):
    M = mats()
    B = by_name(M)
    R = B[a.ref]
    rows = []
    for m in M:
        if m.name == a.ref:
            continue
        o = offset(R, m)
        mt = match(m, R, only=None if a.orientation == 'any' else {a.orientation, '(0001)'})
        rows.append(dict(name=m.name, struct=m.struct, Eg=m.Eg, dEc=o.dEc, dEv=o.dEv, type=o.kind, unc=o.unc, source=o.source,
                         strain=(mt['strain'] if mt else None), facets=(f"{mt['facetA']}/{mt['facetB']}" if mt else ''),
                         area=(mt['area'] if mt else None), vdw=m.vdw))
    rows.sort(key=lambda r: (r['strain'] if r['strain'] is not None else 9, abs(r['dEc'])))
    path = os.path.join(RES, f'pairs_{a.ref}.csv')
    with open(path, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        for r in rows:
            w.writerow({k: (f'{v:.4f}' if isinstance(v, float) else v) for k, v in r.items()})
    print(f'wrote {path} ({len(rows)} rows)')


def cmd_stacks(a):
    M = mats()
    out = {}
    carriers = ['e', 'h'] if a.carrier == 'both' else [a.carrier]
    md = [f'# Stacks {a.target} -> Si{a.orientation} (max {a.max_layers} intermediate layers, max strain {100 * a.max_strain:.0f}%)\n']
    for car in carriers:
        st, cands = search(M, target=a.target, end='Si', carrier=car, max_layers=a.max_layers, max_strain=a.max_strain,
                           top=a.top, orientation=None if a.orientation == 'any' else a.orientation)
        out[car] = [dict(layers=s.layers, key=s.key, steps=s.steps) for s in st]
        md.append(f'\n## carrier {car} ({len(cands)} candidates in the band-edge window)\n')
        md.append('key = (largest barrier eV, summed barriers eV, number of materials, largest strain)\n')
        for s in st:
            md.append(f"\n**{' | '.join(s.layers)}**  key {s.key}\n```\n{s.table()}\n```\n")
    json.dump(out, open(os.path.join(RES, f'stacks_{a.target}.json'), 'w'), indent=1, default=float)
    open(os.path.join(RES, f'stacks_{a.target}.md'), 'w').write(''.join(md))
    print(''.join(md))


def cce_case(B, names, thick, carrier, graded=None, **kw):
    Ls = dev.layers_from_stack(B, names, thick, carrier=carrier, tau=kw.pop('tau', 1e-6), graded=graded)
    r = dev.solve(Ls, carrier=carrier, **kw)
    return r


def cmd_cce(a):
    M = mats()
    B = by_name(M)
    sj = os.path.join(RES, f'stacks_{a.target}.json')
    if not os.path.exists(sj):
        sys.exit('run the stacks step first')
    stacks = json.load(open(sj))[a.carrier]
    t_abs, t_mid, t_si = a.absorber_um, a.layer_um, 0.5
    cases = [('direct', [a.target, 'Si'], None)]
    for i, s in enumerate(stacks[:3]):
        cases.append((f'stack{i + 1} abrupt', s['layers'], None))
        cases.append((f'stack{i + 1} graded', s['layers'], [False] + [True] * (len(s['layers']) - 2) + [False]))
    # ideal: one graded layer running linearly from the target's edges to Si's (upper bound for any stack)
    cases.append(('ideal linear grade', [a.target, 'Si0.5Ge0.5', 'Si'], [False, True, False]))
    grid = dict(V=[1.0, 5.0, 20.0], tau=[1e-9, 1e-7, 1e-5], S=[1e2, 1e4, 1e6])
    rows = []
    for label, names, graded in cases:
        t_layer = a.grade_um if (graded or label == 'ideal linear grade') else t_mid
        th = [t_abs] + [t_layer] * (len(names) - 2) + [t_si]
        if label == 'ideal linear grade':
            th = [t_abs, a.grade_um * 3, t_si]
        for V in grid['V']:
            for tau in grid['tau']:
                for S in grid['S']:
                    r = cce_case(B, names, th, a.carrier, graded=graded, T=a.T, V_drive=V, S_int=S, S_back=S, tau=tau)
                    rows.append(dict(case=label, stack=' | '.join(names), V=V, tau=tau, S=S, cce=r.cce_absorber,
                                     cce_min=r.cce_min))
    path = os.path.join(RES, f'cce_{a.target}_{a.carrier}.csv')
    with open(path, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    # compact summary: mid operating point
    print(f'CCE (absorber-averaged), carrier {a.carrier}, T {a.T} K, absorber {t_abs} um, layers {t_mid} um')
    print(f"{'case':24s} {'V':>5s} {'tau':>7s} {'S':>7s}  cce")
    for r in rows:
        if r['S'] == 1e4 and r['tau'] == 1e-7:
            print(f"{r['case']:24s} {r['V']:5.1f} {r['tau']:7.0e} {r['S']:7.0e}  {r['cce']:.4f}")
    print('wrote', path)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('step', choices=['db', 'pairs', 'stacks', 'cce', 'all'])
    ap.add_argument('--ref', default='Si')
    ap.add_argument('--target', default='SrSn2As2')
    ap.add_argument('--carrier', default='e')
    ap.add_argument('--max-layers', type=int, default=3)
    ap.add_argument('--max-strain', type=float, default=0.04)
    ap.add_argument('--top', type=int, default=8)
    ap.add_argument('--orientation', default='(001)', help="Si wafer facet for cubic layers ('any' = free)")
    ap.add_argument('--T', type=float, default=135.0)
    ap.add_argument('--absorber-um', type=float, default=5.0)
    ap.add_argument('--layer-um', type=float, default=0.05, help='thickness of each abrupt intermediate layer')
    ap.add_argument('--grade-um', type=float, default=0.3, help='thickness of each graded intermediate layer')
    a = ap.parse_args()
    os.makedirs(RES, exist_ok=True)
    if a.step in ('db', 'all'):
        cmd_db(a)
    if a.step in ('pairs', 'all'):
        cmd_pairs(a)
        a2 = argparse.Namespace(**vars(a)); a2.ref = a.target
        cmd_pairs(a2)
    if a.step in ('stacks', 'all'):
        a2 = argparse.Namespace(**vars(a)); a2.carrier = 'both' if a.step == 'all' else a.carrier
        cmd_stacks(a2)
    if a.step in ('cce', 'all'):
        for car in (['e', 'h'] if a.step == 'all' else [a.carrier]):
            a2 = argparse.Namespace(**vars(a)); a2.carrier = car
            cmd_cce(a2)


if __name__ == '__main__':
    main()
