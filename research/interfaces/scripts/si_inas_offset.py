"""Si | InAs valence-band offset from the explicit (110) superlattice, against the ionization-potential route and experiment,
and the reverse-bias verdict for an InAs backside absorber on a Si CCD.

    dEv(InAs - Si) = [PBE superlattice, natural, results/dft_offsets.json: (AlAs - Si) + (InAs - AlAs), or the direct
                      Si|InAs stack when it is not metallic (at the mean lattice it is: see qe_offset.py, "Limit")]
                     + [dSOC(InAs) - dSOC(Si)]            (bulk spin-orbit shift of the VBM, results/dft_ip.json)
                     + [dEv_HSE(InAs) - dEv_HSE(Si)]       (bulk hybrid-functional shift, results/dft_hse_edges.json)
    hole drop = -dEv;   inj = Ec(InAs) - Ev(Si) = Eg_lowT(InAs) + dEv;   pass(T): hole drop >= 0 and inj >= phi_min(T)

The superlattice is computed with scalar-relativistic PBE (PseudoDojo NC) and the corrections with the bulk runs, which is
the standard way of adding SOC and quasiparticle-type shifts to a ground-state lineup. Writes results/si_inas_offset.{json,md}.
"""
from __future__ import annotations

import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)
from ifx import lowT                                # noqa: E402
from backside_candidates import EG_LOWT            # noqa: E402

RES = os.path.join(ROOT, 'results')
EXPT = {'Bjork et al., APL 97, 163501 (2010), Si-InAs nanowire Esaki diodes (magnitude)': 0.13,
        'Brenneis et al., ACS Nano (2015), arXiv:1510.01143, phi_B - V_oc': 0.02}


def pick(rows, A, B):
    s = [r for r in rows if r['A'] == A and r['B'] == B and r.get('orientation') == '110' and r.get('apar_mode') == 'mean'
         and not r.get('cB_scale')]
    return s[-1] if s else None


def main():
    rows = json.load(open(os.path.join(RES, 'dft_offsets.json')))
    direct = pick(rows, 'Si', 'InAs')
    legs = pick(rows, 'Si', 'AlAs'), pick(rows, 'AlAs', 'InAs')
    routes, notes = {}, []
    if direct and not direct.get('broken_gap'):
        routes['direct superlattice (natural, site-potential strain correction)'] = direct['dEv']
        routes['direct superlattice (core route)'] = direct['dEv_core_route']
    elif direct:
        notes.append(f"direct Si|InAs superlattice skipped: strained band edges overlap by {direct['band_overlap']:.2f} eV (metallic in PBE)")
    if all(legs):
        for leg in legs:
            if leg.get('broken_gap'):
                notes.append(f"WARNING: {leg['A']}|{leg['B']} edges overlap by {leg['band_overlap']:.2f} eV")
        routes['AlAs bridge: (AlAs - Si) + (InAs - AlAs), natural'] = legs[0]['dEv'] + legs[1]['dEv']
        routes['AlAs bridge, core route'] = legs[0]['dEv_core_route'] + legs[1]['dEv_core_route']
    if not routes:
        sys.exit('no usable Si|InAs superlattice result in results/dft_offsets.json yet (need Si|AlAs and AlAs|InAs (110), mean)')
    ip = json.load(open(os.path.join(RES, 'dft_ip.json')))
    hse = json.load(open(os.path.join(RES, 'dft_hse_edges.json')))
    dsoc = ip['InAs']['dSOC_VBM'] - ip['Si']['dSOC_VBM']
    dhse = hse['InAs']['dEv'] - hse['Si']['dEv']
    eg = EG_LOWT['InAs']
    out = dict(direct=direct, legs=[l for l in legs if l], dSOC=dsoc, dHSE=dhse, Eg_lowT=eg, notes=notes,
               phi_min={T: lowT.phi_min(T) for T in (10, 40)}, routes={})
    for name, d in routes.items():
        dev = d + dsoc + dhse
        inj = eg + dev
        out['routes'][name] = dict(dEv_PBE=d, dEv=dev, hole_drop=-dev, inj=inj,
                                   **{f'pass_{T}K': bool(-dev >= 0 and inj >= lowT.phi_min(T)) for T in (10, 40)})
    ipr = ip['InAs']['Ev_vac'] - ip['Si']['Ev_vac'] + dhse          # IP route already includes SOC (PBE+SOC slabs)
    out['ip_route'] = dict(dEv=ipr, hole_drop=-ipr, inj=eg + ipr)
    out['experiment_hole_drop'] = EXPT
    json.dump(out, open(os.path.join(RES, 'si_inas_offset.json'), 'w'), indent=1)

    L = ['# Si | InAs valence-band offset and reverse-bias verdict', '']
    for sl in [direct] + list(legs):
        if not sl:
            continue
        L.append(f"- {sl['A']}|{sl['B']} (110), {sl['nA']}+{sl['nB']} cells, a_par {sl['a_par']:.3f} A (PBE {sl['a_A']:.3f} / "
                 f"{sl['a_B']:.3f}): natural {sl['dEv']:+.3f}, core route {sl['dEv_core_route']:+.3f}, strained "
                 f"{sl['dEv_strained']:+.3f} eV; strain corrections {sl['ref']['A']['Delta']:+.3f} / {sl['ref']['B']['Delta']:+.3f} eV; "
                 f"flatness {sl['flat_A']:.3f} / {sl['flat_B']:.3f} eV; band overlap {sl.get('band_overlap', float('nan')):+.2f} eV")
    L += [f'- {n}' for n in notes]
    L += ['', f'Corrections: SOC {dsoc:+.3f} eV, HSE06 {dhse:+.3f} eV. Eg(InAs, low T) {eg:.3f} eV; phi_min 10 K '
          f"{lowT.phi_min(10):.2f}, 40 K {lowT.phi_min(40):.2f} eV.", '',
          '| route | dEv PBE | dEv final | hole drop | Ec(InAs) - Ev(Si) | 10 K | 40 K |', '|---|---|---|---|---|---|---|']
    for name, r in out['routes'].items():
        L.append(f"| {name} | {r['dEv_PBE']:+.3f} | {r['dEv']:+.3f} | {r['hole_drop']:+.3f} | {r['inj']:+.3f} | "
                 f"{'pass' if r['pass_10K'] else 'fail'} | {'pass' if r['pass_40K'] else 'fail'} |")
    r = out['ip_route']
    L.append(f"| ionization potentials (Si(111)-H vs InAs(110)) | | {r['dEv']:+.3f} | {r['hole_drop']:+.3f} | {r['inj']:+.3f} | | |")
    for k, v in EXPT.items():
        L.append(f'| experiment: {k} | | {-v:+.3f} | {v:+.3f} | {eg - v:+.3f} | | |')
    open(os.path.join(RES, 'si_inas_offset.md'), 'w').write('\n'.join(L) + '\n')
    print('\n'.join(L))


if __name__ == '__main__':
    main()
