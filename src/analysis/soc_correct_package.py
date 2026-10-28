"""SOC-corrected variant of a response package (estimate): W(q, w) x f(w), f = smoothed ratio of the SOC and scalar joint DOS, both
scissored to the same gap (soc_jdos.py, constant matrix elements, spin-allowed pairs), Gaussian-smoothed over SMOOTH eV, joined
smoothly to 1 between 4 and 6 eV above the gap (beyond the reliable range; f-sum). Writes <package>_soc.mrp.h5, a material card
pointing to it, and runs the CCDarkSens C++ limits for the default yield variant, compared with the uncorrected limits.
Usage: python soc_correct_package.py WORKSPACE PACKAGE RATIO_JSON  ->  WORKSPACE/limits_soc.json, data/benchmarks/soc_correction_<name>.json
"""
import json, os, sys
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), os.path.join(ROOT, 'integrations', 'ccdarksens')]
from dmtargets.material_response import MaterialResponse
SMOOTH = 0.25

ws, pkg, rj = sys.argv[1:4]
d = json.load(open(rj)); w = np.array(d['omega_eV']); gap = d['gap_target_eV']
Js, Jo = np.array(d['scalar']['J']), np.array(d['soc']['J'])
k = np.exp(-0.5 * ((w[:, None] - w[None, :]) / SMOOTH) ** 2)
f = (k @ Jo) / np.maximum(k @ Js, 1e-30)
x = np.clip((w - gap - 4.0) / 2.0, 0, 1); f = (1 - x) * f + x                 # -> 1 between 4 and 6 eV above the gap
f = np.where(w < gap, f[np.searchsorted(w, gap)], f)
m = MaterialResponse.load(os.path.join(ws, pkg))
fac = np.interp(m.omega_eV, w, f, right=1.0)
m.elf = m.elf * fac[None, :]
m.notes = (m.notes + ' | ' if m.notes else '') + 'SOC correction (joint-DOS ratio estimate, soc_correct_package.py)'
out = os.path.join(ws, pkg.replace('.mrp.h5', '_soc.mrp.h5')); m.save(out)
card = json.load(open(os.path.join(ws, 'ccdarksens', f'{m.material}.card.json')))
card['response']['elf_h5'] = out; card['response']['source'] += ' | x SOC joint-DOS factor (estimate)'
cp = os.path.join(ws, 'ccdarksens', f'{m.material}_soc.card.json'); json.dump(card, open(cp, 'w'), indent=1)
from run_cpp_trial import run
from dmchain.stages import ANALYSES
L0 = json.load(open(os.path.join(ws, 'limits.json')))['limits']
grid = {'mchi_MeV': {'values': [round(v, 6) for v in np.geomspace(0.5, 1000, 30)]},
        'sigma_e_cm2': {'logspace': {'start_exp': -46, 'stop_exp': -26, 'num': 81, 'endpoint': True}}, 'format': {'mchi': '.6f', 'sigma': '.1e'}}
res = {}
for an, tmpl in ANALYSES.items():
    for med in ('heavy', 'light'):
        r = run(cp, f'{m.material}_soc_{an}_{med}', med, tmpl, workdir=os.path.join(ws, 'limits_soc', f'{an}_{med}'),
                out_json=os.path.join(ws, 'limits_soc', f'{an}_{med}.json'), grid=grid)['result']
        o = L0.get(f'{an}|{med}|cascade_mc')
        res[f'{an}|{med}'] = dict(mchi_MeV=r['mchi_MeV'], sigma_UL_cm2=r['sigma_UL_cm2'],
                                  soc_over_nosoc={f'{M:g}MeV': float(np.interp(M, r['mchi_MeV'], r['sigma_UL_cm2']) / np.interp(M, o['mchi_MeV'], o['sigma_UL_cm2']))
                                                  for M in (0.7, 1, 2, 5, 10, 100)} if o else None)
        print(an, med, res[f'{an}|{med}']['soc_over_nosoc'], flush=True)
json.dump(dict(factor_omega_eV=w.tolist(), factor=f.tolist(), limits=res), open(os.path.join(ws, 'limits_soc.json'), 'w'))
json.dump({k: v['soc_over_nosoc'] for k, v in res.items()}, open(os.path.join(ROOT, 'data', 'benchmarks', f'soc_correction_{m.material}.json'), 'w'), indent=1)
