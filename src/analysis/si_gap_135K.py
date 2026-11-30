"""Si limits with the band gap at the operating temperature (135 K) instead of room temperature. 2026-11-27.

The production Si card (integrations/ccdarksens/materials/Si_dmchain.json) scissors the loss function to E_g = 1.11 eV (300 K). The
DAMIC-M CCDs run at 135 K, where Varshni gives E_g = 1.170 - 4.73e-4 T^2/(T + 636) = 1.159 eV. A rigid scissor moves every
transition energy by the gap change, so the 135 K package is the production loss function shifted by Delta = +0.049 eV in omega
(W(q, omega) -> W(q, omega - Delta), zero below the new gap); the screening change from the scissor is neglected (sub-percent).
Both cards go through the same CCDarkSens chain (p100K yield, 1 kg-yr, pattern projection and n_e = 1-20 analysis, heavy and light).
Output: data/benchmarks/si_gap_135K.json (cpp scans data/benchmarks/integration/cpp_scan_Si_gap{111,116}_*.json)
"""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..'))
    from dmtargets.paths import expand as dmt_expand
import copy, json, os, sys
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
I = os.path.join(ROOT, 'integrations', 'ccdarksens')
sys.path[:0] = [os.path.join(ROOT, 'src'), I]
from dmtargets.material_response import MaterialResponse   # noqa: E402
from run_cpp_trial import run                              # noqa: E402

T = 135.0
EG_T = 1.170 - 4.73e-4 * T ** 2 / (T + 636.0)
W = dmt_expand('~/work/si_gap'); os.makedirs(W, exist_ok=True)
ANALYSES = {'pattern': 'scan_SrCd2Sb2_heavy_projection_1kgyear.json', 'ne20': 'scan_SrCd2Sb2_ne20_dc1e3_1kgyear.json'}


def main():
    base = json.load(open(os.path.join(I, 'materials', 'Si_dmchain.json')))
    src = os.path.abspath(os.path.join(I, 'materials', base['response']['elf_h5']))
    m0 = MaterialResponse.load(src)
    eg0 = float(base['band_gap_eV']['value'])
    d = EG_T - eg0
    m1 = MaterialResponse.load(src)
    w = m1.omega_eV
    m1.elf = np.array([np.where(w >= EG_T, np.interp(w - d, w, row, left=0.0), 0.0) for row in m0.elf])
    m1.E_gap_eV = EG_T
    m1.scissor_eV = float(m1.scissor_eV or 0.0) + d
    m1.notes = (m1.notes or '') + f' | rigid shift +{d:.4f} eV to E_g({T:g} K) = {EG_T:.4f} eV (si_gap_135K.py)'
    for a in ('eps_re', 'eps_im'):
        if getattr(m1, a, None) is not None:
            setattr(m1, a, None)
    p1 = m1.save(os.path.join(W, 'Si_135K.mrp.h5'))
    cards = {}
    for lab, eg, p in (('gap111', eg0, src), ('gap116', EG_T, p1)):
        c = copy.deepcopy(base)
        c['band_gap_eV'] = dict(value=float(eg), source=('300 K (production card)' if lab == 'gap111' else f'Varshni at {T:g} K'))
        c['response']['elf_h5'] = os.path.abspath(p)
        for v in c['ionization']['variants'].values():
            if not v['table_csv'].startswith('@') and not os.path.isabs(v['table_csv']):
                v['table_csv'] = os.path.abspath(os.path.join(I, 'materials', v['table_csv']))
        cp = os.path.join(W, f'Si_{lab}.json'); json.dump(c, open(cp, 'w'), indent=1); cards[lab] = cp
    out = dict(doc=__doc__.split('Output')[0].strip(), E_gap_300K=eg0, E_gap_135K=EG_T, results={})
    for med in ('heavy', 'light'):
        for an, tpl in ANALYSES.items():
            r = {}
            for lab, cp in cards.items():
                label = f'Si_{lab}_{med}_{an}'
                run(cp, label, mediator=med, scan_template=tpl, workdir=os.path.join(W, label))
                dd = json.load(open(os.path.join(ROOT, 'data', 'benchmarks', 'integration', f'cpp_scan_{label}.json')))['result']
                r[lab] = (np.array(dd['mchi_MeV']), np.array(dd['sigma_UL_cm2'], dtype=float))
            mm = r['gap111'][0]; ratio = r['gap116'][1] / r['gap111'][1]
            out['results'][f'{med}|{an}'] = dict(mchi_MeV=mm.tolist(), sigma_gap111=r['gap111'][1].tolist(),
                                                 sigma_gap116=r['gap116'][1].tolist(), ratio_116_over_111=ratio.tolist())
            fin = np.isfinite(r['gap111'][1]); fin2 = np.isfinite(r['gap116'][1])
            print(f"{med:5s} {an:7s}: lightest mass with a limit {mm[fin].min():.3g} -> {mm[fin2].min():.3g} MeV; ratio 116/111 at "
                  + ' '.join(f'{x:.3g}:{y:.2f}' for x, y in zip(mm, ratio) if np.isfinite(y) and x in mm[::4]), flush=True)
    json.dump(out, open(os.path.join(ROOT, 'data', 'benchmarks', 'si_gap_135K.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
