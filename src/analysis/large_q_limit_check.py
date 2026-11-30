"""Effect of the large-q impulse-approximation (IA) tail on the CCDarkSens Si LIMITS (physics audit B-O1, 2026-11-27).

large_q_spectrum_check.py found the IA tail (production settings) close to QCDark2 in total rate but not bin by bin. For the heavy
mediator the first energy bin (n_e = 1) is 1.4-1.6x QCDark2's and bins 4-6 swing 0.1-2.2x, compensated at higher energy. Here both
versions go through the full CCDarkSens chain (elf backend, p100K yield, 1 kg-yr):
  full : QCDark2 Si table (q to 47 A^-1)
  tail : the same table cut at 5 A^-1 (our DFT range) + the production IA tail (binding 'measured', match 'none')
for the heavy and light mediators, pattern projection and n_e = 1-20 analysis. Output: data/benchmarks/large_q_limit_check.json
(cpp scans in data/benchmarks/integration/cpp_scan_Si_lqcheck_*.json).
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
from dmtargets.material_response import from_qcdark2   # noqa: E402
from dmtargets.large_q import extend_large_q            # noqa: E402
from run_cpp_trial import run                           # noqa: E402

QD = os.path.join(os.environ.get('QCDARK2_DIR', dmt_expand('~/work/ext/qcdark2')), 'dielectric_functions', 'composite')
W = dmt_expand('~/work/lq_limit'); os.makedirs(W, exist_ok=True)
ANALYSES = {'pattern': 'scan_SrCd2Sb2_heavy_projection_1kgyear.json', 'ne20': 'scan_SrCd2Sb2_ne20_dc1e3_1kgyear.json'}


def main():
    full = from_qcdark2(os.path.join(QD, 'Si_comp.h5'), 'Si', E_gap_eV=1.11)
    cut = from_qcdark2(os.path.join(QD, 'Si_comp.h5'), 'Si', E_gap_eV=1.11)
    k = cut.q_invA <= 5.0
    cut.q_invA, cut.elf, cut.eps_re, cut.eps_im = cut.q_invA[k], cut.elf[k], None, None
    tail = extend_large_q(cut, q_max_invA=float(full.q_invA[-1]), symbols=['Si', 'Si'], match='none', binding_eV='measured')
    base = json.load(open(os.path.join(I, 'materials', 'Si_dmchain.json')))
    cards = {}
    for lab, m in (('full', full), ('tail', tail)):
        p = m.save(os.path.join(W, f'Si_qcdark2_{lab}.mrp.h5'))
        c = copy.deepcopy(base)
        c['response']['elf_h5'] = os.path.abspath(p)
        c['response']['source'] = f'QCDark2 Si composite table, {lab} (large_q_limit_check.py)'
        for v in c['ionization']['variants'].values():       # card paths are relative to the card's own directory
            if not v['table_csv'].startswith('@') and not os.path.isabs(v['table_csv']):
                v['table_csv'] = os.path.abspath(os.path.join(I, 'materials', v['table_csv']))
        cp = os.path.join(W, f'Si_lqcheck_{lab}.json'); json.dump(c, open(cp, 'w'), indent=1); cards[lab] = cp
    out = dict(doc=__doc__.split('Output')[0].strip(), results={})
    for med in ('heavy', 'light'):
        for an, tpl in ANALYSES.items():
            r = {}
            for lab, cp in cards.items():
                label = f'Si_lqcheck_{lab}_{med}_{an}'
                res = run(cp, label, mediator=med, scan_template=tpl, workdir=os.path.join(W, label))
                d = json.load(open(os.path.join(ROOT, 'data', 'benchmarks', 'integration', f'cpp_scan_{label}.json')))['result']
                r[lab] = (np.array(d['mchi_MeV']), np.array(d['sigma_UL_cm2'], dtype=float))
            m = r['full'][0]
            ratio = r['tail'][1] / r['full'][1]
            out['results'][f'{med}|{an}'] = dict(mchi_MeV=m.tolist(), sigma_full=r['full'][1].tolist(), sigma_tail=r['tail'][1].tolist(),
                                                 tail_over_full=ratio.tolist())
            sel = [i for i, x in enumerate(m) if x in m[::5]]
            print(f'{med:5s} {an:7s} sigma_UL tail/full: ' + ' '.join(f'{m[i]:g}:{ratio[i]:.2f}' for i in sel if np.isfinite(ratio[i])),
                  flush=True)
    json.dump(out, open(os.path.join(ROOT, 'data', 'benchmarks', 'large_q_limit_check.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
