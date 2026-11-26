"""Si limits with the 210Pb TRACK templates (pcc_track_mc.py), default rule and migration + measured acceptance, both analyses and
mediators; profiles linear 3.1 um, physics, physics + 3 % floor. -> data/pcc/pcc_track_ratios.json (limit ratios to the no-PCC baselines
of the same mode)."""
import json, os, sys
import numpy as np
R = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
I = os.path.join(R, 'integrations', 'ccdarksens'); sys.path.insert(0, I)
from run_cpp_trial import run, WORK, DE_EV   # noqa: E402
INT = os.path.join(R, 'data', 'benchmarks', 'integration'); card = os.path.join(I, 'materials', 'Si_dmchain.json')
CFG = {'pattern': ('scan_SrCd2Sb2_heavy_projection_1kgyear.json', 'eff_back_w3.1.csv', 'eff_signal_measured.csv'),
       'ne20': ('scan_SrCd2Sb2_ne20_dc1e3_1kgyear.json', 'eff_back_ne20_w3.1.csv', 'eff_signal_measured_ne20.csv')}
SFX = ('' if os.environ.get('TRACK_MODEL', 'csda') == 'csda' else '_' + os.environ['TRACK_MODEL']) + \
      ('' if os.environ.get('PB_SOURCE', 'si') == 'si' else '_' + os.environ['PB_SOURCE'])
PSET = os.environ.get('PROFILE_SET', 'std')
SFX += '' if PSET == 'std' else '_' + PSET
_td = float(os.environ.get('T_DEAD_UM', 0.9))
SFX += '' if os.environ.get('PB_SOURCE', 'si') == 'si' or _td == 0.9 else f'_dead{_td:g}'
_PF = {'cce': 'cce_models.json', 'ppc': 'cce_ppc.json', 'h4': 'cce_h4_manybody.json', 'pdiff': 'cce_pdiff.json'}
PROFS = (('linear3.1', 'phys', 'phys_floor0.03') if PSET == 'std' else
         tuple(json.load(open(os.path.join(R, 'data', 'pcc', _PF[PSET])))['cce']))
PREFIX = os.environ.get('TPL_PREFIX', 'pb210')       # 'pbbi' = 210Pb + 210Bi (pcc_bi210_mc.py)
if PREFIX != 'pb210':
    SFX = '_' + PREFIX + SFX
out = {}
for an, (cfg, backeff, sigeff) in CFG.items():
    for med in ('light', 'heavy'):
        for mode in ('default', 'today'):
            base = os.path.join(INT, f'cpp_scan_Si_{med}_{an}_p100K_' + ('v2026-11-25' if mode == 'default' else 'mig_effmeas') + '.json')
            x = np.array(json.load(open(base))['result']['sigma_UL_cm2']); m = np.array(json.load(open(base))['result']['mchi_MeV'])
            for prof in PROFS:
                lab = f'Si_{med}_{an}_pcctrack{SFX}_{prof}_{mode}'
                f = os.path.join(INT, f'cpp_scan_{lab}.json')
                if not os.path.exists(f):
                    s = json.load(open(os.path.join(I, 'configs', cfg)))
                    if mode == 'today':
                        s['response']['ne_migration'] = True
                        s['response'].setdefault('efficiency_mc', {})['efficiency_csv'] = os.path.join(R, 'data', 'pcc', sigeff)
                    s['backgrounds']['ne_templates'] = [{'csv': os.path.join(R, 'data', 'pcc', (f'pcc_template_pb210_track{SFX}_{prof}.csv' if PREFIX == 'pb210' else f'pcc_template_{PREFIX}_track{SFX.replace("_" + PREFIX, "", 1)}_{prof}.csv')),
                                                          'scale': 1.0, 'efficiency_csv': os.path.join(R, 'data', 'pcc', backeff)}]
                    t = f'_{lab}.json'; json.dump(s, open(os.path.join(I, 'configs', t), 'w'), indent=1)
                    w = os.path.join(WORK, lab); os.makedirs(w, exist_ok=True)
                    src = os.path.join(WORK, f'Si_{med}_rates_shared', f'rates_dE{DE_EV:g}'); dst = os.path.join(w, f'rates_dE{DE_EV:g}')
                    if os.path.isdir(src) and not os.path.exists(dst):
                        os.symlink(os.path.realpath(src), dst)
                    run(card, lab, med, t, workdir=w, out_json=f, variant='p100K')
                y = np.array(json.load(open(f))['result']['sigma_UL_cm2'])
                ok = (m > 0.3) & (x < 0.99e-26) & np.isfinite(y)
                out[f'{med}_{an}_{prof}_{mode}'] = dict(median=float(np.median(y[ok] / x[ok])), max=float(np.max(y[ok] / x[ok])))
                print(f'{med:5s} {an:7s} {prof:15s} {mode:7s} 210Pb tracks: limit x{np.median(y[ok]/x[ok]):.2f} (max x{np.max(y[ok]/x[ok]):.2f})', flush=True)
                json.dump(out, open(os.path.join(R, 'data', 'pcc', f'pcc_track_ratios{SFX}.json'), 'w'), indent=1)
