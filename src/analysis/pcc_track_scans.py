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
# Normalization of the PCC template in the likelihood (CCDarkSens patch 0008, run.template_nuisance). 'shared' (the only option before
# 2026-11-30) put ONE free scale on dark current + PCC: the PCC shape then calibrates the dark-current scale, which can make the limit
# STRONGER at low mass (x0.2 at 0.5 MeV) and understates the weakening near 1 MeV. 'fixed' (default): PCC at its predicted
# normalization, the scale stays on the dark current. 'free': PCC with its own unconstrained normalization (pessimistic bound).
TN = os.environ.get('TEMPLATE_NUISANCE', 'fixed')
TSFX = SFX + ('' if TN == 'shared' else f'_tn{TN}')
JOBS = int(os.environ.get('DMT_SCAN_JOBS', '1'))
TASKS = []
for an, (cfg, backeff, sigeff) in CFG.items():
    for med in ('light', 'heavy'):
        for mode in ('default', 'today'):
            for prof in PROFS:
                TASKS.append((an, cfg, backeff, sigeff, med, mode, prof))


def label(an, med, mode, prof):
    return f'Si_{med}_{an}_pcctrack{TSFX}_{prof}_{mode}'


def scan(task):
    an, cfg, backeff, sigeff, med, mode, prof = task
    lab = label(an, med, mode, prof)
    f = os.path.join(INT, f'cpp_scan_{lab}.json')
    if os.path.exists(f):
        return
    s = json.load(open(os.path.join(I, 'configs', cfg)))
    if mode == 'today':
        s['response']['ne_migration'] = True
        s['response'].setdefault('efficiency_mc', {})['efficiency_csv'] = os.path.join(R, 'data', 'pcc', sigeff)
    s['backgrounds']['ne_templates'] = [{'csv': os.path.join(R, 'data', 'pcc', (f'pcc_template_pb210_track{SFX}_{prof}.csv' if PREFIX == 'pb210' else f'pcc_template_{PREFIX}_track{SFX.replace("_" + PREFIX, "", 1)}_{prof}.csv')),
                                          'scale': 1.0, 'efficiency_csv': os.path.join(R, 'data', 'pcc', backeff)}]
    s['run']['template_nuisance'] = TN
    t = f'_{lab}.json'; json.dump(s, open(os.path.join(I, 'configs', t), 'w'), indent=1)
    w = os.path.join(WORK, lab); os.makedirs(w, exist_ok=True)
    src = os.path.join(WORK, f'Si_{med}_rates_shared', f'rates_dE{DE_EV:g}'); dst = os.path.join(w, f'rates_dE{DE_EV:g}')
    if os.path.isdir(src) and not os.path.exists(dst):
        os.symlink(os.path.realpath(src), dst)
    run(card, lab, med, t, workdir=w, out_json=f, variant='p100K')


if __name__ == '__main__':
    todo = [t for t in TASKS if not os.path.exists(os.path.join(INT, f'cpp_scan_{label(t[0], t[4], t[5], t[6])}.json'))]
    if JOBS > 1 and len(todo) > 1:
        from multiprocessing import Pool
        with Pool(min(JOBS, len(todo))) as pool:
            pool.map(scan, todo, chunksize=1)
    else:
        for t in todo:
            scan(t)
    out = {}
    for an, cfg, backeff, sigeff, med, mode, prof in TASKS:
        base = os.path.join(INT, f'cpp_scan_Si_{med}_{an}_p100K_' + ('v2026-11-25' if mode == 'default' else 'mig_effmeas') + '.json')
        x = np.array(json.load(open(base))['result']['sigma_UL_cm2']); m = np.array(json.load(open(base))['result']['mchi_MeV'])
        y = np.array(json.load(open(os.path.join(INT, f'cpp_scan_{label(an, med, mode, prof)}.json')))['result']['sigma_UL_cm2'])
        ok = (m > 0.3) & (x < 0.99e-26) & np.isfinite(y)
        r = y[ok] / x[ok]
        out[f'{med}_{an}_{prof}_{mode}'] = dict(median=float(np.median(r)), max=float(np.max(r)), min=float(np.min(r)),
                                                 m_at_min=float(m[ok][np.argmin(r)]), template_nuisance=TN)
        print(f'{med:5s} {an:7s} {prof:22s} {mode:7s} [{TN}] limit x{np.median(r):.2f} (min x{np.min(r):.2f} at {m[ok][np.argmin(r)]:.2f} MeV, '
              f'max x{np.max(r):.2f})', flush=True)
    json.dump(out, open(os.path.join(R, 'data', 'pcc', f'pcc_track_ratios{TSFX}.json'), 'w'), indent=1)
