"""Consistent acceptance treatment in CCDarkSens' n_e mode (2026-11-26, patches 0006 fix + 0007).

CCDarkSens' n_e mode gives the signal eps(n_e) = clamp(sum over accepted single-pixel labels L of Eff(L, n_e)): an event that splits
(e.g. a 2 e- cloud seen as an isolated 1 e- pixel) is still counted in its TRUE bin. Patch 0006 first gave a background template only
the diagonal Eff(n_e, n_e) -> signal and template were treated differently (the back-side PCC suppression was overstated). Fixed: the
template now uses the same sum rule. Patch 0007 adds response.ne_migration = true: signal AND templates are folded through the
migration matrix M(n | n_e) = Eff(code n, n_e) (a split event lands in the bin it is seen in; n_e > 5: 'count every cluster' identity).
Steps (each skips existing outputs):
 (0) validation: default mode reproduces the committed Si heavy pattern baseline (signal path unchanged) -> abort otherwise;
 (1) migration-mode Si baselines (p100K; pattern = 1 kg-yr projection n_e 1-5, ne20) x light/heavy;
 (2) 210Pb PCC (w = 3.1 um, linear; and the physics profile) with the back-side table, default rule and migration mode;
 (3) summary -> data/pcc/pcc_consistent_ratios.json (limit ratios with / without PCC, both modes; migration / default baseline).
"""
import json, os, sys
import numpy as np
R = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
I = os.path.join(R, 'integrations', 'ccdarksens'); sys.path.insert(0, I)
from run_cpp_trial import run, WORK, DE_EV, tn_tag   # noqa: E402
INT = os.path.join(R, 'data', 'benchmarks', 'integration')
card = os.path.join(I, 'materials', 'Si_dmchain.json')
CFG = {'pattern': ('scan_SrCd2Sb2_heavy_projection_1kgyear.json', 'eff_back_w3.1.csv'),
       'ne20': ('scan_SrCd2Sb2_ne20_dc1e3_1kgyear.json', 'eff_back_ne20_w3.1.csv')}
TPL = {'lin': 'pcc_template_pb210_w3.1.csv', 'phys': 'pcc_template_pb210_physprof.csv',
       'floor0.01': 'pcc_template_pb210_floor0.01.csv', 'floor0.03': 'pcc_template_pb210_floor0.03.csv'}   # pcc_surface_floor.py


EFFMEAS = bool(os.environ.get('EFFMEAS'))      # signal acceptance from the user's measured diffusion (si_signal_eff_measured.py)
EFFTAB = {'pattern': os.path.join(R, 'data', 'pcc', 'eff_signal_measured.csv'), 'ne20': os.path.join(R, 'data', 'pcc', 'eff_signal_measured_ne20.csv')}


def scan(lab, med, an, migration=False, tpl=None):
    if EFFMEAS:
        lab = lab + '_effmeas'
    if tpl:
        lab = lab + tn_tag()
    f = os.path.join(INT, f'cpp_scan_{lab}.json')
    if not os.path.exists(f):
        s = json.load(open(os.path.join(I, 'configs', CFG[an][0])))
        if EFFMEAS:
            s['response'].setdefault('efficiency_mc', {})['efficiency_csv'] = EFFTAB[an]
        if migration:
            s['response']['ne_migration'] = True
        if tpl:
            s['backgrounds']['ne_templates'] = [{'csv': os.path.join(R, 'data', 'pcc', TPL[tpl]), 'scale': 1.0,
                                                  'efficiency_csv': os.path.join(R, 'data', 'pcc', CFG[an][1])}]
        t = f'_{lab}.json'; json.dump(s, open(os.path.join(I, 'configs', t), 'w'), indent=1)
        w = os.path.join(WORK, lab); os.makedirs(w, exist_ok=True)
        src = os.path.join(WORK, f'Si_{med}_rates_shared', f'rates_dE{DE_EV:g}'); dst = os.path.join(w, f'rates_dE{DE_EV:g}')
        if os.path.isdir(src) and not os.path.exists(dst):
            os.symlink(os.path.realpath(src), dst)
        run(card, lab, med, t, workdir=w, out_json=f, variant='p100K')
        print('done', lab, flush=True)
    return np.array(json.load(open(f))['result']['sigma_UL_cm2']), np.array(json.load(open(f))['result']['mchi_MeV'])


# (0) validation of the rebuilt binary (default mode, signal path untouched)
v, m = scan('Si_heavy_pattern_p100K_validate0007', 'heavy', 'pattern')
ref = np.array(json.load(open(os.path.join(INT, 'cpp_scan_Si_heavy_pattern_p100K_v2026-11-25.json')))['result']['sigma_UL_cm2'])
ok = ref < 1e-27
q = v[ok] / ref[ok]
print(f'validation (default mode vs committed): median {np.median(q):.6f}, range {q.min():.6f}-{q.max():.6f}', flush=True)
if not EFFMEAS and (abs(np.median(q) - 1) > 1e-3 or q.max() - q.min() > 1e-2):   # with EFFMEAS the acceptance differs by design
    sys.exit('validation FAILED: default-mode limits changed')

out = {}
for an in CFG:
    for med in ('light', 'heavy'):
        base_d = np.array(json.load(open(os.path.join(INT, f'cpp_scan_Si_{med}_{an}_p100K_v2026-11-25.json')))['result']['sigma_UL_cm2'])
        base_m, m = scan(f'Si_{med}_{an}_p100K_mig', med, an, migration=True)
        ok = (m > 0.3) & (base_d < 1e-27) & np.isfinite(base_m) & (base_m < 0.99e-26)
        row = dict(migration_over_default_baseline=float(np.median(base_m[ok] / base_d[ok])))
        for tpl in (TPL if os.environ.get('WITH_FLOORS') else ('lin', 'phys')):
            yd, _ = scan(f'Si_{med}_{an}_pcc_{tpl}_sumrule', med, an, tpl=tpl)
            ym, _ = scan(f'Si_{med}_{an}_pcc_{tpl}_mig', med, an, migration=True, tpl=tpl)
            row[f'{tpl}_default_rule'] = float(np.median(yd[ok] / base_d[ok])); row[f'{tpl}_default_rule_max'] = float(np.max(yd[ok] / base_d[ok]))
            row[f'{tpl}_migration'] = float(np.median(ym[ok] / base_m[ok])); row[f'{tpl}_migration_max'] = float(np.max(ym[ok] / base_m[ok]))
        out[f'{med}_{an}'] = row
        print(f'{med:5s} {an:7s}', json.dumps({k: round(v_, 3) for k, v_ in row.items()}), flush=True)
name = 'pcc_consistent_ratios' + ('_floors' if os.environ.get('WITH_FLOORS') else '') + ('_effmeas' if EFFMEAS else '')
json.dump(out, open(os.path.join(R, 'data', 'pcc', name + tn_tag() + '.json'), 'w'), indent=1)
