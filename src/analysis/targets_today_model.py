"""Target materials with the 2026-11-26 detector model (queue 35).

The target chain workspaces in ~/work were lost in a container reset, but each target's committed copy (data/dmchain/<mat>/<tag>/) has
the material card, the large-q response package and the default (cascade) ionization table. The card's paths point into the old
workspace, so a remapped copy is written to ~/work/targets/<mat>/card.json and run through the same scan code as Si (run_cpp_trial).
Per target, analysis (projection n_e 1-5 / ne20) and mediator:
  default : CCDarkSens default counting, shipped acceptance  -> must reproduce the committed limits.json (validation, printed)
  today   : migration counting (patch 0007) + measured-diffusion acceptance (eff_signal_measured{,_ne20}.csv)
Si reference in the 'today' model: lewis2025 yield, migration + measured acceptance (4 extra Si scans).
Outputs: data/benchmarks/targets_today_model.json (all limits) and better_than_si_today.json (ratios at fixed masses, both models).
"""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..'))
    from dmtargets.paths import expand as dmt_expand
import copy, json, os, sys
import numpy as np
R = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
I = os.path.join(R, 'integrations', 'ccdarksens'); sys.path.insert(0, I)
from run_cpp_trial import run, WORK, DE_EV   # noqa: E402
B = os.path.join(R, 'data', 'benchmarks'); INT = os.path.join(B, 'integration')
TARGETS = {'SrCd2Sb2': 'SrCd2Sb2/tb09_k886_r2z_ecut100_soc', 'SrCd2As2': 'SrCd2As2/newmat', 'GaAs': 'GaAs/newmat',
           'SrSn2Sb2': 'SrSn2Sb2/densek_kp', 'SrSn2As2': 'SrSn2As2/densek_wan'}
AN = {'pattern_lowdc': ('scan_SrCd2Sb2_heavy_projection_1kgyear.json', 'eff_signal_measured.csv', 'pattern'),
      'ne20_dc1e3': ('scan_SrCd2Sb2_ne20_dc1e3_1kgyear.json', 'eff_signal_measured_ne20.csv', 'ne20')}
TW = dmt_expand('~/work/targets')


def card_for(mat, rel):
    d = os.path.join(R, 'data', 'dmchain', rel)
    c = json.load(open(os.path.join(d, f'{mat}.card.json')))
    lq = [f for f in os.listdir(d) if f.endswith('_lq.mrp.h5')][0]
    c['response']['elf_h5'] = os.path.join(d, lq)
    v = c['ionization']['variants']['cascade_mc']; v['table_csv'] = os.path.join(d, 'ionization_table.csv')
    c['ionization']['variants'] = {'cascade_mc': v}; c['ionization']['default'] = 'cascade_mc'
    os.makedirs(os.path.join(TW, mat), exist_ok=True)
    p = os.path.join(TW, mat, 'card.json'); json.dump(c, open(p, 'w'), indent=1)
    return p, json.load(open(os.path.join(d, 'limits.json')))['limits']


def scan(card, lab, med, an, today, masses, variant):
    out = os.path.join(TW, 'results', f'{lab}.json')
    if os.path.exists(out):
        return json.load(open(out))['result']
    os.makedirs(os.path.dirname(out), exist_ok=True)
    cfg, eff, _ = AN[an]
    s = json.load(open(os.path.join(I, 'configs', cfg)))
    if today:
        s['response']['ne_migration'] = True
        s['response'].setdefault('efficiency_mc', {})['efficiency_csv'] = os.path.join(R, 'data', 'pcc', eff)
    t = f'_tgt_{lab}.json'; json.dump(s, open(os.path.join(I, 'configs', t), 'w'), indent=1)
    grid = {'mchi_MeV': {'values': [round(float(x), 6) for x in masses]},
            'sigma_e_cm2': {'logspace': {'start_exp': -46, 'stop_exp': -20, 'num': 105, 'endpoint': True}},
            'format': {'mchi': '.6f', 'sigma': '.1e'}}
    w = os.path.join(WORK, 'tgt_' + lab); os.makedirs(w, exist_ok=True)
    shared = os.path.join(TW, lab.split('_')[0], f'rates_{med}')     # one rate set per target and mediator (same mass/sigma grid)
    dst = os.path.join(w, f'rates_dE{DE_EV:g}')
    if os.path.isdir(shared) and not os.path.exists(dst):
        os.symlink(shared, dst)
    r = run(card, lab, med, t, workdir=w, out_json=out, grid=grid, variant=variant)
    if not os.path.exists(shared) and os.path.isdir(dst) and not os.path.islink(dst):
        os.symlink(os.path.realpath(dst), shared)              # reuse this mediator's rate files for the other scans
    print('done', lab, flush=True)
    return r['result']


def curve(r, ceil):
    m, s = np.asarray(r['mchi_MeV'], float), np.asarray(r['sigma_UL_cm2'], float)
    ok = np.isfinite(s) & (s > 0) & (s < ceil)
    return m[ok], s[ok]


def at(c, m):
    x, y = c
    if not len(x) or m < x.min() or m > x.max():
        return None
    return float(np.exp(np.interp(np.log(m), np.log(x), np.log(y))))


res = {}
for mat, rel in TARGETS.items():
    card, old = card_for(mat, rel)
    for an in AN:
        for med in ('heavy', 'light'):
            key = f'{an}|{med}|cascade_mc'
            if not old.get(key):
                continue
            masses = old[key]['mchi_MeV']
            d = scan(card, f'{mat}_{an}_{med}_default', med, an, False, masses, 'cascade_mc')
            t = scan(card, f'{mat}_{an}_{med}_today', med, an, True, masses, 'cascade_mc')
            x, y = np.array(old[key]['sigma_UL_cm2'], float), np.array(d['sigma_UL_cm2'], float)
            ok = (x < 1e-21) & np.isfinite(y) & (y < 1e-21)
            print(f'{mat:9s} {an:13s} {med:5s} validation default/committed: median {np.median(y[ok]/x[ok]):.4f}', flush=True)
            res[f'{mat}|{an}|{med}'] = dict(default=d, today=t)
            json.dump(res, open(os.path.join(B, 'targets_today_model.json'), 'w'), indent=1)

# Si reference in the today model (lewis2025 yield)
card_si = os.path.join(I, 'materials', 'Si_dmchain.json')
si = {}
for an, (cfg, eff, an2) in AN.items():
    for med in ('heavy', 'light'):
        lab = f'Si_{med}_{an2}_lewis2025_mig_effmeas'
        f = os.path.join(INT, f'cpp_scan_{lab}.json')
        if not os.path.exists(f):
            s = json.load(open(os.path.join(I, 'configs', cfg)))
            s['response']['ne_migration'] = True
            s['response'].setdefault('efficiency_mc', {})['efficiency_csv'] = os.path.join(R, 'data', 'pcc', eff)
            t = f'_{lab}.json'; json.dump(s, open(os.path.join(I, 'configs', t), 'w'), indent=1)
            w = os.path.join(WORK, lab); os.makedirs(w, exist_ok=True)
            src = os.path.join(WORK, f'Si_{med}_rates_shared', f'rates_dE{DE_EV:g}'); dst = os.path.join(w, f'rates_dE{DE_EV:g}')
            if os.path.isdir(src) and not os.path.exists(dst):
                os.symlink(os.path.realpath(src), dst)
            run(card_si, lab, med, t, workdir=w, out_json=f, variant='lewis2025')
        si[(an, med, 'today')] = json.load(open(f))['result']
        si[(an, med, 'default')] = json.load(open(os.path.join(INT, f'cpp_scan_Si_{med}_{an2}_lewis2025_v2026-11-25.json')))['result']

M = [0.5, 1.0, 2.0, 5.0, 10.0, 100.0]
bt = dict(masses_MeV=M, note='Si reference: lewis2025 yield. default = CCDarkSens default counting + shipped acceptance; today = migration '
          '+ measured-diffusion acceptance (both Si and target)', ratios={})
for key, v in res.items():
    mat, an, med = key.split('|')
    row = {}
    for mode in ('default', 'today'):
        sc, tc = curve(si[(an, med, mode)], 0.99e-26), curve(v[mode], 1e-21)
        row[mode] = [None if (at(sc, m) is None or at(tc, m) is None) else at(sc, m) / at(tc, m) for m in M]
    bt['ratios'][key] = row
    fmt = lambda r: ' '.join('   -  ' if q is None else f'{q:6.2f}' for q in r)
    print(f'{mat:9s} {an:13s} {med:5s} default {fmt(row["default"])} | today {fmt(row["today"])}', flush=True)
json.dump(bt, open(os.path.join(B, 'better_than_si_today.json'), 'w'), indent=1)
