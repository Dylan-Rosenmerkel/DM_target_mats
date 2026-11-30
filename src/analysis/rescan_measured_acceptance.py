"""Queue 30 (2026-11-25): limits on a consistent footing with the user's MEASURED diffusion (A = 185 um^2, b = 1.40e-3 /um).

Needs data/pcc/eff_signal_measured{,_ne20}.csv (si_signal_eff_measured.py: CCDarkSens efficiency MC, projection settings, measured A/b).
 (a) Si with the measured yield (card variant lewis2025) and the measured-diffusion acceptance: pattern (n_e 1-5 projection) and ne20,
     light/heavy -> data/benchmarks/integration/cpp_scan_Si_<med>_<an>_lewis2025_effmeas.json
 (b) every target's chain scan (~/work/dmchain/<target>/limits/<an>_<med>_cascade_mc/scan.json) rerun with efficiency_csv replaced by
     the measured-diffusion table -> data/benchmarks/limits_measured_acceptance.json  {'<target>|<an>|<med>': {mchi_MeV, sigma_UL_cm2}}
 (c) kink check: Si p100K ne20 with a 4x finer sigma grid (the 1-MeV point is non-monotonic in the yield) -> cpp_scan_Si_<med>_ne20_p100K_finesigma.json
 (d) 'x better than Si' with both sides on the measured acceptance -> data/benchmarks/better_than_si_effmeas.json
Each step skips outputs that exist (resumable after a container reset).
"""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..'))
    from dmtargets.paths import expand as dmt_expand
import copy, json, os, subprocess, sys
import numpy as np
R = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
I = os.path.join(R, 'integrations', 'ccdarksens'); sys.path.insert(0, I)
from run_cpp_trial import run, WORK, DE_EV, CCD, ROOTPY, GRID   # noqa: E402
B = os.path.join(R, 'data', 'benchmarks'); INT = os.path.join(B, 'integration')
EFF = {'pattern': os.path.join(R, 'data', 'pcc', 'eff_signal_measured.csv'), 'ne20': os.path.join(R, 'data', 'pcc', 'eff_signal_measured_ne20.csv')}
CFG = {'pattern': 'scan_SrCd2Sb2_heavy_projection_1kgyear.json', 'ne20': 'scan_SrCd2Sb2_ne20_dc1e3_1kgyear.json'}
CHAIN_AN = {'pattern_lowdc': 'pattern', 'ne20_dc1e3': 'ne20'}
TARGETS = {'SrCd2Sb2': 'SrCd2Sb2/tb09_k886_r2z_ecut100_soc', 'SrCd2As2': 'SrCd2As2/newmat', 'GaAs': 'GaAs/newmat',
           'SrSn2Sb2': 'SrSn2Sb2/densek_kp', 'SrSn2As2': 'SrSn2As2/densek_wan'}
card = os.path.join(I, 'materials', 'Si_dmchain.json')
GCODE = ("import ROOT, json, sys\nf = ROOT.TFile.Open(sys.argv[1]); g = f.Get('upper_limit_sigma_e_mchi_graph')\n"
         "print(json.dumps({'mchi_MeV': [g.GetPointX(i) for i in range(g.GetN())], 'sigma_UL_cm2': [g.GetPointY(i) for i in range(g.GetN())]}))")


def si_scan(lab, med, an, variant, eff=None, grid=None):
    f = os.path.join(INT, f'cpp_scan_{lab}.json')
    if os.path.exists(f):
        return
    s = json.load(open(os.path.join(I, 'configs', CFG[an])))
    if eff:
        s['response'].setdefault('efficiency_mc', {})['efficiency_csv'] = eff
    t = f'_{lab}.json'; json.dump(s, open(os.path.join(I, 'configs', t), 'w'), indent=1)
    w = os.path.join(WORK, lab); os.makedirs(w, exist_ok=True)
    src = os.path.join(WORK, f'Si_{med}_rates_shared', f'rates_dE{DE_EV:g}'); dst = os.path.join(w, f'rates_dE{DE_EV:g}')
    if grid is None and os.path.isdir(src) and not os.path.exists(dst):
        os.symlink(os.path.realpath(src), dst)
    run(card, lab, med, t, workdir=w, out_json=f, variant=variant, grid=grid)
    print('done', lab, flush=True)


# (a) Si, measured yield + measured acceptance
for an in ('pattern', 'ne20'):
    for med in ('light', 'heavy'):
        si_scan(f'Si_{med}_{an}_lewis2025_effmeas', med, an, 'lewis2025', EFF[an])

# (b) targets with the measured acceptance
outp = os.path.join(B, 'limits_measured_acceptance.json')
res = json.load(open(outp)) if os.path.exists(outp) else {}
for t, d in TARGETS.items():
    for an, an2 in CHAIN_AN.items():
        for med in ('light', 'heavy'):
            key = f'{t}|{an}|{med}'
            if key in res:
                continue
            src = dmt_expand(f'~/work/dmchain/{d}/limits/{an}_{med}_cascade_mc/scan.json')
            if not os.path.exists(src):
                print('missing', src, flush=True); continue
            s = json.load(open(src))
            s['response'].setdefault('efficiency_mc', {})['efficiency_csv'] = EFF[an2]
            w = os.path.join(WORK, 'meas_acc', f'{t}_{an}_{med}'); os.makedirs(w, exist_ok=True)
            s['run']['outdir'] = os.path.join(w, 'out'); s['run']['label'] = f'measacc_{t}_{an}_{med}'
            sp = os.path.join(w, 'scan.json'); json.dump(s, open(sp, 'w'), indent=1)
            r = subprocess.run([os.path.join(CCD, 'build', 'ccdarksens_scan_generic'), sp], cwd=os.path.join(CCD, 'build'), capture_output=True, text=True)
            open(os.path.join(w, 'scan.log'), 'w').write(r.stdout + r.stderr)
            if r.returncode:
                print('FAILED', key, flush=True); continue
            rf = [os.path.join(dp, x) for dp, _, fs in os.walk(os.path.join(w, 'out')) for x in fs if x.endswith('.root')]
            p = subprocess.run([ROOTPY, '-c', GCODE, rf[0]], capture_output=True, text=True)
            res[key] = json.loads(p.stdout.strip().splitlines()[-1])
            json.dump(res, open(outp, 'w'), indent=1)
            print('done', key, flush=True)

# (c) kink check: finer sigma grid
g = copy.deepcopy(GRID); g['sigma_e_cm2']['logspace']['num'] = 321
for med in ('heavy', 'light'):
    si_scan(f'Si_{med}_ne20_p100K_finesigma', med, 'ne20', 'p100K', None, grid=g)

# (d) better than Si, both on the measured acceptance
CEIL = 1e-21; M = [0.5, 1.0, 2.0, 5.0, 10.0, 100.0]


def curve(r, ceil=CEIL):
    m, s = np.asarray(r['mchi_MeV'], float), np.asarray(r['sigma_UL_cm2'], float)
    ok = np.isfinite(s) & (s > 0) & (s < ceil)
    return m[ok], s[ok]


def at(c, m):
    x, y = c
    if not len(x) or m < x.min() or m > x.max():
        return None
    return float(np.exp(np.interp(np.log(m), np.log(x), np.log(y))))


bt = dict(masses_MeV=M, note='Si: measured yield (lewis2025) + measured-diffusion acceptance; targets: chain yield + same acceptance', ratios={})
for key, r in res.items():
    t, an, med = key.split('|')
    sf = os.path.join(INT, f'cpp_scan_Si_{med}_{CHAIN_AN[an]}_lewis2025_effmeas.json')
    if not os.path.exists(sf):
        continue
    si = curve(json.load(open(sf))['result'], 0.99e-26); c = curve(r)
    bt['ratios'][key] = [None if (at(si, m) is None or at(c, m) is None) else at(si, m) / at(c, m) for m in M]
    print(key, ['-' if v is None else round(v, 2) for v in bt['ratios'][key]], flush=True)
json.dump(bt, open(os.path.join(B, 'better_than_si_effmeas.json'), 'w'), indent=1)
print('queue 30 analysis done', flush=True)
