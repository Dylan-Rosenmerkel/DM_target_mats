"""PCC background with the BACK-SIDE pattern acceptance (CCDarkSens patch 0006). The PCC template was folded with the signal's
depth-averaged P(pattern | n_e); back-side clusters are wider (sigma_xy ~ 1.43 px at z = d with A = 803.25, b = 6.5e-4, d = 670 um), so
fewer pass the compact patterns. Steps: (1) ccdarksens_pattern_signal_eff with the analysis config, depth uniform (check against the
shipped Efficiencies_patterns table) and depth in [d - 8, d] um (the PCC ramp + 3 um) -> data/pcc/eff_{uniform,back}.csv; (2) the 210Pb
PCC scans again with efficiency_csv = eff_back for the template. Both analyses run with observable_bins n_e (the 'pattern' label is the
CCDarkSens 1 kg-yr projection, n_e = 1-5; 'ne20' is n_e = 1-20): the accepted label for bin n_e is the isolated single pixel, so the
template efficiency is Eff(n_e, n_e). The ne20 analysis needs the back-side table to n_e = 20 (data/pcc/eff_back_ne20.csv).
Output: data/benchmarks/integration/cpp_scan_Si_<med>_<an>_pccpb210_backeff.json and printed ratios.
"""
import json, os, subprocess, sys, shutil
import numpy as np
R = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
I = os.path.join(R, 'integrations', 'ccdarksens'); sys.path.insert(0, I)
from run_cpp_trial import run, WORK, DE_EV, tn_tag, CCD   # noqa: E402
sys.path.insert(0, os.path.join(R, 'src'))
from dmtargets.transport import SI_DAMICM_45V     # noqa: E402
# PCC ramp width (default: user round 2, 3.1 um) and the diffusion used for the back-side table. Round 1 (w = 5, CCDarkSens' own A, b)
# keeps the untagged files; other settings carry _w<w>. Back-side window = ramp + 3 um. Measured diffusion (round 2): A 185, B 1.40e-3.
W = float(os.environ.get('PCC_W_UM', SI_DAMICM_45V['pcc_w_um']))
TAG = '' if W == 5.0 else f'_w{W:g}'
DIFF_BACK = None if W == 5.0 else dict(A_um2=SI_DAMICM_45V['A_um2'], b_umInv=SI_DAMICM_45V['b_umInv'])
APP = os.path.join(CCD, 'build', 'ccdarksens_pattern_signal_eff')
base_scan = json.load(open(os.path.join(WORK, 'Si_heavy_pattern_p100K_v2026-11-25', 'scan.json')))
d = float(base_scan['detector']['thickness_mm']) * 1000.0
NS = int(os.environ.get('NSIMS', 200000))
for tag, zr, nmax in (('uniform', None, 5), ('back' + TAG, (d - W - 3.0, d), 5), ('back_ne20' + TAG, (d - W - 3.0, d), 20)):
    out = os.path.join(R, 'data', 'pcc', f'eff_{tag}.csv')
    if os.path.exists(out):
        continue
    c = json.loads(json.dumps(base_scan))
    dif = c['response'].setdefault('efficiency_mc', {}).setdefault('diffusion', {})
    dif.update(A_um2=c['response']['efficiency_mc'].get('A_um2', 803.25), b_umInv=c['response']['efficiency_mc'].get('b_umInv', 6.5e-4),
               alpha=1.0, beta_per_keV=0.0)
    if zr:
        dif.update(z_min_um=zr[0], z_max_um=zr[1])
        if DIFF_BACK:
            dif.update(DIFF_BACK)
    w = os.path.join(WORK, f'eff_{tag}'); os.makedirs(w, exist_ok=True)
    cp = os.path.join(w, 'config.json'); json.dump(c, open(cp, 'w'), indent=1)
    r = subprocess.run([APP, cp, str(NS), w, str(nmax)], cwd=os.path.join(CCD, 'build'), capture_output=True, text=True)
    open(os.path.join(w, 'log.txt'), 'w').write(r.stdout + r.stderr)
    if r.returncode:
        raise RuntimeError(f'efficiency app failed ({tag}); see {w}/log.txt')
    shutil.copy(os.path.join(w, 'Efficiencies_patterns.csv'), out)
    if nmax > 5:                                        # keep CCDarkSens' n_e >= 6 full-acceptance convention (dmtargets.eff_tables)
        from dmtargets.eff_tables import apply_ne20_convention
        apply_ne20_convention(out, os.path.join(CCD, 'data', 'Efficiencies_patterns_Nsims1000000_DCTrue_alpha1_ne20.csv'))


def load(f):
    m = {}
    for l in open(f):
        p = l.strip().split(',')
        if len(p) >= 3 and p[0][:1].isdigit():
            m[(int(p[0]), int(p[1]))] = float(p[2])
    return m


u, b = load(os.path.join(R, 'data', 'pcc', 'eff_uniform.csv')), load(os.path.join(R, 'data', 'pcc', f'eff_back{TAG}.csv'))
ship = load(os.path.join(CCD, 'data', 'Efficiencies_patterns_Nsims1000000_DCTrue_alpha1.csv'))
roi = base_scan['experiment'].get('pattern_roi', [11, 21, 111, 31, 22, 211])
print('pattern, n_e: shipped / uniform (this MC) / back-side')
for p in roi:
    for ne in range(2, 6):
        if ship.get((p, ne), 0) > 1e-4 or b.get((p, ne), 0) > 1e-4:
            print(f'  {p:4d} {ne}: {ship.get((p, ne), 0):.4f} / {u.get((p, ne), 0):.4f} / {b.get((p, ne), 0):.4f}')
# The 1 kg-yr projection runs with experiment.observable_bins = "n_e" (roi_bins 1-5): the accepted label for bin n_e is the isolated
# single pixel holding all n_e electrons (pattern code == n_e), so eps(n_e) = Eff(n_e, n_e). That is the efficiency patch 0006 applies.
print('single-pixel (n_e-mode) efficiency, n_e: shipped / uniform (this MC) / back-side')
for ne in range(1, 6):
    print(f'  {ne}: {ship.get((ne, ne), 0):.4f} / {u.get((ne, ne), 0):.4f} / {b.get((ne, ne), 0):.4f}')
AN = {'pattern': ('scan_SrCd2Sb2_heavy_projection_1kgyear.json', f'eff_back{TAG}.csv'),
      'ne20': ('scan_SrCd2Sb2_ne20_dc1e3_1kgyear.json', f'eff_back_ne20{TAG}.csv')}
card = os.path.join(I, 'materials', 'Si_dmchain.json')
summary = {}
for an, (cfgname, effname) in AN.items():
    for med in ('light', 'heavy'):
        base = json.load(open(os.path.join(R, 'data', 'benchmarks', 'integration', f'cpp_scan_Si_{med}_{an}_p100K_v2026-11-25.json')))['result']
        up = json.load(open(os.path.join(R, 'data', 'benchmarks', 'integration', f'cpp_scan_Si_{med}_{an}_pccpb210{TAG}' + tn_tag() + '.json')))['result']
        lab = f'Si_{med}_{an}_pccpb210{TAG}_backeff' + tn_tag()
        f = os.path.join(R, 'data', 'benchmarks', 'integration', f'cpp_scan_{lab}.json')
        if not os.path.exists(f):
            s_ = json.load(open(os.path.join(I, 'configs', cfgname)))
            s_['backgrounds']['ne_templates'] = [{'csv': os.path.join(R, 'data', 'pcc', f'pcc_template_pb210{TAG}.csv'), 'scale': 1.0,
                                                  'efficiency_csv': os.path.join(R, 'data', 'pcc', effname)}]
            t = f'_pccpb210{TAG}_backeff_{an}.json'; json.dump(s_, open(os.path.join(I, 'configs', t), 'w'), indent=1)
            w = os.path.join(WORK, lab); os.makedirs(w, exist_ok=True)
            src = os.path.join(WORK, f'Si_{med}_rates_shared', f'rates_dE{DE_EV:g}'); dst = os.path.join(w, f'rates_dE{DE_EV:g}')
            if os.path.isdir(src) and not os.path.exists(dst):
                os.symlink(os.path.realpath(src), dst)
            run(card, lab, med, t, workdir=w, out_json=f, variant='p100K')
        r = json.load(open(f))['result']
        m = np.array(base['mchi_MeV']); x = np.array(base['sigma_UL_cm2']); y = np.array(r['sigma_UL_cm2']); yu = np.array(up['sigma_UL_cm2'])
        ok = (m > 0.3) & (x < 1e-27) & np.isfinite(y)
        summary[f'{med}_{an}'] = dict(backeff_median=float(np.median(y[ok] / x[ok])), backeff_max=float(np.max(y[ok] / x[ok])),
                                      signaleff_median=float(np.median(yu[ok] / x[ok])), signaleff_max=float(np.max(yu[ok] / x[ok])))
        print(f'{med:5s} {an:7s} 210Pb PCC: limit ratio with back-side acceptance median {summary[f"{med}_{an}"]["backeff_median"]:.2f} '
              f'(max {summary[f"{med}_{an}"]["backeff_max"]:.2f}); with signal acceptance {summary[f"{med}_{an}"]["signaleff_median"]:.2f} '
              f'(max {summary[f"{med}_{an}"]["signaleff_max"]:.2f})', flush=True)
json.dump(summary, open(os.path.join(R, 'data', 'pcc', f'pcc_backeff_ratios{TAG}' + tn_tag() + '.json'), 'w'), indent=1)
