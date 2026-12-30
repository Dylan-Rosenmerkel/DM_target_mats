"""Signal pattern acceptance with the user's MEASURED diffusion (round 2, VSUB 45.1 V: A = 185 um^2, b = 1.40e-3 /um, z_max = 669 um).

The shipped CCDarkSens tables (Efficiencies_patterns_Nsims1000000_DCTrue_alpha1[_ne20].csv) use A = 803.25, b = 6.5e-4, i.e.
sigma(mid-depth) ~ 0.94 px against the measured 0.72 px. A narrower cloud keeps more of the n_e electrons in one pixel, so the
single-pixel signal acceptance Eff(n_e, n_e) should rise. Steps:
 (1) ccdarksens_pattern_signal_eff with each analysis' own resolved config (projection: n_e <= 5; ne20: n_e <= 20), depth uniform in
     [0, 669] um, A/b replaced -> data/pcc/eff_signal_measured{,_ne20}.csv (same readout noise, DC, classifier, alpha = 1);
 (2) Si limits (p100K, light/heavy) with efficiency_mc.efficiency_csv = that table: baseline, and with the back-surface 210Pb PCC
     template (w = 3.1 um, back-side table eff_back{,_ne20}_w3.1.csv);
 (3) ratios vs the shipped-table baselines -> data/pcc/signal_eff_measured_ratios.json.
"""
import json, os, subprocess, sys, shutil
import numpy as np
R = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
I = os.path.join(R, 'integrations', 'ccdarksens'); sys.path.insert(0, I); sys.path.insert(0, os.path.join(R, 'src'))
from run_cpp_trial import run, WORK, DE_EV, tn_tag, CCD   # noqa: E402
from dmtargets.transport import SI_DAMICM_45V     # noqa: E402
APP = os.path.join(CCD, 'build', 'ccdarksens_pattern_signal_eff')
NS = int(os.environ.get('NSIMS', 1000000))
A, B, ZMAX = SI_DAMICM_45V['A_um2'], SI_DAMICM_45V['b_umInv'], SI_DAMICM_45V['thickness_um']
AN = {'pattern': ('scan_SrCd2Sb2_heavy_projection_1kgyear.json', 5, '', 'eff_back_w3.1.csv'),
      'ne20': ('scan_SrCd2Sb2_ne20_dc1e3_1kgyear.json', 20, '_ne20', 'eff_back_ne20_w3.1.csv')}


def load(f):
    m = {}
    for l in open(f):
        p = l.strip().split(',')
        if len(p) >= 3 and p[0][:1].isdigit():
            m[(int(p[0]), int(p[1]))] = float(p[2])
    return m


card = os.path.join(I, 'materials', 'Si_dmchain.json')
INT = os.path.join(R, 'data', 'benchmarks', 'integration')


def ensure_baseline(med):
    """After a container reset ~/work/ccd_trial is gone: regenerate the p100K projection baseline (its resolved scan.json is the template
    for the efficiency MC, and its rate files become Si_<med>_rates_shared). The limits must reproduce the committed
    cpp_scan_Si_<med>_pattern_p100K_v2026-11-25.json (rebuild check, printed)."""
    lab = f'Si_{med}_pattern_p100K_v2026-11-25'
    w = os.path.join(WORK, lab)
    if not os.path.exists(os.path.join(w, 'scan.json')):
        chk = os.path.join(INT, f'cpp_scan_Si_{med}_pattern_p100K_rebuild_check.json')
        run(card, lab, med, AN['pattern'][0], workdir=w, out_json=chk, variant='p100K')
        ref = np.array(json.load(open(os.path.join(INT, f'cpp_scan_{lab}.json')))['result']['sigma_UL_cm2'])
        new_ = np.array(json.load(open(chk))['result']['sigma_UL_cm2'])
        ok = (ref < 1e-27) & np.isfinite(new_)
        print(f'rebuild check {med}: limit ratio new/committed median {np.median(new_[ok] / ref[ok]):.4f}, '
              f'range {np.min(new_[ok] / ref[ok]):.4f}-{np.max(new_[ok] / ref[ok]):.4f}', flush=True)
    shared = os.path.join(WORK, f'Si_{med}_rates_shared')
    if not os.path.exists(os.path.join(shared, f'rates_dE{DE_EV:g}')):
        os.makedirs(shared, exist_ok=True)
        os.symlink(os.path.realpath(os.path.join(w, f'rates_dE{DE_EV:g}')), os.path.join(shared, f'rates_dE{DE_EV:g}'))


for med in ('heavy', 'light'):
    ensure_baseline(med)

tables = {}
for an, (cfgname, nmax, sfx, _) in AN.items():
    out = os.path.join(R, 'data', 'pcc', f'eff_signal_measured{sfx}.csv'); tables[an] = out
    if os.path.exists(out):
        continue
    # both shipped tables (n_e <= 5 and <= 20) were generated with the projection's settings (DC 4.1e-4 e/pix/yr, readout 0.16 e-):
    # generate both from that config so only A and b change (the ne20 analysis config has readout 0.21 and DC 0 in efficiency_mc)
    c = json.load(open(os.path.join(WORK, 'Si_heavy_pattern_p100K_v2026-11-25', 'scan.json')))
    emc = c['response']['efficiency_mc']
    dif = emc.setdefault('diffusion', {})
    dif.update(A_um2=A, b_umInv=B, alpha=emc.get('alpha', 1.0), beta_per_keV=emc.get('beta_per_keV', 0.0), z_min_um=0.0, z_max_um=ZMAX)
    emc.update(A_um2=A, b_umInv=B)
    w = os.path.join(WORK, f'eff_signal_measured{sfx}'); os.makedirs(w, exist_ok=True)
    cp = os.path.join(w, 'config.json'); json.dump(c, open(cp, 'w'), indent=1)
    r = subprocess.run([APP, cp, str(NS), w, str(nmax)], cwd=os.path.join(CCD, 'build'), capture_output=True, text=True)
    open(os.path.join(w, 'log.txt'), 'w').write(r.stdout + r.stderr)
    if r.returncode:
        raise RuntimeError(f'efficiency app failed ({an}); see {w}/log.txt')
    shutil.copy(os.path.join(w, 'Efficiencies_patterns.csv'), out)
    if nmax > 5:                                        # keep CCDarkSens' n_e >= 6 full-acceptance convention (dmtargets.eff_tables)
        from dmtargets.eff_tables import apply_ne20_convention
        apply_ne20_convention(out, os.path.join(CCD, 'data', 'Efficiencies_patterns_Nsims1000000_DCTrue_alpha1_ne20.csv'))

ship = load(os.path.join(CCD, 'data', 'Efficiencies_patterns_Nsims1000000_DCTrue_alpha1.csv'))
new = load(tables['pattern'])
print('single-pixel signal acceptance Eff(n_e, n_e): shipped (A 803, b 6.5e-4) / measured (A 185, b 1.40e-3)')
for ne in range(1, 6):
    print(f'  {ne}: {ship.get((ne, ne), 0):.4f} / {new.get((ne, ne), 0):.4f}  (x{new.get((ne, ne), 0) / max(ship.get((ne, ne), 1e-12), 1e-12):.2f})')

summary = {}
for an, (cfgname, nmax, sfx, backeff) in AN.items():
    for med in ('light', 'heavy'):
        old = json.load(open(os.path.join(R, 'data', 'benchmarks', 'integration', f'cpp_scan_Si_{med}_{an}_p100K_v2026-11-25.json')))['result']
        res = {}
        for case in ('base', 'pcc'):
            lab = f'Si_{med}_{an}_effmeas_{case}' + (tn_tag() if case == 'pcc' else '')
            f = os.path.join(R, 'data', 'benchmarks', 'integration', f'cpp_scan_{lab}.json')
            if not os.path.exists(f):
                s = json.load(open(os.path.join(I, 'configs', cfgname)))
                s['response'].setdefault('efficiency_mc', {})['efficiency_csv'] = tables[an]
                if case == 'pcc':
                    s['backgrounds']['ne_templates'] = [{'csv': os.path.join(R, 'data', 'pcc', 'pcc_template_pb210_w3.1.csv'), 'scale': 1.0,
                                                          'efficiency_csv': os.path.join(R, 'data', 'pcc', backeff)}]
                t = f'_effmeas_{case}_{an}.json'; json.dump(s, open(os.path.join(I, 'configs', t), 'w'), indent=1)
                w = os.path.join(WORK, lab); os.makedirs(w, exist_ok=True)
                src = os.path.join(WORK, f'Si_{med}_rates_shared', f'rates_dE{DE_EV:g}'); dst = os.path.join(w, f'rates_dE{DE_EV:g}')
                if os.path.isdir(src) and not os.path.exists(dst):
                    os.symlink(os.path.realpath(src), dst)
                run(card, lab, med, t, workdir=w, out_json=f, variant='p100K')
            res[case] = json.load(open(f))['result']
        m = np.array(old['mchi_MeV']); x = np.array(old['sigma_UL_cm2'])
        yb = np.array(res['base']['sigma_UL_cm2']); yp = np.array(res['pcc']['sigma_UL_cm2'])
        ok = (m > 0.3) & (x < 1e-27) & np.isfinite(yb) & np.isfinite(yp)
        q = yb[ok] / x[ok]
        summary[f'{med}_{an}'] = dict(new_over_shipped_median=float(np.median(q)), new_over_shipped_min=float(q.min()),
                                      new_over_shipped_max=float(q.max()), pcc_ratio_median=float(np.median(yp[ok] / yb[ok])),
                                      pcc_ratio_max=float(np.max(yp[ok] / yb[ok])),
                                      mchi_MeV=[float(v) for v in m[ok]], ratio_per_mass=[float(v) for v in q])
        d = summary[f'{med}_{an}']
        print(f'{med:5s} {an:7s}: limit (measured diffusion) / limit (shipped table) median {d["new_over_shipped_median"]:.3f} '
              f'(range {d["new_over_shipped_min"]:.3f}-{d["new_over_shipped_max"]:.3f}); 210Pb PCC ratio {d["pcc_ratio_median"]:.2f} '
              f'(max {d["pcc_ratio_max"]:.2f})', flush=True)
json.dump(summary, open(os.path.join(R, 'data', 'pcc', 'signal_eff_measured_ratios' + tn_tag() + '.json'), 'w'), indent=1)
