"""PCC with the user's PHYSICS collection profile instead of the linear ramp (2026-11-26).

The user's SIMS-anchored physics model of the back contact (ISDP phosphorus tail -> drift-diffusion -> Donolato collection) gives
eta = 10/50/90 % at 1.7/3.1/4.0 um below the back surface. A Gumbel profile eta = 1 - exp(-exp((z' - mu)/beta)) matches the three
points to 0.01 um (mu 3.38, beta 0.75 um): exponential onset, and eta(0) = 1.1 % at the surface itself.
2026-12-14 (user): those depths count from the OUTER surface, above 1.45 um of dead oxides + poly; in z' below the poly/Si interface
the points are FE55_SI_UM = 0.25/1.65/2.55 um (mu 1.93 um) and eta(0) = 7.3 %. The code now uses that; the template and ratios on
disk were made with the old origin (delete data/pcc/pcc_template_pb210_physprof.csv to regenerate).
Key point: for k << n the feed into bin k comes from eta ~ (k+1)/n, i.e. from the ONSET of collection; with eta(0) = 1.1 % a keV deposit
at the surface still yields >= 1 % of its pairs, so k = 1-2 needs low-energy deposits (feed suppressed) while k = 5-20 is enhanced.
Templates (dmtargets.pcc_background.pcc_ne_spectrum_profile): 210Pb as in si_pcc_scans.py with the Gumbel profile ->
data/pcc/pcc_template_pb210_physprof.csv; scans with the back-side acceptance (eff_back{,_ne20}_w3.1.csv), pattern/ne20 x light/heavy,
vs the no-PCC baselines and vs the linear-ramp result -> data/pcc/pcc_profile_ratios.json.
"""
import json, os, sys
import numpy as np
R = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
sys.path.insert(0, os.path.join(R, 'src')); I = os.path.join(R, 'integrations', 'ccdarksens'); sys.path.insert(0, I)
from dmtargets.pcc_background import pcc_ne_spectrum_profile, gumbel_profile, write_template   # noqa: E402
from dmtargets.cce_models import FE55_SI_UM   # noqa: E402
from run_cpp_trial import run, WORK, DE_EV, tn_tag                                                     # noqa: E402

PB = 56e-9 * 86400 * 38.0 / (2.33 * 38.0 * 0.0675 / 1000.0) * 365.25
SRC = [dict(kind='bulk', rate_per_kg_year_keV=1.0, E_lo_eV=50.0, E_hi_eV=20000.0),
       dict(kind='surface', rate_per_kg_year=PB, lambda_um=3.0, E_lo_eV=1000.0, E_hi_eV=60000.0)]
g = gumbel_profile(*FE55_SI_UM)
tpl = os.path.join(R, 'data', 'pcc', 'pcc_template_pb210_physprof.csv')
if not os.path.exists(tpl):
    sp = pcc_ne_spectrum_profile(SRC, g['z_of_eta'], kmax=30, nE=120)
    write_template(tpl, sp)
    lin = np.loadtxt(os.path.join(R, 'data', 'pcc', 'pcc_template_pb210_w3.1.csv'), delimiter=',', comments='#')
    print('feed per n_e bin per kg-yr (k = 1,2,3,5,10,20): physics profile', [float('%.3g' % sp['total'][k]) for k in (1, 2, 3, 5, 10, 20)],
          '| linear 3.1 um', [float('%.3g' % lin[lin[:, 0] == k, 1][0]) for k in (1, 2, 3, 5, 10, 20)], flush=True)
CFG = {'pattern': ('scan_SrCd2Sb2_heavy_projection_1kgyear.json', 'eff_back_w3.1.csv'),
       'ne20': ('scan_SrCd2Sb2_ne20_dc1e3_1kgyear.json', 'eff_back_ne20_w3.1.csv')}
card = os.path.join(I, 'materials', 'Si_dmchain.json')
out = dict(profile={k: v for k, v in g.items() if k != 'z_of_eta'}, ratios={})
for an, (cfgname, eff) in CFG.items():
    for med in ('light', 'heavy'):
        lab = f'Si_{med}_{an}_pccpb210_physprof_backeff' + tn_tag()
        f = os.path.join(R, 'data', 'benchmarks', 'integration', f'cpp_scan_{lab}.json')
        if not os.path.exists(f):
            s = json.load(open(os.path.join(I, 'configs', cfgname)))
            s['backgrounds']['ne_templates'] = [{'csv': tpl, 'scale': 1.0, 'efficiency_csv': os.path.join(R, 'data', 'pcc', eff)}]
            t = f'_pccpb210_physprof_backeff_{an}.json'; json.dump(s, open(os.path.join(I, 'configs', t), 'w'), indent=1)
            w = os.path.join(WORK, lab); os.makedirs(w, exist_ok=True)
            src = os.path.join(WORK, f'Si_{med}_rates_shared', f'rates_dE{DE_EV:g}'); dst = os.path.join(w, f'rates_dE{DE_EV:g}')
            if os.path.isdir(src) and not os.path.exists(dst):
                os.symlink(os.path.realpath(src), dst)
            run(card, lab, med, t, workdir=w, out_json=f, variant='p100K')
        base = json.load(open(os.path.join(R, 'data', 'benchmarks', 'integration', f'cpp_scan_Si_{med}_{an}_p100K_v2026-11-25.json')))['result']
        lin = json.load(open(os.path.join(R, 'data', 'benchmarks', 'integration', f'cpp_scan_Si_{med}_{an}_pccpb210_w3.1_backeff' + tn_tag() + '.json')))['result']
        r = json.load(open(f))['result']
        m = np.array(base['mchi_MeV']); x = np.array(base['sigma_UL_cm2']); y = np.array(r['sigma_UL_cm2']); yl = np.array(lin['sigma_UL_cm2'])
        ok = (m > 0.3) & (x < 1e-27) & np.isfinite(y)
        out['ratios'][f'{med}_{an}'] = dict(physprof_median=float(np.median(y[ok] / x[ok])), physprof_max=float(np.max(y[ok] / x[ok])),
                                            linear_median=float(np.median(yl[ok] / x[ok])))
        print(f'{med:5s} {an:7s}: 210Pb PCC limit ratio, physics profile {np.median(y[ok]/x[ok]):.2f} (max {np.max(y[ok]/x[ok]):.2f}) '
              f'vs linear 3.1 um {np.median(yl[ok]/x[ok]):.2f}', flush=True)
json.dump(out, open(os.path.join(R, 'data', 'pcc', 'pcc_profile_ratios' + tn_tag() + '.json'), 'w'), indent=1)
