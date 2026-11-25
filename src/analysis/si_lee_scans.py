"""Effect of the DAMIC low-energy excess (LEE) on Si DM-electron limits (backgrounds research path 3; CCDarkSens patch 0004 folds the
LEE through the charge yield in the n_e and pattern analyses). LEE as measured by DAMIC at SNOLAB: 10.0 events/kg-day, eps = 89 eVee
(skipper CCDs, arXiv:2306.01717) and 5.1 events/kg-day, eps = 67 eVee (2020, 11 kg-day). Light and heavy mediators, 1 kg-yr pattern
projection and n_e = 1-20 analysis, p100K yield. Outputs data/benchmarks/integration/cpp_scan_Si_<med>_<an>_lee<tag>.json and prints
the limit ratios to the no-LEE scans of si_lewis_scans.py (same build, same yield)."""
import json, os, sys
import numpy as np
R = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
I = os.path.join(R, 'integrations', 'ccdarksens'); sys.path.insert(0, I)
from run_cpp_trial import run, WORK, DE_EV   # noqa: E402
AN = {'pattern': 'scan_SrCd2Sb2_heavy_projection_1kgyear.json', 'ne20': 'scan_SrCd2Sb2_ne20_dc1e3_1kgyear.json'}
LEE = {'2023': (10.0, 89.0), '2020': (5.1, 67.0)}
card = os.path.join(I, 'materials', 'Si_dmchain.json')
for med in ('light', 'heavy'):
    for an, tmpl in AN.items():
        base = json.load(open(os.path.join(R, 'data', 'benchmarks', 'integration', f'cpp_scan_Si_{med}_{an}_p100K_v2026-11-25.json')))['result']
        for tag, (rate, eps) in LEE.items():
            lab = f'Si_{med}_{an}_lee{tag}'
            f = os.path.join(R, 'data', 'benchmarks', 'integration', f'cpp_scan_{lab}.json')
            if not os.path.exists(f):
                s = json.load(open(os.path.join(I, 'configs', tmpl)))
                s['backgrounds']['lee'] = {'enabled': True, 'rate_per_kg_day': rate, 'decay_energy_eV': eps}
                t = f'_lee{tag}_{an}.json'; json.dump(s, open(os.path.join(I, 'configs', t), 'w'), indent=1)
                w = os.path.join(WORK, lab); os.makedirs(w, exist_ok=True)
                src = os.path.join(WORK, f'Si_{med}_rates_shared', f'rates_dE{DE_EV:g}'); dst = os.path.join(w, f'rates_dE{DE_EV:g}')
                if os.path.isdir(src) and not os.path.exists(dst):
                    os.symlink(os.path.realpath(src), dst)
                run(card, lab, med, t, workdir=w, out_json=f, variant='p100K')
            r = json.load(open(f))['result']
            m = np.array(base['mchi_MeV']); x = np.array(base['sigma_UL_cm2']); y = np.array(r['sigma_UL_cm2'])
            ok = (m > 0.3) & (x < 1e-27) & np.isfinite(y)
            q = y[ok] / x[ok]
            sel = {mm: round(float(qq), 2) for mm, qq in zip(m[ok], q) if mm in (0.5, 1.0, 2.0, 5.0, 10.0, 100.0) or abs(np.log10(mm) - np.round(np.log10(mm))) < 0.01}
            print(f'{med:5s} {an:7s} LEE {tag}: limit ratio median {np.median(q):.2f}, max {q.max():.2f} at {m[ok][np.argmax(q)]:.3g} MeV', flush=True)
