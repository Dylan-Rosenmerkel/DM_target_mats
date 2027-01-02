"""Backside partial-charge-collection (PCC) background for Si DM-electron limits (backgrounds research path 1; dmtargets.pcc_background
+ CCDarkSens patch 0005). PCC ramp from the user's Fe-55 analysis (45 V): linear, no dead layer, d = 669 um; w from PCC_W_UM (default
transport.SI_DAMICM_45V: round 2, 3.1 um). w = 5.0 (round 1) outputs carry no tag, other w the tag _w<w>.
Sources:
  bulk   : radiogenic, flat, at the pattern projection's level (1 event/(kg yr keV)) and at the DAMIC-M goal 0.1 dru (36.5 /(kg yr keV)),
           50 eV - 20 keV (above the signal-energy range of the scans);
  210Pb  : wafer-back surface contamination measured by DAMIC at SNOLAB, 56 +- 8 nBq/cm^2 at ~3 um below the backside (arXiv:2110.13133):
           38 cm^2 / 5.98 g per CCD -> 30.7 decays/kg/day = 1.12e4 /kg/yr; depth scale 3 um; deposits flat 1-60 keV (210Pb beta + conversion
           electrons; crude: single deposit per decay, no track structure, no 210Bi).
Templates -> data/pcc/*.csv; scans (light/heavy, pattern/ne20, p100K) -> data/benchmarks/integration/cpp_scan_Si_<med>_<an>_pcc<tag>.json;
limit ratios vs the no-PCC scans printed. Caveat: the template uses the signal's depth-averaged n_e -> pattern efficiency; backside
clusters are wider (sigma_xy ~ 1.4-1.5 px), so the pattern acceptance of PCC events is overestimated (upper estimate).
"""
import json, os, sys
import numpy as np
R = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
sys.path.insert(0, os.path.join(R, 'src')); I = os.path.join(R, 'integrations', 'ccdarksens'); sys.path.insert(0, I)
from dmtargets.pcc_background import pcc_ne_spectrum, write_template   # noqa: E402
from run_cpp_trial import run, WORK, DE_EV, tn_tag                               # noqa: E402
from dmtargets.transport import SI_DAMICM_45V                            # noqa: E402
W = float(os.environ.get('PCC_W_UM', SI_DAMICM_45V['pcc_w_um']))
TAG = '' if W == 5.0 else f'_w{W:g}'

PB = 56e-9 * 86400 * 38.0 / (2.33 * 38.0 * 0.0675 / 1000.0) * 365.25     # decays / kg / yr
SRC = {'bulk1': [dict(kind='bulk', rate_per_kg_year_keV=1.0, E_lo_eV=50.0, E_hi_eV=20000.0)],
       'bulk01dru': [dict(kind='bulk', rate_per_kg_year_keV=36.525, E_lo_eV=50.0, E_hi_eV=20000.0)],
       'pb210': [dict(kind='bulk', rate_per_kg_year_keV=1.0, E_lo_eV=50.0, E_hi_eV=20000.0),
                 dict(kind='surface', rate_per_kg_year=PB, lambda_um=3.0, E_lo_eV=1000.0, E_hi_eV=60000.0)]}
out = {}
for tag, src in SRC.items():
    sp = pcc_ne_spectrum(src, thickness_um=669.0, w_um=W, kmax=30)
    f = os.path.join(R, 'data', 'pcc', f'pcc_template_{tag}{TAG}.csv'); write_template(f, sp)
    out[tag] = dict(counts_per_kg_year_k1_20=float(sp['total'][1:21].sum()), per_k=[float(x) for x in sp['total'][:21]])
    print(f'template {tag}: {sp["total"][1:21].sum():.3g} counts/kg-yr in n_e = 1-20; k=1,2,5,10,20: '
          f'{[float("%.3g" % sp["total"][k]) for k in (1, 2, 5, 10, 20)]}', flush=True)
json.dump(dict(pb210_rate_per_kg_year=PB, w_um=W, templates=out), open(os.path.join(R, 'data', 'pcc', f'pcc_templates{TAG}.json'), 'w'), indent=1)
AN = {'pattern': 'scan_SrCd2Sb2_heavy_projection_1kgyear.json', 'ne20': 'scan_SrCd2Sb2_ne20_dc1e3_1kgyear.json'}
card = os.path.join(I, 'materials', 'Si_dmchain.json')
for med in ('light', 'heavy'):
    for an, tmpl in AN.items():
        base = json.load(open(os.path.join(R, 'data', 'benchmarks', 'integration', f'cpp_scan_Si_{med}_{an}_p100K_v2026-11-25.json')))['result']
        for tag in ('bulk01dru', 'pb210'):
            lab = f'Si_{med}_{an}_pcc{tag}{TAG}' + tn_tag()
            f = os.path.join(R, 'data', 'benchmarks', 'integration', f'cpp_scan_{lab}.json')
            if not os.path.exists(f):
                s = json.load(open(os.path.join(I, 'configs', tmpl)))
                s['backgrounds']['ne_templates'] = [{'csv': os.path.join(R, 'data', 'pcc', f'pcc_template_{tag}{TAG}.csv'), 'scale': 1.0}]
                t = f'_pcc{tag}{TAG}_{an}.json'; json.dump(s, open(os.path.join(I, 'configs', t), 'w'), indent=1)
                w = os.path.join(WORK, lab); os.makedirs(w, exist_ok=True)
                src = os.path.join(WORK, f'Si_{med}_rates_shared', f'rates_dE{DE_EV:g}'); dst = os.path.join(w, f'rates_dE{DE_EV:g}')
                if os.path.isdir(src) and not os.path.exists(dst):
                    os.symlink(os.path.realpath(src), dst)
                run(card, lab, med, t, workdir=w, out_json=f, variant='p100K')
            r = json.load(open(f))['result']
            m = np.array(base['mchi_MeV']); x = np.array(base['sigma_UL_cm2']); y = np.array(r['sigma_UL_cm2'])
            ok = (m > 0.3) & (x < 1e-27) & np.isfinite(y)
            q = y[ok] / x[ok]
            print(f'{med:5s} {an:7s} PCC {tag:9s}: limit ratio median {np.median(q):.3f}, max {q.max():.3f} at {m[ok][np.argmax(q)]:.3g} MeV', flush=True)
