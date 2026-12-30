"""Follow-ups of the 2026-11-26 results (queue 34). Each scan is skipped if its output exists (resumable).

 (A) Si reference band in the MIGRATION mode (patch 0007): yields p100K (exists), lewis2025, bulk_cascade_{light,heavy} for the
     projection (n_e 1-5) and ne20, light/heavy -> where does the near-threshold Si uncertainty stand with the physical counting rule?
 (B) finer back-surface collection floor for the 210Pb PCC: eps0 = 0.3 %, 0.5 %, 2 % (templates from pcc_surface_floor), sum rule and
     migration -> where PCC stops mattering (results so far: 0 % x3.5-4.8, 1 % x1.7-2.1, 3 % x1.04-1.09 in the projection).
 (C) the DAMIC LEE (2023: 10/kg-day, eps 89 eVee) in the migration mode (the earlier LEE ratios used CCDarkSens' sum rule).
Output: data/benchmarks/si_followups.json (median / max limit ratios, mass of the max).
"""
import json, os, sys
import numpy as np
R = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
I = os.path.join(R, 'integrations', 'ccdarksens'); sys.path[:0] = [I, os.path.join(R, 'src'), os.path.dirname(__file__)]
from run_cpp_trial import run, WORK, DE_EV, tn_tag   # noqa: E402
INT = os.path.join(R, 'data', 'benchmarks', 'integration')
card = os.path.join(I, 'materials', 'Si_dmchain.json')
CFG = {'pattern': ('scan_SrCd2Sb2_heavy_projection_1kgyear.json', 'eff_back_w3.1.csv'),
       'ne20': ('scan_SrCd2Sb2_ne20_dc1e3_1kgyear.json', 'eff_back_ne20_w3.1.csv')}


def scan(lab, med, an, variant='p100K', migration=False, tpl=None, lee=None):
    if tpl:
        lab = lab + tn_tag()
    f = os.path.join(INT, f'cpp_scan_{lab}.json')
    if not os.path.exists(f):
        s = json.load(open(os.path.join(I, 'configs', CFG[an][0])))
        if migration:
            s['response']['ne_migration'] = True
        if tpl:
            s['backgrounds']['ne_templates'] = [{'csv': os.path.join(R, 'data', 'pcc', tpl), 'scale': 1.0,
                                                  'efficiency_csv': os.path.join(R, 'data', 'pcc', CFG[an][1])}]
        if lee:
            s['backgrounds']['lee'] = {'enabled': True, 'rate_per_kg_day': lee[0], 'decay_energy_eV': lee[1]}
        t = f'_{lab}.json'; json.dump(s, open(os.path.join(I, 'configs', t), 'w'), indent=1)
        w = os.path.join(WORK, lab); os.makedirs(w, exist_ok=True)
        src = os.path.join(WORK, f'Si_{med}_rates_shared', f'rates_dE{DE_EV:g}'); dst = os.path.join(w, f'rates_dE{DE_EV:g}')
        if os.path.isdir(src) and not os.path.exists(dst):
            os.symlink(os.path.realpath(src), dst)
        run(card, lab, med, t, workdir=w, out_json=f, variant=variant)
        print('done', lab, flush=True)
    r = json.load(open(f))['result']
    return np.array(r['mchi_MeV']), np.array(r['sigma_UL_cm2'])


def ratio(a, b):
    m, x = b; y = a[1]
    ok = (m > 0.3) & (x < 0.99e-26) & np.isfinite(y) & (y < 0.99e-26)
    q = y[ok] / x[ok]
    return dict(median=float(np.median(q)), max=float(q.max()), at_MeV=float(m[ok][np.argmax(q)]))


# floor templates not yet made
from dmtargets.pcc_background import pcc_ne_spectrum_profile, write_template   # noqa: E402
from pcc_surface_floor import floor_inv, SRC                                     # noqa: E402  (module runs its own table once; cheap re-import guarded below)
for e0 in (0.005, 0.02):
    p = os.path.join(R, 'data', 'pcc', f'pcc_template_pb210_floor{e0:g}.csv')
    if not os.path.exists(p):
        write_template(p, pcc_ne_spectrum_profile(SRC, floor_inv(e0), kmax=30, nE=80))
out = {'A_reference_band_migration': {}, 'B_floors': {}, 'C_lee_migration': {}}
for an in CFG:
    for med in ('light', 'heavy'):
        base_mig = scan(f'Si_{med}_{an}_p100K_mig', med, an, migration=True)
        base_def = scan(f'Si_{med}_{an}_p100K_v2026-11-25', med, an)
        # (A)
        for var in ('lewis2025', f'bulk_cascade_{med}'):
            r = scan(f'Si_{med}_{an}_{var.split("_")[0] if var == "lewis2025" else "bulkcascade"}_mig', med, an, variant=var, migration=True)
            out['A_reference_band_migration'][f'{med}_{an}_{var}'] = ratio(r, base_mig)
        # (B)
        for e0 in ('0.003', '0.005', '0.02'):
            for mode, mig, base in (('sumrule', False, base_def), ('migration', True, base_mig)):
                r = scan(f'Si_{med}_{an}_pcc_floor{e0}_{"mig" if mig else "sumrule"}', med, an, migration=mig, tpl=f'pcc_template_pb210_floor{e0}.csv')
                out['B_floors'][f'{med}_{an}_floor{e0}_{mode}'] = ratio(r, base)
        # (C)
        r = scan(f'Si_{med}_{an}_lee2023_mig', med, an, migration=True, lee=(10.0, 89.0))
        out['C_lee_migration'][f'{med}_{an}'] = ratio(r, base_mig)
        json.dump(out, open(os.path.join(R, 'data', 'benchmarks', 'si_followups' + tn_tag() + '.json'), 'w'), indent=1)
for sec, d in out.items():
    for k, v in d.items():
        print(f'{sec:28s} {k:40s} median x{v["median"]:.2f}  max x{v["max"]:.2f} at {v["at_MeV"]:.3g} MeV', flush=True)
