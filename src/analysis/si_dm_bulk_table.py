"""A DM-appropriate Si ionization table from our BULK cascade, and the Si reference band (2026-11-26).

Why: the joint fit of the Si photon data (yield_si_diag.json) says the cold measurements (Lewis 2025 SiPMs, WFC3) are consistent with our
bulk cascade PLUS a surface loss of ~half the hot first-pair carriers (photons at 4.5-8 eV are absorbed within ~5 nm of the surface).
A DM-electron scatter happens in the bulk, so that surface loss does not apply: the measured Lewis table (variant lewis2025) is then a
pessimistic Si reference for DM, and the bulk cascade (no surface loss, q-resolved first pair for the light / heavy mediator) the
physically matched one. The truth is bracketed by the two.

Table: CCDarkSens layout on the p100K energy grid. E < 1.2 eV: no pair, 1.2 eV-2 Eg: one pair (p100K convention); 1.2-10 eV: cascade
CascadeELF variants 'kcC_dm_light' / 'kcC_dm_heavy' of yield_variants.si_builders (D = 7.65e8 eV/cm, Coulomb k-space factor,
loss table, no first_escape), N_EVENTS per energy; 10-15 eV: linear blend into p100K; > 15 eV: p100K.
Outputs: data/si_ionization/si_bulk_cascade_{light,heavy}.csv, card variants bulk_cascade_{light,heavy}; Si limits for pattern/ne20 x
light/heavy (cpp_scan_Si_<med>_<an>_bulkcascade.json); data/benchmarks/si_reference_band.json (bulk cascade vs p100K vs lewis2025).
"""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..'))
    from dmtargets.paths import expand as dmt_expand
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), HERE, os.path.join(ROOT, 'integrations', 'ccdarksens')]
N_EV = int(os.environ.get('N_EVENTS', 3000))
P100K = dmt_expand('~/work/ccd_build/src/data/p100K_table.csv')
CARD = os.path.join(ROOT, 'integrations', 'ccdarksens', 'materials', 'Si_dmchain.json')
INT = os.path.join(ROOT, 'data', 'benchmarks', 'integration')


def tables():
    from yield_variants import si_builders, D
    T = np.loadtxt(P100K, delimiter=','); K = T.shape[1] - 1
    b = si_builders()
    c = json.load(open(CARD))
    for med in ('light', 'heavy'):
        dst = os.path.join(ROOT, 'data', 'si_ionization', f'si_bulk_cascade_{med}.csv')
        if not os.path.exists(dst):
            mc = b[f'kcC_dm_{med}'](D)
            out = T.copy()
            for i, E in enumerate(T[:, 0]):
                if E < 1.2 or E >= 15.0:
                    continue
                if E < 2 * 1.16:
                    row = np.zeros(K); row[0] = 1.0
                else:
                    n = mc.pairs(float(E), N_EV)
                    row = np.bincount(np.clip(n, 1, K), minlength=K + 1)[1:K + 1] / len(n)
                if E >= 10.0:
                    w = (E - 10.0) / 5.0
                    row = (1 - w) * row + w * T[i, 1:] / max(T[i, 1:].sum(), 1e-12)
                out[i, 1:] = row
            np.savetxt(dst, out, delimiter=',', fmt='%.6g')
            print('wrote', dst, flush=True)
        c['ionization']['variants'][f'bulk_cascade_{med}'] = dict(
            table_csv=f'../../../data/si_ionization/si_bulk_cascade_{med}.csv', pair_energy_eV=3.8,
            source=f'bulk cascade (CascadeELF kcC_dm_{med}: q-resolved first pair, no surface loss) 1.2-10 eV, blend to p100K by 15 eV; '
                   'src/analysis/si_dm_bulk_table.py')
    json.dump(c, open(CARD, 'w'), indent=1)
    n = np.arange(1, K + 1)
    for E in (4.0, 4.8, 5.6, 6.9, 7.8, 9.0, 12.0):
        j = int(np.argmin(abs(T[:, 0] - E))); row = [f'{(T[j,1:]*n).sum()/max(T[j,1:].sum(),1e-12):.3f}']
        for f in ('p100K_lewis2025.csv', 'si_bulk_cascade_light.csv', 'si_bulk_cascade_heavy.csv'):
            X = np.loadtxt(os.path.join(ROOT, 'data', 'si_ionization', f), delimiter=',')
            row.append(f'{(X[j,1:]*n).sum()/max(X[j,1:].sum(),1e-12):.3f}')
        print(f'E {T[j,0]:5.2f} <n>: p100K {row[0]}  lewis2025 {row[1]}  bulk light {row[2]}  bulk heavy {row[3]}', flush=True)


def scans():
    from run_cpp_trial import run, WORK, DE_EV
    card = CARD
    CFG = {'pattern': 'scan_SrCd2Sb2_heavy_projection_1kgyear.json', 'ne20': 'scan_SrCd2Sb2_ne20_dc1e3_1kgyear.json'}
    band = dict(masses_MeV=None, curves={})
    for an, tmpl in CFG.items():
        for med in ('light', 'heavy'):
            lab = f'Si_{med}_{an}_bulkcascade'
            f = os.path.join(INT, f'cpp_scan_{lab}.json')
            if not os.path.exists(f):
                w = os.path.join(WORK, lab); os.makedirs(w, exist_ok=True)
                src = os.path.join(WORK, f'Si_{med}_rates_shared', f'rates_dE{DE_EV:g}'); dst = os.path.join(w, f'rates_dE{DE_EV:g}')
                if os.path.isdir(src) and not os.path.exists(dst):
                    os.symlink(os.path.realpath(src), dst)
                run(card, lab, med, tmpl, workdir=w, out_json=f, variant=f'bulk_cascade_{med}')
            cur = {'bulk_cascade': json.load(open(f))['result'],
                   'p100K': json.load(open(os.path.join(INT, f'cpp_scan_Si_{med}_{an}_p100K_v2026-11-25.json')))['result'],
                   'lewis2025': json.load(open(os.path.join(INT, f'cpp_scan_Si_{med}_{an}_lewis2025_v2026-11-25.json')))['result']}
            m = np.array(cur['p100K']['mchi_MeV']); band['masses_MeV'] = m.tolist()
            band['curves'][f'{an}|{med}'] = {k: v['sigma_UL_cm2'] for k, v in cur.items()}
            x = np.array(cur['p100K']['sigma_UL_cm2']); b_ = np.array(cur['bulk_cascade']['sigma_UL_cm2']); l = np.array(cur['lewis2025']['sigma_UL_cm2'])
            ok = (x < 1e-27) & np.isfinite(b_) & (b_ < 0.99e-26)
            for M in (1.0, 1.3, 1.6, 2.0, 3.0):
                j = int(np.argmin(abs(m - M)))
                print(f'{an:7s} {med:5s} {m[j]:5.2f} MeV  bulk/p100K {b_[j]/x[j]:6.2f}  lewis/p100K {l[j]/x[j]:6.2f}', flush=True)
            print(f'{an:7s} {med:5s} median bulk/p100K {np.median(b_[ok]/x[ok]):.2f}', flush=True)
    json.dump(band, open(os.path.join(ROOT, 'data', 'benchmarks', 'si_reference_band.json'), 'w'), indent=1)


if __name__ == '__main__':
    tables()
    scans()
