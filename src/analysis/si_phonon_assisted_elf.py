"""Phonon-assisted (indirect-gap) absorption in the Si loss function near threshold, and its effect on light-DM limits. 2026-11-27.

Si's gap is indirect (Gamma -> near X, ~0.97 A^-1). Dark matter near the kinematic threshold transfers q >= omega/v_max ~ 0.2 A^-1 at
omega ~ 1-3 eV: below the X momentum, so between E_g (1.16 eV at 135 K) and the direct gap (~3.3 eV) the only transitions at small q are
PHONON-ASSISTED (the phonon supplies the missing momentum). Our DFT (RPA) has no phonons; its strength there is only broadening leakage.
The measured indirect absorption sets the phonon-assisted strength at q -> 0:
    alpha(E, 135 K) from Rajkanan, Singh & Shewchun 1979 (subgap_light.alpha_rss), kappa = alpha hbar c / (2E), eps2 = 2 n kappa,
    n(E) from Si optical constants (Green 2008, 300 K: 3.57/3.68/3.94/4.29/4.67/5.57 at 1.24/1.55/2.07/2.48/2.76/3.10 eV), eps1 = n^2 - kappa^2,
    ELF_opt(E) = eps2 / (eps1^2 + eps2^2).
Phonon-assisted transitions take their momentum from the phonon, so to first approximation the strength does not depend on q while q is
small compared with the zone (q < ~1 A^-1). Corrected loss function: W(q, omega) = max(W_DFT, ELF_opt(omega)) for q < Q_PA = 1.0 A^-1 and
omega < 3.3 eV (0 below E_g). Applied to the 135 K Si package (si_gap_135K.py), then CCDarkSens limits (p100K, 1 kg-yr, pattern and
n_e = 1-20, heavy and light) compared with the uncorrected 135 K package.
Output: data/benchmarks/si_phonon_assisted_elf.json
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
I = os.path.join(R, 'integrations', 'ccdarksens')
sys.path[:0] = [os.path.join(R, 'src'), os.path.join(R, 'src', 'analysis'), I]
from dmtargets.material_response import MaterialResponse   # noqa: E402
import subgap_light as SG                                  # noqa: E402

HBARC = 1.97327e-5                                          # eV cm
EN = np.array([1.24, 1.55, 2.07, 2.48, 2.76, 3.10]); NN = np.array([3.57, 3.68, 3.94, 4.29, 4.67, 5.57])
EG = 1.1588; QPA = 1.0; EMAX = 3.3
W = dmt_expand('~/work/si_pa'); os.makedirs(W, exist_ok=True)
ANALYSES = {'pattern': 'scan_SrCd2Sb2_heavy_projection_1kgyear.json', 'ne20': 'scan_SrCd2Sb2_ne20_dc1e3_1kgyear.json'}


def elf_opt(E):
    E = np.asarray(E, float)
    a = SG.alpha_rss(E, 135.0)
    n = np.interp(E, EN, NN)
    k = a * HBARC / (2 * np.maximum(E, 1e-9))
    e1, e2 = n ** 2 - k ** 2, 2 * n * k
    return np.where(E > EG, e2 / (e1 ** 2 + e2 ** 2), 0.0)


def main():
    card0 = os.path.join(I, 'materials', 'Si_dmchain_135K.json')
    base = json.load(open(card0))
    src = os.path.abspath(os.path.join(I, 'materials', base['response']['elf_h5']))
    m0 = MaterialResponse.load(src); m1 = MaterialResponse.load(src)
    w = m0.omega_eV; q = m0.q_invA
    eo = elf_opt(w)
    sel_q = q < QPA; sel_w = (w > EG) & (w < EMAX)
    cmp = {}
    for E in (1.3, 1.6, 2.0, 2.5, 3.0):
        j = np.argmin(abs(w - E))
        dft = m0.elf[sel_q, j]
        cmp[f'{E:g}eV'] = dict(elf_optical=float(eo[j]), dft_median_q_lt_1=float(np.median(dft)), dft_max=float(dft.max()),
                               ratio_opt_over_dft_median=float(eo[j] / max(np.median(dft), 1e-30)))
        print(f'{E:.1f} eV: ELF optical (phonon-assisted) {eo[j]:.3g}; DFT (q<1/A) median {np.median(dft):.3g}, max {dft.max():.3g}', flush=True)
    new = m0.elf.copy()
    for i in np.where(sel_q)[0]:
        new[i, sel_w] = np.maximum(new[i, sel_w], eo[sel_w])
    m1.elf = new
    m1.notes = (m1.notes or '') + ' | phonon-assisted indirect absorption added for q < 1/A, E_g < omega < 3.3 eV (si_phonon_assisted_elf.py)'
    p1 = m1.save(os.path.join(W, 'Si_135K_pa.mrp.h5'))
    from run_cpp_trial import run
    cards = {'dft': card0}
    c = copy.deepcopy(base); c['response']['elf_h5'] = os.path.abspath(p1)
    for v in c['ionization']['variants'].values():
        if not v['table_csv'].startswith('@') and not os.path.isabs(v['table_csv']):
            v['table_csv'] = os.path.abspath(os.path.join(I, 'materials', v['table_csv']))
    cards['pa'] = os.path.join(W, 'Si_135K_pa.json'); json.dump(c, open(cards['pa'], 'w'), indent=1)
    # the 135 K card has relative table paths: make an absolute copy for the baseline too
    c0 = copy.deepcopy(base); c0['response']['elf_h5'] = src
    for v in c0['ionization']['variants'].values():
        if not v['table_csv'].startswith('@') and not os.path.isabs(v['table_csv']):
            v['table_csv'] = os.path.abspath(os.path.join(I, 'materials', v['table_csv']))
    cards['dft'] = os.path.join(W, 'Si_135K_dft.json'); json.dump(c0, open(cards['dft'], 'w'), indent=1)
    out = dict(doc=__doc__.split('Output')[0].strip(), elf_comparison=cmp, results={})
    for med in ('light', 'heavy'):
        for an, tpl in ANALYSES.items():
            r = {}
            for lab, cp in cards.items():
                label = f'Si135K_{lab}_{med}_{an}'
                run(cp, label, mediator=med, scan_template=tpl, workdir=os.path.join(W, label))
                d = json.load(open(os.path.join(R, 'data', 'benchmarks', 'integration', f'cpp_scan_{label}.json')))['result']
                r[lab] = (np.array(d['mchi_MeV']), np.array(d['sigma_UL_cm2'], dtype=float))
            mm = r['dft'][0]; ratio = r['pa'][1] / r['dft'][1]
            out['results'][f'{med}|{an}'] = dict(mchi_MeV=mm.tolist(), sigma_dft=r['dft'][1].tolist(), sigma_pa=r['pa'][1].tolist(),
                                                 ratio_pa_over_dft=ratio.tolist())
            sel = (mm >= 0.3) & (mm <= 5)
            print(f'{med:5s} {an:7s} sigma_UL(PA)/sigma_UL(DFT): ' + ' '.join(f'{x:.3g}:{y:.2f}' for x, y in zip(mm[sel], ratio[sel])), flush=True)
    json.dump(out, open(os.path.join(R, 'data', 'benchmarks', 'si_phonon_assisted_elf.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
