"""Validation A1 (docs/theory/near_gap_plan_2026-12-02.md): first-principles phonon-assisted absorption of Si (QE + DFPT + EPW lindabs,
dft/Si_epw/run_si_epw.sh) against the measured indirect absorption (Rajkanan-Singh-Shewchun alpha(E, T), subgap_light.alpha_rss).

Compared quantity: eps2(E) at q -> 0. Measured: eps2 = 2 n kappa, kappa = alpha hbar c / (2E), n(E) from the Si optical constants
(si_phonon_assisted_elf.EN/NN). EPW writes eps2 for nine intermediate-state broadenings eta (0.001 ... 0.5 eV); the result is quoted
at eta = 0.05 eV with the 0.02-0.1 eV spread as its numerical uncertainty. Window: E_g + 0.05 eV to 2.5 eV (below the direct gap,
where only phonon-assisted transitions exist). Pass: within x1.5 of the measurement across the window at both temperatures (the
level of Noffsinger et al., PRL 108, 167402 (2012)), and the 135 K / 300 K ratio right (the phonon-absorption branch freezes out).
    python src/analysis/si_epw_absorption_check.py      -> data/benchmarks/si_epw_absorption.json, latex/figures/V_si_epw_absorption.png
"""
import glob
import json
import os
import sys

import numpy as np

R = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
sys.path[:0] = [os.path.join(R, 'src'), os.path.join(R, 'src', 'analysis')]
from dmtargets.paths import work                            # noqa: E402
import subgap_light as SG                                   # noqa: E402

HBARC = 1.97327e-5                                          # eV cm
EN = np.array([1.24, 1.55, 2.07, 2.48, 2.76, 3.10]); NN = np.array([3.57, 3.68, 3.94, 4.29, 4.67, 5.57])   # Si n(E), Green 2008
ETAS = [0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5]
EG = {135: 1.164, 300: 1.124}


def eps2_measured(E, T):
    a = SG.alpha_rss(np.asarray(E, float), float(T))
    n = np.interp(E, EN, NN)
    return 2 * n * a * HBARC / (2 * E)


def main():
    W = work('epw', 'Si')
    out = {'doc': __doc__, 'runs': {}}
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    for T in (135, 300):
        runs = sorted(glob.glob(os.path.join(W, f'epw2_T{T}_k*_q*', f'epsilon2_indabs_{T}.0K.dat')))
        for f in runs:
            tag = os.path.basename(os.path.dirname(f))
            d = np.loadtxt(f)
            E, e2 = d[:, 0], d[:, 1:]
            i5, i2, i10 = ETAS.index(0.05), ETAS.index(0.02), ETAS.index(0.1)
            win = (E > EG[T] + 0.05) & (E < 2.5)
            meas = eps2_measured(E[win], T)
            ratio = e2[win, i5] / meas
            spread = np.abs(np.log(e2[win, i2] / e2[win, i10]))
            res = dict(T_K=T, E_eV=E[win].tolist(), eps2_epw=e2[win, i5].tolist(), eps2_meas=meas.tolist(), ratio=ratio.tolist(),
                       ratio_median=float(np.median(ratio)), ratio_min=float(ratio.min()), ratio_max=float(ratio.max()),
                       eta_spread_median=float(np.median(spread)),
                       passes=bool(np.all((ratio > 1 / 1.5) & (ratio < 1.5))))
            out['runs'][tag] = res
            print(f'{tag}: EPW/measured median {res["ratio_median"]:.2f} (range {res["ratio_min"]:.2f}-{res["ratio_max"]:.2f}), '
                  f'eta spread {res["eta_spread_median"]:.2f} (log), pass x1.5: {res["passes"]}')
            ax[0 if T == 135 else 1].semilogy(E, e2[:, i5], label=f'EPW {tag.split("_", 2)[2]}')
        Em = np.linspace(EG[T] + 0.01, 3.3, 200)
        a = ax[0 if T == 135 else 1]
        a.semilogy(Em, eps2_measured(Em, T), 'k--', label='measured (RSS 1979)')
        a.set_xlabel('photon energy (eV)'); a.set_ylabel(r'$\varepsilon_2$'); a.set_title(f'Si, {T} K'); a.set_xlim(1.0, 3.4)
        a.set_ylim(1e-6, 10); a.legend(fontsize=8)
    for (T1, T2) in [(135, 300)]:
        k1 = [k for k in out['runs'] if k.startswith(f'epw2_T{T1}')]; k2 = [k for k in out['runs'] if k.startswith(f'epw2_T{T2}')]
        if k1 and k2:
            a1, a2 = out['runs'][k1[-1]], out['runs'][k2[-1]]
            Ec = np.array([1.4, 1.6, 2.0])
            out['T_ratio'] = dict(E_eV=Ec.tolist(),
                                  epw=(np.interp(Ec, a1['E_eV'], a1['eps2_epw']) / np.interp(Ec, a2['E_eV'], a2['eps2_epw'])).tolist(),
                                  meas=(eps2_measured(Ec, T1) / eps2_measured(Ec, T2)).tolist())
            print('eps2(135 K)/eps2(300 K) at 1.4/1.6/2.0 eV: EPW', np.round(out['T_ratio']['epw'], 2), 'measured', np.round(out['T_ratio']['meas'], 2))
    fig.tight_layout(); fig.savefig(os.path.join(R, 'latex', 'figures', 'V_si_epw_absorption.png'), dpi=150)
    json.dump(out, open(os.path.join(R, 'data', 'benchmarks', 'si_epw_absorption.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
