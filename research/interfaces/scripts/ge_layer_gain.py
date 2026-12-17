"""What a thin Ge absorber adds to a Si Skipper CCD in DM-electron scattering (cold operation, ~85-90 K).

Rates from the DarkELF GPAW loss functions (Knapen, Kozaczuk, Lin, arXiv:2104.12786) through dmtargets.rates. An energy
deposit w gives n_e = 1 + floor((w - Eg) / eps) electron-hole pairs (Ramanathan & Kurinsky-style step model):
Si Eg 1.165 eV, eps 3.75 eV; Ge Eg 0.73 eV, eps 2.96 eV (values near 90 K / 77 K). Per unit area, the detector mass is
rho * thickness, so the Ge layer counts with weight rho_Ge t_Ge / (rho_Si t_Si).
Output: results/ge_layer_gain.md, figures/ge_layer_gain.{png,pdf}.
Needs $DARKELF_DATA (default ~/work/ref/DarkELF/data) with Si/Si_gpaw_withLFE.dat and Ge/Ge_gpaw_withLFE.dat.
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '..', '..', 'src'))
from dmtargets import rates, constants as C           # noqa: E402
from dmtargets.reference_elf import ReferenceELF       # noqa: E402

RES = os.path.join(HERE, '..', 'results')
FIG = os.path.join(HERE, '..', 'figures')
MAT = {'Si': dict(Eg=1.165, eps=3.75, rho=2.33), 'Ge': dict(Eg=0.73, eps=2.96, rho=5.32)}
T_SI_UM = 675.0
MASSES_MEV = np.geomspace(0.1, 100.0, 61)
AREA_CM2, YEARS = 9.2, 1.0        # one SENSEI-size CCD (~9.2 cm2 x 675 um, ~1.4 g Si), one year


def rate(elf, m, mchi_mev, med, ne):
    E_th = m['Eg'] + (ne - 1) * m['eps']
    return rates.scatter_rate_per_sigma(elf, mchi_mev * C.MeV, m['rho'], mediator=med, E_th=E_th)


def main():
    elf = {k: ReferenceELF.from_darkelf(k) for k in MAT}
    tab = {}
    for med in ('heavy', 'light'):
        for ne in (1, 2):
            for k, m in MAT.items():
                tab[(med, ne, k)] = np.array([rate(elf[k], m, mm, med, ne) for mm in MASSES_MEV])
    lines = ['# A thin Ge absorber on a Si Skipper CCD: DM-electron event-rate gain', '',
             'Rate per unit area of (Si 675 um + Ge t) over Si 675 um alone, i.e. 1 + (rho t R)_Ge / (rho t R)_Si.',
             '"Si = 0" means the mass is below the Si threshold for that n_e, so only the Ge layer sees it.',
             'Script: `scripts/ge_layer_gain.py` (DarkELF GPAW loss functions).', '']
    for med in ('heavy', 'light'):
        for ne in (1, 2):
            lines += [f'**{med} mediator, n_e >= {ne}**', '',
                      '| m_chi (MeV) | R_Ge/R_Si per kg | gain, Ge 1 um | gain, Ge 5 um |', '|---|---|---|---|']
            for j, mm in enumerate(MASSES_MEV):
                rs, rg = tab[(med, ne, 'Si')][j], tab[(med, ne, 'Ge')][j]
                if rg <= 0:
                    continue
                if rs <= 0:
                    lines.append(f'| {mm:.3g} | Si = 0 | Ge only | Ge only |')
                    continue
                g = lambda t: 1 + MAT['Ge']['rho'] * t * rg / (MAT['Si']['rho'] * T_SI_UM * rs)   # noqa: E731
                if j % 3 == 0 or rs <= 0:
                    lines.append(f'| {mm:.3g} | {rg / rs:.3g} | {g(1.0):.3g} | {g(5.0):.3g} |')
            lines.append('')
    open(os.path.join(RES, 'ge_layer_gain.md'), 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))

    def reach(med, ne, t_ge):
        """3-event cross section (cm2) for one CCD-year: Si 675 um plus a Ge layer t_ge um."""
        kgyr = lambda k, t: MAT[k]['rho'] * t * 1e-4 * AREA_CM2 * 1e-3 * YEARS      # noqa: E731
        r = tab[(med, ne, 'Si')] * kgyr('Si', T_SI_UM) + tab[(med, ne, 'Ge')] * kgyr('Ge', t_ge)
        with np.errstate(divide='ignore'):
            return np.where(r > 0, 3.0 / r, np.nan)

    lines = ['', '**Lowest DM mass with any signal (MeV)**', '', '| | n_e >= 1 | n_e >= 2 |', '|---|---|---|']
    for k in MAT:
        lo = [MASSES_MEV[np.argmax(tab[('heavy', ne, k)] > 0)] for ne in (1, 2)]
        lines.append(f'| {k} | {lo[0]:.2f} | {lo[1]:.2f} |')
    open(os.path.join(RES, 'ge_layer_gain.md'), 'a').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))

    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(1, 2, figsize=(8.4, 3.6), sharey=True)
    for ax, med in zip(axs, ('heavy', 'light')):
        for ne, ls in ((1, '-'), (2, '--')):
            ax.loglog(MASSES_MEV, reach(med, ne, 0.0), color='k', ls=ls, label=f'Si alone, n_e>={ne}')
            ax.loglog(MASSES_MEV, reach(med, ne, 5.0), color='tab:blue', ls=ls, label=f'Si + 5 um Ge, n_e>={ne}')
        ax.set_title(f'{med} mediator', fontsize=10)
        ax.set_xlabel('DM mass (MeV)')
        ax.set_xlim(0.15, 100)
    axs[0].set_ylabel('cross section for 3 events (cm$^2$)\none CCD, one year, no background')
    axs[1].legend(fontsize=7, frameon=False)
    fig.tight_layout()
    for ext in ('png', 'pdf'):
        fig.savefig(os.path.join(FIG, f'ge_layer_gain.{ext}'), dpi=200)


if __name__ == '__main__':
    main()
