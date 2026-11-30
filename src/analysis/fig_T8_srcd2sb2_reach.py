"""T8: SrCd2Sb2 vs Si DM-electron reach from the dmchain material response packages, with CCDarkSens's P(n_e|E) convention.

SrCd2Sb2: dmchain spec specs/SrCd2Sb2.yaml (TB09 6x6x4, scissor 0.63 eV, RPA+LFE, eta -> 0). Si: our GPAW TB09 8^3 loss function
(DarkELF recipe) with eta -> 0 from eta = 0.05 / 0.1 eV, and DarkELF's own table as reference. Rates with the CCDarkSens 'elf' backend
(halo v0/vE/vesc = 238/253.7/544 km/s). Reach: 3 events in 1 kg yr, background free, (a) all events above the gap, (b) n_e >= 2 with the
P(n_e|E) tables (Si: CCDarkSens p100K; SrCd2Sb2: p100K remapped to Eg 0.63, eps 2.55 eV, CCDarkSens convention).
Output: latex/figures/T8_srcd2sb2_reach.(pdf|png), data/dmchain/SrCd2Sb2/tb09_k664_r2z/reach_summary.json
"""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..'))
    from dmtargets.paths import expand as dmt_expand
import os, sys, json, copy, tempfile
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'src')); sys.path.insert(0, os.path.join(ROOT, 'integrations', 'ccdarksens', 'python'))
import figstyle as fs
from dmtargets.material_response import MaterialResponse, from_elf_repro_npz, from_reference_darkelf, richardson_eta0
from ccdarkphys.elf.entry import compute_dRdE

os.environ.setdefault('DARKELF_DATA', dmt_expand('~/work/ref/DarkELF/data'))
WS = dmt_expand('~/work/dmchain/SrCd2Sb2/tb09_k664_r2z')
HALO = dict(v0_kms=238.0, vE_kms=253.7, vesc_kms=544.0)
MASSES = np.geomspace(0.5, 1000, 22)


def packages():
    tmp = tempfile.mkdtemp(); out = {}
    out['SrCd2Sb2'] = (os.path.join(WS, 'SrCd2Sb2_tb09_k664_r2z.mrp.h5'), os.path.join(WS, 'ccdarksens', 'p100K_gap0.630_eh2.552.csv'))
    a = from_elf_repro_npz(dmt_expand('~/work/elfrep/elfrep_Si_k8_eta0.05.npz'), 'Si', density_g_cm3=2.33, e_eh_eV=3.6)
    b = from_elf_repro_npz(dmt_expand('~/work/elfrep/elfrep_Si_k8.npz'), 'Si', density_g_cm3=2.33, e_eh_eV=3.6)
    out['Si (ours)'] = (richardson_eta0(a, b).save(os.path.join(tmp, 'si.mrp.h5')), dmt_expand(os.environ.get('P100K', os.path.join(os.environ.get('CCDARKSENS_ROOT', '~/work/ccd_build/src'), 'data', 'p100K_table.csv'))))
    out['Si (DarkELF)'] = (from_reference_darkelf('Si').save(os.path.join(tmp, 'si_de.mrp.h5')), dmt_expand(os.environ.get('P100K', os.path.join(os.environ.get('CCDARKSENS_ROOT', '~/work/ccd_build/src'), 'data', 'p100K_table.csv'))))
    return out


def reach(mrp, ion, med):
    t = np.loadtxt(ion, delimiter=','); Et, P = t[:, 0], t[:, 1:]
    p_ge2 = 1.0 - P[:, 0] / np.maximum(P.sum(axis=1), 1e-300) * (P.sum(axis=1) > 0)
    r_all, r2 = [], []
    for m in MASSES:
        res = compute_dRdE(None, med, m * 1e6, 1.0, HALO, binsize_eV=0.05, elf_h5=mrp)
        E, R = res['E_eV'][2:], res['dRdE_kg_year_eV'][2:]
        if len(E) < 2:
            r_all.append(np.inf); r2.append(np.inf); continue
        f2 = np.interp(E, Et, p_ge2, left=0.0, right=1.0)
        r_all.append(3.0 / max(np.trapezoid(R, E), 1e-300)); r2.append(3.0 / max(np.trapezoid(R * f2, E), 1e-300))
    return np.array(r_all), np.array(r2)


def main():
    fs.use()
    pk = packages(); res = {}
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.0), sharey=False)
    sty = {'SrCd2Sb2': (fs.SERIES[0], '-'), 'Si (ours)': (fs.SERIES[1], '-'), 'Si (DarkELF)': (fs.INK2, ':')}
    for ax, med in zip(axs, ('heavy', 'light')):
        for name, (mrp, ion) in pk.items():
            a, b = reach(mrp, ion, med)
            res[f'{name}|{med}'] = dict(masses_MeV=MASSES.tolist(), reach_all=a.tolist(), reach_ne2=b.tolist())
            c, ls = sty[name]
            ax.loglog(MASSES, a, color=c, ls=ls, lw=1.2, label=f'{name}, $E>E_g$')
            if name != 'Si (DarkELF)':
                ax.loglog(MASSES, b, color=c, ls='--', lw=1.0, label=f'{name}, $n_e\\geq2$')
        ax.set_xlabel('$m_\\chi$ (MeV)'); ax.set_title(f'{med} mediator', fontsize=8)
        ax.set_ylim(1e-43 if med == 'heavy' else 1e-42, 1e-34 if med == 'heavy' else 1e-33)
    axs[0].set_ylabel('$\\bar\\sigma_e$ (cm$^2$), 3 events / kg yr')
    axs[1].legend(fontsize=5.8, loc='upper right')
    fig.tight_layout(); fs.save(fig, 'T8_srcd2sb2_reach')
    json.dump(res, open(os.path.join(ROOT, 'data', 'dmchain', 'SrCd2Sb2', 'tb09_k664_r2z', 'reach_summary.json'), 'w'), indent=1)
    for k in ('heavy', 'light'):
        for m in (1.0, 3.0, 10.0, 100.0):
            i = int(np.argmin(abs(MASSES - m)))
            s = res[f'SrCd2Sb2|{k}']; si = res[f'Si (ours)|{k}']
            print(f'{k:5s} m={MASSES[i]:7.2f} MeV: SrCd2Sb2 {s["reach_all"][i]:.2e} (ne>=2 {s["reach_ne2"][i]:.2e}) | Si {si["reach_all"][i]:.2e} (ne>=2 {si["reach_ne2"][i]:.2e})')


if __name__ == '__main__':
    main()
