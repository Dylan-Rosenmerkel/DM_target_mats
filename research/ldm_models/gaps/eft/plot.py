"""Figure for gap A: MDM and anapole coupling limits before (dashed) and after (solid, band = low/high bracket) the current correction
and large-q tail. Data: DAMIC-M 2025 recast; projection: 1 kg-yr CCDarkSens pattern_lowdc p100K. Output: gaps/eft/eft_gaps.pdf/.png"""
import json, os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, 'limits.json')))
BLUE, ORANGE, INK, INK2 = '#257de0', '#f47230', '#191919', '#666666'


def xy(key):
    d = R[key]
    p = [(m, c) for m, c in zip(d['mchi_MeV'], d['coupling']) if c]
    return np.array(p).T if p else (np.array([]), np.array([]))


fig, axs = plt.subplots(1, 2, figsize=(10, 4.2), constrained_layout=True)
for ax, model, ylab in ((axs[0], 'magnetic_dipole', r'$g/\Lambda$ [GeV$^{-1}$]'), (axs[1], 'anapole', r'$g/\Lambda^2$ [GeV$^{-2}$]')):
    for kind, col, lab in (('damicm2025', BLUE, 'DAMIC-M 2025 (data)'), ('proj_p100K', ORANGE, '1 kg-yr projection')):
        m0, c0 = xy(f'{model}|before|{kind}')
        m1, c1 = xy(f'{model}|after|{kind}')
        ml, cl = xy(f'{model}|low|{kind}')
        mh, ch = xy(f'{model}|high|{kind}')
        if len(ml) and len(mh):
            mm = np.intersect1d(ml, mh)
            ax.fill_between(mm, np.interp(mm, mh, ch), np.interp(mm, ml, cl), color=col, alpha=0.18, lw=0)
        ax.plot(m0, c0, color=col, lw=1.5, ls='--')
        ax.plot(m1, c1, color=col, lw=2, label=lab)
    if model == 'anapole':
        m = np.geomspace(1, 1000, 50)
        ax.plot(m, 0.1 * 10 / m, color=INK2, lw=1.2, ls=':')
        ax.text(1.3, 0.03, 'thermal target\n' + r'0.1 GeV$^{-2}$ (10 MeV/$m_\chi$)', color=INK2, fontsize=8.5)
    ax.set_xscale('log'); ax.set_yscale('log')
    ax.set_xlim(1, 1000)
    ax.set_xlabel(r'$m_\chi$ [MeV]', color=INK); ax.set_ylabel(ylab, color=INK)
    ax.set_title({'magnetic_dipole': 'Magnetic dipole', 'anapole': 'Anapole'}[model], color=INK, fontsize=11)
    ax.grid(alpha=0.25, lw=0.5)
    for s in ('top', 'right'):
        ax.spines[s].set_visible(False)
axs[0].set_ylim(1e-7, 1e-2); axs[1].set_ylim(1e-2, 1e3)
h = axs[0].get_legend_handles_labels()
from matplotlib.lines import Line2D
extra = [Line2D([], [], color=INK2, ls='--', lw=1.5), Line2D([], [], color=INK2, lw=2)]
axs[0].legend(h[0] + extra, h[1] + ['before (W1 only, q < 93 keV)', 'after (+ currents, + IA tail); band: bracket'], fontsize=8.5,
              frameon=False, loc='upper right')
fig.savefig(os.path.join(HERE, 'eft_gaps.pdf')); fig.savefig(os.path.join(HERE, 'eft_gaps.png'), dpi=150)
print('saved')
