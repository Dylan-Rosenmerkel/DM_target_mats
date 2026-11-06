"""SrSn2As2 CCD limits for the dense-k loss-function variants (same detector, yield and statistics; only the ELF changes).
a: full chain (8^3 GPAW RPA); b: + r2SCAN k.p below 0.3 eV; c: + PBE+SOC Wannier dense-k 0.7-1.5 eV; c': Wannier from 0.3 eV (upper bracket).
-> latex/figures/srsn2as2_densek.png"""
import os, json
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..')); W = os.path.expanduser('~/work/dmchain/SrSn2As2')
V = [('newmat', '(a) chain, 8$^3$ DFT', '#9a9a9a', '-'), ('densek_kp', '(b) + k$\\cdot$p below 0.3 eV', '#2a78d6', '-'),
     ('densek_wan', '(c) + Wannier dense-k 0.7-1.5 eV', '#e8692f', '-'), ('densek_wan03', "(c') Wannier from 0.3 eV (upper bracket)", '#e8692f', ':')]
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.3), sharey=False)
for j, med in enumerate(('heavy', 'light')):
    a = ax[j]
    for tag, lab, c, ls in V:
        d = json.load(open(f'{W}/{tag}/limits.json'))['limits'][f'pattern_lowdc|{med}|cascade_mc']
        x, y = np.array(d['mchi_MeV']), np.array(d['sigma_UL_cm2']); ok = y < 1e-21
        a.loglog(x[ok], y[ok], color=c, ls=ls, lw=1.8 if tag != 'newmat' else 2.4, label=lab)
    a.set_xlim(0.012, 30); a.set_xlabel('$m_\\chi$ (MeV)'); a.grid(color='#e4e4e0', lw=0.5)
    a.set_title(f'SrSn$_2$As$_2$, 1 kg yr, pattern analysis, {med} mediator', fontsize=7.5, loc='left')
ax[0].set_ylabel('$\\bar\\sigma_e$ 90% CL (cm$^2$)'); ax[1].legend(fontsize=6.3, frameon=False)
ax[0].set_ylim(1e-41, 1e-27); ax[1].set_ylim(5e-42, 1e-34)
fig.tight_layout(); fig.savefig(f'{ROOT}/latex/figures/srsn2as2_densek.png', dpi=170)
