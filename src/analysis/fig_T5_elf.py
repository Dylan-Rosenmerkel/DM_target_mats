"""T5 figures: (1) direction-averaged ELF(q, w) of the SrSn2As2 k.p/BHZ model with the DM kinematic regions;
(2) differential rate dR/dln(w) for representative masses (where the events come from).
Input: data/calculations/srsn2as2_T5_scans.json (elf_base on qmags x w_elf, spectra). Output: latex/figures/T5_elf_map, T5_spectra.
"""
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from figstyle import use, SERIES, INK, INK2, MUTED, SEQ_CMAP, save, ROOT

HB = 1973.269804; VMAX = (232.0 + 544.0) / 299792.458
J = json.load(open(os.path.join(ROOT, 'data', 'calculations', 'srsn2as2_T5_scans.json')))
P = J['meta']['params']; q = np.array(J['meta']['qmags']); w = np.array(J['w_elf']); E = np.array(J['elf_base'])
g = J['scans']['base']['gap_dir']

use()
fig, ax = plt.subplots(figsize=(5.4, 3.7))
Z = np.where(E > 1e-9, E, np.nan)
pc = ax.pcolormesh(q, w * 1e3, Z.T, cmap=SEQ_CMAP, norm=LogNorm(1e-5, np.nanmax(Z)), shading='auto', rasterized=True)
cb = fig.colorbar(pc, ax=ax, pad=0.02); cb.set_label(r'$\langle\mathrm{Im}[-1/\epsilon(\mathbf{q},\omega)]\rangle_{\hat q}$')
qq = np.geomspace(q[0], q[-1], 400); qe = qq * HB
for m, ls, lab in [(3e4, '-', '30 keV'), (1e5, '--', '100 keV'), (1e6, ':', '1 MeV')]:
    wmax = qe * VMAX - qe ** 2 / (2 * m)
    ax.plot(qq, wmax * 1e3, color=INK, ls=ls, lw=1.2, label=r'$\omega_{\max}(q)=qv_{\max}-q^2/2m_\chi$, %s' % lab)
for A, ls, lab in [(P['A_par'], '-', r'\parallel'), (P['A_z'], '--', 'z')]:
    ax.plot(qq, 1e3 * 2 * np.sqrt(P['M'] ** 2 + (A * qq / 2) ** 2), color=SERIES[1], ls=ls, lw=1.0,
            label=r'Dirac pair edge $2\sqrt{M^2+(A_{%s}q/2)^2}$' % lab)
ax.axhline(g * 1e3, color=MUTED, lw=0.8); ax.text(1.15e-3, g * 1e3 + 4, '$2|M|$ = %.1f meV' % (g * 1e3), fontsize=7.5, color='white')
ax.text(1.15e-3, 292, r'top = $\omega_c$ (above: $\kappa_{\rm bg}$ only, ELF = 0)', fontsize=7.5, color='white', va='top')
ax.set_xscale('log'); ax.set_xlim(q[0], q[-1]); ax.set_ylim(0, 300)
ax.set_xlabel(r'$|\mathbf{q}|$ (Å$^{-1}$)   [1 Å$^{-1}$ = 1.97 keV]'); ax.set_ylabel(r'$\omega$ (meV)')
ax.set_title('k$\\cdot$p/BHZ ELF of SrSn$_2$As$_2$ ($N_k$=50, 6 polar directions)')
ax.legend(fontsize=6.2, loc='upper right', framealpha=0.85, frameon=True, edgecolor='none')
fig.tight_layout(); save(fig, 'T5_elf_map')

# ---------------- spectra
fig, ax = plt.subplots(figsize=(5.0, 3.3))
for (k, lab), c, ls in zip([('light|30000', 'light, 30 keV'), ('light|100000', 'light, 100 keV'), ('light|1000000', 'light, 1 MeV'),
                            ('heavy|1000000', 'heavy, 1 MeV')], SERIES[4:8], ['-', '--', '-.', ':']):
    s = J['spectra'][k]; x = np.array(s['w']) * 1e3; y = np.array(s['dR_dlnw']) / s['total']
    ax.plot(x, y, color=c, ls=ls, lw=2 if ls == ':' else 1.6, label=lab)
ax.axvline(g * 1e3, color=MUTED, lw=0.8); ax.axvline(300, color=MUTED, lw=0.8, ls=':')
ax.text(300 * 0.97, 0.95, r'$\omega_c$', transform=ax.get_xaxis_transform(), ha='right', fontsize=7, color=INK2)
ax.set_xscale('log'); ax.set_xlim(40, 320); ax.set_ylim(bottom=0)
ax.set_xticks([50, 100, 200, 300]); ax.set_xticklabels(['50', '100', '200', '300'])
ax.xaxis.set_minor_formatter(plt.NullFormatter())
ax.set_xlabel(r'energy deposit $\omega$ (meV)'); ax.set_ylabel(r'$(1/R)\,\mathrm{d}R/\mathrm{d}\ln\omega$')
ax.set_title('Where the events come from (k$\\cdot$p model)')
ax.legend(fontsize=7.5); fig.tight_layout(); save(fig, 'T5_spectra')
