"""T5 figure: sensitivity small multiples of the SrSn2As2 k.p reach, relative to the baseline, vs
(a) the minimum direct gap (M scan, other BHZ parameters fixed), (b) the background kappa scale, (c) the velocity scale
(A_par and A_z together), (d) UV/numerical cutoffs (k-ball radius k_c and KK split frequency w_c with kappa_bg(w_c)).
Input: data/calculations/srsn2as2_T5_scans.json. Output: latex/figures/T5_sensitivity.{pdf,png}. Prints fitted exponents.
"""
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import matplotlib.pyplot as plt
from figstyle import use, SERIES, INK2, MUTED, save, ROOT
from fig_T5_reach import obs, S

LAB = ['light 30 keV', 'light 100 keV', 'light 1 MeV', 'heavy 1 MeV', r"absorption, $m_{A'}=1.5\,E_g$"]
STY = [dict(color=SERIES[4], ls='-', marker='o'), dict(color=SERIES[5], ls='--', marker='s'), dict(color=SERIES[6], ls='-.', marker='^'),
       dict(color=SERIES[7], ls=':', marker='D'), dict(color=INK2, ls=(0, (1, 1)), marker='x')]
b0 = obs(S['base'])
use()
fig, axs = plt.subplots(2, 2, figsize=(6.8, 5.6))

# (a) gap
keys = ['base'] + [k for k in S if k.startswith('M=')]
g = np.array([S[k]['gap_dir'] for k in keys]) * 1e3; o = np.array([obs(S[k]) for k in keys]) / b0; i = np.argsort(g)
ax = axs[0, 0]
for j in range(5):
    y = o[i, j]; y[~np.isfinite(y)] = np.nan
    ax.plot(g[i], y, label=LAB[j], **STY[j])
ax.axvspan(g[keys.index('base')] - 15, g[keys.index('base')] + 15, color=SERIES[0], alpha=0.08, lw=0)
ax.set_xlabel(r'min. direct gap $E_g$ (meV)  [$M$ scan]'); ax.set_yscale('log'); ax.set_title('(a) gap')
ax.text(0.03, 0.95, 'shaded: $\\pm$15 meV', transform=ax.transAxes, fontsize=7, color=INK2, va='top')

# (b) kappa
ks = [0.5, 0.75, 0.8, 1.0, 1.2, 1.25, 1.5, 2.0]
o = np.array([obs(S['base'] if s == 1.0 else S[f'kappa x{s}']) for s in ks]) / b0
ax = axs[0, 1]
expo = {}
for j in range(5):
    ax.plot(ks, o[:, j], **STY[j])
    expo[LAB[j]] = np.polyfit(np.log(ks), np.log(o[:, j]), 1)[0]
x = np.array([0.5, 2.0]); ax.plot(x, x ** 2, color=MUTED, lw=0.8, ls='--'); ax.text(1.75, 1.75 ** 2 * 1.25, r'$\propto\kappa^2$', fontsize=7, color=MUTED)
ax.plot(x, x ** 1, color=MUTED, lw=0.8, ls=':'); ax.text(1.75, 1.75 * 0.62, r'$\propto\kappa$', fontsize=7, color=MUTED)
ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlabel(r'$\kappa_{\rm bg}$ scale factor'); ax.set_title(r'(b) background $\kappa$')
ax.set_xticks([0.5, 0.75, 1, 1.5, 2]); ax.set_xticklabels(['0.5', '0.75', '1', '1.5', '2']); ax.minorticks_off()

# (c) velocity
vs = [0.8, 0.9, 1.0, 1.1, 1.2]
o = np.array([obs(S['base'] if s == 1.0 else S[f'A x{s}']) for s in vs]) / b0
ax = axs[1, 0]; expv = {}
for j in range(5):
    ax.plot(vs, o[:, j], **STY[j]); expv[LAB[j]] = np.polyfit(np.log(vs), np.log(o[:, j]), 1)[0]
x = np.array([0.8, 1.2]); ax.plot(x, x, color=MUTED, lw=0.8, ls=':'); ax.text(1.12, 1.12 * 0.85, r'$\propto v$', fontsize=7, color=MUTED)
ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlabel(r'velocity scale ($A_\parallel$, $A_z$)'); ax.set_title('(c) band velocity')
ax.set_xticks(vs); ax.set_xticklabels([str(v) for v in vs]); ax.minorticks_off()

# (d) cutoffs
cats = [('kcut=0.15', '$k_c$=0.15'), ('base', 'base\n$k_c$=0.2, $\\omega_c$=0.3'), ('kcut=0.25', '$k_c$=0.25'),
        ('wc=0.2', '$\\omega_c$=0.2'), ('wc=0.4', '$\\omega_c$=0.4')]
o = np.array([obs(S[k]) for k, _ in cats]) / b0
ax = axs[1, 1]
for j in range(5):
    ax.plot(np.arange(len(cats)) + (j - 2) * 0.06, o[:, j], ls='none', marker=STY[j]['marker'], color=STY[j]['color'], label=LAB[j])
ax.set_xticks(range(len(cats))); ax.set_xticklabels([c for _, c in cats], fontsize=6.5)
ax.set_yscale('log'); ax.set_title(r'(d) cutoffs ($k_c$ in Å$^{-1}$, $\omega_c$ in eV)')
ax.axvline(2.5, color=MUTED, lw=0.5)
for a in axs.ravel():
    a.axhline(1, color=MUTED, lw=0.6)
    a.set_ylabel(r'reach / baseline')
axs[0, 0].legend(fontsize=6.5, loc='upper left', bbox_to_anchor=(0.0, 0.88))
fig.tight_layout(); save(fig, 'T5_sensitivity')
print('kappa exponents', {k: round(v, 2) for k, v in expo.items()})
print('velocity exponents', {k: round(v, 2) for k, v in expv.items()})
for k in keys:
    print(k, 'gap_dir %.1f gap_ind %.1f k_ring %.3f' % (1e3 * S[k]['gap_dir'], 1e3 * S[k]['gap_ind'], S[k]['k_ring']), ' '.join('%.2e' % x for x in obs(S[k])))
