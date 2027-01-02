"""Figure: fully ab initio bulk pair yield for dark-matter deposits at 135 K (yield_si_dm_abinitio.py) vs the Ramanathan-Kurinsky
p100K table used by CCDarkSens. Left: mean pairs <n>(E) with the 1-sigma band (stat + model + ab initio gap chain). Right:
p1..p4 near threshold. Output: latex/figures/Y_dm_pn_abinitio.png"""
import json, os, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'src'))
from dmtargets.paths import expand as dmt_expand  # noqa: E402
d = json.load(open(os.path.join(ROOT, 'data', 'si_ionization', 'abinitio', 'pn_135K_abinitio.json')))
E = np.array(d['E']); n = np.arange(1, 21)
rk = np.loadtxt(dmt_expand('~/work/ccd_build/src/data/p100K.dat')); Erk, Prk = rk[:, 0], rk[:, 1:]
fig, (a1, a2) = plt.subplots(1, 2, figsize=(11.5, 4.2))
BLUE, GRAY = '#2c4fa8', '0.35'
m = d['modes']['heavy']; p = np.array(m['p']); et = np.array(m['err_total'])
mean = p @ n
# error on <n>: propagate the total per-n errors as fully correlated within a variant (conservative): use the gap and model shifts
eg = np.array(m['err_gap']); em = np.array(m['err_model'])
sig = np.sqrt((eg @ n) ** 2 / 4 + (em @ n) ** 2 / 4 + 1e-6)          # half of |sum n dp| per source ~ shift of <n>
ok = E >= 1.2
a1.plot(Erk, Prk @ n, color=GRAY, ls='--', lw=1.6, label='Ramanathan-Kurinsky p100K (CCDarkSens)')
a1.plot(E[ok], mean[ok], color=BLUE, lw=2, label='this work, ab initio, 135 K (heavy mediator)')
a1.fill_between(E[ok], (mean - sig)[ok], (mean + sig)[ok], color=BLUE, alpha=0.18, lw=0)
for eps, lab in ((3.75, r'$E/3.75$ eV (measured $\varepsilon$, 5.9 keV)'),):
    a1.plot(E, np.maximum(E / eps, 1), color='0.6', lw=1, ls=':', label=lab)
a1.set_xlim(1, 50); a1.set_ylim(0, 14); a1.set_xlabel('deposited energy (eV)'); a1.set_ylabel(r'mean pairs $\langle n\rangle$')
a1.legend(fontsize=8, frameon=False, loc='upper left')
cols = ['#2c4fa8', '#c0504d', '#4f9a4f', '#8064a2']
for k in range(4):
    a2.plot(E[ok], p[ok, k], color=cols[k], lw=2, label=f'$p_{k + 1}$')
    a2.fill_between(E[ok], (p - et)[ok, k], (p + et)[ok, k], color=cols[k], alpha=0.15, lw=0)
    a2.plot(Erk, Prk[:, k], color=cols[k], lw=1.2, ls='--')
a2.set_xlim(1, 16); a2.set_ylim(0, 1.02); a2.set_xlabel('deposited energy (eV)'); a2.set_ylabel('probability')
a2.text(0.98, 0.97, 'solid + band: this work (135 K)\ndashed: RK p100K', transform=a2.transAxes, ha='right', va='top', fontsize=8)
a2.legend(fontsize=8, frameon=False, loc='center right')
for ax in (a1, a2):
    ax.grid(alpha=0.25, lw=0.6)
    for s in ('top', 'right'):
        ax.spines[s].set_visible(False)
eps = m['eps150']
fig.suptitle(f"Ab initio bulk pair yield for DM deposits, 135 K: eps(150 eV) = {eps['central']:.2f} "
             f"(+{eps['gap+1s'] - eps['central']:.2f}/{eps['gap-1s'] - eps['central']:.2f} gap, "
             f"{eps['all_X'] - eps['central']:+.2f} model); measured 3.71-3.75", fontsize=10.5)
fig.tight_layout(); fig.savefig(os.path.join(ROOT, 'latex', 'figures', 'Y_dm_pn_abinitio.png'), dpi=170)
print('ok')
