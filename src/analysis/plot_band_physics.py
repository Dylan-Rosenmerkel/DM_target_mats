"""Figure for the band-rate physics benchmark: Lewis 2025 p2 vs photon energy at 163/213/233 K with extracted error bars, the RK p100K
table, and three cascade variants (own band rate; all five physics items; all + umklapp correction U).
Input: data/benchmarks/yield_si_band_physics.json, yield_rk_baseline.json, si_yield_data.json.  Output: latex/figures/Y_band_physics.png
"""
import json, os
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
B = os.path.join(ROOT, 'data', 'benchmarks')
res = json.load(open(os.path.join(B, 'yield_si_band_physics.json')))
rk = json.load(open(os.path.join(B, 'yield_rk_baseline.json')))['lewis']
dat = json.load(open(os.path.join(B, 'si_yield_data.json')))['lewis2025_pn']
VAR = [('band', 'own band rate', '#2a6fdb', '-'), ('all', '+ five physics items', '#e07a10', '-'),
       ('all_U', '+ umklapp correction', '#8a8a8a', '--')]
fig, axs = plt.subplots(1, 3, figsize=(12, 3.8), sharey=True)
for ax, T in zip(axs, ('163K', '213K', '233K')):
    pts = dat[T]
    ax.errorbar([p['E_eV'] for p in pts], [p['p2'] for p in pts], yerr=[p.get('p2_err', 0.0122) for p in pts], fmt='o', color='k',
                ms=5, capsize=2, label='Lewis 2025 (data)', zorder=5)
    r = [x for x in rk if x['T'] == T]
    ax.plot([x['E'] for x in r], [x['RK p100K:p2'] for x in r], color='#b03060', lw=1.5, ls=':', label='RK p100K')
    for k, lab, c, ls in VAR:
        L = res['variants'][k]['lewis'][T]
        ax.plot([x['E'] for x in L], [x['p2'] for x in L], color=c, lw=2, ls=ls,
                label=f"{lab} ($\\chi^2$={res['variants'][k]['chi2_total']:.0f})" if T == '163K' else lab)
    ax.set_title(T.replace('K', ' K')); ax.set_xlabel('photon energy (eV)'); ax.grid(alpha=0.25)
axs[0].set_ylabel('$p_2$ (two-pair probability)')
axs[0].legend(fontsize=7.5, frameon=False, loc='upper left')
fig.suptitle(f"Near-threshold two-pair probability; RK $\\chi^2$={res['rk_chi2']:.0f}, 16 points", fontsize=10)
fig.tight_layout(); out = os.path.join(ROOT, 'latex', 'figures', 'Y_band_physics.png'); fig.savefig(out, dpi=150); print(out)
