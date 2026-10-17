"""T1 convergence study: rate vs number of log-spaced q and omega points (ideal isotropic Dirac ELF).

The ELF is evaluated once per mass on a nested 1281 x 1281 log grid; coarser nested grids (N = 1 + 1280/2^k)
are passed to the library integrator rates.scatter_rate_per_sigma unchanged, with a lookup elf_fn.
Output: latex/figures/T1_convergence.{pdf,png} and T1_convergence.json.
Run: OMP_NUM_THREADS=1 nice python src/analysis/fig_T1_convergence.py   (~4 min; REPLOT=1 redraws from the json)
"""
import json, time
import numpy as np
import matplotlib.pyplot as plt
from fig_T1_common import C, R, IDEAL, elf_dirac, dirac_grids, VMAX
from figstyle import use, save, SERIES, FIGDIR

use()
NREF = 1281
NS = [11, 21, 41, 81, 161, 321, 641]
MASSES = [3e4, 1e5, 1e6]
MEDS = ['light', 'heavy']


def chunked(fn, Q, W, rows=64):
    out = np.empty(np.broadcast(Q, W).shape)
    for i in range(0, Q.shape[0], rows):
        out[i:i + rows] = fn(Q[i:i + rows], W[i:i + rows])
    return out


def lookup_elf(qf, wf, table):
    def f(Q, W):
        iq = np.searchsorted(qf, Q.ravel()); iw = np.searchsorted(wf, W.ravel())
        iq = np.clip(iq, 0, qf.size - 1); iw = np.clip(iw, 0, wf.size - 1)
        assert np.allclose(qf[iq], Q.ravel(), rtol=1e-12) and np.allclose(wf[iw], W.ravel(), rtol=1e-12)
        return table[iq, iw].reshape(Q.shape)
    return f


def sub(a, n):
    step = (a.size - 1) // (n - 1)
    return a[::step]


import os
res = {}
t0 = time.time()
if os.environ.get('REPLOT'):
    res = json.load(open(f'{FIGDIR}/T1_convergence.json'))['res']; MASSES_RUN = []
else:
    MASSES_RUN = MASSES
E_th = 2 * IDEAL['Delta']
Ec = 2 * IDEAL['Lam'] * IDEAL['vF']           # end of the linear Dirac dispersion; ELF is cut to 0 above it
for m in MASSES_RUN:
    wmax = 0.5 * m * VMAX**2
    tabs = {}
    for g in ['A', 'B']:
        qf, wf = dirac_grids(m, NREF, NREF)
        if g == 'B':                              # 'aligned' grid: last omega node exactly at the cutoff E_c
            wf = np.geomspace(wf[0], min(wmax, Ec), NREF)
        Qf, Wf = np.meshgrid(qf, wf, indexing='ij')
        tabs[g] = (qf, wf, lookup_elf(qf, wf, chunked(elf_dirac, Qf, Wf)))
    for med in MEDS:
        def rate(g, nq, nw):
            qf, wf, elf = tabs[g]
            return R.scatter_rate_per_sigma(elf, m, IDEAL['rho'], med, E_th=E_th * 0.99999,
                                            q_grid=sub(qf, nq), w_grid=sub(wf, nw))
        ref = rate('B', NREF, NREF)
        dq = [rate('B', n, NREF) / ref - 1 for n in NS]
        dwA = [rate('A', NREF, n) / ref - 1 for n in NS]
        dwB = [rate('B', NREF, n) / ref - 1 for n in NS]
        ddB = [rate('B', n, n) / ref - 1 for n in NS]
        # grids used for the published tables (s4_candidates.py: 160 q x 120 w, grid A) -- direct ELF evaluation
        qg, wg = dirac_grids(m, 160, 120)
        prod = R.scatter_rate_per_sigma(elf_dirac, m, IDEAL['rho'], med, E_th=E_th, q_grid=qg, w_grid=wg) / ref - 1
        prodB = R.scatter_rate_per_sigma(elf_dirac, m, IDEAL['rho'], med, E_th=E_th, q_grid=qg,
                                         w_grid=np.geomspace(wg[0], min(wmax, Ec), 120)) / ref - 1
        # library default grids (300 w x 400 q, w from E_th to w_max)
        dflt = R.scatter_rate_per_sigma(elf_dirac, m, IDEAL['rho'], med, E_th=E_th) / ref - 1
        res[f'{m:.0e}_{med}'] = dict(m=m, med=med, ref=ref, reach_ref=3 / ref, dq=dq, dwA=dwA, dwB=dwB, dboth=ddB,
                                     s4_grid_160x120=prod, aligned_160x120=prodB, library_default=dflt)
        print(f'm={m:.0e} {med:5s} R={ref:.4e}/(kg yr) reach={3/ref:.4e} cm2 | s4 grid {prod:+.2e} aligned160x120 {prodB:+.2e} '
              f'default {dflt:+.2e} | dq {["%.1e" % x for x in dq]} | dwA {["%.1e" % x for x in dwA]} '
              f'| dwB {["%.1e" % x for x in dwB]} | both {["%.1e" % x for x in ddB]} ({time.time()-t0:.0f}s)', flush=True)

if MASSES_RUN:
    json.dump(dict(NS=NS, NREF=NREF, res=res), open(f'{FIGDIR}/T1_convergence.json', 'w'), indent=1)

fig, axs = plt.subplots(1, 3, figsize=(7.0, 2.6), sharey=True)
marks = {'light': ('o', '-'), 'heavy': ('s', '--')}
panels = [(axs[0], 'dq', r'$N_q$ ($N_\omega=1281$)', '(a) $q$ grid'),
          (axs[1], 'dwA', r'$N_\omega$ ($N_q=1281$)', r'(b) $\omega$ grid to $1.2E_c$'),
          (axs[2], 'dwB', r'$N_\omega$ ($N_q=1281$)', r'(c) $\omega$ grid to $E_c$')]
for ax, key, lab, title in panels:
    for i, m in enumerate(MASSES):
        for med in MEDS:
            r = res[f'{m:.0e}_{med}']
            y = np.abs(r[key]); y = np.where(y > 0, y, 1e-12)
            mk, ls = marks[med]
            ax.loglog(NS, y, ls=ls, marker=mk, color=SERIES[i], lw=1.0, ms=3.2, mfc='white' if med == 'heavy' else SERIES[i],
                      label=(f'{m/1e3:g} keV' if m < 1e6 else f'{m/1e6:g} MeV') + f', {med}' if ax is axs[0] else None)
    ax.axhline(1e-2, color='0.4', lw=0.8, ls=':')
    if ax is axs[0]:
        ax.text(700, 1.3e-2, '1%', fontsize=7, color='0.3', ha='right')
    ax.set_xlabel(lab); ax.set_title(title, loc='left')
    ax.set_ylim(1e-7, 3)
axs[0].set_ylabel(r'$|R_N/R_{\rm ref}-1|$')
axs[0].legend(ncol=1, fontsize=6, loc='lower left')
fig.tight_layout()
save(fig, 'T1_convergence')
