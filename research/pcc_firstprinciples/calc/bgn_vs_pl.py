"""Our band-gap narrowing (bgn/bgn_rpa.py run at 20 K and 300 K -> results/bgn_rpa_20K.json) against the optical
(photoluminescence) data of n-Si in data/literature/bgn_nSi_optical_digitized.csv.
-> results/bgn_vs_pl.json, figures/bgn_vs_pl.png

What is compared.
  ours : dEg = -(sum of the chemical-potential shifts), i.e. the narrowing seen by p0*n0 (what the collection model uses).
  PL   : Wagner 1985 line-shape fit E_G2 (+-10 meV per the paper); Wagner 1984 5%-edge and Dumke 1983 shown, not fitted.
The PL number is the shift of the band edge (self-energy at k=0), ours is the shift at the Fermi level; for a
degenerate electron gas the band-edge exchange shift is larger, so ours is expected to sit somewhat BELOW PL.
The cleanest like-for-like test is therefore the SLOPE d(dEg)/d(log10 N) over 1e19-1.6e20, not the offset.
Absorption data (Schmid, Balkanski) measure yet another quantity (gap minus Fermi filling) and are only listed."""
import json, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
d = json.load(open(os.path.join(TOP, 'results', 'bgn_rpa_20K.json')))
ours = {}
for T, recs in d['T'].items():
    recs = sorted({r['N']: r for r in recs}.values(), key=lambda r: r['N'])
    recs = [r for i, r in enumerate(recs) if i == 0 or r['n_cm3'] > 1.001 * recs[i - 1]['n_cm3']]  # grid cap repeats the last n
    ours[T] = (np.array([r['N'] for r in recs]), 1e3 * np.array([r['dEg'] for r in recs]))
f = lambda T, N: np.interp(np.log10(N), np.log10(ours[T][0]), ours[T][1])
rows = [l.rstrip('\n').split(',') for l in open(os.path.join(TOP, 'data', 'literature', 'bgn_nSi_optical_digitized.csv'))
        if l[0] not in '#s']
src = lambda key, T: np.array([[float(r[-2]), float(r[-1])] for r in rows if r[0].startswith(key) and r[2].startswith(T)])
sets = {'20': dict(main=('Wagner PRB32', '20'), extra=[('Wagner PRB29', '10', 'Wagner 1984 (10 K, 5% edge)'),
                                                         ('Dumke', 'low', 'Dumke 1983 (low T)')]),
        '300': dict(main=('Wagner PRB32', '300'), extra=[])}
LO, HI, ERR = 1e19, 1.6e20, 10.0
out = {}
for T, s in sets.items():
    if T not in ours: continue
    P = src(*s['main']); N, y = P[:, 0], P[:, 1]; m = (N >= 0.99 * LO) & (N <= HI)
    res = y - f(T, N)
    A = np.vstack([np.ones(m.sum()), np.log10(N[m]) - 19.5]).T
    coef, cov = np.polyfit(np.log10(N[m]) - 19.5, y[m], 1, w=np.full(m.sum(), 1 / ERR), cov='unscaled')
    NN = np.logspace(np.log10(LO), np.log10(HI), 50); co = np.polyfit(np.log10(NN) - 19.5, f(T, NN), 1)
    out[T] = dict(points=[dict(N=float(a), pl=float(b), ours=float(f(T, a)), diff=float(b - f(T, a))) for a, b in zip(N, y)],
                  slope_pl=float(coef[0]), slope_pl_err=float(np.sqrt(cov[0, 0])), slope_ours=float(co[0]),
                  offset_mean=float(res[m].mean()), offset_sd=float(res[m].std(ddof=1)),
                  chi2_offset_free=float((((res[m] - res[m].mean()) / ERR) ** 2).sum()), npts=int(m.sum()))
    print(T, 'K slope PL %.0f +- %.0f, ours %.0f meV/dec; PL - ours = %.1f +- %.1f meV (%d pts)' % (
        coef[0], np.sqrt(cov[0, 0]), co[0], res[m].mean(), res[m].std(ddof=1), m.sum()))
json.dump(dict(note=__doc__, err_meV=ERR, range=[LO, HI], T=out), open(os.path.join(TOP, 'results', 'bgn_vs_pl.json'), 'w'), indent=1)

import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
Ts = [T for T in ('20', '300') if T in out]
fig, axs = plt.subplots(1, len(Ts), figsize=(5.2 * len(Ts), 4.2), squeeze=False)
for ax, T in zip(axs[0], Ts):
    N, y = ours[T]; k = (N > 2e18) & (N < 3e20); ax.semilogx(N[k], y[k], 'k', lw=2, label=f'this work ({T} K)')
    P = src(*sets[T]['main']); ax.errorbar(P[:, 0], P[:, 1], yerr=ERR, fmt='o', color='C0', label=f'Wagner 1985 PL ({T} K)')
    for (key, tt, lab), mk in zip(sets[T]['extra'], ('s', '^')):
        Q = src(key, tt); ax.plot(Q[:, 0], Q[:, 1], mk, mfc='none', color='0.45', label=lab)
    o = out[T]; ax.text(0.04, 0.96, 'slope 1e19-1.6e20 (meV/decade)\nPL %.0f $\\pm$ %.0f,  ours %.0f' % (
        o['slope_pl'], o['slope_pl_err'], o['slope_ours']), transform=ax.transAxes, va='top', fontsize=9)
    ax.set(xlabel='donor density (cm$^{-3}$)', ylabel='band-gap narrowing (meV)', xlim=(2e18, 3e20), ylim=(0, 190))
    ax.legend(frameon=False, loc='lower right', fontsize=8.5)
fig.tight_layout(); fig.savefig(os.path.join(TOP, 'figures', 'bgn_vs_pl.png'), dpi=140)
