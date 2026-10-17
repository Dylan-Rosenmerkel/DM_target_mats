"""T2 figure: joint density of states of the BHZ models.  -> latex/figures/T2_jdos.{pdf,png}

(a) q = 0 JDOS J(w) = int d^3k/(2pi)^3 sum_{v,c} delta(w - E_c + E_v) for SrSn2As2, its massive-Dirac limit (numerical and
analytic) and the ring demo set; (b) matrix-element-weighted JDOS at q = 0.02 1/A along x (the quantity in Im eps).
Grid: ball |k| < 0.2 1/A, n = 90, Gaussian sigma = 3 meV.
"""
from fig_T2_common import *
import matplotlib.pyplot as plt

fs.use()
w = np.linspace(0.0, W_C, 601)
sets = [(SRSN, r'SrSn$_2$As$_2$ BHZ', '-'), (dirac_limit(SRSN), r'Dirac limit ($B\!=\!D\!=\!0$)', '--'), (RING, 'ring demo', '-.')]
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.9), gridspec_kw=dict(wspace=0.3))
cols = [fs.SERIES[0], fs.SERIES[1], fs.SERIES[2]]
for (p, lab, ls), c in zip(sets, cols):
    J = jdos(model(p), w, n=90) * 1e3            # 1/(eV nm^3)
    ax[0].plot(w * 1e3, J, color=c, ls=ls, label=lab)
    Jw = jdos(model(p), w, n=90, qvec=(0.02, 0, 0), weighted=True) * 1e3
    ax[1].plot(w * 1e3, Jw, color=c, ls=ls, label=lab)
we = np.linspace(0.0, W_C + 0.03, 661)                       # extended grid: no convolution edge effect at w_c
Ja = gauss_smooth(we, dirac_jdos_analytic(we, SRSN['M'], SRSN['A_par'] ** 2 * SRSN['A_z']), 0.003)[:601] * 1e3
ax[0].plot(w * 1e3, Ja, color=fs.INK, lw=0.9, ls=':', label='Dirac analytic (smoothed)')
ax[0].set(xlabel=r'$\omega$ (meV)', ylabel=r'$J(\omega)$ (eV$^{-1}$ nm$^{-3}$)', title=r'(a) JDOS, $q=0$', xlim=(0, 300), ylim=(0, None))
ax[1].set(xlabel=r'$\omega$ (meV)', ylabel=r'$J_{|M|^2}(\omega)$ (eV$^{-1}$ nm$^{-3}$)',
          title=r'(b) weighted JDOS, $q=0.02$ Å$^{-1}\parallel x$', xlim=(0, 300), ylim=(0, None))
ax[0].legend(loc='upper left', fontsize=7); ax[1].legend(loc='upper left', fontsize=7)
fs.save(fig, 'T2_jdos')
