"""T2 figure: bands of the 3D BHZ model, inverted 'ring' vs no ring.  -> latex/figures/T2_bhz_bands.{pdf,png}

(a) SrSn2As2 r2SCAN+SOC fit (k_z line to the left of Gamma, k_x line to the right) with the massive-Dirac limit (B = D = 0);
(b) ring demonstration set M = 0.05 eV, B = 20 eV A^2, A = 0.5 eV A, D = 0; (c) direct gap E_c(k) - E_v(k) along k_x.
"""
from fig_T2_common import *
import matplotlib.pyplot as plt

fs.use()
kk = np.linspace(0, 0.15, 1501)


def line(mdl, ax_i):
    k = np.zeros((len(kk), 3)); k[:, ax_i] = kk
    return mdl.bands(k)[0]


fig, ax = plt.subplots(1, 3, figsize=(7.4, 2.9), gridspec_kw=dict(wspace=0.38))
for j, (p, title) in enumerate([(SRSN, r'(a) SrSn$_2$As$_2$ fit'), (RING, '(b) ring demo set')]):
    m, md = model(p), model(dirac_limit(p))
    for ax_i, sgn in [(2, -1), (0, 1)]:
        E, Ed = line(m, ax_i), line(md, ax_i)
        for b, lab in [(1, 'BHZ'), (2, None)]:
            ax[j].plot(sgn * kk, E[:, b], color=fs.SERIES[0], label=lab if (sgn == 1 and b == 1) else None)
            ax[j].plot(sgn * kk, Ed[:, b], color=fs.SERIES[1], ls='--', lw=1.1,
                       label=r'Dirac ($B\!=\!D\!=\!0$)' if (sgn == 1 and b == 1) else None)
    ax[j].axvline(0, color=fs.MUTED, lw=0.6)
    ax[j].set(xlim=(-0.15, 0.15), ylim=(-0.35, 0.35), xlabel=r'$\leftarrow k_z$ (1/Å)  |  $k_x$ (1/Å) $\rightarrow$',
              ylabel='E (eV)', title=title)
    ax[j].legend(loc='lower center', fontsize=7)
# (c) direct gap along k_x
for i, (p, lab, ls) in enumerate([(SRSN, r'SrSn$_2$As$_2$', '-'), (RING, 'ring demo', '-.')]):
    E = line(model(p), 0); g = E[:, 2] - E[:, 1]
    k0a = np.sqrt(max(2 * p['M'] * p['B_par'] - p['A_par'] ** 2, 0) / (2 * p['B_par'] ** 2))
    ax[2].plot(kk, 1e3 * g, color=fs.SERIES[2 * i], ls=ls, label=lab)
    ax[2].plot([k0a], [1e3 * np.interp(k0a, kk, g)], 'o', color=fs.SERIES[2 * i], ms=4.5, mfc='white')
    print(f'{lab}: gap(Gamma) {1e3 * g[0]:.2f} meV, min direct gap {1e3 * g.min():.3f} meV at k = {kk[g.argmin()]:.4f} 1/A,'
          f' formula k0 = {k0a:.4f}; VB max at k = {kk[E[:, 1].argmax()]:.4f} (E = {1e3 * E[:, 1].max():.2f} meV)')
ax[2].set(xlim=(0, 0.1), ylim=(0, 200), xlabel=r'$k_x$ (1/Å)', ylabel=r'$E_c-E_v$ (meV)', title=r'(c) direct gap; $\circ$ = $k_0$ formula')
ax[2].legend(loc='upper left', fontsize=7)
fs.save(fig, 'T2_bhz_bands')
