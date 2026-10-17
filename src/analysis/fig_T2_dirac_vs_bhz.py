"""T2 figure: Im eps(q, w) of the 4-band BHZ k.p response vs the analytic massive-Dirac result.  -> T2_dirac_vs_bhz

(a) B = D = 0 limit (M, A_par, A_z of SrSn2As2), q = 0.02 1/A along x: kp_response.im_eps (ball kcut = 0.15 1/A, n = 90,
    sigma = 2 meV) vs dielectric.dirac_eps_aniso (g = 2, Lambda -> infinity), raw and Gaussian-smoothed with the same sigma.
(b) relative deviation from the smoothed analytic curve.
(c) full SrSn2As2 parameters (kcut = 0.2, n = 90, sigma = 3 meV) vs the Dirac model with the same M, A, for q along x and z.
"""
from fig_T2_common import *
import json
import matplotlib.pyplot as plt

fs.use()
q0 = 0.02
w = np.linspace(0.0005, 0.25, 500)
p0 = dirac_limit(SRSN)
v3 = np.array([SRSN['A_par'], SRSN['A_par'], SRSN['A_z']]) / HBARC
k, dV = K.kgrid_ball(0.15, 90)
im_b = K.im_eps(model(p0), np.array([q0, 0, 0]), w, k, dV, sigma=0.002)
ref = D.dirac_eps_aniso(np.array([[q0 * HBARC, 0, 0]]), w, v3, SRSN['M'], [1, 1, 1], g=2, Lam=1e5).imag.ravel()
we = np.linspace(w[0], w[-1] + 0.02, 540)                     # extended grid avoids the convolution edge
ref_ext = D.dirac_eps_aniso(np.array([[q0 * HBARC, 0, 0]]), we, v3, SRSN['M'], [1, 1, 1], g=2, Lam=1e5).imag.ravel()
ref_s = gauss_smooth(we, ref_ext, 0.002)[:len(w)]
win = (w > 0.08) & (w < 0.2)
dev = (im_b - ref_s) / ref_s
stats = dict(mean_abs_dev=float(np.mean(np.abs(dev[win]))), max_abs_dev=float(np.max(np.abs(dev[win]))),
             mean_abs_dev_raw=float(np.mean(np.abs((im_b - ref) / ref)[win])),
             below_gap_max_ratio=float(np.max(im_b[w < 2 * SRSN['M'] - 0.01]) / ref.max()))
print('B=D=0 vs Dirac, window 80-200 meV:', stats)

fig, ax = plt.subplots(1, 3, figsize=(7.6, 2.8), gridspec_kw=dict(wspace=0.42))
ax[0].plot(w * 1e3, im_b, color=fs.SERIES[0], label=r'BHZ, $B\!=\!D\!=\!0$')
ax[0].plot(w * 1e3, ref, color=fs.SERIES[1], ls='--', lw=1.1, label='Dirac analytic')
ax[0].plot(w * 1e3, ref_s, color=fs.INK, ls=':', lw=1.0, label=r'analytic $\ast$ Gaussian')
ax[0].set(xlabel=r'$\omega$ (meV)', ylabel=r'Im $\epsilon$', title=r'(a) Dirac limit, $q=0.02$ Å$^{-1}\!\parallel\!x$', xlim=(0, 250))
ax[0].legend(loc='center right', fontsize=7)
ax[1].plot(w[w > 0.05] * 1e3, 100 * dev[w > 0.05], color=fs.SERIES[0], lw=1.0)
ax[1].axhspan(-0.5, 0.5, color=fs.SERIES[2], alpha=0.15, lw=0)
ax[1].axvspan(80, 200, color=fs.GRID, alpha=0.5, lw=0)
ax[1].set(xlabel=r'$\omega$ (meV)', ylabel='deviation from analytic (%)', title='(b) relative deviation', xlim=(50, 250), ylim=(-3, 3))
ax[1].text(140, 2.3, 'window used', ha='center', fontsize=7, color=fs.INK2)
ax[1].text(240, 0.65, r'$\pm0.5\%$', ha='right', fontsize=7, color=fs.INK2)

# (c) full parameters
w2 = np.linspace(0.0005, W_C, 600)
k2, dV2 = K.kgrid_ball(0.2, 90)
mk = model(SRSN)
for i, (qh, lab) in enumerate([((1, 0, 0), 'x'), ((0, 0, 1), 'z')]):
    qh = np.array(qh, float)
    im_full = K.im_eps(mk, q0 * qh, w2, k2, dV2, sigma=0.003)
    im_d = D.dirac_eps_aniso(np.array([q0 * HBARC * qh]), w2, v3, SRSN['M'], [1, 1, 1], g=2, Lam=1e5).imag.ravel()
    ls = ['-', '-.'][i]
    ax[2].plot(w2 * 1e3, im_full, color=fs.SERIES[0], ls=ls, label=rf'BHZ, $\hat q\parallel {lab}$')
    ax[2].plot(w2 * 1e3, im_d, color=fs.SERIES[1], ls=['--', ':'][i], lw=1.1, label=rf'Dirac, $\hat q\parallel {lab}$')
    stats[f'peak_ratio_{lab}'] = float(im_full.max() / im_d.max())
    stats[f'ratio_at_100meV_{lab}'] = float(np.interp(0.1, w2, im_full) / np.interp(0.1, w2, im_d))
ax[2].set(xlabel=r'$\omega$ (meV)', ylabel=r'Im $\epsilon$', title=r'(c) SrSn$_2$As$_2$, $q=0.02$ Å$^{-1}$', xlim=(0, 300))
ax[2].legend(loc='upper right', fontsize=6.5)
print(stats)
json.dump(stats, open(os.path.join(os.environ.get('T2_OUT', '/tmp'), 'T2_dirac_vs_bhz.json'), 'w'))
fs.save(fig, 'T2_dirac_vs_bhz')
