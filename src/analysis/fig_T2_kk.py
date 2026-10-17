"""T2 figure: Kramers-Kronig tests of the numerical helpers.  -> latex/figures/T2_kk_test.{pdf,png}

(a) Gaussian absorption line Im eps = a[exp(-(w-w0)^2/2s^2) - exp(-(w+w0)^2/2s^2)], w0 = 80 meV, s = 3 meV, a = 5, on the
    PRODUCTION energy grid of elf_table (300 points on [1 meV, 300 meV]): Re eps - 1 from kp_response.kk_real and
    dielectric.kk_real_from_imag vs the exact Dawson-function result (2a/sqrt(pi)) [F((w+w0)/sqrt2 s) - F((w-w0)/sqrt2 s)].
(b) gapped Dirac cone at q = 0 (SrSn2As2 M, A_par; g = 2): subtracted KK  Re eps(w) - Re eps(0)  from kk_real of the
    analytic Im eps on [0, 1 eV] plus the analytic tail beyond 1 eV, vs the closed-form real part of dielectric.dirac_eps.
(c) absolute errors.
"""
from fig_T2_common import *
import json
from scipy.integrate import quad
from scipy.special import dawsn
import matplotlib.pyplot as plt

fs.use()
out = {}
# (a) Gaussian line on the production grid
w0, sg, amp = 0.08, 0.003, 5.0
w = np.linspace(0.001, W_C, 300)
im_g = amp * (np.exp(-0.5 * ((w - w0) / sg) ** 2) - np.exp(-0.5 * ((w + w0) / sg) ** 2))
exact = 2 * amp / np.sqrt(np.pi) * (dawsn((w + w0) / (np.sqrt(2) * sg)) - dawsn((w - w0) / (np.sqrt(2) * sg)))
re_kp = K.kk_real(w, im_g)                                         # Re eps - background
re_di = D.kk_real_from_imag(w, im_g) - 1.0                         # helper adds the vacuum 1
scale = np.max(np.abs(exact))
out['gauss_max_rel_err_kp'] = float(np.max(np.abs(re_kp - exact)) / scale)
bad = np.abs(re_di - exact) > 10 * scale
out['gauss_n_bad_points_dielectric'] = int(bad.sum()); out['gauss_bad_w_dielectric'] = w[bad].tolist()
out['gauss_max_rel_err_dielectric_excl_bad'] = float(np.max(np.abs(re_di - exact)[~bad]) / scale)
out['gauss_static_rel_err_kp'] = float(abs(re_kp[0] - exact[0]) / exact[0])
# same test on a 4x finer grid (convergence of the trapezoid PV scheme)
wf = np.linspace(0.001, W_C, 1200)
imf = amp * (np.exp(-0.5 * ((wf - w0) / sg) ** 2) - np.exp(-0.5 * ((wf + w0) / sg) ** 2))
exf = 2 * amp / np.sqrt(np.pi) * (dawsn((wf + w0) / (np.sqrt(2) * sg)) - dawsn((wf - w0) / (np.sqrt(2) * sg)))
out['gauss_max_rel_err_kp_fine'] = float(np.max(np.abs(K.kk_real(wf, imf) - exf)) / scale)

# (b) Dirac q = 0
M, v = SRSN['M'], SRSN['A_par'] / HBARC
wd = np.linspace(0, 1.0, 4001)
im_d = dirac_im_closed(wd**2, M, 2, v)
kk = K.kk_real(wd, im_d)
Wc = wd[-1]
tail = np.array([quad(lambda x: 2 / np.pi * x * dirac_im_closed(x**2, M, 2, v) * (1 / (x**2 - wi**2) - 1 / x**2), Wc, np.inf,
                      limit=200)[0] for wi in wd])
kk_sub = kk - kk[0] + tail
an = D.dirac_eps(0.0 * wd, wd, v, M, 0.0, g=2, Lam=1e6, cut_im=False).real
an_sub = an - an[0]
sel2 = (wd <= 0.3) & (np.abs(wd - 2 * M) > 0.002)
out['dirac_max_abs_err'] = float(np.max(np.abs(kk_sub - an_sub)[sel2]))
out['dirac_scale'] = float(np.max(np.abs(an_sub[wd <= 0.3])))
print(out)
json.dump(out, open(os.path.join(os.environ.get('T2_OUT', '/tmp'), 'T2_kk.json'), 'w'), indent=1)

fig, ax = plt.subplots(1, 3, figsize=(7.6, 2.8), gridspec_kw=dict(wspace=0.42))
ax[0].plot(w * 1e3, exact, color=fs.INK, lw=0.9, ls='-', label='exact (Dawson)')
ax[0].plot(w * 1e3, re_kp, color=fs.SERIES[0], ls='--', label=r'kp\_response.kk\_real')
ax[0].plot(w * 1e3, re_di, color=fs.SERIES[1], ls=':', lw=1.3, label=r'dielectric.kk\_real\_from\_imag')
ax[0].plot(w * 1e3, im_g, color=fs.SERIES[2], ls='-.', lw=1.0, label=r'Im $\epsilon$ (input)')
ax[0].set(xlim=(0, 300), ylim=(-4, 10), xlabel=r'$\omega$ (meV)', ylabel=r'Re $\epsilon-1$;  Im $\epsilon$', title=r'(a) Gaussian line, $\Delta\omega=1$ meV')
ax[0].legend(loc='upper right', fontsize=6)
ax[1].plot(wd * 1e3, an_sub, color=fs.INK, lw=0.9, label='closed form')
ax[1].plot(wd * 1e3, kk_sub, color=fs.SERIES[0], ls='--', label='KK of Im (+ tail)')
ax[1].plot(wd * 1e3, im_d, color=fs.SERIES[2], ls='-.', lw=1.1, label=r'Im $\epsilon$ (input)')
ax[1].set(xlim=(0, 300), xlabel=r'$\omega$ (meV)', ylabel=r'Re $\epsilon(\omega)-$Re $\epsilon(0)$;  Im $\epsilon$',
          title=r'(b) gapped Dirac, $q=0$', ylim=(-8, 8))
ax[1].legend(loc='lower left', fontsize=6.5)
ax[2].semilogy(w * 1e3, np.abs(re_kp - exact) + 1e-12, color=fs.SERIES[0], label='Gaussian, kp\\_response')
ax[2].semilogy(w * 1e3, np.abs(re_di - exact) + 1e-12, color=fs.SERIES[2], ls=':', lw=1.2, label='Gaussian, dielectric')
ax[2].semilogy(wd[wd <= 0.3] * 1e3, np.abs(kk_sub - an_sub)[wd <= 0.3] + 1e-12, color=fs.SERIES[1], ls='--', label='Dirac, kp\\_response')
ax[2].set(xlim=(0, 300), ylim=(1e-5, 1e3), xlabel=r'$\omega$ (meV)', ylabel=r'|KK $-$ analytic|', title='(c) absolute error')
ax[2].legend(loc='upper right', fontsize=6.5)
fs.save(fig, 'T2_kk_test')
