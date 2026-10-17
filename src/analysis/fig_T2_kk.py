"""T2 figure: Kramers-Kronig tests of the numerical helpers.  -> latex/figures/T2_kk_test.{pdf,png}

(a) Lorentz oscillator eps = eps_inf + f w0^2/(w0^2 - w^2 - i g w) (w0 = 0.1 eV, g = 0.01 eV, f = 5): Re eps from
    kp_response.kk_real and dielectric.kk_real_from_imag (Im on [0, 3 eV], 6000 points) vs the analytic real part.
(b) gapped Dirac cone at q = 0 (SrSn2As2 M, A_par; g = 2): subtracted KK  Re eps(w) - Re eps(0)  from kk_real of the
    analytic Im eps on [0, 1 eV] plus the analytic tail beyond 1 eV, vs the closed-form real part of dielectric.dirac_eps.
(c) absolute errors.
"""
from fig_T2_common import *
import json
from scipy.integrate import quad
import matplotlib.pyplot as plt

fs.use()
out = {}
# (a) Lorentz
w0, gm, f, einf = 0.1, 0.01, 5.0, 3.0
w = np.linspace(0, 3.0, 6000)
eps = einf + f * w0**2 / (w0**2 - w**2 - 1j * gm * w)
re_kp = (einf - 1) + 1 + K.kk_real(w, eps.imag)                   # kk_real gives Re eps - (constant background)
re_di = (einf - 1) + D.kk_real_from_imag(w, eps.imag)             # kk_real_from_imag includes the vacuum 1
sel = w <= 0.4
out['lorentz_max_abs_err_kp'] = float(np.max(np.abs(re_kp - eps.real)[sel]))
out['lorentz_max_abs_err_dielectric'] = float(np.max(np.abs(re_di - eps.real)[sel]))
out['lorentz_rel_err_static'] = float(abs(re_kp[0] - eps.real[0]) / (eps.real[0] - einf))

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
ax[0].plot(w * 1e3, eps.real, color=fs.INK, lw=0.9, ls='-', label='analytic')
ax[0].plot(w * 1e3, re_kp, color=fs.SERIES[0], ls='--', label=r'kp\_response.kk\_real')
ax[0].plot(w * 1e3, re_di, color=fs.SERIES[1], ls=':', lw=1.3, label=r'dielectric.kk\_real\_from\_imag')
ax[0].set(xlim=(0, 250), xlabel=r'$\omega$ (meV)', ylabel=r'Re $\epsilon$', title='(a) Lorentz oscillator')
ax[0].legend(loc='upper right', fontsize=6.5)
ax[1].plot(wd * 1e3, an_sub, color=fs.INK, lw=0.9, label='closed form')
ax[1].plot(wd * 1e3, kk_sub, color=fs.SERIES[0], ls='--', label='KK of Im (+ tail)')
ax[1].plot(wd * 1e3, im_d, color=fs.SERIES[2], ls='-.', lw=1.1, label=r'Im $\epsilon$ (input)')
ax[1].set(xlim=(0, 300), xlabel=r'$\omega$ (meV)', ylabel=r'Re $\epsilon(\omega)-$Re $\epsilon(0)$;  Im $\epsilon$',
          title=r'(b) gapped Dirac, $q=0$')
ax[1].legend(loc='upper right', fontsize=6.5)
ax[2].semilogy(w[w <= 0.3] * 1e3, np.abs(re_kp - eps.real)[w <= 0.3] + 1e-12, color=fs.SERIES[0], label='Lorentz, kk\\_real')
ax[2].semilogy(wd[wd <= 0.3] * 1e3, np.abs(kk_sub - an_sub)[wd <= 0.3] + 1e-12, color=fs.SERIES[1], ls='--', label='Dirac, kk\\_real')
ax[2].set(xlim=(0, 300), ylim=(1e-5, 10), xlabel=r'$\omega$ (meV)', ylabel=r'|KK $-$ analytic|', title='(c) absolute error')
ax[2].legend(loc='upper right', fontsize=6.5)
fs.save(fig, 'T2_kk_test')
