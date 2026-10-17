"""T2 figure (open item): effect of free holes on the low-energy loss function.  -> latex/figures/T2_free_carriers.{pdf,png}

eps = kappa_xx + eps_kp(q, w) + [eps_Mermin(q, w; n, m*, gamma) - 1], q = 0.01 1/A along x, m* = 0.2 m_e, gamma = 10 meV
(assumed), hole densities n = 1e18, 1e19, 1e20, 1e21 cm^-3. Interband Pauli blocking by the Fermi sea is NOT included.
Screened plasma energy  w_p* = sqrt(4 pi alpha n / (m* kappa_xx)).
"""
from fig_T2_common import *
import json
import matplotlib.pyplot as plt

fs.use()
q0 = 0.01; qh = np.array([1.0, 0, 0])
w = np.linspace(0.001, W_C, 300)
k, dV = K.kgrid_ball(0.2, 80)
im = K.im_eps(model(SRSN), q0 * qh, w, k, dV, 0.003)
eps_kp = KAPPA_BG[0] + K.kk_real(w, im) + 1j * im
mstar, gam = 0.2 * C.m_e, 0.010
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.9), gridspec_kw=dict(wspace=0.32))
ax[0].plot(w * 1e3, D.elf(eps_kp), color=fs.SERIES[0], label='intrinsic (no carriers)')
out = {}
ls = ['--', '-.', ':', (0, (5, 1, 1, 1))]
for i, nc in enumerate([1e18, 1e19, 1e20, 1e21]):
    n = nc / C.cm**3
    e = eps_kp + (D.mermin(q0 * HBARC, w, n, gam, mstar) - 1)
    wp = D.plasma_frequency(n, mstar); wps = D.plasma_frequency(n, mstar, KAPPA_BG[0])
    kF = (3 * np.pi**2 * n) ** (1 / 3); EF = kF**2 / (2 * mstar)
    out[f'{nc:.0e}'] = dict(wp_eV=float(wp), wp_screened_eV=float(wps), kF_invA=float(kF / HBARC), EF_eV=float(EF))
    ax[0].plot(w * 1e3, D.elf(e), color=fs.SERIES[i + 1], ls=ls[i], lw=1.2, label=rf'$p=10^{{{int(np.log10(nc))}}}$ cm$^{{-3}}$')
ax[0].set(yscale='log', ylim=(1e-5, 300), xlim=(0, 300), xlabel=r'$\omega$ (meV)', ylabel=r'Im$[-1/\epsilon]$',
          title=r'(a) $q=0.01$ Å$^{-1}\parallel x$, $m^*=0.2m_e$')
ax[0].legend(loc='upper right', fontsize=6.5, ncol=1)
nn = np.geomspace(1e16, 1e22, 200)
ax[1].loglog(nn, 1e3 * D.plasma_frequency(nn / C.cm**3, mstar, KAPPA_BG[0]), color=fs.SERIES[0], label=r'$\omega_p^*$, $\kappa=19.6$')
ax[1].loglog(nn, 1e3 * D.plasma_frequency(nn / C.cm**3, mstar), color=fs.SERIES[1], ls='--', label=r'$\omega_p$ (unscreened)')
ax[1].axhline(2e3 * SRSN['M'], color=fs.MUTED, ls=':', lw=0.8); ax[1].text(1.5e16, 2e3 * SRSN['M'] * 1.15, r'$2M$ (gap at $\Gamma$)', fontsize=7, color=fs.INK2)
ax[1].axhline(1e3 * W_C, color=fs.MUTED, ls='-.', lw=0.8); ax[1].text(1.5e16, 1e3 * W_C * 1.15, r'$\omega_c$', fontsize=7, color=fs.INK2)
ax[1].set(xlabel=r'hole density $p$ (cm$^{-3}$)', ylabel='plasma energy (meV)', title=r'(b) plasma energy, $m^*=0.2m_e$')
ax[1].legend(loc='lower right', fontsize=7)
print(out)
json.dump(out, open(os.path.join(os.environ.get('T2_OUT', '/tmp'), 'T2_carriers.json'), 'w'), indent=1)
fs.save(fig, 'T2_free_carriers')
