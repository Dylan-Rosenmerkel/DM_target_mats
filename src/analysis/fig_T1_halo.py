"""T1 figure: SHM speed distribution F(v) and mean inverse speed eta(v_min).

(a) Earth-frame F(v): analytic (line) vs Monte-Carlo histogram (markers, 2e6 samples drawn in the galactic frame,
    truncated at v_esc, then boosted by v_E); galactic-frame F (v_E = 0) for comparison.
(b) eta(v_min): closed form dmtargets.halo.eta (line) vs nested adaptive quadrature (markers);
    untruncated boosted Maxwellian (dashed); un-boosted (v_E = 0, dotted).
Run: OMP_NUM_THREADS=1 nice python src/analysis/fig_T1_halo.py
"""
import numpy as np
import matplotlib.pyplot as plt
from fig_T1_common import C, halo, speed_dist, eta_numeric, eta_no_escape, VMAX
from figstyle import use, save, SERIES, INK2

use()
kms = C.c_kms
rng = np.random.default_rng(1)

# Monte-Carlo: galactic-frame truncated Maxwellian, then lab frame v = u - vE
n = 2_000_000
u = rng.normal(scale=C.v0 / np.sqrt(2), size=(int(n * 1.05), 3))
u = u[np.linalg.norm(u, axis=1) < C.vesc][:n]
vlab = np.linalg.norm(u - np.array([0, 0, C.vE]), axis=1) * kms
bins = np.linspace(0, VMAX * kms, 61)
h, e = np.histogram(vlab, bins=bins, density=True)
vc = 0.5 * (e[1:] + e[:-1])

v = np.linspace(0, VMAX * kms * 1.02, 800)
F = speed_dist(v / kms) / kms                       # per (km/s)
Fgal = speed_dist(v / kms, vE=1e-9) / kms

fig, axs = plt.subplots(1, 2, figsize=(6.6, 2.7))
ax = axs[0]
ax.plot(v, F * 1e3, color=SERIES[0], label=r'Earth frame, analytic')
ax.plot(vc, h * 1e3, 'o', color=SERIES[0], mfc='white', ms=3.2, mew=0.8, label=r'Earth frame, MC ($2\times10^6$)')
ax.plot(v, Fgal * 1e3, '--', color=SERIES[1], lw=1.2, label=r'galactic frame ($v_E=0$)')
ax.set_xlabel(r'$v$ [km/s]'); ax.set_ylabel(r'$F(v)$ [$10^{-3}$ (km/s)$^{-1}$]')
ax.set_title('(a) speed distribution', loc='left')
ax.set_xlim(0, 820); ax.set_ylim(0, 5.2)
ax.legend(fontsize=6.8, loc='upper right')

ax = axs[1]
vm = np.linspace(0, 800, 600)
ax.semilogy(vm, halo.eta(vm / kms) / kms * 1e3, color=SERIES[0], label=r'closed form (halo.eta)')
vpts = np.linspace(0, 775, 32)
ax.semilogy(vpts, [eta_numeric(x / kms) / kms * 1e3 for x in vpts], 's', color=SERIES[0], mfc='white', ms=3.2, mew=0.8,
            label='numerical quadrature')
vm2 = vm[vm < 770]
ax.semilogy(vm2, eta_no_escape(vm2 / kms) / kms * 1e3, '--', color=SERIES[1], lw=1.2, label=r'no escape cut ($v_{\rm esc}\to\infty$)')
ax.semilogy(vm, halo.eta(vm / kms, vE=1e-9) / kms * 1e3, ':', color=SERIES[2], lw=1.4, label=r'no boost ($v_E=0$)')
for x, t in [((C.vesc - C.vE) * kms, r'$v_{\rm esc}-v_E$'), (VMAX * kms, r'$v_{\rm esc}+v_E$')]:
    ax.axvline(x, color=INK2, lw=0.6, ls='-.')
    ax.text(x + 8, 1.3e-4, t, rotation=90, fontsize=7, ha='left', va='bottom', color=INK2)
ax.set_ylim(1e-4, 600); ax.set_xlim(0, 840)
ax.set_xlabel(r'$v_{\min}$ [km/s]'); ax.set_ylabel(r'$\eta(v_{\min})$ [$10^{-3}$ s/km]')
ax.set_title(r'(b) mean inverse speed', loc='left')
ax.legend(fontsize=6.8, loc='upper right')
fig.tight_layout()
save(fig, 'T1_halo')

# numbers quoted in the text
print('eta(0) = %.6e s/km ; <1/v> MC = %.6e s/km' % (halo.eta(np.array([0.0]))[0] / kms, np.mean(1 / vlab)))
print('<v> analytic = %.2f km/s ; MC = %.2f km/s' % (np.trapezoid(v * F, v), vlab.mean()))
print('peak of F at %.1f km/s' % v[np.argmax(F)])
print('max |hist-analytic|/max F = %.3e' % (np.max(np.abs(h - speed_dist(vc / kms) / kms)) / F.max()))
