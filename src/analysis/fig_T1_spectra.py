"""T1 figures: where the rate comes from (spectra) and the end-to-end reach for the ideal Dirac benchmark.

T1_spectra: (1/R) dR/dln(omega) and (1/R) dR/dln(q) for m_chi = 30 keV, 100 keV, 1 MeV, light and heavy mediator,
            computed from the same integrand as rates.scatter_rate_per_sigma (checked: totals agree to 1e-12).
T1_reach:   (a) sigma_e reach (3 events, 1 kg yr), light/heavy, aligned 400x400 grids (line) vs data/calculations/candidates.json
            (markers, s4_candidates.py, anisotropic code with 26 directions, 160x120 grids);
            (b) dark-photon kinetic mixing kappa reach; (c) ALP g_aee reach.
Material: ideal isotropic gapped Dirac (v_F = 4e-4, 2Delta = 5 meV, kappa = 40, g = 2, Lambda = 200 eV, rho_T = 3.33 g/cm^3).
Run: OMP_NUM_THREADS=1 nice python src/analysis/fig_T1_spectra.py   (~2 min)
"""
import json, os
import numpy as np
import matplotlib.pyplot as plt
from fig_T1_common import C, R, D, halo, IDEAL, elf_dirac, VMAX
from figstyle import use, save, SERIES, ROOT, FIGDIR

use()
p = IDEAL
Eth = 2 * p['Delta']; Ec = 2 * p['Lam'] * p['vF']


def grids(m, nq=400, nw=400):
    wmax = 0.5 * m * VMAX**2
    wg = np.geomspace(Eth * 1.0001, min(wmax, Ec), nw)
    qg = np.geomspace(Eth / VMAX * 0.5, 2 * m * VMAX, nq)
    return qg, wg


def integrand(m, med, qg, wg):
    """Same algebra as rates.scatter_rate_per_sigma; returns d^2R/dq dw (events/kg/yr/eV^2 for sigma = 1 cm^2)."""
    mu = m * C.m_e / (m + C.m_e)
    Q, W = np.meshgrid(qg, wg, indexing='ij')
    vm = W / Q + Q / (2 * m)
    et = halo.eta(vm.ravel()).reshape(vm.shape)
    I = Q**3 * R.F_DM(Q, med) ** 2 * elf_dirac(Q, W) * et
    rhoT = p['rho'] * C.gram / C.cm**3
    pref = C.rho_chi * C.cm**2 / (m * rhoT * mu**2 * 8 * np.pi**2 * C.alpha) * C.kg * C.year
    return pref * I


masses = [(3e4, '30 keV'), (1e5, '100 keV'), (1e6, '1 MeV')]
fig, axs = plt.subplots(1, 2, figsize=(6.6, 2.7))
info = {}
for i, (m, lab) in enumerate(masses):
    qg, wg = grids(m)
    for med, ls in [('light', '-'), ('heavy', '--')]:
        I = integrand(m, med, qg, wg)
        tot = np.trapezoid(np.trapezoid(I, wg, axis=1), qg)
        lib = R.scatter_rate_per_sigma(elf_dirac, m, p['rho'], med, E_th=Eth * 0.99999, q_grid=qg, w_grid=wg)
        dRdlnw = wg * np.trapezoid(I, qg, axis=0) / tot
        dRdlnq = qg * np.trapezoid(I, wg, axis=1) / tot
        info[f'{lab}_{med}'] = dict(total=tot, lib=lib, w_peak=float(wg[np.argmax(dRdlnw)]), q_peak=float(qg[np.argmax(dRdlnq)]))
        kw = dict(color=SERIES[i], ls=ls, lw=1.3, label=f'{lab}, {med}')
        axs[0].semilogx(wg * 1e3, dRdlnw, **kw)
        axs[1].semilogx(qg, dRdlnq, **kw)
axs[0].set_xlabel(r'$\omega$ [meV]'); axs[0].set_ylabel(r'$R^{-1}\,\mathrm{d}R/\mathrm{d}\ln\omega$')
axs[1].set_xlabel(r'$q$ [eV]'); axs[1].set_ylabel(r'$R^{-1}\,\mathrm{d}R/\mathrm{d}\ln q$')
axs[0].set_title('(a) energy-deposit spectrum', loc='left'); axs[1].set_title('(b) momentum-transfer distribution', loc='left')
axs[0].set_ylim(0, None); axs[1].set_ylim(0, None); axs[1].set_xlim(0.5, 1e4)
axs[0].legend(fontsize=6.3, loc='upper left', ncol=1)
fig.tight_layout()
save(fig, 'T1_spectra')
for k, v in info.items():
    print(k, 'R=%.4e lib=%.4e diff=%.1e  peak w=%.2f meV  peak q=%.1f eV' % (v['total'], v['lib'], v['total'] / v['lib'] - 1,
                                                                          v['w_peak'] * 1e3, v['q_peak']))

# ------------------------------------------------------------------------------------------- reach figure
ms = np.geomspace(2.2e3, 1e7, 26)
reach = {'light': [], 'heavy': []}
for m in ms:
    for med in reach:
        if 0.5 * m * VMAX**2 <= Eth * 1.0002:
            reach[med].append(np.nan); continue
        qg, wg = grids(m, 300, 300)
        reach[med].append(float(R.reach_sigma(R.scatter_rate_per_sigma(elf_dirac, m, p['rho'], med, E_th=Eth * 0.99999,
                                                                         q_grid=qg, w_grid=wg))))
cj = json.load(open(os.path.join(ROOT, 'data', 'calculations', 'candidates.json')))
idl = cj['res']['ideal Dirac (Hochberg)']; mj = np.array(cj['masses'])
mabs = np.geomspace(3e-3, 0.2, 200)
Wabs = D.dirac_absorption_elf(mabs, [p['vF']] * 3, p['Delta'], [p['kappa']] * 3, p['g'], p['Lam'])
kap = R.reach_kappa(R.absorption_rate_per_kappa2(Wabs, p['rho']))
im_eps = np.imag(D.dirac_eps(np.zeros_like(mabs), mabs, p['vF'], p['Delta'], p['kappa'], p['g'], p['Lam']))
with np.errstate(divide='ignore'):
    gaee = np.sqrt(3.0 / R.alp_rate_per_gaee2(im_eps, mabs, p['rho']))

fig, axs = plt.subplots(1, 3, figsize=(7.0, 2.6))
ax = axs[0]
for i, (med, mk) in enumerate([('light', 'o'), ('heavy', 's')]):
    ax.loglog(ms / 1e3, reach[med], color=SERIES[i], ls='-' if med == 'light' else '--', label=f'{med}, this report')
    ax.loglog(mj / 1e3, idl[med], mk, color=SERIES[i], mfc='white', ms=4, mew=0.9, label=f'{med}, candidates.json')
ax.set_xlabel(r'$m_\chi$ [keV]'); ax.set_ylabel(r'$\bar\sigma_e$ reach [cm$^2$]')
ax.set_title(r'(a) scattering', loc='left')
ax.set_ylim(1e-43, 1e-30)
ax = axs[1]
ax.loglog(mabs * 1e3, kap, color=SERIES[0], label='dark photon')
ax.axvline(Eth * 1e3, color='0.5', lw=0.6, ls=':'); ax.axvline(Ec * 1e3, color='0.5', lw=0.6, ls=':')
ax.text(Eth * 1e3 * 1.1, 2.2e-15, r'$2\Delta$', fontsize=7); ax.text(Ec * 1e3 * 0.62, 2.2e-15, r'$E_c$', fontsize=7)
ax.set_xlabel(r'$m_{A^\prime}$ [meV]'); ax.set_ylabel(r'$\kappa$ reach'); ax.set_title(r'(b) dark-photon absorption', loc='left')
ax.set_ylim(3e-16, 3e-15)
ax = axs[2]
ax.loglog(mabs * 1e3, gaee, color=SERIES[0])
ax.axvline(Eth * 1e3, color='0.5', lw=0.6, ls=':'); ax.axvline(Ec * 1e3, color='0.5', lw=0.6, ls=':')
ax.set_xlabel(r'$m_a$ [meV]'); ax.set_ylabel(r'$g_{aee}$ reach'); ax.set_title(r'(c) ALP absorption', loc='left')
h, l = axs[0].get_legend_handles_labels()
fig.legend(h, l, loc='lower center', ncol=4, fontsize=7, bbox_to_anchor=(0.5, -0.07))
fig.tight_layout()
save(fig, 'T1_reach')
json.dump(dict(ms=ms.tolist(), reach=reach, mabs=mabs.tolist(), kappa=list(map(float, kap)), gaee=list(map(float, gaee)),
               spectra=info), open(f'{FIGDIR}/T1_reach.json', 'w'), indent=1)
i = np.argmin(np.abs(mabs - 2 * Eth))
print('kappa reach at 2*2Delta = %.2e ; min kappa = %.2e at %.1f meV' % (kap[i], np.nanmin(kap), mabs[np.nanargmin(kap)] * 1e3))
print('gaee reach at 10 meV = %.2e ; at 100 meV = %.2e' % (np.interp(0.01, mabs, gaee), np.interp(0.1, mabs, gaee)))
for m in [3e4, 1e5, 1e6]:
    print(m, 'light %.3e heavy %.3e' % (np.interp(np.log(m), np.log(ms), reach['light']), np.interp(np.log(m), np.log(ms), reach['heavy'])))
