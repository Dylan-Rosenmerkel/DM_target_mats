"""T2 figure: Lindhard / Mermin electron-gas loss function (validation model).  -> latex/figures/T2_lindhard_elf.{pdf,png}

Electron gas at aluminium-like density n = 1.8e23 cm^-3 (m = m_e): (a) ELF(q, w) map (Mermin, gamma = 0.5 eV) with the
particle-hole continuum edges and the RPA (Lindhard) plasmon dispersion; (b) ELF at fixed q for Lindhard and Mermin.
"""
from fig_T2_common import *
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

fs.use()
n = 1.8e23 / C.cm**3
kF = (3 * np.pi**2 * n) ** (1 / 3); vF = kF / C.m_e; wp = D.plasma_frequency(n)
print(f'kF = {kF:.0f} eV = {kF / HBARC:.3f} 1/A, vF = {vF:.4f} c, EF = {kF**2 / 2 / C.m_e:.2f} eV, wp = {wp:.2f} eV')

q = np.linspace(0.02, 2.5, 220) * kF
w = np.linspace(0.05, 60, 400)
Q, W = np.meshgrid(q, w, indexing='ij')
elf_m = D.elf(D.mermin(Q, W, n, 0.5))

# RPA plasmon: largest root of Re eps_Lindhard(q, w) = 0
wpl = []
for qi in q:
    re = D.lindhard(qi, w, n, eta=0.0).real
    s = np.where(np.diff(np.sign(re)) > 0)[0]
    wpl.append(np.interp(0, re[s[-1]:s[-1] + 2], w[s[-1]:s[-1] + 2]) if len(s) else np.nan)
wpl = np.array(wpl)
up = q * vF + q**2 / (2 * C.m_e); lo = np.clip(q**2 / (2 * C.m_e) - q * vF, 0, None)
ok = wpl > up

fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0), gridspec_kw=dict(width_ratios=[1.15, 1], wspace=0.5))
pc = ax[0].pcolormesh(q / kF, w, elf_m.T, cmap=fs.SEQ_CMAP, norm=LogNorm(1e-3, elf_m.max()), shading='auto', rasterized=True)
fig.colorbar(pc, ax=ax[0], label=r'$\mathrm{Im}[-1/\epsilon]$')
ax[0].plot(q / kF, up, color=fs.SERIES[1], lw=1.0, ls='--', label=r'$qv_F+q^2/2m$')
ax[0].plot(q / kF, lo, color=fs.SERIES[1], lw=1.0, ls=':', label=r'$q^2/2m-qv_F$')
ax[0].plot(q[ok] / kF, wpl[ok], color=fs.SERIES[3], lw=1.2, label='RPA plasmon')
ax[0].set(xlabel=r'$q/k_F$', ylabel=r'$\omega$ (eV)', ylim=(0, 60), xlim=(0, 2.5), title=r'(a) Mermin ELF, $\gamma=0.5$ eV')
ax[0].grid(False); ax[0].legend(loc='upper left', fontsize=7)

qf = 0.3 * kF
ww = np.linspace(0.05, 40, 4000)
ax[1].plot(ww, D.elf(D.lindhard(qf, ww, n, eta=0.1)), color=fs.SERIES[0], label=r'Lindhard ($\eta=0.1$ eV)')
ax[1].plot(ww, D.elf(D.mermin(qf, ww, n, 0.5)), color=fs.SERIES[1], ls='--', label=r'Mermin $\gamma=0.5$ eV')
ax[1].plot(ww, D.elf(D.mermin(qf, ww, n, 2.0)), color=fs.SERIES[2], ls='-.', label=r'Mermin $\gamma=2$ eV')
ax[1].axvline(wp, color=fs.MUTED, lw=0.8, ls=':'); ax[1].text(wp * 0.97, 2e-3, r'$\omega_p$', ha='right', color=fs.INK2, fontsize=8)
ax[1].set(xlabel=r'$\omega$ (eV)', ylabel=r'$\mathrm{Im}[-1/\epsilon]$', yscale='log', ylim=(1e-3, 400),
          title=r'(b) $q=0.3\,k_F$')
ax[1].legend(loc='upper right', fontsize=7)
fs.save(fig, 'T2_lindhard_elf')
