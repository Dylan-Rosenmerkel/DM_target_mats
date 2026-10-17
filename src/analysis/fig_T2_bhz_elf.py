"""T2 figure: ELF(q, w) of the SrSn2As2 BHZ k.p model + DFT background.  -> latex/figures/T2_bhz_elf_map.{pdf,png}

eps(q, w) = qhat.kappa_bg.qhat + Re eps_kp (KK on [0, w_c]) + i Im eps_kp, kappa_bg = (19.59, 19.59, 11.48), w_c = 0.3 eV.
Panels: q along x and along z. Grid: ball kcut = 0.2 1/A, n = 80, sigma = 3 meV, 300 energies on (0, w_c].
Dashed line: massive-Dirac pair threshold w_min(q) = 2 sqrt(M^2 + (A_i q / 2)^2).
"""
from fig_T2_common import *
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

fs.use()
OUT = os.environ.get('T2_OUT', '/tmp')
qm = np.geomspace(2e-3, 0.3, 30)
w = np.linspace(0.001, W_C, 300)
k, dV = K.kgrid_ball(0.2, 80)
mk = model(SRSN)
res = {}
for lab, qh, kap, A in [('x', np.array([1., 0, 0]), KAPPA_BG[0], SRSN['A_par']), ('z', np.array([0, 0, 1.]), KAPPA_BG[2], SRSN['A_z'])]:
    IM = np.array([K.im_eps(mk, q * qh, w, k, dV, 0.003) for q in qm])
    RE = kap + np.array([K.kk_real(w, im) for im in IM])
    res[lab] = (IM, RE)
np.savez(os.path.join(OUT, 'T2_bhz_elf.npz'), qm=qm, w=w, **{f'{l}_{t}': v for l, (a, b) in res.items() for t, v in zip(('im', 're'), (a, b))})

fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0), sharey=True, gridspec_kw=dict(wspace=0.08))
vmax = max((im / (re**2 + im**2)).max() for im, re in res.values())
for j, (lab, A) in enumerate([('x', SRSN['A_par']), ('z', SRSN['A_z'])]):
    IM, RE = res[lab]; E = IM / (RE**2 + IM**2)
    pc = ax[j].pcolormesh(qm, w * 1e3, E.T, cmap=fs.SEQ_CMAP, norm=LogNorm(vmax * 1e-3, vmax), shading='auto', rasterized=True)
    ax[j].plot(qm, 2e3 * np.sqrt(SRSN['M'] ** 2 + (A * qm / 2) ** 2), color=fs.SERIES[1], ls='--', lw=1.0,
               label=r'Dirac threshold $2\sqrt{M^2+(A_iq/2)^2}$')
    ax[j].set(xscale='log', xlabel=r'$q$ (Å$^{-1}$)', title=rf'$\hat q\parallel {lab}$, $\kappa_{{{lab}{lab}}}={KAPPA_BG[0 if lab == "x" else 2]:.2f}$',
              ylim=(0, 300), xlim=(qm[0], qm[-1]))
    ax[j].grid(False)
ax[0].set_ylabel(r'$\omega$ (meV)'); ax[0].legend(loc='upper left', fontsize=7)
fig.colorbar(pc, ax=ax, label=r'$\mathrm{Im}[-1/\epsilon]$', pad=0.02)
fs.save(fig, 'T2_bhz_elf_map')
print('max ELF', vmax)
