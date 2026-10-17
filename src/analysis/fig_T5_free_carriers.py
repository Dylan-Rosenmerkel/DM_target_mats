"""T5 figure: effect of free holes (Sn vacancies; grown crystals are p-type, ~1e21 cm^-3) on the SrSn2As2 response.
eps = kappa_bg + eps_kp + [eps_Mermin(q, w; p, m* = 0.2 m_e, gamma = 10 meV) - 1]  (dielectric.mermin), Pauli blocking ignored.
(a) ELF vs w at |q| = qmags[10]; (b) reach (counting only w > E_g) relative to the intrinsic crystal vs hole density.
Input: data/calculations/srsn2as2_T5_scans.json (free). Output: latex/figures/T5_free_carriers.{pdf,png}
"""
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import matplotlib.pyplot as plt
from figstyle import use, SERIES, INK2, MUTED, SEQ_CMAP, save, ROOT
from fig_T5_reach import obs, S, J

F = J['free']; keys = sorted(F, key=lambda k: F[k]['n_cm3']); qi = 1          # index into free_qidx -> qmags[10]
q = J['meta']['qmags'][J['free_qidx'][qi]]; w = np.array(J['w_elf']) * 1e3; E0 = np.array(J['elf_base'])[J['free_qidx'][qi]]
g = S['base']['gap_dir']
use()
fig, axs = plt.subplots(1, 2, figsize=(6.8, 3.0))
ax = axs[0]
ax.plot(w, E0, color=SERIES[0], lw=2, label='intrinsic (k$\\cdot$p)')
cols = [SEQ_CMAP(x) for x in np.linspace(0.35, 1.0, len(keys))]
for k, c in zip(keys, cols):
    ax.plot(w, F[k]['elf_q'][qi], color=c, lw=1.2, label='$p$ = 10$^{%d}$ cm$^{-3}$' % round(np.log10(F[k]['n_cm3'])))
ax.set_yscale('log'); ax.set_ylim(1e-7, 1e-1); ax.set_xlim(0, 300)
ax.set_xlabel(r'$\omega$ (meV)'); ax.set_ylabel(r'$\langle$Im$[-1/\epsilon]\rangle$')
ax.set_title('(a) ELF at $|q|$ = %.3f Å$^{-1}$' % q); ax.legend(fontsize=6, ncol=2, loc='lower right')
ax = axs[1]
n = np.array([F[k]['n_cm3'] for k in keys])
LAB = ['light 30 keV', 'light 100 keV', 'light 1 MeV', 'heavy 1 MeV']; MK = ['o', 's', '^', 'D']; LS = ['-', '--', '-.', ':']
b0 = obs(S['base'])
for j, (med, i) in enumerate([('light', 2), ('light', 3), ('light', 5), ('heavy', 5)]):
    ax.plot(n, [F[k][med][i] / b0[j] for k in keys], color=SERIES[4 + j], marker=MK[j], ls=LS[j], label=LAB[j])
wa = np.array(J['abs_base']['w'])
ka = [np.interp(1.5 * g, wa, F[k]['kappa_abs']) / b0[4] for k in keys]
ax.plot(n, ka, color=INK2, marker='x', ls=(0, (1, 1)), label="absorption 1.5 $E_g$")
wps = np.array([F[k]['wp_screened'] for k in keys])
ncross = np.exp(np.interp(np.log(g), np.log(wps), np.log(n)))
ax.axvline(ncross, color=MUTED, lw=0.8, ls='--')
ax.text(ncross * 1.2, 0.05, r'$\omega_p/\sqrt{\bar\kappa}=E_g$' + '\n$p\\approx$%.0e' % ncross, transform=ax.get_xaxis_transform(), fontsize=7, color=INK2)
ax.axhline(1, color=MUTED, lw=0.6)
ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlabel('hole density $p$ (cm$^{-3}$)'); ax.set_ylabel('reach / intrinsic reach')
ax.set_title('(b) free-carrier screening'); ax.legend(fontsize=6.3, loc='upper left')
fig.tight_layout(); save(fig, 'T5_free_carriers')
for k in keys:
    f = F[k]
    print(f"p={f['n_cm3']:.0e}: wp bare {f['wp_bare']:.3f} eV, screened {f['wp_screened']:.4f} eV, EF {f['EF']:.4f} eV, kF {f['kF_invA']:.3f}/A;",
          'ratios', ' '.join('%.2g' % (f[m][i] / b0[j]) for j, (m, i) in enumerate([('light', 2), ('light', 3), ('light', 5), ('heavy', 5)])))
print('crossing density', ncross)
