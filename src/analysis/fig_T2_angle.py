"""T2 figure: direction dependence of the loss function for anisotropic kappa_bg (SrSn2As2 BHZ).  -> T2_angle

q = 0.02 1/A. (a) Re eps = qhat.kappa_bg.qhat + Re eps_kp for q along x and z; (b) ELF for q along x, z and the polar-angle
average used by kp_response.elf_table (6 angles, sin-theta weights), with the anisotropic massive-Dirac ELF for comparison;
(c) energy-integrated ELF  int_0^{w_c} ELF dw  versus the polar angle theta of qhat (theta = 0: q along z).
Grid: kcut = 0.2 1/A, n = 80, sigma = 3 meV, 300 energies on (0, w_c].
"""
from fig_T2_common import *
import json
import matplotlib.pyplot as plt

fs.use()
q0 = 0.02
w = np.linspace(0.001, W_C, 300)
k, dV = K.kgrid_ball(0.2, 80)
mk = model(SRSN)
v3 = np.array([SRSN['A_par'], SRSN['A_par'], SRSN['A_z']]) / HBARC


def eps_kp(qh):
    im = K.im_eps(mk, q0 * qh, w, k, dV, 0.003)
    return KAPPA_BG @ qh**2 + K.kk_real(w, im), im


def eps_dirac(qh):
    return D.dirac_eps_aniso(np.array([q0 * HBARC * qh]), w, v3, SRSN['M'], KAPPA_BG, g=2, Lam=0.1 * HBARC).ravel()


th = np.linspace(0, np.pi / 2, 7)
res = {}
for t in th:
    qh = np.array([np.sin(t), 0, np.cos(t)])
    re, im = eps_kp(qh); ed = eps_dirac(qh)
    res[t] = dict(re=re, im=im, elf=im / (re**2 + im**2), elf_d=D.elf(ed))
avg = K.elf_table(mk, KAPPA_BG, [q0], w, ndir=6, kcut=0.2, n=80, sigma=0.003)[0]

fig, ax = plt.subplots(1, 3, figsize=(7.6, 2.8), gridspec_kw=dict(wspace=0.42))
tx, tz = th[-1], th[0]
ax[0].plot(w * 1e3, res[tx]['re'], color=fs.SERIES[0], label=r'BHZ, $\hat q\parallel x$')
ax[0].plot(w * 1e3, res[tz]['re'], color=fs.SERIES[0], ls='-.', label=r'BHZ, $\hat q\parallel z$')
ax[0].axhline(KAPPA_BG[0], color=fs.MUTED, lw=0.7, ls=':'); ax[0].axhline(KAPPA_BG[2], color=fs.MUTED, lw=0.7, ls=':')
ax[0].text(295, KAPPA_BG[0] + 0.3, r'$\kappa_{xx}$', ha='right', fontsize=7, color=fs.INK2)
ax[0].text(295, KAPPA_BG[2] + 0.3, r'$\kappa_{zz}$', ha='right', fontsize=7, color=fs.INK2)
ax[0].set(xlabel=r'$\omega$ (meV)', ylabel=r'Re $\epsilon$', title=r'(a) Re $\epsilon$, $q=0.02$ Å$^{-1}$', xlim=(0, 300))
ax[0].legend(loc='upper right', fontsize=6.5)
ax[1].plot(w * 1e3, res[tx]['elf'], color=fs.SERIES[0], label=r'BHZ $\hat q\parallel x$')
ax[1].plot(w * 1e3, res[tz]['elf'], color=fs.SERIES[0], ls='-.', label=r'BHZ $\hat q\parallel z$')
ax[1].plot(w * 1e3, avg, color=fs.SERIES[2], ls='--', label='BHZ angle avg.')
ax[1].plot(w * 1e3, res[tx]['elf_d'], color=fs.SERIES[1], lw=1.0, ls=(0, (4, 1.5)), label=r'Dirac $\hat q\parallel x$')
ax[1].plot(w * 1e3, res[tz]['elf_d'], color=fs.SERIES[1], lw=1.0, ls=':', label=r'Dirac $\hat q\parallel z$')
ax[1].set(xlabel=r'$\omega$ (meV)', ylabel=r'Im$[-1/\epsilon]$', title='(b) loss function', xlim=(0, 300))
ax[1].legend(loc='upper right', fontsize=6)
I_kp = [np.trapezoid(res[t]['elf'], w) * 1e3 for t in th]; I_d = [np.trapezoid(res[t]['elf_d'], w) * 1e3 for t in th]
ax[2].plot(np.degrees(th), I_kp, 'o-', color=fs.SERIES[0], label='BHZ')
ax[2].plot(np.degrees(th), I_d, 's--', color=fs.SERIES[1], label='massive Dirac')
ax[2].set(xlabel=r'polar angle $\theta$ of $\hat q$ (deg)', ylabel=r'$\int_0^{\omega_c}\mathcal{W}\,d\omega$ (meV)',
          title=r'(c) angle dependence', xticks=[0, 30, 60, 90])
ax[2].legend(loc='upper right', fontsize=7)
out = dict(theta_deg=np.degrees(th).tolist(), int_elf_kp_meV=I_kp, int_elf_dirac_meV=I_d,
           int_elf_avg_meV=float(np.trapezoid(avg, w) * 1e3))
print(out)
json.dump(out, open(os.path.join(os.environ.get('T2_OUT', '/tmp'), 'T2_angle.json'), 'w'), indent=1)
fs.save(fig, 'T2_angle')
