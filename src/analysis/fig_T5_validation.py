"""T5 figures: numerical convergence and validation of the SrSn2As2 k.p reach.
T5_convergence: (a) relative change of the reach vs k-grid N_k (35, 50 = baseline, 80, 110; s8 runs for 80/110);
                (b) other numerical choices (ndir, broadening, k-ball, E_th) relative to the baseline.
T5_validation:  (a) Im eps of the k.p model with B = D = 0 vs the analytic massive-Dirac Im eps (same M, A);
                (b) reach ratio k.p(B=D=0) / analytic Dirac (E_c = w_c) at the standard masses.
Inputs: data/calculations/srsn2as2_T5_scans.json; NK=80/110 outputs of s8 (scratchpad kpconv/, copied numbers are printed).
"""
import os, sys, json, glob
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import matplotlib.pyplot as plt
from figstyle import use, SERIES, INK2, MUTED, save, ROOT
from fig_T5_reach import obs, S, J, MS

SCR = '/tmp/claude-0/-home-user-DM-target-mats/24d061b1-e67b-55c6-9aed-831e226b02ed/scratchpad'
LAB = ['light 30 keV', 'light 100 keV', 'light 1 MeV', 'heavy 1 MeV', 'absorption 1.5 $E_g$']
COL = SERIES[4:8] + [INK2]; MK = ['o', 's', '^', 'D', 'x']


def s8_obs(path):
    d = json.load(open(path)); r = d['res']['kp (BHZ, ring)']; gap = d['gap_min']
    ka = np.interp(1.5 * gap, d['absm'], d['kappa_abs_kp'])
    return np.array([r['light'][2], r['light'][3], r['light'][5], r['heavy'][5], ka])


# NK convergence: s8 runs with identical settings except N_k. The repo file data/calculations/srsn2as2_kp_reach.json was
# the NK=50 run and was overwritten by the NK=110 run on 2026-10-17; the NK=50 numbers below are copied from it (full precision).
S8_NK50 = np.array([1.1574707108313224e-41, 5.425967359174276e-42, 1.686038767899802e-40, 8.265473865545158e-36, np.nan])
s8 = {50: S8_NK50, 80: s8_obs(os.path.join(SCR, 't5cache', 'kp_nk80.json')),
      110: s8_obs(os.path.join(ROOT, 'data', 'calculations', 'srsn2as2_kp_reach.json'))}
ref = s8[50].copy(); ref[4] = s8[110][4]          # absorption: compare NK=80 against NK=110
use()
fig, axs = plt.subplots(1, 2, figsize=(6.8, 2.9), gridspec_kw=dict(width_ratios=[1, 1.4]))
ax = axs[0]
ns = sorted(s8)
for j in range(5):
    ax.plot(ns, [100 * (s8[n][j] / ref[j] - 1) for n in ns], color=COL[j], marker=MK[j], label=LAB[j])
# own NK=35 point relative to own baseline (t5 grid)
for j in range(5):
    ax.plot([35], [100 * (obs(S['NK=35'])[j] / obs(S['base'])[j] - 1)], color=COL[j], marker=MK[j], ls='none', mfc='white')
ax.axhline(0, color=MUTED, lw=0.6); ax.set_xlabel('$N_k$ (points per side of the $k$ cube)'); ax.set_ylabel('change vs $N_k$=50 (%)')
ax.set_title('(a) $k$-grid convergence'); ax.set_xticks([35, 50, 80, 110])
ax.legend(fontsize=6.3)
ax = axs[1]
cats = [('ndir=10', '$n_{\\rm dir}$=10'), ('sigma=2meV', '$\\sigma$=2 meV\n($N_k$=60)'), ('kcut=0.15', '$k_c$=0.15'),
        ('kcut=0.25', '$k_c$=0.25'), ('E_th=indirect', '$E_{\\rm th}=E_g^{\\rm ind}$')]
o = np.array([obs(S[k]) for k, _ in cats]) / obs(S['base'])
for j in range(5):
    ax.plot(np.arange(len(cats)) + (j - 2) * 0.08, 100 * (o[:, j] - 1), ls='none', marker=MK[j], color=COL[j])
ax.axhline(0, color=MUTED, lw=0.6); ax.set_xticks(range(len(cats))); ax.set_xticklabels([c for _, c in cats], fontsize=7)
ax.set_ylabel('change vs baseline (%)'); ax.set_title('(b) other numerical choices')
fig.tight_layout(); save(fig, 'T5_convergence')
print('s8 NK obs:', {n: ' '.join('%.3e' % x for x in v) for n, v in s8.items()})
print('NK=35 vs base %:', np.round(100 * (obs(S['NK=35']) / obs(S['base']) - 1), 2))
for k, _ in cats:
    print(k, np.round(100 * (obs(S[k]) / obs(S['base']) - 1), 2))

# ---------------- validation: B = D = 0 vs analytic Dirac
fig, axs = plt.subplots(1, 2, figsize=(6.8, 2.9))
w = np.array(J['w']) * 1e3; ax = axs[0]
devs = []
for (k, v), c, ls in zip(list(J['imcmp'].items())[::2][:3], [SERIES[4], SERIES[5], SERIES[6]], ['-', '--', '-.']):
    kp, an = np.array(v['kp']), np.array(v['dirac'])
    ax.plot(w, an, color=c, ls=ls, lw=1.2, label='analytic Dirac, ' + k.split(',')[0].replace('q=', '$q$=') + ' Å$^{-1}$')
    ax.plot(w[::12], kp[::12], 'o', color=c, ms=3, mfc='none')
    sel = (w > 70) & (w < 280) & (an > 0.02 * an.max())
    devs.append(np.max(np.abs(kp[sel] / an[sel] - 1)))
for k, v in J['imcmp'].items():
    kp, an = np.array(v['kp']), np.array(v['dirac']); sel = (w > 70) & (w < 280) & (an > 0.02 * an.max())
    print('Im eps B=D=0 vs Dirac', k, 'max rel dev (70-280 meV) %.3f' % np.max(np.abs(kp[sel] / an[sel] - 1)),
          'integral ratio %.4f' % (np.trapezoid(kp[w < 290], w[w < 290]) / np.trapezoid(an[w < 290], w[w < 290])))
ax.plot([], [], 'o', color=INK2, mfc='none', ms=3, label='k$\\cdot$p, $B=D=0$ (in-plane $\\hat q$)')
ax.set_xlim(0, 300); ax.set_xlabel(r'$\omega$ (meV)'); ax.set_ylabel(r'Im $\epsilon_{\rm band}(\mathbf{q},\omega)$')
ax.set_title('(a) Im $\\epsilon$: k$\\cdot$p limit vs analytic'); ax.legend(fontsize=6.3, loc='lower right')
ax = axs[1]
bd, bdh = np.array(S['B=D=0']['light']), np.array(S['B=D=0']['heavy'])
dk, dkh = np.array(J['dirac_kk']['light']), np.array(J['dirac_kk']['heavy'])
da, dah = np.array(J['refs']['Dirac Ec=wc@7']['light']), np.array(J['refs']['Dirac Ec=wc@7']['heavy'])
ok = np.isfinite(bd) & np.isfinite(dk)
ax.plot(MS[ok] / 1e3, bd[ok] / dk[ok], color=SERIES[0], marker='o', label='light, vs Dirac (KK on $[0,\\omega_c]$)')
ax.plot(MS[ok] / 1e3, bdh[ok] / dkh[ok], color=SERIES[0], marker='s', ls='--', label='heavy, vs Dirac (KK on $[0,\\omega_c]$)')
ax.plot(MS[ok] / 1e3, bd[ok] / da[ok], color=SERIES[1], marker='o', mfc='white', ls='-', lw=1.0, label='light, vs analytic Re$\\,\\epsilon_D$ ($E_c=\\omega_c$)')
ax.plot(MS[ok] / 1e3, bdh[ok] / dah[ok], color=SERIES[1], marker='s', mfc='white', ls='--', lw=1.0, label='heavy, vs analytic Re$\\,\\epsilon_D$ ($E_c=\\omega_c$)')
ax.axhline(1, color=MUTED, lw=0.6); ax.set_xscale('log'); ax.set_xlabel(r'$m_\chi$ (keV)')
ax.set_ylabel(r'$\bar\sigma_e$[k$\cdot$p, $B$=$D$=0] / $\bar\sigma_e$[Dirac]'); ax.set_title('(b) reach ratio')
ax.set_ylim(0.5, 1.2); ax.legend(fontsize=6, loc='lower left')
print('reach ratio BD0/DiracKK light', np.round(bd / dk, 3), 'heavy', np.round(bdh / dkh, 3),
      'abs', round(S['B=D=0']['kappa_abs_at_1p5gap'] / J['dirac_kk']['kappa_abs_at_1p5gap'], 3))
print('reach ratio BD0/Dirac analytic light', np.round(bd / da, 3), 'heavy', np.round(bdh / dah, 3))
fig.tight_layout(); save(fig, 'T5_validation')
