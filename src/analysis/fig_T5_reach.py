"""T5 figures: SrSn2As2 dark-matter reach vs mass (light mediator, heavy mediator, dark-photon absorption), comparing
  k.p / BHZ model with r2SCAN+SOC parameters (this work, SERIES[0]) with its uncertainty band,
  massive Dirac with the same parameters (SERIES[1]), the old layered literature-parameter model (SERIES[2]),
  ZrTe5 (SERIES[3]) and the ideal Dirac benchmark of Hochberg et al. (SERIES[4]).
Input: data/calculations/srsn2as2_T5_scans.json (src/analysis/t5_scans.py).
Output: latex/figures/T5_reach_light, T5_reach_heavy, T5_absorption (pdf+png). Also prints the numbers used in the T5 tables.
"""
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import matplotlib.pyplot as plt
from figstyle import use, SERIES, INK2, MUTED, save, ROOT

VMAX = (232.0 + 544.0) / 299792.458
J = json.load(open(os.path.join(ROOT, 'data', 'calculations', 'srsn2as2_T5_scans.json')))
S = J['scans']; MS = np.array(J['meta']['masses']); DENSE = np.array(J['meta']['dense'])
OBS = [('light', 2), ('light', 3), ('light', 5), ('heavy', 5)]          # 30 keV, 100 keV, 1 MeV light; 1 MeV heavy


def obs(d):
    """[light 30k, light 100k, light 1M, heavy 1M, kappa_abs(1.5 gap)] of one scan entry."""
    return np.array([d[med][i] for med, i in OBS] + [d['kappa_abs_at_1p5gap']])


def gap_interp(dg):
    """log-linear interpolation of the observables in the M (gap) scan at gap_dir(base) + dg (eV)."""
    keys = ['base'] + [k for k in S if k.startswith('M=')]
    g = np.array([S[k]['gap_dir'] for k in keys]); o = np.log(np.array([obs(S[k]) for k in keys]))
    i = np.argsort(g); g, o = g[i], o[i]
    g0 = S['base']['gap_dir']
    return np.exp(np.array([np.interp(g0 + dg, g, o[:, j]) for j in range(o.shape[1])]))


def budget():
    """Uncertainty budget: dict source -> (low, high) ratio arrays relative to base, plus combined (quadrature of logs)."""
    b0 = obs(S['base'])
    src = {'gap $\\pm$15 meV': (gap_interp(-0.015) / b0, gap_interp(0.015) / b0),
           'ZPR $\\pm$20 meV': (gap_interp(-0.020) / b0, gap_interp(0.020) / b0),
           '$\\kappa_{\\rm bg}\\pm$20\\%': (obs(S['kappa x0.8']) / b0, obs(S['kappa x1.2']) / b0),
           '$v$ ($A$) $\\pm$10\\%': (obs(S['A x0.9']) / b0, obs(S['A x1.1']) / b0)}
    lo = np.zeros(5); hi = np.zeros(5)
    for a, b in src.values():
        la, lb = np.log(a), np.log(b)
        lo += np.minimum(np.minimum(la, lb), 0) ** 2; hi += np.maximum(np.maximum(la, lb), 0) ** 2
    return src, np.exp(-np.sqrt(lo)), np.exp(np.sqrt(hi))


def band_light_heavy(med):
    """combined fractional band at the 7 standard masses for mediator med, from the same sources."""
    keys = ['base'] + [k for k in S if k.startswith('M=')]
    g = np.array([S[k]['gap_dir'] for k in keys]); i = np.argsort(g)
    L = np.log(np.array([S[k][med] for k in keys]))[i]; g = g[i]; g0 = S['base']['gap_dir']; b = np.log(np.array(S['base'][med]))
    devs = []
    for dg in (-0.015, 0.015, -0.020, 0.020):
        devs.append(np.array([np.interp(g0 + dg, g, L[:, j]) for j in range(L.shape[1])]) - b)
    for k in ('kappa x0.8', 'kappa x1.2', 'A x0.9', 'A x1.1'):
        devs.append(np.log(np.array(S[k][med])) - b)
    devs = np.array(devs); devs[~np.isfinite(devs)] = np.nan
    pairs = [devs[0:2], devs[2:4], devs[4:6], devs[6:8]]
    lo = sum(np.nan_to_num(np.minimum(np.minimum(p[0], p[1]), 0)) ** 2 for p in pairs)
    hi = sum(np.nan_to_num(np.maximum(np.maximum(p[0], p[1]), 0)) ** 2 for p in pairs)
    return np.exp(b - np.sqrt(lo)), np.exp(b + np.sqrt(hi))


def reach_fig(med, name):
    use(); fig, ax = plt.subplots(figsize=(5.2, 3.6))
    R = J['refs']
    m_k = DENSE / 1e3
    lo, hi = band_light_heavy(med); ok = np.isfinite(lo) & np.isfinite(hi)
    ax.fill_between(MS[ok] / 1e3, lo[ok], hi[ok], color=SERIES[0], alpha=0.15, lw=0, label='k$\\cdot$p: gap, ZPR, $\\kappa$, $v$ budget')
    ax.plot(m_k, J['base_dense'][med], color=SERIES[0], label='k$\\cdot$p / BHZ, r$^2$SCAN+SOC (this work)')
    ax.plot(MS / 1e3, S['base'][med], 'o', color=SERIES[0], ms=4)
    ax.plot(m_k, R['Dirac same (s8)'][med], color=SERIES[1], ls='--', label='massive Dirac, same $M$, $v$, $\\kappa$')
    ax.plot(m_k, R['layered (old)'][med], color=SERIES[2], ls='-.', label='layered (old): $v_z\\to0$, $\\kappa=25$, 25 meV')
    ax.plot(m_k, R['ZrTe5'][med], color=SERIES[3], ls=':', lw=2, label='ZrTe$_5$ (exp. $v$, gap; DFPT $\\kappa$)')
    ax.plot(m_k, R['ideal Dirac'][med], color=SERIES[4], ls=(0, (5, 1, 1, 1)), label='ideal Dirac benchmark (5 meV, $\\kappa$=40)')
    mth = 2 * S['base']['gap_dir'] / VMAX ** 2 / 1e3
    ax.axvline(mth, color=MUTED, lw=0.8, ls='--')
    ax.text(mth * 1.05, 0.03, '$m_{\\min}=2E_g/v_{\\max}^2$ = %.1f keV' % mth, transform=ax.get_xaxis_transform(), fontsize=7, color=INK2)
    ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlim(10, 1e4)
    ax.set_ylim(*((1e-43, 1e-37) if med == 'light' else (1e-38, 1e-30)))
    ax.set_xlabel('$m_\\chi$ (keV)'); ax.set_ylabel('$\\bar\\sigma_e$ (cm$^2$), 1 kg yr, 3 events')
    ax.set_title('DM-electron scattering, %s mediator ($F_{\\rm DM}=%s$)' % (med, '(\\alpha m_e/q)^2' if med == 'light' else '1'))
    ax.legend(fontsize=6.6, loc='upper right' if med == 'light' else 'upper right', ncol=1)
    fig.tight_layout(); save(fig, name)


def abs_fig():
    use(); fig, ax = plt.subplots(figsize=(5.2, 3.5))
    A = J['abs_refs']; am = np.array(J['absm_ref']); wa = np.array(J['abs_base']['w']); ka = np.array(J['abs_base']['kappa'])
    g = S['base']['gap_dir']; sel = wa >= g
    ax.plot(wa[sel] * 1e3, ka[sel], color=SERIES[0], label='k$\\cdot$p / BHZ (this work)')
    for k, c, ls, lab in [('Dirac same (s8)', SERIES[1], '--', 'massive Dirac, same parameters'),
                          ('layered (old)', SERIES[2], '-.', 'layered (old)'), ('ZrTe5', SERIES[3], ':', 'ZrTe$_5$'),
                          ('ideal Dirac', SERIES[4], (0, (5, 1, 1, 1)), 'ideal Dirac benchmark')]:
        y = np.array(A[k], float); y[~np.isfinite(y)] = np.nan
        ax.plot(am * 1e3, y, color=c, ls=ls, lw=2 if ls == ':' else 1.6, label=lab)
    ax.axvline(g * 1e3, color=MUTED, lw=0.8, ls='--'); ax.text(g * 1e3 * 1.04, 0.92, '$2|M|$', transform=ax.get_xaxis_transform(), fontsize=7, color=INK2)
    ax.axvline(300, color=MUTED, lw=0.8, ls=':'); ax.text(300 * 0.96, 0.92, '$\\omega_c$', ha='right', transform=ax.get_xaxis_transform(), fontsize=7, color=INK2)
    ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlim(3, 1000); ax.set_ylim(1e-16, 1e-14)
    ax.set_xlabel("$m_{A'}$ (meV)"); ax.set_ylabel('kinetic mixing $\\kappa$ (1 kg yr, 3 events)')
    ax.set_title('Dark-photon absorption')
    ax.legend(fontsize=7, loc='upper center', ncol=2); fig.tight_layout(); save(fig, 'T5_absorption')


if __name__ == '__main__':
    reach_fig('light', 'T5_reach_light'); reach_fig('heavy', 'T5_reach_heavy'); abs_fig()
    np.set_printoptions(precision=2)
    print('base obs', obs(S['base']))
    src, lo, hi = budget()
    for k, (a, b) in src.items():
        print(f'{k:28s}', ' '.join(f'{x:.2f}-{y:.2f}' for x, y in zip(np.minimum(a, b), np.maximum(a, b))))
    print('combined', ' '.join(f'{x:.2f}-{y:.2f}' for x, y in zip(lo, hi)))
    print('combined abs range', obs(S['base']) * lo, obs(S['base']) * hi)
