"""Dark-photon (and ALP) absorption reach that a thin Ge layer opens below the Si gap (0.74-1.16 eV), cold Skipper CCD.

Absorption of a bosonic DM particle of mass m deposits w = m (q ~ 0), so the rate follows the measured optical response:
  dark photon: R = (rho_DM / rho_T) kappa^2 Im[-1/eps(m)]       (in-medium mixing included)
  ALP:         R = (rho_DM / rho_T) 3 m^2 g_ae^2 / (4 m_e^2 e^2) Im eps(m)
(dmtargets.rates.absorption_rate_per_kappa2, alp_rate_per_gaee2). Every absorption below Eg + eps gives one e-h pair,
so the whole window is a 1-electron search.

Optical data (refractiveindex.info database, CC0; $REFIDX_DB, default $DMT_WORK/ref/refractiveindex.info-database):
  Si: Franta et al. 2017 temperature-dependent model, 50 K and 100 K tables, linearly interpolated to T.
  Ge: Nunley et al. 2016 (300 K). No low-T Ge table with k near the edge exists in the database, so the 300 K spectrum is
      blue-shifted by the Varshni shift of the direct gap E0 (0.8893 eV, 6.842e-4 eV/K, 398 K), the part below the
      300 K direct gap (phonon-assisted, indirect) is scaled by 0.5 (no phonon absorption when cold), and n is shifted by
      Li (1980) n(100 K) - n(293 K) at 2 um. Uncertainty: about x2 in alpha in 0.74-0.88 eV, ~30 % above.
  Pair creation needs an interband transition, so k is set to 0 below the indirect gap at T for Ge (0.734 eV at 80 K)
  and below Eg - hbar*Omega_TO (1.108 eV at 80 K) for Si; the tables' sub-gap tails are model tails (or free-carrier
  absorption), which make no e-h pair.
Existing limits: AxionLimits (O'Hare; $AXIONLIMITS, default $DMT_WORK/ref/axionlimits), which assumes rho_DM 0.45 GeV/cc;
our curves are rescaled from 0.3 to 0.45 GeV/cc for the plot.
Output: results/ge_absorption_window.md, figures/ge_absorption_window.{png,pdf}.
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '..', '..', 'src'))
sys.path.insert(0, HERE)
from dmtargets import rates, constants as C          # noqa: E402
from dmtargets import paths                           # noqa: E402
import dark_grade                                     # noqa: E402

RES = os.path.join(HERE, '..', 'results')
FIG = os.path.join(HERE, '..', 'figures')
REFIDX = os.environ.get('REFIDX_DB', paths.work('ref', 'refractiveindex.info-database'))
AXL = os.environ.get('AXIONLIMITS', paths.work('ref', 'axionlimits'))
DB = os.path.join(REFIDX, 'database', 'data', 'main')

T_K = 80.0
AREA_CM2, YEARS, PIX_UM = 9.2, 1.0, 15.0          # one SENSEI-size CCD, one year, 15 um pixels
T_SI_UM, RHO_SI, RHO_GE = 675.0, 2.33, 5.32
GE_UM = (5.0, 10.0)
DC_SI = 1e-4                                       # e/pix/day, SENSEI-class Skipper single-electron rate
RHO_RESCALE = np.sqrt(0.3 / 0.45)                  # our rho_DM 0.3 -> AxionLimits 0.45 GeV/cc
MASSES = np.linspace(0.60, 2.0, 701)               # eV
HC = 1.23984193                                    # eV um


def read_table(path):
    """Tabulated rows of a refractiveindex.info yml file (first DATA block)."""
    rows, on = [], False
    for ln in open(path):
        s = ln.strip()
        if s.startswith('data: |'):
            on = True
            continue
        if on:
            try:
                rows.append([float(x) for x in s.split()])
            except ValueError:
                break
    return np.array(rows)


def nk_on(path, E):
    d = read_table(path)
    e = HC / d[:, 0]
    o = np.argsort(e)
    return np.interp(E, e[o], d[o, 1]), np.interp(E, e[o], d[o, 2], left=0.0, right=np.nan)


def e0_ge(T):
    return 0.8893 - 6.842e-4 * T**2 / (T + 398.0)


def ge_nk(E, T=T_K, f_ind=0.5):
    dE = e0_ge(T) - e0_ge(300.0)
    n, k = nk_on(os.path.join(DB, 'Ge', 'nk', 'Nunley.yml'), E - dE)
    k = np.where(E - dE < e0_ge(300.0), f_ind * k, k)
    lo, hi = (read_table(os.path.join(DB, 'Ge', 'nk', 'Li-%s.yml' % t)) for t in ('100K', '293K'))
    dn = np.interp(2.0, lo[:, 0], lo[:, 1]) - np.interp(2.0, hi[:, 0], hi[:, 1])
    return n + dn, k


def si_nk(E, T=T_K):
    a, b = (nk_on(os.path.join(DB, 'Si', 'nk', 'Franta-%dK.yml' % t), E) for t in (50, 100))
    w = (T - 50.0) / 50.0
    return (1 - w) * a[0] + w * b[0], (1 - w) * a[1] + w * b[1]


def varshni(T, e0, a, b):
    return e0 - a * T**2 / (T + b)


def eps(n, k):
    return (n + 1j * k) ** 2


def elf(n, k):
    return np.imag(-1.0 / eps(n, k))


def alpha_cm(E, k):
    return 4 * np.pi * k / (HC / E * 1e-4)


def kg(rho, t_um):
    return rho * AREA_CM2 * t_um * 1e-4 * 1e-3


def limit(path, E):
    d = np.loadtxt(path)
    out = np.full_like(E, np.nan)
    for i, e in enumerate(E):                       # lower edge of the excluded polygon at this mass
        j = np.where(np.diff(np.sign(d[:, 0] - e)) != 0)[0]
        if len(j):
            y = [d[q, 1] + (d[q + 1, 1] - d[q, 1]) * (e - d[q, 0]) / (d[q + 1, 0] - d[q, 0]) for q in j]
            out[i] = min(y)
    out[out > 1e-6] = np.nan
    return out


def main():
    E = MASSES
    nS, kS = si_nk(E)
    nG, kG = ge_nk(E)
    kS = np.where(E < varshni(T_K, 1.170, 4.73e-4, 636.0) - 0.058, 0.0, kS)
    kG = np.where(E < varshni(T_K, 0.7437, 4.774e-4, 235.0), 0.0, kG)
    elfS, elfG = elf(nS, kS), elf(nG, kG)
    rS = rates.absorption_rate_per_kappa2(elfS, RHO_SI) * kg(RHO_SI, T_SI_UM) * YEARS     # events per kappa^2
    npix = AREA_CM2 / (PIX_UM * 1e-4) ** 2
    dc_grade = dark_grade.grade_depleted(T_K, L_um=3.0, tau=1e-7)
    res = {}
    for t in GE_UM:
        rG = rates.absorption_rate_per_kappa2(elfG, RHO_GE) * kg(RHO_GE, t) * YEARS
        res[t] = rG
    B_si = DC_SI * npix * 365.25 * YEARS
    B_ge = (DC_SI + dc_grade) * npix * 365.25 * YEARS

    def kap(N, B=None, mode='free'):
        need = 3.0 if mode == 'free' else (1.64 * np.sqrt(B) if mode == 'stat' else B + 1.28 * np.sqrt(B))
        with np.errstate(divide='ignore', invalid='ignore'):
            return np.sqrt(need / N)

    stellar = limit(os.path.join(AXL, 'limit_data', 'DarkPhoton', 'DP_Combined_Stellar.txt'), E)
    dmsearch = limit(os.path.join(AXL, 'limit_data', 'DarkPhoton', 'DP_Combined_DarkMatterSearches.txt'), E)
    rg = limit(os.path.join(AXL, 'limit_data', 'AxionElectron', 'RedGiants.txt'), E)

    # ALP, 5 um Ge
    aG = rates.alp_rate_per_gaee2(np.imag(eps(nG, kG)), E, RHO_GE) * kg(RHO_GE, 5.0) * YEARS
    aS = rates.alp_rate_per_gaee2(np.imag(eps(nS, kS)), E, RHO_SI) * kg(RHO_SI, T_SI_UM) * YEARS

    L = ['# Dark-photon absorption window opened by a thin Ge layer on a Si Skipper CCD (%.0f K)' % T_K, '',
         'One SENSEI-size CCD (%.1f cm2, %d um Si, %.0f g) for %.0f yr; Ge layer %s um (%s g). Every absorption gives one '
         'e-h pair, so this is a 1-electron search. Optical data: Si Franta 2017 (50/100 K, interpolated); Ge Nunley 2016 '
         '(300 K) shifted to %.0f K (see script). Kappa below uses rho_DM 0.45 GeV/cc to match AxionLimits. '
         'Script: `scripts/ge_absorption_window.py`.' % (
             AREA_CM2, T_SI_UM, kg(RHO_SI, T_SI_UM) * 1e3, YEARS, ' / '.join('%g' % t for t in GE_UM),
             ' / '.join('%.3f' % (kg(RHO_GE, t) * 1e3) for t in GE_UM), T_K), '',
         '1-electron background: Si %.0e e/pix/day x %.2e pixels = %.2e events/yr; the depleted 3 um grade at %.0f K '
         '(tau 100 ns) adds %.1e e/pix/day.' % (DC_SI, npix, B_si, T_K, dc_grade), '',
         '| m (eV) | alpha Si (1/cm) | alpha Ge (1/cm) | Im(-1/eps) Ge | kappa, Si alone, 3 ev | kappa, +5 um Ge, 3 ev |'
         ' kappa, +5 um Ge, stat-limited | kappa, +5 um Ge, SENSEI-style | stellar | DM searches |',
         '|---|---|---|---|---|---|---|---|---|---|']
    for m in (0.70, 0.75, 0.80, 0.85, 0.90, 1.00, 1.10, 1.15, 1.20, 1.30, 1.50):
        i = np.argmin(abs(E - m))
        N5 = rS[i] + res[5.0][i]
        f = lambda x: '%.2e' % x if np.isfinite(x) else 'none'      # noqa: E731
        L.append('| %.2f | %.2g | %.3g | %.2e | %s | %s | %s | %s | %s | %s |' % (
            m, alpha_cm(m, kS[i]), alpha_cm(m, kG[i]), elfG[i], f(kap(rS[i]) * RHO_RESCALE),
            f(kap(N5) * RHO_RESCALE), f(kap(N5, B_ge, 'stat') * RHO_RESCALE), f(kap(N5, B_ge, 'cons') * RHO_RESCALE),
            '%.1e' % stellar[i] if np.isfinite(stellar[i]) else '-',
            '%.1e' % dmsearch[i] if np.isfinite(dmsearch[i]) else '-'))
    i1 = np.argmin(abs(E - 1.0))
    L += ['', 'Columns: 3 ev = background-free, 3 events; stat-limited = 1.64 sqrt(B) with the background rate known '
          'exactly (e.g. from a Ge-free reference CCD); SENSEI-style = all observed 1-electron events counted as signal '
          '(B + 1.28 sqrt(B)). The 10 um layer gives kappa smaller by sqrt(2).',
          '', 'ALP (axio-electric), 5 um Ge, 1 CCD-yr, 3 events, at 1.0 eV: g_ae = %.1e (Si alone: none); red-giant bound '
          '%.1e. A gram-scale target does not reach the stellar ALP bound here.' % (
              np.sqrt(3.0 / (aG[i1] + aS[i1])) * RHO_RESCALE, rg[i1] if np.isfinite(rg[i1]) else np.nan)]
    os.makedirs(RES, exist_ok=True)
    open(os.path.join(RES, 'ge_absorption_window.md'), 'w').write('\n'.join(L) + '\n')
    print('\n'.join(L))

    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(6.4, 4.4))
    ax.fill_between(E, stellar, 1, color='0.85', lw=0)
    ax.fill_between(E, dmsearch, 1, color='0.70', lw=0)
    ax.text(1.62, 3e-12, 'stellar', color='0.35', fontsize=9)
    ax.text(0.705, 1.5e-11, 'LAMPOST', color='0.25', fontsize=8, rotation=90)
    ax.text(1.62, 2.4e-11, 'DAMIC, SENSEI, ...', color='0.25', fontsize=8)
    N5 = rS + res[5.0]
    ax.plot(E, kap(rS) * RHO_RESCALE, 'k-', lw=1.5, label='Si CCD alone')
    ax.plot(E, kap(N5) * RHO_RESCALE, 'C0-', lw=1.5, label='+ 5 um Ge, no background')
    ax.plot(E, kap(N5, B_ge, 'stat') * RHO_RESCALE, 'C0--', lw=1.2, label='+ 5 um Ge, 1e-4 e/pix/day, known')
    ax.plot(E, kap(N5, B_ge, 'cons') * RHO_RESCALE, 'C0:', lw=1.2, label='+ 5 um Ge, 1e-4 e/pix/day, conservative')
    ax.plot(E, kap(rS, B_si, 'stat') * RHO_RESCALE, 'k--', lw=1.0, label='Si CCD alone, 1e-4 e/pix/day, known')
    ax.set_yscale('log')
    ax.set_xlim(0.65, 2.0)
    ax.set_ylim(1e-16, 1e-9)
    ax.set_xlabel('dark-photon mass (eV)')
    ax.set_ylabel('kinetic mixing kappa')
    ax.set_title('One CCD-year at %.0f K (90%% CL / 3 events)' % T_K, fontsize=10)
    ax.legend(loc='lower left', fontsize=8, frameon=False)
    fig.tight_layout()
    os.makedirs(FIG, exist_ok=True)
    for ext in ('png', 'pdf'):
        fig.savefig(os.path.join(FIG, 'ge_absorption_window.' + ext), dpi=150)


if __name__ == '__main__':
    main()
