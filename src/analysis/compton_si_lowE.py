"""Compton scattering of 241Am gammas (59.54 keV) in Si at low energy transfer, from first principles. 2026-11-27.

Why: Compton scattering of radiogenic gammas is the main 'flat' background of a Skipper-CCD dark-matter search, and dark-matter-electron
scattering looks the same. DAMIC-M measured it down to 23 eV (Norcini et al., PRD 106, 092001 (2022), arXiv:2207.00809): the relativistic
impulse approximation (RIA, Geant4) overestimates the spectrum by up to 20 % below 0.5 keV and in the L-shell region; the ab initio FEFF10
matches to < 10 %. Below 23 eV (n_e <= 6, the dark-matter bins) there is no measurement.
Here: d sigma / d omega (energy transfer omega = deposited energy) for unpolarized 59.54 keV photons on Si, in the Waller-Hartree form
    d sigma / d omega  ~  int dOmega  (1 + cos^2 theta)/2 * (k'/k) * q^2 W(q, omega),     q^2 = k^2 + k'^2 - 2 k k' cos theta,
with W the loss function (S(q, omega) ~ q^2 Im(-1/eps); at these q, eps ~ 1). Two models of W:
  IA   : dmtargets.large_q.ia_loss (nonrelativistic impulse approximation, atomic Compton profiles, measured binding energies: the same
         physics as the RIA up to relativistic corrections), all shells (valence, L, K);
  QCD2 : QCDark2's ab initio crystal response for Si (q to 47.3 A^-1, omega <= 50 eV), the same table validated in large_q_validation.py.
Angles with q > 47.3 A^-1 (backscattering above ~100 deg) are taken from the IA in both cases (stated in the output). Checks: the
IA reproduces the shell structure (valence plateau below L2,3 = 99.2 eV with height ~ 4/12 of the L-K region per atom, K step at 1.84 keV).
Output: data/benchmarks/compton_si_lowE.json, figure latex/figures/compton_si_lowE.png
"""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..'))
    from dmtargets.paths import expand as dmt_expand
import json, os, sys
import numpy as np
R = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..')); sys.path.insert(0, os.path.join(R, 'src'))
from dmtargets.large_q import ia_loss                     # noqa: E402
from dmtargets.material_response import from_qcdark2       # noqa: E402

HC = 12398.42                                               # eV A
E0 = 59540.0
K0 = 2 * np.pi * E0 / HC                                    # A^-1 (30.17)
QD = os.path.join(os.environ.get('QCDARK2_DIR', dmt_expand('~/work/ext/qcdark2')), 'dielectric_functions', 'composite')
TH = np.linspace(1e-3, np.pi, 721)


def qgrid(w):
    k1 = 2 * np.pi * (E0 - w) / HC
    return np.sqrt(K0 ** 2 + k1 ** 2 - 2 * K0 * k1 * np.cos(TH)), k1 / K0


def spectrum(Wfun, omegas):
    out = []
    for w in omegas:
        q, kr = qgrid(w)
        Wq = Wfun(q, w)
        out.append(np.trapezoid(np.sin(TH) * 0.5 * (1 + np.cos(TH) ** 2) * kr * q ** 2 * Wq, TH))
    return np.array(out)


def main():
    qd = from_qcdark2(os.path.join(QD, 'Si_comp.h5'), 'Si', E_gap_eV=1.11)
    V = qd.cell_volume_A3; QMAX = float(qd.q_invA[-1])
    # IA on a (q, omega) grid, then interpolated
    qg = np.linspace(0.05, 2 * K0 + 0.5, 700)
    wlo = np.concatenate([np.linspace(1.2, 50, 196), np.linspace(51, 2100, 1100)])
    Wia = ia_loss(qg, wlo, ['Si', 'Si'], V, 1.11, binding_eV='measured')
    ia = lambda q, w: np.array([np.interp(qq, qg, Wia[:, np.argmin(abs(wlo - w))]) for qq in np.atleast_1d(q)])

    def qcd(q, w):
        j = np.argmin(abs(qd.omega_eV - w))
        inside = q <= QMAX
        return np.where(inside, np.interp(q, qd.q_invA, qd.elf[:, j]), ia(q, w))
    s_ia = spectrum(ia, wlo)
    wq = wlo[wlo <= 50]
    s_qd = spectrum(qcd, wq)
    # fraction of the angular integral from q > QMAX (IA in both) at each omega
    fr = []
    for w in wq:
        q, kr = qgrid(w); f = np.sin(TH) * 0.5 * (1 + np.cos(TH) ** 2) * kr * q ** 2 * ia(q, w)
        fr.append(float(np.trapezoid(f[q > QMAX], TH[q > QMAX]) / np.trapezoid(f, TH)))
    # shell checks on the IA spectrum
    def mean(lo, hi, s=s_ia, w=wlo):
        m = (w >= lo) & (w <= hi); return float(s[m].mean())
    plateau_val, plateau_L, above_K = mean(40, 90), mean(300, 1500), mean(1950, 2050)
    ratio = s_qd / np.interp(wq, wlo, s_ia)
    bins = {}
    for lo, hi in ((1.2, 5), (5, 10), (10, 23), (23, 50)):
        m = (wq >= lo) & (wq < hi)
        bins[f'{lo:g}-{hi:g}eV'] = float(np.trapezoid(s_qd[m], wq[m]) / np.trapezoid(np.interp(wq[m], wlo, s_ia), wq[m]))
    out = dict(doc=__doc__.split('Output')[0].strip(), E_gamma_eV=E0, q_max_qcdark2_invA=QMAX,
               ia=dict(omega_eV=wlo.tolist(), dsigma_domega_arb=s_ia.tolist()),
               qcdark2=dict(omega_eV=wq.tolist(), dsigma_domega_arb=s_qd.tolist(), frac_from_q_above_qmax=fr),
               ratio_qcdark2_over_ia_bins=bins,
               ia_shell_checks=dict(valence_plateau_40_90eV=plateau_val, L_to_K_plateau_300_1500eV=plateau_L, above_K_2keV=above_K,
                                    valence_over_LK=plateau_val / plateau_L, LK_over_aboveK=plateau_L / above_K,
                                    expected_valence_over_LK=4 / 12, expected_LK_over_aboveK=12 / 14))
    json.dump(out, open(os.path.join(R, 'data', 'benchmarks', 'compton_si_lowE.json'), 'w'), indent=1)
    print('IA shell checks: valence/L-K plateau %.3f (electron count 0.333), L-K/above-K %.3f (0.857)' %
          (plateau_val / plateau_L, plateau_L / above_K), flush=True)
    print('QCDark2 / IA (integrated):', {k: round(v, 3) for k, v in bins.items()}, flush=True)
    print('share from q > %.1f (IA in both): %.2f-%.2f' % (QMAX, min(fr), max(fr)), flush=True)
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    n = np.interp(300, wlo, s_ia)
    ax[0].loglog(wlo, s_ia / n, label='impulse approximation (RIA-like)')
    ax[0].loglog(wq, s_qd / n, label='QCDark2 ab initio (q ≤ 47 Å$^{-1}$)')
    for e, l in ((99.2, 'L$_{2,3}$'), (1839, 'K')):
        ax[0].axvline(e, color='grey', lw=0.6, ls=':'); ax[0].text(e * 1.05, 0.05, l, fontsize=8)
    ax[0].axvline(23, color='k', lw=0.6, ls='--'); ax[0].text(24, 0.02, 'DAMIC-M\nthreshold', fontsize=7)
    ax[0].set_xlabel('energy deposit (eV)'); ax[0].set_ylabel('dσ/dE (normalized at 300 eV)'); ax[0].legend(fontsize=8)
    ax[0].set_title('$^{241}$Am 59.5 keV Compton in Si')
    ax[1].semilogx(wq, ratio); ax[1].axhline(1, color='grey', lw=0.6); ax[1].axvline(23, color='k', lw=0.6, ls='--')
    ax[1].set_xlabel('energy deposit (eV)'); ax[1].set_ylabel('QCDark2 / impulse approximation')
    fig.tight_layout(); fig.savefig(os.path.join(R, 'latex', 'figures', 'compton_si_lowE.png'), dpi=150)


if __name__ == '__main__':
    main()
