"""Published full-band impact-ionization rates of Si near threshold (opt-in replacement for the loss-function rate of
dmtargets.ionization.CascadeELF at low carrier energy; docs/theory/ionization_fp_plan_2026-12-15.md, section 8).

Why: the loss-function (Ritchie/Penn) rate of CascadeELF treats the pair-creation final states with densities of states and
free-particle kinematics; with the momentum-conserving factor fC it is still 5-50x above full-band calculations below ~4 eV
(electrons) and 3-6x (holes, 2-4 eV), and it meets them only near 8 eV. The near-threshold yield (p2 at 4-8 eV photons) is set by
exactly this range.

Rates (carrier kinetic energy E in eV measured from the band edge of its own band; s^-1):
  electrons  W_e(E) = 1.0e11  (E - 1.1)^4.6      Y. Kamakura, H. Mizuno, M. Yamaji, M. Morifuji, K. Taniguchi, C. Hamaguchi,
                                                 T. Kunikiyo, M. Takenaka, J. Appl. Phys. 75, 3500 (1994): empirical-pseudopotential
                                                 bands and wave functions, dielectric-screened Coulomb matrix elements, BZ-averaged
                                                 (the prefactor as quoted in A. V. Borzdov et al., Devices and Methods of
                                                 Measurements 7, 161 (2016), eq. 7).
  holes      W_h(E) = 1.14e12 (E - 1.49)^3.4     T. Kunikiyo, M. Takenaka, M. Morifuji, K. Taniguchi, C. Hamaguchi, J. Appl. Phys. 79,
                                                 7718 (1996), same method, primary holes (energy from the valence-band top).
Independent first-principles check: the QSGW impact-ionization rates (2Z Im Sigma^GW, T. Kotani and M. van Schilfgaarde, Phys.
Rev. B 81, 125201 (2010)) agree with both fits for Si "in the low carrier energy region" (Y. Kamakura, R. Fujita, K. Konaga,
Y. Ueoka, N. Mori, T. Kotani, SISPAD 2016, pp. 47-50, Fig. 3). Experimental support for the 4.6 exponent: the soft threshold
from soft-x-ray photoemission + Monte Carlo (E. Cartier, M. V. Fischetti, E. A. Eklund, F. R. McFeely, Appl. Phys. Lett. 62, 3339
(1993)) and the 2026 PTB/Aalto rate measurement over four decades (AIP Advances 16, 105116), which is drawn against 4.6.

Limits (stated, not hidden):
  * both are BZ averages at fixed energy; the rates are anisotropic below ~3 eV (both papers), which an energy-only cascade drops;
  * the thresholds 1.1 / 1.49 eV belong to room-temperature EPM bands; by default they are NOT shifted with E_g(T)
    (shift_with_gap=True moves them by E_g(T) - 1.12 eV as a sensitivity check; that shift is our assumption, not the papers');
  * the fits are used only up to where they meet the loss-function rate (crossing near 8 eV for both carriers in Si); above it the
    loss-function rate, which reproduces the high-energy pair energy (eps), is kept. blend() does this and reports the crossing.
"""
from __future__ import annotations

import numpy as np

REFS = {
    0: 'Kamakura et al., J. Appl. Phys. 75, 3500 (1994); prefactor as quoted by Borzdov et al., Dev. Meth. Meas. 7, 161 (2016)',
    1: 'Kunikiyo et al., J. Appl. Phys. 79, 7718 (1996)',
    'check': 'Kotani & van Schilfgaarde, PRB 81, 125201 (2010); Kamakura et al., SISPAD 2016, 47',
}
PARAMS = {0: (1.0e11, 1.1, 4.6), 1: (1.14e12, 1.49, 3.4)}      # (P s^-1, E_th eV, exponent), E in eV
EG_300 = 1.12


def rate(E, kind, Eg=None, shift_with_gap=False):
    """W_ii(E) in s^-1 for electrons (kind 0) or holes (kind 1) of kinetic energy E (eV)."""
    P, Eth, a = PARAMS[kind]
    if shift_with_gap and Eg is not None:
        Eth = Eth + (Eg - EG_300)
    x = np.clip(np.asarray(E, float) - Eth, 0.0, None)
    return P * x ** a


def blend(E, gamma_lf, kind, Eg=None, shift_with_gap=False, e_max=12.0):
    """Published rate below its first crossing with the loss-function rate gamma_lf (same grid E), gamma_lf above.
    Returns (rate, E_cross); E_cross = None (published rate everywhere up to e_max) if they do not cross below e_max."""
    E = np.asarray(E, float); g = np.asarray(gamma_lf, float)
    w = rate(E, kind, Eg, shift_with_gap)
    above = (w >= g) & (E > PARAMS[kind][1] + 0.5) & (g > 0)
    idx = np.nonzero(above)[0]
    if len(idx) and E[idx[0]] <= e_max:
        Ex = float(E[idx[0]])
        return np.where(E < Ex, w, g), Ex
    return np.where(E <= e_max, w, g), None
