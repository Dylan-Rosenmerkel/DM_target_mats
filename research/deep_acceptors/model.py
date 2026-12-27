"""Deep neutral acceptors in Si as a sub-gap dark-matter target read out by a p-channel (hole-collecting) Skipper CCD.

Physics (basic -> advanced)
---------------------------
A neutral acceptor A0 in cold Si is a hole bound by E_A. Depositing w >= E_A frees it: A0 -> A- + h+. The hole is already in
silicon's own valence band, so there is no heterojunction, no band offset and no lattice mismatch: the target and the detector
are the same Si(100) crystal. The threshold is E_A (In 0.156 eV) instead of Si's 1.17 eV gap.

1. Bound state and final states. Deep acceptor = short-range ("quantum defect", Lucovsky 1965) potential:
     psi_0(r) = sqrt(kappa/2 pi) exp(-kappa r)/r,   kappa = sqrt(2 m* E_A)/hbar,
   with the exact scattering states of the same potential,
     phi_k(r) = exp(i k.r) + g exp(-ikr)/r,   g = -1/(kappa - i k)   (incoming-wave normalisation).
   The matrix element <phi_k| exp(i q.r) |psi_0> is then closed-form (function `structure_factor`), complete (sum rule = 1) and
   gives Lucovsky's photoionisation cross section at q -> 0, which peaks at w = 2 E_A.
2. Loss function. N acceptors/cm3 add  Im eps(q,w) = (4 pi^2 alpha_em / q^2) N S(q,w)  to the host's eps ~ 11.7, so
     W = Im(-1/eps) = Im eps / |eps_host(q)|^2,  used by dmtargets.rates for scattering and absorption.
   One bound hole per centre; the measured/model cross-section ratio rescales S (column `f_osc`).
3. Dark counts: hole emission e_p = sigma_p v_th N_V exp[-(E_A - dPF)/kT] (detailed balance), dPF = Poole-Frenkel lowering.
4. Collection: a drifting hole is recaptured by ionised acceptors A-, whose density equals the donor compensation N_D.

Units: eV, cm, s, K unless a name says otherwise; natural units inside the loss function (dmtargets.constants).
"""
import os
import sys

import numpy as np
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '..', 'src'))
from dmtargets import constants as C, rates          # noqa: E402

KB, EPS_SI, RHO_SI = C.k_B, 11.7, 2.33
M_H = 0.40                    # valence-band mass entering kappa and the final states (nuisance: 0.25-0.60)
EG_SI = 1.17
PIX_UM, T_UM, AREA_CM2 = 15.0, 650.0, 9.2      # SENSEI-like CCD
N_PIX = AREA_CM2 / (PIX_UM * 1e-4) ** 2
DARK_1E = 1.39e-5             # e/pix/day, single-electron rate measured by SENSEI at SNOLAB (PRL 134, 161002, 2025)

# E_A thermal ionisation energy (eV); sig measured peak photoionisation cross sections (cm2, list = independent measurements);
# N usable concentration (cm-3). Sources in README.md.
ACCEPTORS = {
    'B':  dict(E=0.045, sig=[], N=1e17, note='shallow; the BIB-type dopant'),
    'Ga': dict(E=0.072, sig=[], N=1e17, note='standard 17 um extrinsic detector'),
    'In': dict(E=0.156, sig=[3.3e-17, 1.55e-16], N=2.7e17, note='standard 3-7 um extrinsic detector and CCD substrate'),
    'Tl': dict(E=0.246, sig=[2.6e-17], N=1.0e17, note='grown to 1.3e17 from a Sn-Tl melt'),
    'Zn': dict(E=0.319, sig=[], N=3e16, note='double acceptor; first level; N from DFT at 1350 K and 1 atm of Zn (1.5e17 in a sealed tube at 4 atm), factor ~10'),
    'Cu': dict(E=0.430, sig=[], N=1e14, note='substitutional Cu(0/-); fast interstitial diffuser, low solubility'),
    'Au': dict(E=0.620, sig=[], N=1e16, note='amphoteric; the (0/-) level; recombination centre'),
}


# ---------------------------------------------------------------- bound state -> continuum
def kappa_eV(E_A, m=M_H):
    """Inverse decay length of the bound state (natural units, eV)."""
    return np.sqrt(2 * m * C.m_e * E_A)


def structure_factor(q, w, E_A, m=M_H, n_ang=48):
    """S(q, w) per bound hole (1/eV): int d3k/(2pi)^3 |<phi_k|e^{iq.r}|psi_0>|^2 delta(w - E_A - k^2/2m*)."""
    q, w = np.broadcast_arrays(np.asarray(q, float), np.asarray(w, float))
    kap = kappa_eV(E_A, m)
    ms = m * C.m_e
    k = np.sqrt(np.clip(2 * ms * (w - E_A), 0, None))
    mu, wt = np.polynomial.legendre.leggauss(n_ang)
    qq, kk = q[..., None], k[..., None]
    # <phi_k| carries g* = -1/(kappa + ik), and int e^{ikr} e^{iq.r} e^{-kappa r}/r^2 = (4 pi/q) atan(q/(kappa - ik)); at q = 0
    # the two terms cancel exactly (orthogonality to the bound state)
    plane = 4 * np.pi / (kk**2 + qq**2 - 2 * kk * qq * mu + kap**2)
    swave = -1.0 / (kap + 1j * k) * 4 * np.pi / q * np.arctan(q / (kap + 0j - 1j * k))
    M2 = kap / (2 * np.pi) * (np.abs(plane + swave[..., None]) ** 2)
    ang = 2 * np.pi * np.sum(M2 * wt, axis=-1)
    return np.where(w > E_A, k * ms / (2 * np.pi) ** 3 * ang, 0.0)


def sigma_photo(w, E_A, m=M_H, f=1.0):
    """Photoionisation cross section (cm2) from the q -> 0 limit of the same S: sigma = w Im eps /(n N)."""
    q = 1e-3 * kappa_eV(E_A, m)
    ime = 4 * np.pi**2 * C.alpha / q**2 * structure_factor(q, w, E_A, m)        # per unit density (eV^-3)
    return f * w * ime / np.sqrt(EPS_SI) * C.hbarc_eVcm**2


def f_osc(name):
    """Measured / model peak cross section: (low, central, high). Dopants without data take the In-Tl range."""
    def ratio(d):
        w = np.linspace(1.05, 4, 200) * d['E']
        return [s / sigma_photo(w, d['E']).max() for s in d['sig']]
    r = ratio(ACCEPTORS[name])
    if not r:
        r = ratio(ACCEPTORS['In']) + ratio(ACCEPTORS['Tl'])
    return min(r), float(np.exp(np.mean(np.log(r)))), max(r)


def eps_host(q):
    """Static Si screening (Cappellini-type interpolation), eps(0) = 11.7, Thomas-Fermi momentum 4.13 keV."""
    return 1 + 1 / (1 / (EPS_SI - 1) + 1.563 * (q / 4130.0) ** 2)


def elf(name=None, E_A=None, N=None, f=1.0, m=M_H):
    d = ACCEPTORS.get(name, {})
    E_A, N = E_A or d['E'], N or d['N']
    n_nat = N * C.hbarc_eVcm**3

    def W(q, w):
        return f * 4 * np.pi**2 * C.alpha / q**2 * n_nat * structure_factor(q, w, E_A, m) / eps_host(q) ** 2
    return W


# ---------------------------------------------------------------- dark counts and temperature
def n_v(T, m=0.55):
    return 2.509e19 * m**1.5 * (T / 300.0) ** 1.5


def v_th(T, m=M_H):
    return np.sqrt(3 * KB * T / (m * C.m_e)) * 2.99792458e10


def sigma_capture(T, scale=1.0):
    """Capture of a hole by a negative acceptor: 2e-13 cm2 measured for In-, flat over 70-120 K; T^-1.5 assumed below 70 K."""
    return scale * 2e-13 * np.where(T < 70.0, (70.0 / T) ** 1.5, 1.0)


def poole_frenkel(E_Vcm):
    """Coulomb barrier lowering (eV) of an attractive centre in a field."""
    return 2 * np.sqrt(1.43996e-7 * E_Vcm / EPS_SI)


def emission_rate(E_A, T, E_Vcm=1.5e3, scale=1.0):
    return sigma_capture(T, scale) * v_th(T) * n_v(T) * np.exp(-(E_A - poole_frenkel(E_Vcm)) / (KB * T))


def dark_pix_day(E_A, T, N, t_um=T_UM, **kw):
    return N * (PIX_UM * 1e-4) ** 2 * t_um * 1e-4 * emission_rate(E_A, T, **kw) * 86400.0


def T_max(E_A, N, target=DARK_1E, **kw):
    return brentq(lambda T: np.log(dark_pix_day(E_A, T, N, **kw) / target), max(1.0, E_A / (KB * 400)), 400.0)


def E_min(T, N, target=DARK_1E, **kw):
    return brentq(lambda E: np.log(dark_pix_day(E, T, N, **kw) / target), 0.01, 1.5)


# ---------------------------------------------------------------- collection
def drift_velocity(E_Vcm, T, mu=1.0e4, vsat=1.0e7):
    return mu * E_Vcm / (1 + mu * E_Vcm / vsat)


def capture_length_um(N_comp, T, E_Vcm=1.5e3, scale=1.0):
    return 1e4 * drift_velocity(E_Vcm, T) / (sigma_capture(T, scale) * v_th(T) * N_comp)


def collection(N_comp, T, t_um=T_UM, **kw):
    """Mean collection of holes born uniformly over the thickness: (L/t)(1 - e^{-t/L})."""
    x = t_um / capture_length_um(N_comp, T, **kw)
    return (1 - np.exp(-x)) / x


# ---------------------------------------------------------------- DM reach
def mass_kg(t_um=T_UM):
    return RHO_SI * AREA_CM2 * t_um * 1e-4 * 1e-3


def absorption_events(m, W0, t_um=T_UM, years=1.0):
    """Dark-photon absorption events for kappa = 1 (rho_DM 0.3 GeV/cc)."""
    return rates.absorption_rate_per_kappa2(W0, RHO_SI) * mass_kg(t_um) * years


def events_needed(B=0.0, mode='free', syst=0.01):
    """Signal events for a 90 % CL-type exclusion: no background; background B known to `syst`; every event called signal."""
    return {'free': 3.0, 'known': 1.64 * np.sqrt(B + (syst * B) ** 2), 'all': B + 1.28 * np.sqrt(B)}[mode]


def kappa_reach(events, B=0.0, mode='free'):
    need = events_needed(B, mode)
    with np.errstate(divide='ignore'):
        return np.sqrt(need / events) * np.sqrt(0.3 / 0.45)          # AxionLimits uses 0.45 GeV/cc
