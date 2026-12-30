"""Charge-radius dark matter: rate generation in silicon.

Model (Dirac fermion; a Majorana fermion has no vector current, so b = 0):
    L = b chi-bar gamma^mu chi d^nu F_mu,nu ,     <r^2>_chi = 6 b .
The DM vertex is  -i e-less b (q^2 gamma^mu - q^mu q-slash); contracted with the photon propagator -i g_mu,nu / q^2, the q^2 cancels and
the q^mu q-slash term vanishes on the conserved electron current. Scattering on an electron is therefore a contact vector interaction
with G = e b:
    |M_NR|^2 (spin-averaged, NR normalisation) = 16 m_chi^2 m_e^2 e^2 b^2 ,   sigma_e-bar = mu_chi,e^2 e^2 b^2 / pi ,   F_DM(q) = 1 .
The exchanged boson is the photon itself, so in the crystal the rate takes the screened loss function Im[-1/eps]: the spectrum is that
of the heavy-mediator benchmark (ldm.core.dRdomega, m_med = inf) at sigma_e-bar(b).
Units: b in eV^-2 (1 GeV^-2 = 1e-18 eV^-2; <r^2>[cm^2] = 6 b (hbar c)^2). The limit machinery is linear in the coupling, so the
coupling axis is b^2 [eV^-4] and spectrum(..., b2) is the rate at b^2.
"""
import numpy as np
from . import core

E_EM = np.sqrt(4 * np.pi * core.ALPHA)
B_REF_EV2 = 1.0                                  # reference b^2 for the rate grids [eV^-4]


def sigma_from_b2(b2_eV4, m_chi_eV):
    """sigma_e-bar [cm^2] for coupling b^2 [eV^-4]."""
    mu = core.ME * m_chi_eV / (core.ME + m_chi_eV)
    return mu ** 2 * E_EM ** 2 * b2_eV4 / np.pi * core.HBARC_EV_CM ** 2


def b_from_sigma(sigma_cm2, m_chi_eV):
    """b [eV^-2] from sigma_e-bar [cm^2]."""
    mu = core.ME * m_chi_eV / (core.ME + m_chi_eV)
    return np.sqrt(np.pi * np.asarray(sigma_cm2) / core.HBARC_EV_CM ** 2) / (E_EM * mu)


def r2_cm2(b_eV2):
    """Mean-square charge radius <r^2> = 6 b, in cm^2."""
    return 6 * np.asarray(b_eV2) * core.HBARC_EV_CM ** 2


def dRdomega(resp, omega_eV, m_chi_eV, b2_eV4=B_REF_EV2, **kw):
    """dR/domega [events/kg/yr/eV]: the screened heavy-mediator rate at sigma_e-bar(b^2)."""
    return core.dRdomega(resp, omega_eV, m_chi_eV, sigma_from_b2(b2_eV4, m_chi_eV), **kw)


def spectrum(resp, m_chi_eV, b2_eV4=B_REF_EV2, **kw):
    """(E, dR/dE) on the energy grid of core.spectrum at coupling b^2 [eV^-4]."""
    E, R = core.spectrum(resp, m_chi_eV, **kw)
    return E, R * sigma_from_b2(b2_eV4, m_chi_eV)
