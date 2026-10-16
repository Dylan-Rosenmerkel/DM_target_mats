"""Simple kinematic relations for DM-electron scattering and absorption."""
import numpy as np
from . import constants as C
from .halo import vmax


def vmin(q, omega, mchi):
    """Minimum DM speed to deposit energy omega with momentum transfer q."""
    return omega / q + q / (2.0 * mchi)


def omega_max(mchi, v=None):
    """Max energy that DM of mass mchi can deposit (all KE, recoil absorbed by lattice)."""
    v = vmax() if v is None else v
    return 0.5 * mchi * v**2


def mchi_min_scatter(E_th, v=None):
    """Lightest DM that can deposit E_th by scattering."""
    v = vmax() if v is None else v
    return 2.0 * E_th / v**2


def q_range(omega, mchi, v=None):
    """Allowed momentum transfers [q-, q+] for energy omega (solve vmin(q)=v)."""
    v = vmax() if v is None else v
    disc = (mchi * v) ** 2 - 2 * mchi * omega
    disc = np.where(disc > 0, disc, np.nan)
    return mchi * v - np.sqrt(disc), mchi * v + np.sqrt(disc)


def dirac_mass_from_gap(Eg, vF):
    """Band-edge effective mass of a gapped Dirac/Kane band: m* = Delta/vF^2 = Eg/(2 vF^2)."""
    return Eg / (2.0 * vF**2)


def kane_velocity(Eg, mstar_over_me):
    """Inverse: asymptotic band velocity of a two-band Kane model with gap Eg and edge mass m*."""
    return np.sqrt(Eg / (2.0 * mstar_over_me * C.m_e))
