"""Scattering rate of halo millicharged particles in a dielectric target, from first principles.

A non-relativistic particle of charge Q e and speed v moving through a medium loses energy omega with momentum transfer q at the rate
(Lindhard; Fermi; e.g. Knapen, Kozaczuk & Lin, PRD 104, 015031 (2021), Eq. 4 with a photon propagator)

    dGamma/domega = (2 alpha Q^2 / (pi v)) * Integral_{q-}^{q+} dq/q  W(q, omega),     W = Im[-1/eps(q, omega)]

with q+- the kinematic limits of omega = q.v - q^2/(2 m_chi). Integrating over the halo velocity distribution f(v) (swap the
v and q integrals; eta(v_min) = Integral d^3v f(v)/v Theta(v - v_min), v_min = omega/q + q/(2 m_chi)):

    dR/domega = (f rho_DM / m_chi) / rho_T * (2 alpha Q^2 / pi) * Integral dq/q W(q, omega) eta(v_min(q, omega))

W = Im[-1/eps] is the loss function: it contains the in-medium (RPA) screening of the exchanged photon, which matters most for a
massless mediator because the rate is dominated by the smallest q. The unscreened (single-particle) response Im[eps] (what
crystal-form-factor codes such as QEdark compute) is available for comparison when the response provides eps.
The result equals the 'ultralight mediator' DM-electron rate with sigma_e = 16 pi alpha^2 Q^2 mu^2/(alpha m_e)^4 identically
(tests/test_mcp.py checks this against CCDarkSens's elf backend); nothing here passes through sigma_e.
"""
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.special import erf

from .constants import ALPHA, ME, HBARC_EV_A, C_CM_S, CM, GRAM, KG, YEAR, RHO_DM_GEV_CM3, HALO_SHM


def eta_shm(vmin, v0, vE, vesc):
    """Mean inverse speed of the truncated, boosted Maxwellian (velocities in units of c; closed form, both branches)."""
    vmin = np.asarray(vmin, float)
    x, y, z = vmin / v0, vE / v0, vesc / v0
    nesc = erf(z) - 2.0 / np.sqrt(np.pi) * z * np.exp(-z ** 2)
    out = np.zeros_like(vmin)
    a = x < abs(y - z)
    b = (x >= abs(y - z)) & (x < y + z)
    out[a] = (erf(x[a] + y) - erf(x[a] - y) - 4.0 / np.sqrt(np.pi) * y * np.exp(-z ** 2)) / (2 * nesc * vE)
    out[b] = (erf(z) - erf(x[b] - y) - 2.0 / np.sqrt(np.pi) * (y + z - x[b]) * np.exp(-z ** 2)) / (2 * nesc * vE)
    return out


def halo_c(halo=None):
    h = halo or HALO_SHM
    return tuple(float(h[k]) * 1e5 / C_CM_S for k in ('v0_kms', 'vE_kms', 'vesc_kms'))


class ELFTable:
    """Response table on (q, omega): log-q / linear-omega interpolation; q clamped at q_min; 0 above q_max, outside omega, below E_gap."""

    def __init__(self, q_invA, omega_eV, W, E_gap_eV):
        self.lq = np.log(np.asarray(q_invA) * HBARC_EV_A)
        self.w = np.asarray(omega_eV)
        self.ip = RegularGridInterpolator((self.lq, self.w), np.asarray(W), bounds_error=False, fill_value=0.0)
        self.Eg = float(E_gap_eV)

    def __call__(self, Q, W):
        Q, W = np.broadcast_arrays(np.asarray(Q, float), np.asarray(W, float))
        lq = np.log(np.maximum(Q, 1e-300))
        out = self.ip(np.stack([np.clip(lq, self.lq[0], None), W], axis=-1))
        return np.where((lq > self.lq[-1]) | (W < self.Eg), 0.0, out)


def load_response(path, response='screened'):
    """dmtargets material response package (*.mrp.h5) -> dict(table=ELFTable, density, gap, material, method).
    response 'screened': W = Im[-1/eps] (the package's ELF); 'unscreened': W = Im[eps] (needs eps in the package)."""
    import h5py
    with h5py.File(path, 'r') as f:
        if f.attrs.get('schema') != 'dmtargets-material-response':
            raise ValueError(f'{path}: not a dmtargets material response package')
        m = f['meta'].attrs
        q, w = f['elf/q_invA'][()], f['elf/omega_eV'][()]
        if response == 'screened':
            W = f['elf/elf'][()]
        elif response == 'unscreened':
            key = 'eps/eps_im' if 'eps/eps_im' in f else 'elf/eps_im'
            if key not in f:
                raise ValueError(f'{path}: no eps in the package (needed for the unscreened response)')
            W = f[key][()]
        else:
            raise ValueError(response)
        return dict(table=ELFTable(q, w, W, float(m['E_gap_eV'])), density_g_cm3=float(m['density_g_cm3']),
                    E_gap_eV=float(m['E_gap_eV']), material=str(m['material']), method=str(m.get('method', '')),
                    omega_max_eV=float(w[-1]), path=str(path), response=response)


def response_from_arrays(q_invA, omega_eV, W, E_gap_eV, density_g_cm3, material='custom', response='screened'):
    return dict(table=ELFTable(q_invA, omega_eV, W, E_gap_eV), density_g_cm3=density_g_cm3, E_gap_eV=E_gap_eV, material=material,
                method='arrays', omega_max_eV=float(np.asarray(omega_eV)[-1]), path='', response=response)


def dRdomega(resp, omega_eV, m_chi_eV, Q=1.0, f=1.0, halo=None, nq=500, m_med_eV=0.0):
    """dR/domega [events / kg / year / eV] at omega_eV for charge Q (in units of e) and halo fraction f.
    m_med_eV > 0: massive dark photon (Q -> kappa g_chi / e); the propagator 1/q^2 -> 1/(q^2 + m^2) multiplies the integrand by
    [q^2/(q^2 + m^2)]^2 (in-medium dark-photon mixing corrections neglected). m_med_eV = 0: massless mediator / true millicharge."""
    v0, vE, vesc = halo_c(halo)
    vmax = vE + vesc
    tab = resp['table']
    n_chi = f * RHO_DM_GEV_CM3 * 1e9 / CM ** 3 / m_chi_eV          # eV^3
    rho_T = resp['density_g_cm3'] * GRAM / CM ** 3                   # eV^4
    pref = n_chi / rho_T * 2 * ALPHA * Q ** 2 / np.pi
    omega = np.atleast_1d(np.asarray(omega_eV, float))
    out = np.zeros_like(omega)
    for i, w in enumerate(omega):
        if w <= 0 or w >= 0.5 * m_chi_eV * vmax ** 2:
            continue
        s = np.sqrt(1.0 - 2.0 * w / (m_chi_eV * vmax ** 2))
        q = np.geomspace(max(m_chi_eV * vmax * (1 - s), 1e-3), m_chi_eV * vmax * (1 + s), nq)
        vm = w / q + q / (2 * m_chi_eV)
        prop = (q ** 2 / (q ** 2 + m_med_eV ** 2)) ** 2 if m_med_eV > 0 else 1.0
        out[i] = pref * np.trapezoid(tab(q, np.full_like(q, w)) * eta_shm(vm, v0, vE, vesc) * prop, np.log(q))
    return out * KG * YEAR


def energy_grid(resp, m_chi_eV, dE=0.01, Emax=None, halo=None):
    """Gap .. min(omega_max, m v_max^2/2, Emax) in steps dE (eV)."""
    v0, vE, vesc = halo_c(halo)
    top = min(resp['omega_max_eV'], 0.5 * m_chi_eV * (vE + vesc) ** 2, Emax or np.inf)
    Eg = resp['E_gap_eV']
    return np.arange(Eg, top + 0.5 * dE, dE) if top > Eg else np.array([])


def total_rate(resp, m_chi_eV, Q=1.0, f=1.0, halo=None, dE=0.01, Emin=None, m_med_eV=0.0):
    """Events / kg / year with every deposit above max(gap, Emin) counted (ideal detector)."""
    E = energy_grid(resp, m_chi_eV, dE, halo=halo)
    if Emin:
        E = E[E >= Emin]
    if len(E) < 2:
        return 0.0
    return float(np.trapezoid(dRdomega(resp, E, m_chi_eV, Q, f, halo, m_med_eV=m_med_eV), E))


def sigma_e_equivalent(Q, m_chi_eV):
    """Reference cross section of the equivalent ultralight-mediator benchmark [cm^2] (bookkeeping only)."""
    mu = m_chi_eV * ME / (m_chi_eV + ME)
    return 16 * np.pi * ALPHA ** 2 * Q ** 2 * mu ** 2 / (ALPHA * ME) ** 4 / CM ** 2
