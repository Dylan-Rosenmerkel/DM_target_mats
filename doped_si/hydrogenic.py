"""Hydrogenic loss function of shallow dopants in silicon (Si:P), packaged as a dmtargets material response.

Du, Egana-Ugrinovic, Essig & Sholapurkar, PRD 109, 055009 (2024), Eq. (12): ionization of the 1s donor state into hydrogenic
Coulomb-wave conduction states (effective-mass theory; the Bethe/Inokuti generalized-oscillator-strength density of hydrogen,
scaled by a* and m*), screened by the host:

  W(q, omega) = 2^10 pi^2 alpha m* n_D a*^4 / (3 |eps|^2) (E_eff/E_0)^2
                * (3 qt^2 + kt^2 + 1) exp[-(2/kt) atan(2 kt / (qt^2 - kt^2 + 1))]
                / ( [(qt + kt)^2 + 1]^3 [(qt - kt)^2 + 1]^3 [1 - exp(-2 pi / kt)] )

  qt = q a*,  kt = sqrt(2 m* (omega - E_I)) a*  (omega > E_I; the atan takes its [0, pi) branch).
Si:P parameters (Du et al., from Faulkner's variational treatment): E_I = 45 meV, m* = 0.3 m_e, a* = 23 a_0, E_eff/E_0 = 2.2
(local-field factor fixed by photoabsorption data), |eps(q, omega)| ~ eps(0, 0) = 11.7.

Below E_I only bound-bound excitations exist; they leave no free charge, so W = 0 there (counting detector).
"""
import os, sys

import numpy as np

ALPHA = 1 / 137.035999084
ME = 510998.95                        # eV
A0_EV = 1 / (ALPHA * ME)              # Bohr radius in 1/eV
HBARC_EV_A = 1973.269804              # eV A
HBARC_EV_CM = 1.973269804e-5
SIP = dict(E_I=0.045, m_star=0.3, a_star_bohr=23.0, Eeff_over_E0=2.2, eps=11.7)


def elf_hydrogenic(q_eV, omega_eV, n_D_cm3, E_I=SIP['E_I'], m_star=SIP['m_star'], a_star_bohr=SIP['a_star_bohr'],
                   Eeff_over_E0=SIP['Eeff_over_E0'], eps=SIP['eps']):
    """W(q, omega) of the dopant electrons (dimensionless), q and omega in eV (broadcast)."""
    q, w = np.broadcast_arrays(np.asarray(q_eV, float), np.asarray(omega_eV, float))
    a = a_star_bohr * A0_EV
    m = m_star * ME
    n = n_D_cm3 * HBARC_EV_CM ** 3                       # eV^3
    out = np.zeros(q.shape)
    ok = w > E_I
    kt = np.sqrt(2 * m * (w[ok] - E_I)) * a
    qt = q[ok] * a
    den_arg = qt ** 2 - kt ** 2 + 1
    ang = np.arctan2(2 * kt, den_arg)                    # [0, pi): correct branch when qt^2 - kt^2 + 1 < 0
    num = (3 * qt ** 2 + kt ** 2 + 1) * np.exp(-2 / kt * ang)
    den = ((qt + kt) ** 2 + 1) ** 3 * ((qt - kt) ** 2 + 1) ** 3 * (-np.expm1(-2 * np.pi / kt))
    pref = 2 ** 10 * np.pi ** 2 * ALPHA * m * n * a ** 4 / (3 * eps ** 2) * Eeff_over_E0 ** 2
    out[ok] = pref * num / den
    return out


def mermin_q0(omega_eV, A=0.065, wp=0.045, G=0.070):
    """Du et al.'s Mermin fit to Si:P optical data at n_D = 1.8e18 cm^-3 (q -> 0), for validation."""
    w = np.asarray(omega_eV, float)
    eps = 1 - wp ** 2 / (w ** 2 + 1j * G * w)
    return A * np.imag(-1 / eps)


def build_package(n_D_cm3, out_path, q_invA=None, omega_eV=None, rho_g_cm3=2.329, **params):
    """Write a dmtargets *.mrp.h5 with the dopant-only loss function (E_gap = E_I)."""
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'src'))
    from dmtargets.material_response import MaterialResponse
    q = np.geomspace(1e-4, 3.0, 400) if q_invA is None else np.asarray(q_invA)
    w = np.concatenate([np.linspace(0.0, 0.2, 401), np.linspace(0.2005, 5.0, 960)]) if omega_eV is None else np.asarray(omega_eV)
    W = elf_hydrogenic((q * HBARC_EV_A)[:, None], w[None, :], n_D_cm3, **params)
    E_I = params.get('E_I', SIP['E_I'])
    mr = MaterialResponse(material=f'Si:P({n_D_cm3:.0e})', q_invA=q, omega_eV=w, elf=W, density_g_cm3=rho_g_cm3, E_gap_eV=E_I,
                          e_eh_eV=None, code='analytic', method='hydrogenic dopant ionization (Du et al. 2024 Eq. 12)',
                          notes=f'n_D={n_D_cm3:g} cm^-3, params={dict(SIP, **params)}; dopant electrons only (add the Si valence response '
                                f'separately); W = 0 below E_I')
    return mr.save(out_path)
