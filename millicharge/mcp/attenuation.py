"""Energy loss of halo MCPs in the overburden: the large-Q ceiling of a direct-detection exclusion.

A slow MCP crossing rock loses energy to electrons and nuclei. If it loses more than its kinetic energy before reaching the
detector, the halo flux is depleted and the experiment is blind (Emken, Essig, Kouvaris & Sholapurkar, JCAP 2019, 1905.06348,
do this with Monte Carlo transport; here: continuous-slowing-down estimate along a straight vertical path, which is conservative
for the ceiling's position to within a factor ~2 in Q).

  electronic:  dE/dx_e = (2 alpha Q^2 / (pi v^2)) Integral domega omega Integral_{q-}^{q+} dq/q Im[-1/eps(q, omega)]
               (same Lindhard kernel as the scattering rate; a silicon response scaled by electron density stands in for rock)
  nuclear:     dE/dx_n = n_N 2 pi Z^2 Q^2 alpha^2 / (M_N v^2) ln(E_max/E_min), screened Rutherford,
               E_max = 2 mu^2 v^2 / M_N, E_min = q_TF^2/(2 M_N), q_TF = Z^(1/3) / (0.8853 a_0)
Q_ceiling(m): the charge at which the energy lost over the overburden equals m v^2/2 at v = v_E (typical speed).
"""
import numpy as np

from .constants import ALPHA, ME, AMU, CM, GRAM, C_CM_S

A0 = 1 / (ALPHA * ME)                       # Bohr radius, 1/eV


def electronic_stopping(resp, m_chi_eV, v, nomega=300, nq=300):
    """dE/dx [eV per cm] for Q = 1 at speed v (units of c), from the response's loss function."""
    tab = resp['table']
    wmax = min(0.5 * m_chi_eV * v * v, resp['omega_max_eV'])
    if wmax <= resp['E_gap_eV']:
        return 0.0
    ws = np.linspace(resp['E_gap_eV'], wmax, nomega)
    inner = np.zeros_like(ws)
    for i, w in enumerate(ws):
        s = np.sqrt(max(1 - 2 * w / (m_chi_eV * v * v), 0.0))
        q = np.geomspace(max(m_chi_eV * v * (1 - s), 1e-3), m_chi_eV * v * (1 + s), nq)
        inner[i] = np.trapezoid(tab(q, np.full_like(q, w)), np.log(q))
    return 2 * ALPHA / (np.pi * v * v) * np.trapezoid(ws * inner, ws) / (1 / CM)      # eV/(1/eV) -> eV/cm


def nuclear_stopping(m_chi_eV, v, Z=11.0, A=22.0, rho_g_cm3=2.65):
    """dE/dx [eV/cm] for Q = 1 from screened Rutherford scattering on nuclei (standard rock: Z = 11, A = 22)."""
    MN = A * AMU
    nN = rho_g_cm3 * GRAM / CM ** 3 / MN                                            # eV^3
    mu = m_chi_eV * MN / (m_chi_eV + MN)
    Emax = 2 * mu * mu * v * v / MN
    qtf = Z ** (1 / 3) / (0.8853 * A0)
    Emin = qtf * qtf / (2 * MN)
    if Emax <= Emin:
        return 0.0
    S = nN * 2 * np.pi * Z * Z * ALPHA ** 2 / (MN * v * v) * np.log(Emax / Emin)     # eV^2 = eV per (1/eV)
    return S / (1 / CM)


def Q_ceiling(resp_rock, m_chi_eV, depth_mwe=4800.0, rho_rock=2.65, v_kms=253.7, rho_resp=None):
    """Charge above which the halo flux cannot reach a detector under depth_mwe metres water equivalent (Modane ~4800)."""
    v = v_kms * 1e5 / C_CM_S
    L = depth_mwe * 100.0 / rho_rock                                                 # cm of rock
    scale = rho_rock / (rho_resp or resp_rock['density_g_cm3'])                     # electron density ~ mass density
    S1 = electronic_stopping(resp_rock, m_chi_eV, v) * scale + nuclear_stopping(m_chi_eV, v, rho_g_cm3=rho_rock)
    Ekin = 0.5 * m_chi_eV * v * v
    return float(np.sqrt(Ekin / (S1 * L))) if S1 > 0 else np.inf
