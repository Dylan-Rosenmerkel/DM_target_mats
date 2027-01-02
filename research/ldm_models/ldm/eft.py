"""Non-relativistic effective theory of DM--electron scattering in silicon: magnetic-dipole DM, anapole DM and single spin operators.

Operators (Fitzpatrick et al. basis as used for electrons by Catena, Emken, Spaldin & Tarantino 1912.08204; q into the target,
v_perp = DM velocity transverse to q in the elastic limit):
    O1 = 1                     O3 = i S_e.(q/m_e x v)      O4 = S_chi.S_e               O5 = i S_chi.(q/m_e x v)
    O6 = (S_chi.q/m_e)(S_e.q/m_e)   O7 = S_e.v           O8 = S_chi.v                 O9 = i S_chi.(S_e x q/m_e)
    O10 = i S_e.q/m_e          O11 = i S_chi.q/m_e
The amplitude is M_NR = sum_i c_i <O_i> with |M_NR|^2 = spin-average / (16 m_chi^2 m_e^2) (the normalisation in which the electric
dipole, c11 = 16 e m_e^2 m_chi g/(Lambda q^2), gives |M|^2 = e^2 D^2/q^2 with D = 2 g/Lambda, as in Sec. 5 of the report).

Why the density response suffices (and where it does not)
----------------------------------------------------------
For a target whose electron states do not depend on spin (Si: spin-orbit splitting 44 meV, negligible here), the electron spin
operator factorises: <f| e^{iqx} S_e^a |i> = <f|e^{iqx}|i> x (spin matrix). Averaging over DM and electron spins then gives
    |sum A_ab S_chi^a S_e^b|^2 -> (1/16) A_ab A_ab,     |a . S|^2 -> a^2/4,     no interference between terms that carry a different
number of spin operators. Every operator that does not contain the electron's own momentum is therefore a density response times a q-dependent weight, exactly.
Screening: terms that couple to the electron charge density (O1, O11, and the DM-velocity parts of O5, O8) are screened by the
longitudinal dielectric response and use the loss function Im[-1/eps]. Terms that carry the electron spin (O3, O4, O6, O7, O9, O10)
are not: an unpolarised crystal has no linear charge response to a spin perturbation, so they use the unscreened density response
Im[eps] (same prefactor; Catena & Spaldin 2402.06817 find in-medium corrections negligible for the anapole for this reason). Using the
loss function for them would underestimate the rate (by 1.2-1.4x for the magnetic dipole above 5 MeV, up to ~7x at 1 MeV).
The spin-averaged result is
    |M_NR|^2 = [A(q) + B(q) v_perp^2] / (16 m_chi^2 m_e^2),
    A = c1^2 + 3/16 c4^2 + 1/8 c4 c6 q^2/m_e^2 + 1/16 c6^2 q^4/m_e^4 + 1/8 c9^2 q^2/m_e^2 + 1/4 (c10^2 + c11^2) q^2/m_e^2,
    B = 1/4 (c7^2 + c8^2) + 1/4 (c3^2 + c5^2) q^2/m_e^2,
split by AB() into charge-coupled (screened) and spin-coupled (unscreened) parts.
q range (`q_tail`): the QCDark2 table ends at q_c = 25 alpha m_e = 93 keV. Above it the response is continued in the impulse
approximation (IA), the controlled large-q limit: for omega <= 50 eV only the valence shells are open (Si 2p edge 99 eV), so
W(q, omega) = W(q_c, omega) T(q, omega) / T(q_c, omega),  T = J_v(|omega/q - q/2|) / q^3 (a.u.),  J_v = 4 J_3s + 4 J_3p per cell,
with the Hartree-Fock Si Compton profiles of Biggs, Mendelsohn & Mann (ADNDT 16, 201 (1975); _BIGGS_SI below) and W(q_c, omega) a
power-law fit of the table over q = 20-25 alpha m_e (smooths its q noise). Checks (research/ldm_models/gaps/eft/tail_analysis.py): the
un-normalised IA equals QCDark2 at q = 20-25 alpha m_e within 0.75-1.3x for omega > 8 eV; IA slope -6.7 at q_c vs QCDark2 -5.5 to -7.1,
steepening to -7.8 at 40 and -8.7 at 100 alpha m_e; q > m_e adds < 1 %. 'ia' (default) raises the anapole rate (W1 part) by 1.00
(<= 15 MeV), 1.015 (30 MeV), 1.33 (100 MeV), 1.53 (1 GeV); 'ia_slope' 1.43 / 1.81; the magnetic dipole by < 2 %. 'none' (response 0 above q_c, the earlier default), 'ia_slope' (IA shape tilted to the table's own fitted
slope at q_c: slope-continuous bracket) and 'power' (constant continuation of the fitted slope, an extreme upper bracket that ignores
the IA steepening) are options.
The approximation is in B: in a solid the relative velocity in O3, O5, O7, O8 is v_perp - k/m_e (k: the bound electron's momentum),
and the k/m_e part needs the current response, which the loss function does not give (Catena et al. 2105.02233). B multiplies
the DM part, <v_perp^2> = v^2 - v_min^2 averaged over the halo; `vperp_mode` sets the electron part:
    'qedark'     (recommended for 'magnetic_dipole' and 'anapole'; vperp_mode=None selects it for them, 'dm' otherwise) 'dm' plus the
                 electron-current responses W2-W4, transferred from QEdark-EFT as a correction factor K(m, omega) = (all responses) / (W1 only) per
                 QEdark-EFT charge bin (Egap 1.2 eV, 3.8 eV per pair; 4-1000 MeV, K(4 MeV) below):
                     dR = dR_dm + (K - 1) dR_W1,unscreened.
                 K from the DEDD network trained on QEdark-EFT (Catena & Urdshals 2403.07053) with a double ratio against this
                 module that cancels the DFT difference (gaps/eft/current_correction.py). This is a correction-factor transfer between
                 two DFT calculations, not a current-response calculation on QCDark2. Bin-1 K: anapole 1.45-1.6, magnetic dipole 2.2-3.0.
    'qedark_lo', 'qedark_hi'   K bracket (spread of three double-ratio variants, widened by the network's 10 % accuracy)
    'dm'         B x <v^2 - v_min^2>                                     (default: W1 only; kept as default because the vendored
                                                                          CCDarkSens anapole/magnetic_dipole entries pass 'dm')
    'none'       B dropped                                              (lower bracket)
    'continuity' B x (<v^2 - v_min^2> + 2 (omega/q)^2 eta)              (long-wavelength estimate: two transverse current components,
                                                                          each equal to the longitudinal one, omega/q times the density)
The behaviour before 2026-12-10 is vperp_mode='dm', q_tail='none'.
Operators with two spins and a velocity (O12-O15) are not included.

Models (G = g/Lambda [1/eV] for the dipoles, G2 = g/Lambda^2 [1/eV^2] for the anapole; 1912.08204 Table 1):
    magnetic dipole  L = (g/Lambda) chi-bar sigma^{mu nu} chi F_{mu nu}:
        c1 = 4 e m_e G, c4 = 16 e m_chi G, c5 = 16 e m_e^2 m_chi G/q^2, c6 = -16 e m_e^2 m_chi G/q^2
        -> |M|^2 = e^2 G^2 [1/m_chi^2 + 2/m_e^2 + 4 v_perp^2/q^2]       (spin-spin term 2/m_e^2: contact-like, F = 1)
    anapole          L = (g/Lambda^2) chi-bar gamma^mu gamma^5 chi d^nu F_{mu nu}:
        c8 = 8 e m_e m_chi G2, c9 = -8 e m_e m_chi G2
        -> |M|^2 = e^2 G2^2 [q^2/(2 m_e^2) + v_perp^2]                    (q^2 term: |F|^2 = (q/q0)^2)
    electric dipole  c11 = 16 e m_e^2 m_chi G/q^2 -> |M|^2 = 4 e^2 G^2/q^2 (cross-check of edm in the report)

Limits are quoted on sigma_e-bar = mu^2 |M_NR(q0, v_perp = 0)|^2 / pi where that is non-zero, and converted to the model coupling:
magnetic moment mu_chi = 2 g/Lambda (in Bohr magnetons, mu_B = e/2m_e) and g/Lambda^2 [GeV^-2] for the anapole.
"""
from __future__ import annotations

import os

import numpy as np

from . import core
from .core import ALPHA, ME, CM, GRAM, KG, YEAR, RHO_DM_GEV_CM3, HBARC_EV_CM, reduced_mass, halo_c, Q0

E_CHARGE = np.sqrt(4 * np.pi * ALPHA)
OPS = ('c1', 'c3', 'c4', 'c5', 'c6', 'c7', 'c8', 'c9', 'c10', 'c11')


# ----------------------------------------------------------------------------------------------------------------------- couplings
def coeffs(model, m_chi_eV, coupling=1.0):
    """{c_i: function of q (eV) or constant} for a named model; coupling = g/Lambda [1/eV] (dipoles) or g/Lambda^2 [1/eV^2] (anapole);
    single operators 'O4', 'O6', ... get c_i = coupling (dimension chosen by the caller)."""
    e, m, G = E_CHARGE, float(m_chi_eV), float(coupling)
    if model == 'magnetic_dipole':
        return dict(c1=4 * e * ME * G, c4=16 * e * m * G, c5=lambda q: 16 * e * ME ** 2 * m * G / q ** 2,
                    c6=lambda q: -16 * e * ME ** 2 * m * G / q ** 2)
    if model == 'anapole':
        return dict(c8=8 * e * ME * m * G, c9=-8 * e * ME * m * G)
    if model == 'electric_dipole':
        return dict(c11=lambda q: 16 * e * ME ** 2 * m * G / q ** 2)
    if model.startswith('O') and f'c{model[1:]}' in OPS:
        return {f'c{model[1:]}': G}
    raise ValueError(f'unknown model {model!r}')


def AB(c, q, split=False):
    """Spin-averaged A(q), B(q) of the module docstring (|M_NR|^2 = (A + B v_perp^2) / 16 m_chi^2 m_e^2).
    split=True: (A_charge, A_spin, B_charge, B_spin) -- charge-density terms (screened) and electron-spin terms (unscreened)."""
    q = np.asarray(q, float)
    g = {k: (np.asarray(c[k](q), float) if callable(c.get(k)) else np.full_like(q, float(c.get(k, 0.0)))) for k in OPS}
    x = q ** 2 / ME ** 2
    Ac = g['c1'] ** 2 + 1 / 4 * g['c11'] ** 2 * x
    As = (3 / 16 * g['c4'] ** 2 + 1 / 8 * g['c4'] * g['c6'] * x + 1 / 16 * g['c6'] ** 2 * x ** 2 + 1 / 8 * g['c9'] ** 2 * x
          + 1 / 4 * g['c10'] ** 2 * x)
    Bc = 1 / 4 * g['c8'] ** 2 + 1 / 4 * g['c5'] ** 2 * x
    Bs = 1 / 4 * g['c7'] ** 2 + 1 / 4 * g['c3'] ** 2 * x
    if split:
        return Ac, As, Bc, Bs
    return Ac + As, Bc + Bs


# ----------------------------------------------------------------------------------------------------------------------- halo
_HALO_CACHE = {}


def halo_moments(halo=None, n=4000):
    """eta1(vmin) = <1/v Theta(v - vmin)> and eta2(vmin) = <(v^2 - vmin^2)/v Theta(v - vmin)> for the truncated Maxwellian boosted by vE
    (Earth frame, units of c), tabulated on a vmin grid. eta1 reproduces core.eta_shm (checked in tests)."""
    v0, vE, vesc = halo_c(halo)
    key = (v0, vE, vesc)
    if key not in _HALO_CACHE:
        v = np.linspace(1e-7, vesc + vE, n)
        b = 2 * v * vE / v0 ** 2
        cmax = np.clip((vesc ** 2 - v ** 2 - vE ** 2) / (2 * v * vE), -1.0, 1.0)
        # angular integral of exp(-(v^2 + vE^2 + 2 v vE c)/v0^2) over c in [-1, cmax], times v^2 (speed distribution, unnormalised)
        f = v ** 2 * np.exp(-(v - vE) ** 2 / v0 ** 2) * (1 - np.exp(-b * (cmax + 1))) / b
        f = np.where(cmax > -1.0, f, 0.0)
        f /= np.trapezoid(f, v)
        # cumulative integrals from the top: I1(vmin) = int_vmin f/v, I3(vmin) = int_vmin f v
        def tail(y):
            seg = 0.5 * (y[1:] + y[:-1]) * np.diff(v)
            return np.concatenate([np.cumsum(seg[::-1])[::-1], [0.0]])
        _HALO_CACHE[key] = (v, tail(f / v), tail(f * v))
    v, I1, I3 = _HALO_CACHE[key]

    def eta1(vmin):
        return np.interp(vmin, v, I1, right=0.0)

    def eta2(vmin):
        vm = np.asarray(vmin, float)
        return np.maximum(np.interp(vm, v, I3, right=0.0) - vm ** 2 * eta1(vm), 0.0)
    return eta1, eta2


# ----------------------------------------------------------------------------------------------------------------------- rate
_EPS_DEFAULT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data', 'ext', 'Si_comp.h5')
_UNSCR_CACHE = {}


def attach_unscreened(resp, epsilon_h5=None):
    """Copy of a QCDark2 response with 'table_unscreened' = Im[eps(q, omega)] (same grid and units as the loss-function table)."""
    import h5py
    path = os.path.abspath(epsilon_h5 or os.environ.get('CCDARK_SENS_QCDARK2_EPSILON') or _EPS_DEFAULT)
    if path not in _UNSCR_CACHE:
        with h5py.File(path, 'r') as f:
            E, q, eps = f['E'][()], f['q'][()], f['epsilon'][()]
        W = np.clip(np.nan_to_num(np.imag(eps)), 0, None)
        _UNSCR_CACHE[path] = core.response_from_arrays(q * ALPHA * ME / core.HBARC_EV_A, E, W, resp['E_gap_eV'], resp['density_g_cm3'],
                                                       material='Si_QCDark2_unscreened', response='unscreened')['table']
    out = dict(resp)
    out['table_unscreened'] = _UNSCR_CACHE[path]
    return out


# ----------------------------------------------------------------------------------------------------------------------- large-q tail
# Biggs, Mendelsohn & Mann (1975) Si per-electron Compton profiles (DABAX/xraylib copy, data/ext/xraylib_compton): p [a.u.], J_3s, J_3p
_BIGGS_SI = np.array([
    [4., 1.16e-3, 2.17e-3], [5., 3.61e-4, 1.15e-3], [6., 2.87e-4, 5.99e-4], [7., 2.83e-4, 3.19e-4], [8., 2.58e-4, 1.74e-4],
    [10., 1.80e-4, 5.6e-5], [15., 4.9e-5, 5.2e-6], [20., 1.4e-5, 7.7e-7], [30., 1.9e-6, 4.3e-8], [40., 3.9e-7, 5.0e-9],
    [60., 3.9e-8, 2.2e-10], [100., 1.9e-9, 4.1e-12]])
Q_AU = ALPHA * ME                   # atomic unit of momentum, eV
HA_EV = ALPHA ** 2 * ME


def _jv(p):
    """Valence Compton profile per Si cell (4 x 3s + 4 x 3p electrons); log-log interpolation, last-segment power law beyond 100 a.u."""
    lp, out = np.log(_BIGGS_SI[:, 0]), 0.0
    for col in (1, 2):
        lj = np.log(_BIGGS_SI[:, col])
        s = (lj[-1] - lj[-2]) / (lp[-1] - lp[-2])
        x = np.log(np.maximum(p, _BIGGS_SI[0, 0]))
        out = out + 4 * np.exp(np.where(x > lp[-1], lj[-1] + s * (x - lp[-1]), np.interp(x, lp, lj)))
    return out


def _tail(tab, q, w, mode):
    """Response above the table's last q (q_c) for one omega: 'ia' (IA shape matched at q_c) or 'power' (fitted slope continued)."""
    qc = float(np.exp(tab.lq[-1]))
    out = np.zeros_like(q)
    hi = q > qc
    if mode == 'none' or not hi.any():
        return out, hi
    qs = np.geomspace(0.6 * qc, qc * 0.9999, 24)
    W = tab(qs, np.full_like(qs, w))
    for lo in (0.8, 0.6):
        sel = (qs >= lo * qc) & (W > 0)
        if sel.sum() >= 6:
            break
    else:
        return out, hi
    s, a = np.polyfit(np.log(qs[sel] / qc), np.log(W[sel]), 1)
    Wc = np.exp(a)
    if mode == 'power':
        out[hi] = Wc * (q[hi] / qc) ** s
    elif mode in ('ia', 'ia_slope'):
        T = lambda x: _jv(np.abs(w / HA_EV / (x / Q_AU) - (x / Q_AU) / 2)) / (x / Q_AU) ** 3
        out[hi] = Wc * T(q[hi]) / T(qc)
        if mode == 'ia_slope':                       # bracket: IA shape tilted to the table's own fitted slope at q_c
            s_ia = np.log(T(qc) / T(0.8 * qc)) / np.log(1 / 0.8)
            out[hi] *= (q[hi] / qc) ** (s - s_ia)
    else:
        raise ValueError(mode)
    return out, hi


# ----------------------------------------------------------------------------------------------------------------------- currents
# K = (rate with all QEdark-EFT responses) / (W1 only) per QEdark-EFT bin [1.2, 5, 8.8, 12.6, 16.4] eV, from
# research/ldm_models/gaps/eft/current_correction.json (DEDD network, double ratio). Rows: _K_MASSES_MEV; columns: bins 1-4.
_K_MASSES_MEV = np.geomspace(4.0, 1000.0, 25)
_K_EDGES = np.array([5.0, 8.8, 12.6])
_K = dict(
    anapole=dict(
        qedark=[(1.626, 1.420, 1.153, 1.036), (1.537, 1.290, 1.083, 1.016), (1.485, 1.227, 1.059, 1.028), (1.468, 1.224, 1.099, 1.015),
                (1.451, 1.232, 1.103, 1.007), (1.448, 1.226, 1.100, 1.010), (1.445, 1.223, 1.102, 1.017), (1.450, 1.223, 1.103, 1.020),
                (1.455, 1.222, 1.103, 1.021), (1.461, 1.221, 1.102, 1.023), (1.465, 1.221, 1.102, 1.024), (1.465, 1.223, 1.102, 1.024),
                (1.465, 1.225, 1.099, 1.025), (1.467, 1.225, 1.098, 1.026), (1.470, 1.224, 1.098, 1.026), (1.472, 1.224, 1.098, 1.027),
                (1.474, 1.223, 1.098, 1.027), (1.476, 1.222, 1.098, 1.028), (1.478, 1.222, 1.098, 1.029), (1.480, 1.221, 1.098, 1.029),
                (1.482, 1.220, 1.097, 1.030), (1.484, 1.219, 1.097, 1.030), (1.486, 1.219, 1.097, 1.031), (1.488, 1.218, 1.096, 1.032),
                (1.489, 1.217, 1.096, 1.031)],
        qedark_lo=[(1.463, 1.277, 1.031, 1.0), (1.382, 1.160, 1.0, 1.0), (1.335, 1.104, 1.0, 1.0), (1.319, 1.101, 1.0, 1.0),
                   (1.306, 1.107, 1.0, 1.0), (1.303, 1.099, 1.0, 1.0), (1.300, 1.097, 1.0, 1.0), (1.305, 1.098, 1.0, 1.0),
                   (1.310, 1.097, 1.0, 1.0), (1.315, 1.095, 1.0, 1.0), (1.318, 1.094, 1.0, 1.0), (1.318, 1.096, 1.0, 1.0),
                   (1.318, 1.100, 1.0, 1.0), (1.321, 1.101, 1.0, 1.0), (1.323, 1.101, 1.0, 1.0), (1.325, 1.101, 1.0, 1.0),
                   (1.327, 1.101, 1.0, 1.0), (1.329, 1.100, 1.0, 1.0), (1.331, 1.099, 1.0, 1.0), (1.332, 1.099, 1.0, 1.0),
                   (1.334, 1.098, 1.0, 1.0), (1.336, 1.097, 1.0, 1.0), (1.338, 1.097, 1.0, 1.0), (1.339, 1.096, 1.0, 1.0),
                   (1.340, 1.095, 1.0, 1.0)],
        qedark_hi=[(1.836, 1.586, 1.268, 1.140), (1.748, 1.450, 1.192, 1.118), (1.685, 1.378, 1.165, 1.131), (1.621, 1.346, 1.210, 1.117),
                   (1.598, 1.356, 1.215, 1.109), (1.595, 1.351, 1.214, 1.113), (1.594, 1.350, 1.217, 1.122), (1.601, 1.352, 1.219, 1.126),
                   (1.609, 1.352, 1.219, 1.127), (1.617, 1.352, 1.219, 1.129), (1.622, 1.353, 1.219, 1.131), (1.623, 1.355, 1.219, 1.131),
                   (1.623, 1.357, 1.216, 1.133), (1.626, 1.357, 1.215, 1.133), (1.629, 1.357, 1.215, 1.134), (1.632, 1.356, 1.215, 1.134),
                   (1.635, 1.356, 1.215, 1.135), (1.637, 1.355, 1.215, 1.136), (1.639, 1.354, 1.215, 1.137), (1.642, 1.353, 1.214, 1.137),
                   (1.644, 1.353, 1.214, 1.138), (1.646, 1.352, 1.214, 1.139), (1.648, 1.351, 1.214, 1.139), (1.650, 1.350, 1.213, 1.140),
                   (1.652, 1.349, 1.213, 1.140)]),
    magnetic_dipole=dict(
        qedark=[(2.965, 1.686, 1.273, 1.152), (2.824, 1.483, 1.162, 1.164), (2.610, 1.397, 1.120, 1.155), (2.423, 1.361, 1.150, 1.130),
                (2.317, 1.345, 1.148, 1.130), (2.304, 1.336, 1.145, 1.134), (2.279, 1.328, 1.143, 1.137), (2.235, 1.317, 1.140, 1.140),
                (2.208, 1.310, 1.140, 1.142), (2.212, 1.314, 1.141, 1.142), (2.212, 1.316, 1.143, 1.142), (2.204, 1.317, 1.144, 1.142),
                (2.197, 1.317, 1.145, 1.141), (2.195, 1.319, 1.146, 1.143), (2.194, 1.320, 1.148, 1.144), (2.192, 1.322, 1.149, 1.145),
                (2.192, 1.324, 1.153, 1.149), (2.194, 1.326, 1.154, 1.150), (2.197, 1.327, 1.155, 1.151), (2.199, 1.328, 1.156, 1.153),
                (2.202, 1.330, 1.158, 1.154), (2.205, 1.331, 1.159, 1.155), (2.208, 1.332, 1.160, 1.156), (2.211, 1.333, 1.163, 1.157),
                (2.221, 1.334, 1.164, 1.156)],
        qedark_lo=[(2.024, 1.174, 1.0, 1.0), (2.193, 1.111, 1.0, 1.0), (2.035, 1.027, 1.0, 1.0), (1.899, 1.006, 1.0, 1.0),
                   (1.841, 1.010, 1.0, 1.0), (1.813, 1.008, 1.0, 1.0), (1.799, 1.004, 1.0, 1.0), (1.789, 1.004, 1.0, 1.0),
                   (1.786, 1.005, 1.0, 1.0), (1.793, 1.004, 1.0, 1.0), (1.793, 1.003, 1.0, 1.0), (1.781, 1.003, 1.0, 1.0),
                   (1.770, 1.002, 1.0, 1.0), (1.768, 1.002, 1.0, 1.0), (1.766, 1.001, 1.0, 1.0), (1.763, 1.0, 1.0, 1.0),
                   (1.759, 1.0, 1.0, 1.0), (1.757, 1.0, 1.0, 1.0), (1.756, 1.0, 1.0, 1.0), (1.754, 1.0, 1.0, 1.0),
                   (1.753, 1.0, 1.0, 1.0), (1.752, 1.0, 1.0, 1.0), (1.751, 1.0, 1.0, 1.0), (1.750, 1.0, 1.0, 1.0),
                   (1.755, 1.0, 1.0, 1.0)],
        qedark_hi=[(3.268, 1.857, 1.400, 1.268), (3.110, 1.633, 1.278, 1.281), (2.875, 1.540, 1.233, 1.271), (2.670, 1.500, 1.265, 1.244),
                   (2.555, 1.483, 1.264, 1.244), (2.541, 1.473, 1.260, 1.248), (2.515, 1.463, 1.258, 1.251), (2.466, 1.451, 1.255, 1.254),
                   (2.436, 1.444, 1.255, 1.257), (2.440, 1.448, 1.256, 1.257), (2.440, 1.451, 1.258, 1.257), (2.431, 1.451, 1.259, 1.256),
                   (2.423, 1.452, 1.260, 1.256), (2.421, 1.454, 1.262, 1.257), (2.420, 1.455, 1.264, 1.258), (2.418, 1.457, 1.265, 1.260),
                   (2.418, 1.460, 1.269, 1.264), (2.420, 1.461, 1.270, 1.265), (2.423, 1.463, 1.272, 1.267), (2.426, 1.464, 1.273, 1.269),
                   (2.429, 1.466, 1.274, 1.270), (2.433, 1.467, 1.276, 1.271), (2.436, 1.468, 1.277, 1.273), (2.439, 1.469, 1.280, 1.273),
                   (2.451, 1.470, 1.281, 1.272)]))


def current_factor(model, m_chi_eV, omega_eV, which='qedark'):
    """K(m, omega) of the module docstring (piecewise constant in the four QEdark-EFT bins, bin 4 above 16.4 eV; mass clamped to
    4-1000 MeV, log-interpolated)."""
    t = np.asarray(_K[model][which], float)
    lm = np.log(np.clip(m_chi_eV / 1e6, _K_MASSES_MEV[0], _K_MASSES_MEV[-1]))
    row = np.array([np.interp(lm, np.log(_K_MASSES_MEV), t[:, j]) for j in range(4)])
    return row[np.searchsorted(_K_EDGES, np.asarray(omega_eV, float), side='right')]


def dRdomega(resp, omega_eV, m_chi_eV, model, coupling=1.0, halo=None, nq=600, vperp_mode=None, rho_gev_cm3=RHO_DM_GEV_CM3,
             spin_screening=False, q_tail='ia', delta_eV=0.0):
    """dR/domega [events/kg/yr/eV] for a model of coeffs() at the given coupling.

    delta_eV: mass splitting for an inelastic (transition) operator, chi1 -> chi2 = chi1 + delta (delta < 0: exothermic). It enters
    only the kinematics, v_min = |(omega + delta)/q + q/2m|, and <v_perp^2> = <v^2 - v_min^2>; the NR operator coefficients are those
    of the elastic operator (corrections O(delta/m) ~ 1e-7). Used for magnetic inelastic DM (transition magnetic dipole).

    Rate (the report's Eq. for the loss-function rate with |M|^2 general):
        dR/domega = rho_chi / (rho_T m_chi) * 1/(8 pi^2 alpha) * int dq q^3 W(q, omega) <|M_NR|^2>_halo / pi
    with W = Im[-1/eps] for the charge-density terms and Im[eps] for the electron-spin terms (module docstring); for |M_NR|^2 =
    pi sigma_e-bar/mu^2 |F|^2 and only charge terms this is exactly core.dRdomega. spin_screening=True uses Im[-1/eps] for all
    terms (the earlier, conservative treatment). A QCDark2 response without 'table_unscreened' gets it attached from Si_comp.h5.
    vperp_mode: 'dm' (default), 'qedark' (+ calibrated electron currents; magnetic dipole and anapole only), 'qedark_lo'/'_hi',
    'none', 'continuity', or None ('qedark' where calibrated, else 'dm'); q_tail: 'ia' (default), 'ia_slope', 'power', 'none'."""
    v0, vE, vesc = halo_c(halo)
    vmax = vE + vesc
    eta1, eta2 = halo_moments(halo)
    if vperp_mode is None:
        vperp_mode = 'qedark' if model in _K else 'dm'
    if vperp_mode.startswith('qedark') and model not in _K:
        raise ValueError(f'vperp_mode {vperp_mode!r} is calibrated only for {sorted(_K)}')
    c = coeffs(model, m_chi_eV, coupling)
    tab = resp['table']
    if spin_screening:
        tab_u = tab
    else:
        if 'table_unscreened' not in resp:
            if not str(resp.get('material', '')).startswith('Si_QCDark2'):
                raise ValueError('electron-spin terms need the unscreened response: pass a QCDark2 response or spin_screening=True')
            resp = attach_unscreened(resp)
        tab_u = resp['table_unscreened']
    if not hasattr(tab, 'lq'):
        q_tail = 'none'                                  # tail needs a table with a known last q (ELFTable)
    rho_chi = rho_gev_cm3 * 1e9 / CM ** 3
    rho_T = resp['density_g_cm3'] * GRAM / CM ** 3
    pref = rho_chi / (m_chi_eV * rho_T * 8 * np.pi ** 2 * ALPHA) / (16 * np.pi * m_chi_eV ** 2 * ME ** 2)
    omega = np.atleast_1d(np.asarray(omega_eV, float))
    Kw = current_factor(model, m_chi_eV, omega, vperp_mode) if vperp_mode.startswith('qedark') else None
    out = np.zeros_like(omega)
    for i, w in enumerate(omega):
        if w <= 0 or w + delta_eV >= 0.5 * m_chi_eV * vmax ** 2:
            continue
        win = core.q_window(w, m_chi_eV, delta_eV, vmax)
        if win is None or win[1] <= win[0]:
            continue
        q = np.geomspace(win[0], win[1], nq)
        vm = core.vmin_inel(q, w, m_chi_eV, delta_eV)
        Ac, As, Bc, Bs = AB(c, q, split=True)
        e1 = eta1(vm)
        if vperp_mode == 'none':
            vdm, vel = 0.0, 0.0
        elif vperp_mode == 'dm' or vperp_mode.startswith('qedark'):
            vdm, vel = eta2(vm), 0.0
        elif vperp_mode == 'continuity':
            vdm, vel = eta2(vm), 2 * (w / q) ** 2 * e1
        else:
            raise ValueError(vperp_mode)
        wc = Ac * e1 + Bc * vdm                        # charge-density terms: screened
        ws = As * e1 + Bs * vdm + (Bc + Bs) * vel      # electron-spin terms and the electron-current estimate: unscreened
        w_ = np.full_like(q, w)
        W, Wu = tab(q, w_), tab_u(q, w_)
        if q_tail != 'none':
            for arr, t in ((W, tab), (Wu, tab_u)):
                tl, hi = _tail(t, q, w, q_tail)
                arr[hi] = tl[hi]
        out[i] = pref * np.trapezoid(q ** 4 * (W * wc + Wu * ws), np.log(q))
        if Kw is not None and Kw[i] > 1:                # electron-current responses (transverse: unscreened), QEdark-EFT calibrated
            out[i] += (Kw[i] - 1) * pref * np.trapezoid(q ** 4 * Wu * (wc + ws), np.log(q))
    return out * KG * YEAR


def spectrum(resp, m_chi_eV, model, coupling=1.0, dE=0.01, Emax=50.0, halo=None, **kw):
    E = core.energy_grid(resp, m_chi_eV, kw.get('delta_eV', 0.0), dE, Emax, halo)
    return E, (dRdomega(resp, E, m_chi_eV, model, coupling, halo=halo, **kw) if len(E) else np.zeros(0))


# ----------------------------------------------------------------------------------------------------------------------- conversions
def sigma_bar(model, m_chi_eV, coupling=1.0):
    """sigma_e-bar [cm^2] = mu^2 A(q0) / (16 pi m_chi^2 m_e^2) (v_perp = 0): the cross section a heavy-mediator search would quote
    for the same rate at q0."""
    mu = reduced_mass(m_chi_eV, ME)
    A, _ = AB(coeffs(model, m_chi_eV, coupling), np.array([Q0]))
    return float(mu ** 2 * A[0] / (16 * np.pi * m_chi_eV ** 2 * ME ** 2) * HBARC_EV_CM ** 2)


MU_B = E_CHARGE / (2 * ME)          # Bohr magneton, 1/eV (natural units, e included)


def coupling_to_physical(model, G):
    """magnetic dipole: mu_chi = 2 g/Lambda in Bohr magnetons; electric dipole: D = 2 g/Lambda in e cm; anapole: g/Lambda^2 in GeV^-2."""
    if model == 'magnetic_dipole':
        return 2 * G / MU_B                          # mu_chi = 2 g/Lambda (no e: the photon vertex is the dipole itself)
    if model == 'electric_dipole':
        return 2 * G * HBARC_EV_CM / E_CHARGE        # d = 2 g/Lambda (natural units, charge included); in e cm divide by e (fixed 2026-12-19)
    if model == 'anapole':
        return G * 1e18
    return G


def spectrum_sigma(resp, m_chi_eV, model, sigma_e_cm2=1.0, **kw):
    """(E, dR/dE) for a model at the given sigma_e-bar [cm^2] (rate is linear in sigma_e-bar at fixed mass): the form used by the
    projections and the CCDarkSens backends (coupling axis = sigma_e-bar, as for the heavy-mediator and EDM models)."""
    G = G_REF_DEFAULT[model]
    E, R = spectrum(resp, m_chi_eV, model, G, **kw)
    return E, R * sigma_e_cm2 / sigma_bar(model, m_chi_eV, G)


G_REF_DEFAULT = dict(magnetic_dipole=1e-12, anapole=1e-20, electric_dipole=1e-12)


def coupling_from_sigma(model, sigma_e_cm2, m_chi_eV):
    """Model coupling (g/Lambda [1/eV] or g/Lambda^2 [1/eV^2]) for a limit on sigma_e-bar."""
    G = G_REF_DEFAULT[model]
    return G * np.sqrt(sigma_e_cm2 / sigma_bar(model, m_chi_eV, G))
