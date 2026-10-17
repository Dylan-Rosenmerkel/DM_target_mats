"""Shared helpers for technical report T1 (rate formalism): halo checks, model ELFs, grids.

Used by fig_T1_halo.py, fig_T1_kinematics.py, fig_T1_spectra.py, fig_T1_convergence.py, fig_T1_validation.py.
Nothing here changes the library; it only re-derives quantities independently for validation.
"""
import os, sys
import numpy as np
from scipy.integrate import quad
from scipy.special import erf

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))
sys.path.insert(0, HERE)
from dmtargets import constants as C, halo, rates as R, dielectric as D  # noqa: E402

VMAX = C.vE + C.vesc
NESC = erf(C.vesc / C.v0) - 2 / np.sqrt(np.pi) * (C.vesc / C.v0) * np.exp(-(C.vesc / C.v0) ** 2)


# ---------------------------------------------------------------- halo (independent re-derivations)
def f_lab(v, c, v0=C.v0, vE=C.vE, vesc=C.vesc):
    """Earth-frame SHM f(v) at speed v and cos(angle to -vE direction) c (units c^-3)."""
    nesc = erf(vesc / v0) - 2 / np.sqrt(np.pi) * (vesc / v0) * np.exp(-(vesc / v0) ** 2)
    u2 = v**2 + vE**2 + 2 * v * vE * c          # |v + vE|^2 (galactic-frame speed squared)
    return np.where(u2 < vesc**2, np.exp(-u2 / v0**2), 0.0) / (nesc * np.pi**1.5 * v0**3)


def speed_dist(v, v0=C.v0, vE=C.vE, vesc=C.vesc):
    """Analytic Earth-frame speed distribution F(v) = v^2 \\int dOmega f  (units 1/c)."""
    v = np.asarray(v, float)
    nesc = erf(vesc / v0) - 2 / np.sqrt(np.pi) * (vesc / v0) * np.exp(-(vesc / v0) ** 2)
    upper = np.minimum((v + vE) ** 2, vesc**2)
    F = v / (nesc * np.sqrt(np.pi) * v0 * vE) * (np.exp(-(v - vE) ** 2 / v0**2) - np.exp(-upper / v0**2))
    return np.where(v < vE + vesc, np.clip(F, 0, None), 0.0)


def _ang_int(v, g=lambda v: 1.0):
    """2 pi v^2 \\int dc f(v,c) by numerical quadrature in c (truncation boundary located explicitly)."""
    if v <= 0:
        return 0.0
    cmax = min(1.0, (C.vesc**2 - v**2 - C.vE**2) / (2 * v * C.vE))
    if cmax <= -1:
        return 0.0
    val, _ = quad(lambda c: f_lab(v, c), -1.0, cmax, epsabs=0, epsrel=1e-11, limit=200)
    return 2 * np.pi * v**2 * val * g(v)


def norm_numeric():
    """\\int d^3v f(v) in the Earth frame by nested adaptive quadrature."""
    val, _ = quad(_ang_int, 0, VMAX, points=[C.vesc - C.vE], epsabs=0, epsrel=1e-10, limit=400)
    return val


def eta_numeric(vmin):
    """eta(vmin) = \\int d^3v f/v Theta(v - vmin) by nested adaptive quadrature (no closed form used)."""
    if vmin >= VMAX:
        return 0.0
    pts = [p for p in [C.vesc - C.vE] if p > vmin]
    val, _ = quad(lambda v: _ang_int(v) / v, vmin, VMAX, points=pts or None, epsabs=0, epsrel=1e-10, limit=400)
    return val


def eta_no_escape(vmin, v0=C.v0, vE=C.vE):
    """Untruncated (vesc -> infinity) boosted Maxwellian: eta = [erf(x+y)-erf(x-y)]/(2 vE)."""
    x, y = np.asarray(vmin) / v0, vE / v0
    return (erf(x + y) - erf(x - y)) / (2 * vE)


# ---------------------------------------------------------------- representative ELFs
IDEAL = dict(vF=4e-4, Delta=2.5e-3, kappa=40.0, g=2, Lam=200.0, rho=3.33)   # Hochberg+2018 benchmark (iso), rho as s4_candidates.py


def elf_dirac(Q, W, p=IDEAL):
    return D.elf(D.dirac_eps(Q, W, p['vF'], p['Delta'], p['kappa'], p['g'], p['Lam']))


N_EG = 1e22 / C.cm**3      # electron-gas density for the Lindhard background map (metal-like, hbar w_p = 3.7 eV)


def elf_lindhard(Q, W, n=N_EG):
    return D.elf(D.lindhard(Q, W, n))


def elf_free(n, width=0.02):
    """ELF of free electrons at rest: W = (4 pi^2 alpha n / q^2) delta(w - q^2/2m_e), Gaussian-regularised."""
    def f(Q, W):
        w0 = Q**2 / (2 * C.m_e); s = width * w0
        return 4 * np.pi**2 * C.alpha * n / Q**2 * np.exp(-(W - w0) ** 2 / (2 * s**2)) / (np.sqrt(2 * np.pi) * s)
    return f


def dirac_grids(m, nq=160, nw=120, p=IDEAL):
    """Grids used by s4_candidates.py for a Dirac ELF (log-spaced): w from the gap to min(w_max, 1.2 E_c)."""
    gap = 2 * p['Delta']
    wmax = 0.5 * m * VMAX**2
    wg = np.geomspace(gap * 1.0001, min(wmax, 2 * p['Lam'] * p['vF'] * 1.2), nw)
    qg = np.geomspace(gap / VMAX * 0.5, 2 * m * VMAX, nq)
    return qg, wg


def rate_dirac(m, med, nq=160, nw=120, p=IDEAL):
    qg, wg = dirac_grids(m, nq, nw, p)
    return R.scatter_rate_per_sigma(lambda Q, W: elf_dirac(Q, W, p), m, p['rho'], med, E_th=2 * p['Delta'],
                                    q_grid=qg, w_grid=wg)
