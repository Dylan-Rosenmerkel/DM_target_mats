"""DM-electron scattering and absorption rates from a loss function.

Scattering (spin-independent, Hochberg+ 2021 / Knapen+ 2021):
    R = rho_chi sigma_e / (m_chi rho_T mu^2 8 pi^2 alpha) int dq q^3 F(q)^2 int dw W(q,w) eta(vmin)
Absorption of kinetically-mixed dark photon:
    R = rho_chi kappa^2 W(q~0, w=m) / rho_T
Results are returned as events / (kg yr) per unit coupling^2.
"""
import numpy as np
from . import constants as C
from .halo import eta as eta_shm


def F_DM(q, mediator):
    if mediator in ("heavy", 0):
        return np.ones_like(q)
    if mediator in ("light", 2):
        return (C.q0_ref / q) ** 2
    if mediator == "edm":            # electric dipole DM: |F|^2 ~ 1/q^2
        return C.q0_ref / q
    raise ValueError(mediator)


def scatter_rate_per_sigma(elf_fn, mchi, rhoT_gcc, mediator="light", E_th=None,
                           q_grid=None, w_grid=None, eta_fn=eta_shm):
    """Events/(kg yr) for sigma_e-bar = 1 cm^2.

    elf_fn(q, w) -> W on broadcast arrays (natural units).
    """
    mu = mchi * C.m_e / (mchi + C.m_e)
    vmax = C.vE + C.vesc
    wmax = 0.5 * mchi * vmax**2
    if w_grid is None:
        lo = E_th if E_th else 1e-4
        if wmax <= lo:
            return 0.0
        w_grid = np.geomspace(lo, wmax, 300)
    else:
        w_grid = w_grid[(w_grid <= wmax) & ((w_grid >= E_th) if E_th else True)]
        if w_grid.size < 2:
            return 0.0
    if q_grid is None:
        q_grid = np.geomspace(max(w_grid[0] / vmax, 1e-3), 2 * mchi * vmax, 400)
    Q, W = np.meshgrid(q_grid, w_grid, indexing="ij")
    vm = W / Q + Q / (2 * mchi)
    et = eta_fn(vm.ravel()).reshape(vm.shape)
    integrand = Q**3 * F_DM(Q, mediator) ** 2 * elf_fn(Q, W) * et
    inner = np.trapezoid(integrand, w_grid, axis=1)
    tot = np.trapezoid(inner, q_grid)
    rhoT = rhoT_gcc * C.gram / C.cm**3
    sigma = 1.0 * C.cm**2
    R = C.rho_chi * sigma / (mchi * rhoT * mu**2 * 8 * np.pi**2 * C.alpha) * tot
    return R * C.kg * C.year


def reach_sigma(rate_per_sigma, exposure_kgyr=1.0, n_events=3.0):
    with np.errstate(divide="ignore"):
        return n_events / (np.asarray(rate_per_sigma) * exposure_kgyr)


def absorption_rate_per_kappa2(elf_q0, rhoT_gcc):
    """Events/(kg yr) for kappa=1 given W(q=0, w=m) (array over masses)."""
    rhoT = rhoT_gcc * C.gram / C.cm**3
    return C.rho_chi * np.asarray(elf_q0) / rhoT * C.kg * C.year


def reach_kappa(rate_per_k2, exposure_kgyr=1.0, n_events=3.0):
    with np.errstate(divide="ignore"):
        return np.sqrt(n_events / (np.asarray(rate_per_k2) * exposure_kgyr))


def alp_rate_per_gaee2(im_eps_q0, m_a, rhoT_gcc):
    """ALP absorption via axioelectric effect: kappa_eff^2 = 3 m_a^2/(4 m_e^2 e^2), uses Im eps."""
    rhoT = rhoT_gcc * C.gram / C.cm**3
    e2 = 4 * np.pi * C.alpha
    return C.rho_chi * 3 * m_a**2 / (4 * C.m_e**2 * e2) * np.asarray(im_eps_q0) / rhoT * C.kg * C.year
