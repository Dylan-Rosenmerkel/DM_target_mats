"""Shared parameters and helpers for the T2 (dielectric models) figure / validation scripts.

Run any fig_T2_*.py from the repo root:  OMP_NUM_THREADS=1 nice python src/analysis/fig_T2_<name>.py
"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)                              # figstyle
sys.path.insert(0, os.path.join(HERE, '..'))          # dmtargets
import numpy as np
import figstyle as fs
from dmtargets import constants as C, dielectric as D, kp_response as K

HBARC = K.HBARC                                       # eV*Angstrom

# SrSn2As2 BHZ parameters (r2SCAN+SOC fit, experimental structure), eV, eV*A, eV*A^2
SRSN = dict(C0=0.0, M=0.0228, A_par=0.9359, A_z=1.034, B_par=19.39, B_z=5.093, D_par=10.48, D_z=-4.805)
KAPPA_BG = np.array([19.59, 19.59, 11.48])            # background kappa at w_c = 0.3 eV (GPAW RPA+LF, 8^3)
W_C = 0.3                                             # eV, k.p / DFT split
# "ring" demonstration set (isotropic): M B > 0 and A^2 < 2 M B
RING = dict(C0=0.0, M=0.05, A_par=0.5, A_z=0.5, B_par=20.0, B_z=20.0, D_par=0.0, D_z=0.0)


def model(p):
    return K.BHZ3D(**p)


def dirac_limit(p):
    """Same M and A, B = D = 0 (massive Dirac cone)."""
    q = dict(p); q.update(B_par=0.0, B_z=0.0, D_par=0.0, D_z=0.0)
    return q


def broaden(x, y_weights, w, sigma):
    """Histogram + Gaussian convolution (same scheme as kp_response.im_eps). Returns density per eV on grid w."""
    dw = sigma / 4; edges = np.arange(0.0, w[-1] + 6 * sigma, dw)
    h, _ = np.histogram(x, bins=edges, weights=y_weights)
    xx = np.arange(-6 * sigma, 6 * sigma + dw / 2, dw); ker = np.exp(-0.5 * (xx / sigma) ** 2); ker /= ker.sum()
    jd = np.convolve(h, ker, mode='same') / dw
    return np.interp(w, 0.5 * (edges[1:] + edges[:-1]), jd)


def jdos(mdl, w, kcut=0.2, n=90, sigma=0.003, qvec=(0, 0, 0), weighted=False):
    """Joint DOS  J(w) = int d^3k/(2pi)^3 sum_{v,c} [|<c,k+q|v,k>|^2] delta(w - E_c(k+q) + E_v(k))  in 1/(eV A^3)."""
    k, dV = K.kgrid_ball(kcut, n)
    E1, U1 = mdl.bands(k); E2, U2 = mdl.bands(k + np.asarray(qvec, float))
    dE = (E2[:, 2:, None] - E1[:, None, :2]).ravel()
    if weighted:
        wt = (np.abs(np.einsum('nia,nib->nab', U2.conj(), U1)) ** 2)[:, 2:, :2].ravel()
    else:
        wt = np.ones_like(dE)
    return broaden(dE, wt, w, sigma) * dV / (2 * np.pi) ** 3


def dirac_jdos_analytic(w, M, vx_vy_vz_eVA3):
    """q=0 JDOS of a Kramers-degenerate massive Dirac cone (4 v->c pairs): w sqrt(w^2/4 - M^2) / (2 pi^2 A_x A_y A_z)."""
    return np.where(w > 2 * M, w * np.sqrt(np.clip(w**2 / 4 - M**2, 0, None)) / (2 * np.pi**2 * vx_vy_vz_eVA3), 0.0)


def dirac_im_closed(s, Delta, g, v):
    """Closed-form Im eps of the isotropic gapped Dirac cone: (g alpha / 6 v) beta (1 + 2 Delta^2/s), beta = sqrt(1-4Delta^2/s)."""
    s = np.asarray(s, float)
    with np.errstate(invalid='ignore', divide='ignore'):
        b = np.sqrt(np.clip(1 - 4 * Delta**2 / s, 0, None))
        out = g * C.alpha / (6 * v) * b * (1 + 2 * Delta**2 / s)
    return np.where(s > 4 * Delta**2, out, 0.0)


def gauss_smooth(w, y, sigma):
    """Convolve y(w) on a uniform grid with a unit-area Gaussian of width sigma."""
    dw = w[1] - w[0]
    xx = np.arange(-6 * sigma, 6 * sigma + dw / 2, dw); ker = np.exp(-0.5 * (xx / sigma) ** 2); ker /= ker.sum()
    return np.convolve(y, ker, mode='same')
