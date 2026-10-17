"""Low-energy dielectric response of an inverted-band (3D BHZ / Bi2Se3-type) k.p model, for DM rates.

Why: the massive-Dirac model (dielectric.dirac_eps_aniso) misses the band inversion of SrSn2As2-like materials: with
M*B > 0 the valence band is a "Mexican hat" and the smallest gap sits on a ring |k| ~ k0, which piles up joint density
of states just above the gap. Here the response is computed exactly for the 4-band model

    H(k) = eps(k) + M(k) tau_z + A_par (k_x sigma_x + k_y sigma_y) tau_x + A_z k_z sigma_z tau_x
    eps(k) = C + D_par k_par^2 + D_z k_z^2,     M(k) = M - B_par k_par^2 - B_z k_z^2
    E_pm(k) = eps(k) +- sqrt(M(k)^2 + A_par^2 k_par^2 + A_z^2 k_z^2)     (each Kramers-degenerate)

(same per-direction form as qe_tools.bhz_model, so its line fits give the parameters directly). Then

    Im eps_L(q, w) = (4 pi alpha / q^2) Int d^3k/(2pi)^3 sum_{v,c} |<c,k+q|v,k>|^2 pi delta(w - E_c(k+q) + E_v(k))

on a dense k-grid (no interpolation: k+q is evaluated directly), Gaussian-broadened. The model is used only for
w < w_c; everything above w_c is the DFT background kappa_bg (defined with the same w_c by Kramers-Kronig), so

    eps(q, w) = kappa_bg(qhat) + eps_kp(q, w),   Re eps_kp from Kramers-Kronig of Im eps_kp on [0, w_c].

Units: inputs in eV and Angstrom; internally natural units (eV), like the rest of dmtargets.
"""
import numpy as np
from . import constants as C

HBARC = 1973.269804          # eV * Angstrom  (1/A -> eV)


class BHZ3D:
    def __init__(self, C0, M, A_par, A_z, B_par, B_z, D_par=0.0, D_z=0.0):
        self.p = dict(C0=C0, M=M, A_par=A_par, A_z=A_z, B_par=B_par, B_z=B_z, D_par=D_par, D_z=D_z)

    def h(self, k):
        """k: (N,3) in 1/A -> (N,4,4) Hamiltonian in eV."""
        p = self.p; kx, ky, kz = k[:, 0], k[:, 1], k[:, 2]
        kp2 = kx**2 + ky**2
        e = p['C0'] + p['D_par'] * kp2 + p['D_z'] * kz**2
        m = p['M'] - p['B_par'] * kp2 - p['B_z'] * kz**2
        sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1, -1]).astype(complex)
        tx, tz = sx, sz; I2 = np.eye(2)
        H = (e[:, None, None] * np.eye(4) + m[:, None, None] * np.kron(tz, I2)
             + p['A_par'] * (kx[:, None, None] * np.kron(tx, sx) + ky[:, None, None] * np.kron(tx, sy))
             + p['A_z'] * kz[:, None, None] * np.kron(tx, sz))
        return H

    def bands(self, k):
        return np.linalg.eigh(self.h(k))


def kgrid_ball(kcut, n):
    """Uniform cubic grid (n points per side over [-kcut, kcut]) restricted to |k| <= kcut. Returns k (N,3), dV (1/A^3)."""
    x = (np.arange(n) + 0.5) / n * 2 * kcut - kcut
    K = np.stack(np.meshgrid(x, x, x, indexing='ij'), -1).reshape(-1, 3)
    return K[np.linalg.norm(K, axis=1) <= kcut], (2 * kcut / n) ** 3


def im_eps(model, qvec, w, k, dV, sigma=0.003):
    """Im eps_L(q, w) for q (1/A, 3-vector) on the energy grid w (eV). Gaussian broadening sigma (eV)."""
    E1, U1 = model.bands(k); E2, U2 = model.bands(k + qvec)
    ov = np.abs(np.einsum('nia,nib->nab', U2.conj(), U1)) ** 2        # |<band a at k+q | band b at k>|^2
    dE = E2[:, 2:, None] - E1[:, None, :2]                             # conduction (2,3) at k+q minus valence (0,1) at k
    wt = ov[:, 2:, :2]                                                 # (N, 2c, 2v)
    dE, wt = dE.ravel(), wt.ravel()
    # histogram on a fine uniform grid, then Gaussian convolution (memory O(N), not O(N * len(w)))
    dw = sigma / 4; edges = np.arange(0.0, w[-1] + 6 * sigma, dw)
    h, _ = np.histogram(dE, bins=edges, weights=wt)
    x = np.arange(-6 * sigma, 6 * sigma + dw / 2, dw); ker = np.exp(-0.5 * (x / sigma) ** 2); ker /= ker.sum()
    jd = np.convolve(h, ker, mode='same') / dw
    jdos = np.interp(w, 0.5 * (edges[1:] + edges[:-1]), jd) * dV / (2 * np.pi) ** 3   # 1/A^3 per eV
    q_eV = np.linalg.norm(qvec) * HBARC
    return 4 * np.pi * C.alpha / q_eV**2 * np.pi * jdos * HBARC**3     # (1/A^3 -> eV^3)


def kk_real(w, im):
    """Re eps(w) - (background) from Im eps on [0, w_max] by principal-value Kramers-Kronig (trapezoid, odd extension)."""
    wp = w[None, :]; ww = w[:, None]
    with np.errstate(divide='ignore', invalid='ignore'):
        ker = wp * im[None, :] / (wp**2 - ww**2)
    ker[~np.isfinite(ker)] = 0.0
    return 2 / np.pi * np.trapezoid(ker, w, axis=1)


def elf_table(model, kappa3, qmags, w, ndir=6, kcut=0.2, n=110, sigma=0.003):
    """Direction-averaged ELF <Im[-1/eps]> on the (|q|, w) grid. qmags in 1/A, w in eV (must start near 0 for KK).
    Uses in-plane isotropy of the model: directions = polar angles theta in [0, pi/2], weighted by sin(theta)."""
    k, dV = kgrid_ball(kcut, n)
    th = (np.arange(ndir) + 0.5) / ndir * np.pi / 2; wt = np.sin(th) / np.sin(th).sum()
    kap = np.asarray(kappa3, float)
    out = np.zeros((len(qmags), len(w)))
    for i, qm in enumerate(qmags):
        for t, a in zip(th, wt):
            qh = np.array([np.sin(t), 0, np.cos(t)])
            im = im_eps(model, qm * qh, w, k, dV, sigma)
            re = kap @ qh**2 + kk_real(w, im)
            out[i] += a * im / (re**2 + im**2)
    return out


def absorption_elf(model, kappa3, w, kcut=0.2, n=110, sigma=0.003, q0=1e-3):
    """Unpolarized dark-photon absorption ELF (1/3) sum_i Im[-1/eps_ii(q -> 0, w)], q0 in 1/A."""
    k, dV = kgrid_ball(kcut, n); kap = np.asarray(kappa3, float); out = 0
    for i, qh in enumerate(np.eye(3)):
        im = im_eps(model, q0 * qh, w, k, dV, sigma)
        re = kap[i] + kk_real(w, im)
        out = out + im / (re**2 + im**2)
    return out / 3


def elf_interpolator(qmags, w, table):
    """elf_fn(Q, W) for rates.scatter_rate_per_sigma: Q, W in eV (natural units); zero outside the table."""
    from scipy.interpolate import RegularGridInterpolator
    lq = np.log(np.asarray(qmags) * HBARC)
    f = RegularGridInterpolator((lq, np.asarray(w)), table, bounds_error=False, fill_value=0.0)

    def elf_fn(Q, W):
        Q, W = np.broadcast_arrays(Q, W)
        return f(np.stack([np.log(Q.ravel()), W.ravel()], -1)).reshape(Q.shape)
    return elf_fn
