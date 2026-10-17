"""Model dielectric functions eps(q, omega) and energy-loss functions.

All inputs in natural units (eV).  These are *models* meant for scaling studies
and for sanity-checking ab initio loss functions, not replacements for them.
"""
import numpy as np
from . import constants as C

# ----------------------------------------------------------------------------
# Free-electron gas: Lindhard (T=0, RPA) and Mermin (finite lifetime)
# ----------------------------------------------------------------------------

def _lindhard_core(q, w, kF, vF):
    """f(z,u) such that eps_L = 1 + kTF^2/q^2 f, complex w allowed."""
    z = q / (2.0 * kF)
    u = w / (q * vF)
    zm, zp = z - u, z + u
    t1 = (1 - zm**2) * np.log((zm + 1) / (zm - 1))
    t2 = (1 - zp**2) * np.log((zp + 1) / (zp - 1))
    return 0.5 + (t1 + t2) / (8.0 * z)


def lindhard(q, w, n, m=C.m_e, eta=1e-6):
    """Lindhard RPA dielectric function of an electron gas.

    n : electron density in eV^3, m : band mass (eV).  w may be complex; a tiny
    +i eta is added for the retarded branch.
    """
    q = np.asarray(q, dtype=float)
    w = np.asarray(w) + 1j * eta
    kF = (3 * np.pi**2 * n) ** (1 / 3)
    vF = kF / m
    wp2 = 4 * np.pi * C.alpha * n / m
    kTF2 = 3 * wp2 / vF**2
    return 1.0 + kTF2 / q**2 * _lindhard_core(q, w, kF, vF)


def mermin(q, w, n, gamma, m=C.m_e):
    """Mermin (number-conserving relaxation-time) dielectric function."""
    w = np.asarray(w, dtype=float)
    eL = lindhard(q, w + 1j * gamma, n, m, eta=0.0)
    e0 = lindhard(q, 0.0 * w, n, m)
    r = 1j * gamma / w
    return 1.0 + (1 + r) * (eL - 1) / (1 + r * (eL - 1) / (e0 - 1))


def plasma_frequency(n, m=C.m_e, eps_bg=1.0):
    return np.sqrt(4 * np.pi * C.alpha * n / (m * eps_bg))


# ----------------------------------------------------------------------------
# Gapped 3D Dirac / two-band Kane material (one-loop, Hochberg+ 2018,
# Geilhufe+ 2020).  Covers narrow-gap Kane semiconductors as well.
# ----------------------------------------------------------------------------

_xg, _wg = np.polynomial.legendre.leggauss(200)
_xg = 0.5 * (_xg + 1.0)
_wg = 0.5 * _wg


def _dirac_I(s, Delta, Ec):
    """I(s) = int_0^1 dx x(1-x) [ln(Ec^2/|Delta^2 - x(1-x)s|) + i pi Theta(x(1-x)s-Delta^2)]."""
    s = np.asarray(s, dtype=float)[..., None]
    xx = _xg * (1 - _xg)
    arg = Delta**2 - xx * s
    re = np.log(Ec**2 / np.maximum(np.abs(arg), 1e-300))
    # Imaginary part in closed form (quadrature of the step function was ~1.4% off just above threshold, T2):
    # pi * int_{x-}^{x+} x(1-x) dx = (pi/6) beta (1 + 2 Delta^2/s),  beta = sqrt(1 - 4 Delta^2/s),  s > 4 Delta^2
    s0 = s[..., 0]
    beta = np.sqrt(np.clip(1 - 4 * Delta**2 / np.where(s0 > 0, s0, 1.0), 0.0, None))
    im = np.where(s0 > 4 * Delta**2, np.pi / 6 * beta * (1 + 2 * Delta**2 / np.where(s0 > 0, s0, 1.0)), 0.0)
    return np.sum(_wg * xx * re, axis=-1) + 1j * im


def dirac_eps(q, w, vF, Delta, kappa, g=2, Lam=200.0, cut_im=True):
    """Isotropic gapped Dirac material, eps = kappa + (g alpha / pi vF) I(w^2 - vF^2 q^2).

    vF in c, Delta = half gap (eV), kappa background dielectric constant,
    g = spin x cone degeneracy, Lam = momentum cutoff of linear dispersion (eV).
    Interband absorption is cut for w > 2 vF Lam (outside the linear region).
    """
    q, w = np.broadcast_arrays(np.asarray(q, float), np.asarray(w, float))
    Ec = 2 * vF * Lam
    I = _dirac_I(w**2 - (vF * q) ** 2, Delta, Ec)
    eps = kappa + g * C.alpha / (np.pi * vF) * I
    if cut_im:
        # (q > 2 Lam) is redundant for Im: Im != 0 needs w^2 - vF^2 q^2 > 4 Delta^2, and w < Ec = 2 Lam vF then forces q < 2 Lam.
        eps = np.where((w > Ec) | (q > 2 * Lam), eps.real + 0j, eps)
    return eps


def dirac_eps_aniso(qvec, w, vF3, Delta, kappa3, g=2, Lam=200.0):
    """Anisotropic gapped Dirac (principal axes aligned).  qvec shape (...,3).

    eps_L(q) = qhat.kappa.qhat + g alpha/(pi vx vy vz) (qt^2/q^2) I(w^2 - qt^2), qt_i = v_i q_i.
    Cutoff uses Lam_tilde = Lam * min(v_i) (Geilhufe+ 2020 prescription).
    """
    qvec = np.asarray(qvec, float)
    vF3 = np.asarray(vF3, float)
    kappa3 = np.asarray(kappa3, float)
    q2 = np.sum(qvec**2, axis=-1)
    qt2 = np.sum((vF3 * qvec) ** 2, axis=-1)
    kap = np.sum(kappa3 * qvec**2, axis=-1) / q2
    Ec = 2 * Lam * vF3.min()
    I = _dirac_I(w**2 - qt2, Delta, Ec)
    eps = kap + g * C.alpha / (np.pi * np.prod(vF3)) * (qt2 / q2) * I
    return np.where(w > Ec, eps.real + 0j, eps)


# ----------------------------------------------------------------------------
# Generic helpers
# ----------------------------------------------------------------------------

def elf(eps):
    """Energy loss function Im[-1/eps]."""
    return np.imag(-1.0 / eps)


def kk_real_from_imag(w, im_eps):
    """Kramers-Kronig: Re eps(w) - 1 = (2/pi) P int w' Im eps(w') / (w'^2 - w^2) dw'.

    Simple trapezoid on a non-uniform grid with the singular point skipped (by index: testing d == 0 failed when
    array and scalar squares rounded differently, giving 1/2e-16 spikes).
    """
    w = np.asarray(w, float)
    out = np.empty_like(w)
    f = w * im_eps
    w2 = w**2
    for i in range(len(w)):
        d = w2 - w2[i]
        d[i] = 1.0
        integrand = f / d
        integrand[i] = 0.0
        out[i] = np.trapezoid(integrand, w)
    return 1.0 + 2.0 / np.pi * out


def levine_louie_im(q, w, n, gap, m=C.m_e):
    """Im eps of the Levine-Louie model: Im eps_L(q, sqrt(w^2-gap^2)), zero below gap."""
    w = np.asarray(w, float)
    ws = np.sqrt(np.clip(w**2 - gap**2, 0, None))
    im = np.imag(lindhard(q, np.maximum(ws, 1e-12), n, m))
    return np.where(w > gap, im, 0.0)


def fibonacci_sphere(n=48):
    i = np.arange(n) + 0.5
    th = np.arccos(1 - 2 * i / n)
    ph = np.pi * (1 + 5**0.5) * i
    return np.stack([np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)], -1)


def dirac_elf_angle_avg(Q, W, vF3, Delta, kappa3, g=2, Lam=200.0, ndir=48):
    """Direction-averaged ELF <Im[-1/eps(q qhat, w)]>_qhat for an anisotropic Dirac material."""
    dirs = fibonacci_sphere(ndir)
    acc = np.zeros(np.broadcast(Q, W).shape)
    for d in dirs:
        acc += elf(dirac_eps_aniso(np.asarray(Q)[..., None] * d, W, vF3, Delta, kappa3, g, Lam))
    return acc / ndir


def dirac_absorption_elf(w, vF3, Delta, kappa3, g=2, Lam=200.0):
    """Unpolarized dark-photon absorption ELF, (1/3) sum_i Im[-1/eps_ii(q=0,w)]."""
    vF3 = np.asarray(vF3, float); kappa3 = np.asarray(kappa3, float)
    w = np.asarray(w, float)
    Ec = 2 * Lam * vF3.min()
    I = _dirac_I(w**2, Delta, Ec)
    out = 0
    for i in range(3):
        eps = kappa3[i] + g * C.alpha / (np.pi * np.prod(vF3)) * vF3[i] ** 2 * I
        eps = np.where(w > Ec, eps.real + 0j, eps)
        out = out + elf(eps)
    return out / 3


# ----------------------------------------------------------------------------
# Layered (quasi-2D) gapped Dirac material: stack of 2D massive Dirac sheets
# with interlayer spacing d and negligible k_z dispersion.
#   Pi_2D(q,w)/q^2 = (g/16 pi) int_{4D^2}^{Ec^2} dt h(t)/(t - s - i0),
#   h(t) = t^{-1/2} (1 + 4 Delta^2/t),  s = w^2 - v^2 q_par^2
#   eps(q,w) = qhat.kappa.qhat + (4 pi alpha / d) (q_par^2/q^2) Pi_2D/q_par^2
# Optical limit reproduces sigma(w) = (g e^2/16)(1 + 4Delta^2/w^2) per sheet.
# ----------------------------------------------------------------------------

def _layered_G(s, a, X):
    """Complex G(s) = int_a^X 2(1+a^2/x^2)/(x^2 - s - i0) dx  (a = 2 Delta, X = Ec)."""
    s = np.asarray(s, float)
    s_safe = np.where(np.abs(s) < 1e-30, 1e-30, s)
    p = np.sqrt(np.abs(s_safe))
    Jpos = (np.log(np.abs((X - p) / (X + p))) - np.log(np.abs((a - p) / (a + p)))) / (2 * p)
    Jneg = (np.arctan(X / p) - np.arctan(a / p)) / p
    J = np.where(s_safe > 0, Jpos, Jneg)
    re = 2 * ((1 + a**2 / s_safe) * J - (a**2 / s_safe) * (1 / a - 1 / X))
    # imaginary part: pi * h(s) for a^2 < s < X^2  (h(t) = t^-1/2 (1 + a^2/t))
    inside = (s > a**2) & (s < X**2)
    im = np.where(inside, np.pi * (1 + a**2 / np.where(inside, s, 1)) / np.sqrt(np.where(inside, s, 1)), 0.0)
    return re + 1j * im


def layered_dirac_eps(qvec, w, v_par, Delta, kappa3, d, g=2, Ec=0.5):
    """eps_L(q, w) for stacked 2D massive Dirac sheets (q_z along stacking axis).

    v_par in c, Delta half-gap (eV), kappa3 background tensor (diag), d layer
    spacing (eV^-1), g spin x valley degeneracy per sheet, Ec energy cutoff (eV).
    """
    qvec = np.asarray(qvec, float)
    q2 = np.sum(qvec**2, axis=-1)
    qp2 = qvec[..., 0] ** 2 + qvec[..., 1] ** 2
    kap = np.sum(np.asarray(kappa3, float) * qvec**2, axis=-1) / q2
    s = w**2 - v_par**2 * qp2
    G = _layered_G(s, 2 * Delta, Ec)
    return kap + 4 * np.pi * C.alpha / d * (qp2 / q2) * g / (16 * np.pi) * G


def layered_elf_angle_avg(Q, W, v_par, Delta, kappa3, d, g=2, Ec=0.5, ndir=48):
    dirs = fibonacci_sphere(ndir)
    acc = np.zeros(np.broadcast(Q, W).shape)
    for dd in dirs:
        acc += elf(layered_dirac_eps(np.asarray(Q)[..., None] * dd, W, v_par, Delta, kappa3, d, g, Ec))
    return acc / ndir


def layered_absorption_elf(w, v_par, Delta, kappa3, d, g=2, Ec=0.5):
    """Unpolarized absorption: (1/3)[2 Im(-1/eps_par) + Im(-1/kappa_zz)]."""
    w = np.asarray(w, float)
    G = _layered_G(w**2, 2 * Delta, Ec)
    eps_par = kappa3[0] + 4 * np.pi * C.alpha / d * g / (16 * np.pi) * G
    return 2 * elf(eps_par) / 3
