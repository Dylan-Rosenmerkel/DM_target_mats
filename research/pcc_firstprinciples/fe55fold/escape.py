"""Silicon K fluorescence in the Fe-55 fold (default since 2026-12-18, user; ESCAPE=0 in chi2_diag.py turns it off).

Physics (no free parameter on the back side):
  A Mn K X-ray absorbed in Si at depth z ionizes the K shell with probability P_K = 1 - 1/r_K (jump ratio r_K = 10.37 -> 0.904);
  the vacancy fills by Si K fluorescence with probability omega_K = 0.047 (Krause 1979), emitting E_f = 1.740 keV isotropically.
  The rest of the energy (E0 - E_f) is deposited locally. The fluorescence photon is reabsorbed after an exponential path (attenuation
  length LAM_F = 12.6 um at 1.74 keV, below the Si K edge); for an isotropic point source the depth difference Delta of the
  reabsorption point has density (1/2 LAM_F) E1(|Delta| / LAM_F). If it would be reabsorbed above the poly/Si interface (z' < 0: the
  dead stack, or out of the CCD) its energy is lost: probability P_lost(z) = E2(z / LAM_F) / 2. Otherwise it is collected with the
  collection probability phi(z') there.
  Event energy: (E0 - E_f) phi(z) + E_f phi(z')  (with probability w = P_K omega_K), else E0 phi(z).
  Hence the escape peak at (E0 - E_f) for deep absorptions near the back surface, and a shift UP of partially collected events whose
  fluorescence is collected deeper.
Front side: the front escape peak (same physics at the front surface) is fitted with a free amplitude so that it is removed from the
front-derived background template; its fitted size is compared with the same physics as a check of the constants.
Env: ESC_OMEGA (0.047), ESC_LAMF (12.6 um).
"""
import os
import numpy as np
from scipy.special import expn
from scipy.optimize import least_squares
from scipy.signal import fftconvolve

E_F = 1.740
OMEGA = float(os.environ.get('ESC_OMEGA', 0.047)); P_K = 1 - 1 / 10.37; W = OMEGA * P_K
LAM_F = float(os.environ.get('ESC_LAMF', 12.6))


def setup(D):
    """precompute the reabsorption kernel on D's depth grid (cell-integrated, so the log singularity of E1 is exact)"""
    z = D.z; dz = z[1] - z[0]
    P_lost = 0.5 * expn(2, z / LAM_F)
    # kernel for Delta = k dz (k integer), integrated over the cell [Delta - dz/2, Delta + dz/2]
    K = int(np.ceil(12 * LAM_F / dz)); k = np.arange(-K, K + 1); a = np.abs(k) * dz
    lo, hi = np.maximum(a - dz / 2, 0), a + dz / 2
    ker = 0.5 * (expn(2, lo / LAM_F) - expn(2, hi / LAM_F)); ker[k == 0] = 1 - expn(2, dz / 2 / LAM_F)   # both halves of the centre cell
    D._esc = dict(P_lost=P_lost, ker=ker, K=K)


def phi_after(D, cce):
    """mean and variance of phi(z') over the reabsorption points that stay in Si (z' >= 0), per absorption depth z"""
    e = D._esc; K = e['K']
    ext = np.r_[np.zeros(K), cce, np.ones(K)]                       # z' < 0: lost (phi 0, removed below); beyond the grid: phi 1
    inside = np.r_[np.zeros(K), np.ones(len(cce)), np.ones(K)]
    m0 = fftconvolve(inside, e['ker'], mode='same')[K:-K]
    m1 = fftconvolve(ext, e['ker'], mode='same')[K:-K]
    m2 = fftconvolve(ext ** 2, e['ker'], mode='same')[K:-K]
    m0 = np.maximum(m0, 1e-12)
    mean = m1 / m0; var = np.maximum(m2 / m0 - mean ** 2, 0)
    return mean, var, 1 - m0                                          # 1 - m0 = P_lost (numerically)


def template(D, mean_keV, var_pairs, pz, sc, rs, de0):
    """generalized line template: Gaussian per depth with given mean energy (keV, before scale) and pair-count variance"""
    mu = mean_keV * sc + de0
    sig2 = rs ** 2 * D.noise2(np.maximum(mu, 1e-3), 'back')
    var = (D.EPS * sc) ** 2 * var_pairs + sig2
    g = np.exp(-0.5 * (D.EC[None, :] - mu[:, None]) ** 2 / var[:, None]) / np.sqrt(2 * np.pi * var[:, None]) * D.binw
    return (pz[:, None] * g).sum(0) * D.dz


def M_back(D, cce, rs=1.0, fano=None, de0=0.0, lam=None):
    fano = D.P.FANO if fano is None else fano; lam = D.LAM if lam is None else lam
    mp, vp, pl = phi_after(D, cce)
    out = 0
    for E0, rel, l in ((D.KA, 1.0, lam), (D.KB, D.rKB, lam * 37.6 / 29.0)):
        pz = D.depth_pdf(l); n = E0 / D.EPS; n1 = (E0 - E_F) / D.EPS; n2 = E_F / D.EPS
        vA = n * cce * (1 - cce) + fano * n * cce ** 2
        A = template(D, E0 * cce, vA, pz * (1 - W), D.scale_back, rs, de0)
        v1 = n1 * cce * (1 - cce) + fano * n1 * cce ** 2
        Bl = template(D, (E0 - E_F) * cce, v1, pz * W * pl, D.scale_back, rs, de0)
        v2 = v1 + n2 * mp * (1 - mp) + fano * n2 * mp ** 2 + n2 ** 2 * vp
        Bi = template(D, (E0 - E_F) * cce + E_F * mp, v2, pz * W * (1 - pl), D.scale_back, rs, de0)
        out = out + rel * (A + Bl + Bi)
    return out * D.E_REL


def front_escape(D):
    """fit the front escape peaks (K-alpha and K-beta, ratio rKB) + a linear continuum in 3.6-5.2 keV; returns the escape spectrum"""
    g = lambda E0: D.line_template(np.ones(1), np.ones(1) / D.dz, E0 - E_F, D.scale, side='front')
    T = g(D.KA) + D.rKB * g(D.KB)
    m = (D.EC > 3.6) & (D.EC < 5.2)
    res = lambda q: ((D.F - D.Nf * D.Mf - q[0] * T - q[1] - q[2] * (D.EC - 4.4)) / np.sqrt(np.maximum(D.F, 1)))[m]
    r = least_squares(res, [D.F[m].sum() * 0.1, 10.0, 0.0])
    return r.x[0] * T, float(r.x[0] / (D.Nf * (1 + D.rKB)))


def install(D):
    """patch chi2_diag: back model with fluorescence, front escape peak out of the background template"""
    setup(D)
    esc_f, frac = front_escape(D)
    D.BKG = D.BKG - esc_f
    M_plain = D.M_back
    D.M_back = lambda cce, rs=1.0, fano=D.P.FANO, de0=0.0, lam=D.LAM: M_back(D, cce, rs, fano, de0, lam)
    # events that fluorescence moves within the back spectrum (escape peak, partial reabsorption), from the physics with the
    # default curve (they come from X-rays far deeper than the collection region, so hardly depend on it): taken out of the
    # data before the measured-point inversion, which otherwise reads them as partial collection
    C = np.load(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'curves_default.npz'))
    cce = np.interp(D.z, C['z_um'], np.maximum.accumulate(np.clip(C['phi'][0], 0, 1)), left=0, right=1)
    Me = D.M_back(cce); s = (D.B[D.pk].sum() - D.BKG[D.pk].sum()) / (D.Nf * Me[D.pk].sum())
    Mp = M_plain(cce); BKG0 = D.BKG + esc_f
    D.ESC_B = s * D.Nf * (Me - Mp)
    D.ESC_R = s / ((D.B[D.pk].sum() - BKG0[D.pk].sum()) / (D.Nf * Mp[D.pk].sum()))   # peak-normalised signal scale, with / without
    # the physics prediction of the front escape fraction (front X-rays: single slant 0.655, depth from the front Si surface)
    zz = D.z; pz = np.exp(-zz / (29 * 0.655)) / (29 * 0.655)
    pred = W * float((pz * 0.5 * expn(2, zz / LAM_F)).sum() * D.dz)
    D.ESC_INFO = dict(omega_K=OMEGA, P_K=P_K, lam_f_um=LAM_F, front_escape_fraction_fit=frac, front_escape_fraction_physics=pred)
    return D.ESC_INFO
