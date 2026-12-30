"""Minority-hole mobility in n-type Si vs donor density and temperature, built from first-principles ingredients.

What goes in (and where it comes from):
- hole bands: 6-band Luttinger-Kohn k.p with the Luttinger parameters of OUR DFT bands (PBE, Wannier wan16sp3; extracted from
  the [100]/[111]/[110] curvatures, which fit the Luttinger form exactly: gamma1 4.525, gamma2 0.378, gamma3 1.506) and the DFT
  spin-orbit splitting at Gamma (fully relativistic PBE, $DMT_WORK/interfaces/ip/Si/bulk_fr.out: 47.8 meV). Populations, DOS
  masses and band velocities are computed numerically from these bands (warping and SO nonparabolicity included).
- screening by the electron gas: static finite-temperature Lindhard function of the 6 valleys (lindhard_L; checked against a
  direct k-space integral), V(q) = 4 pi e^2 / (eps (q^2 + ks^2 L(q))), ks^2 = 4 pi e^2/eps dn/dmu. SCREEN = 'tf' gives the
  q-independent Thomas-Fermi/Debye form.
- ionized donors (N+ = free-electron density from the Fermi-Dirac/Mott statistics of cce_models) REPEL holes. Born rates with
  the p-like hole overlap factors (intraband (1 + 3 cos^2)/4, heavy<->light 3 sin^2/4; Wiley 1971), times the EXACT/Born ratio
  of the transport cross section from a partial-wave (variable-phase) solution of the repulsive Yukawa potential.
- electron-hole scattering (rate_eh_E): full two-body collisions of a hole of energy E with the Fermi-Dirac electron gas
  (isotropic DOS mass per valley, 2 spins x 6 valleys): relative velocity g = V_h - v_e, CM scattering with the screened
  Born cross section times the exact/Born ratio for the ATTRACTIVE potential with the reduced mass, Pauli blocking of the final
  electron, 1/tau(E) = (hole momentum lost along V)/(m_h V). Tests: Maxwell molecules give n mu/m_h exactly; the infinitely
  heavy hole gives the slow-hole friction formula (rate_eh, EH_MODEL = 'slow').
- neutral donors (the localized fraction of the Altermatt statistics): a hole on a neutral hydrogenic donor (radius
  a_d = e^2/(2 eps E_d) = 13.7 A, E_d = 45 meV) is the positron-hydrogen problem, not the electron-hydrogen one Erginsoy
  treated (no exchange; the static field repels, the polarization attracts). sigma_d0: partial waves on the adiabatic
  static + polarization potential, its one cutoff fixed by the exact positron-hydrogen scattering length. Erginsoy
  (20 a_d/k) and 'none' are kept as brackets (r['mu_neutral']). Above the Mott density the localized fraction is itself a
  model (band tails, not isolated atoms).
- phonons: a phonon-limited hole mobility mu_L(T) (to be supplied from the user's first-principles calculation; until then a
  PLACEHOLDER, the measured lattice mobility of pure Si 470 (T/300)^-2.2, is used and flagged in every output). It enters as
  tau_L(E) = tau_0 (kT/E)^(1/2), tau_0 set so that phonons alone give mu_L(T) on the same bands. With --phonon-rates the
  energy shape per band is instead the user's EPW total rate 1/tau(E) (hole_phonon_rates_*.json, 135/185 K; quasiparticle,
  not (1-cos)-weighted, so only its shape is used), with the same normalisation to mu_L(T).
- rates add (Matthiessen at the level of rates, energy-resolved); mobility = e <tau v^2/3> / kT over the Boltzmann holes.

Approximations (stated, not hidden): spherical bands for the scattering rates (DOS mass of each band at T); scalar (no overlap
factor) e-h scattering; isotropic electron valleys; exact/Born ratio from the Yukawa problem with ks(q=0); static screening (no
plasmon emission or absorption: hbar omega_p >> kT at 135 K above ~3e18); eps = 11.7.

Run: python hole_mobility.py [--phonon path.json] [--tag _x] -> results/hole_mobility_fp[_x].json, figures/hole_mobility_fp.png
(the figure only without --tag). Default since 2026-12-14: --phonon phonon_gwsqp360k20_f1.json (the user's zero-field values; f=1 + balance fix since 2026-12-15) and
--phonon-rates hole_phonon_rates_gwsqp_k20_f1.json (EPW energy shape at 100-300 K; pass --phonon-rates '' for tau ~ E^-1/2).
A phonon file: {"T_K": [...], "mu_cm2_Vs": [...], "source": "..."} (log-log interpolated in T; continued as a power law from
the end segments outside the computed range, flagged in the output).
"""
from __future__ import annotations

import argparse
import json
import os
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import RegularGridInterpolator
from scipy.special import spherical_jn, spherical_yn

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'src'))
from dmtargets import cce_models as cm  # noqa: E402

KB = 8.617333e-5            # eV/K
HB2M0 = 7.619964            # hbar^2/m0, eV A^2
HBAR = 6.582119569e-16      # eV s
E2 = 14.39964               # e^2/(4 pi eps0), eV A
EPS = 11.7
A0 = 0.529177               # Bohr radius, A
GAMMA = (4.525, 0.378, 1.506)          # our DFT (PBE) Luttinger parameters
DSO = 0.0478                           # our DFT (PBE, fully relativistic) spin-orbit splitting at Gamma, eV
ML, MT = 0.94, 0.1915                  # our DFT (PBE) conduction-valley masses (ml from the DFT Gamma-X line; mt Wannier = DFT)
M_E = (ML * MT * MT) ** (1 / 3)        # DOS mass per valley
NV = 6
E_D = 0.045                            # P donor ionization energy (eV), for the neutral-donor radius
SCREEN = 'lindhard'                    # 'lindhard': static finite-T Lindhard; 'tf': q-independent ks (Thomas-Fermi/Debye)
PLASMONS = True                        # hole emission/absorption of electron-gas plasmons (added to the e-h channel)
NEUTRAL_MODEL = 'd0'                   # 'd0': hole on a neutral hydrogenic donor (sigma_d0); 'erginsoy': 20 a_d / k
EH_MODEL = 'full'                      # 'full': two-body kinematics + Pauli blocking (rate_eh_E); 'slow': slow-hole friction
RES = os.path.join(HERE, '..', 'results')
FIG = os.path.join(HERE, '..', 'figures')


# ------------------------------------------------------------------------------------------------ hole bands (6x6 k.p)
def lk_hamiltonian(k, g=GAMMA, dso=DSO):
    """6x6 Luttinger-Kohn matrix for HOLE energies (positive downward from the VBM), basis |3/2,3/2>, |3/2,1/2>, |3/2,-1/2>,
    |3/2,-3/2>, |1/2,1/2>, |1/2,-1/2> (Chuang, Physics of Optoelectronic Devices, Sec. 4.6). k: (n,3) in 1/A."""
    g1, g2, g3 = g
    kx, ky, kz = k[:, 0], k[:, 1], k[:, 2]
    c = HB2M0 / 2
    P = c * g1 * (kx ** 2 + ky ** 2 + kz ** 2)
    Q = c * g2 * (kx ** 2 + ky ** 2 - 2 * kz ** 2)
    R = c * np.sqrt(3) * (-g2 * (kx ** 2 - ky ** 2) + 2j * g3 * kx * ky)
    S = c * 2 * np.sqrt(3) * g3 * (kx - 1j * ky) * kz
    n = len(k)
    H = np.zeros((n, 6, 6), complex)
    s2, s32 = np.sqrt(2), np.sqrt(1.5)
    H[:, 0, 0] = P + Q; H[:, 0, 1] = -S; H[:, 0, 2] = R; H[:, 0, 4] = -S / s2; H[:, 0, 5] = s2 * R
    H[:, 1, 1] = P - Q; H[:, 1, 3] = R; H[:, 1, 4] = -s2 * Q; H[:, 1, 5] = s32 * S
    H[:, 2, 2] = P - Q; H[:, 2, 3] = S; H[:, 2, 4] = s32 * np.conj(S); H[:, 2, 5] = s2 * Q
    H[:, 3, 3] = P + Q; H[:, 3, 4] = -s2 * np.conj(R); H[:, 3, 5] = -np.conj(S) / s2
    H[:, 4, 4] = P + dso; H[:, 5, 5] = P + dso
    iu = np.triu_indices(6, 1)
    H[:, iu[1], iu[0]] = np.conj(H[:, iu[0], iu[1]])
    return H


def hole_energies(k, **kw):
    return np.linalg.eigvalsh(lk_hamiltonian(k, **kw))      # ascending: HH pair, LH pair, SO pair


def band_stats(T, ngrid=56, kmax=None):
    """Boltzmann statistics of the hole bands at T from the k.p bands: per Kramers pair (HH, LH, SO) the relative population,
    the DOS mass, and the sample (E, v^2) for the mobility average. Returns dict."""
    kT = KB * T
    if kmax is None:
        kmax = np.sqrt(2 * 0.8 * 18 * kT / HB2M0)            # E = 18 kT for a 0.8 m0 band
    x = (np.arange(ngrid) + 0.5) / ngrid * 2 * kmax - kmax
    K = np.stack(np.meshgrid(x, x, x, indexing='ij'), -1).reshape(-1, 3)
    dk3 = (2 * kmax / ngrid) ** 3
    E = hole_energies(K)
    h = 1e-4
    v2 = np.zeros_like(E)
    for d in np.eye(3):
        v2 += ((hole_energies(K + h * d) - hole_energies(K - h * d)) / (2 * h * HBAR)) ** 2     # (A/s)^2
    out = {}
    for b, name in ((0, 'HH'), (2, 'LH'), (4, 'SO')):
        e, vv = E[:, b], v2[:, b]
        w = np.exp(-e / kT)
        n1 = w.sum() * dk3 / (2 * np.pi) ** 3                 # one state of the pair, 1/A^3
        mdos = (2 * np.pi * HB2M0 / kT) * n1 ** (2 / 3)
        out[name] = dict(E=e, v2=vv, w=w, n1=n1, mdos=float(mdos))
    tot = sum(o['n1'] for o in out.values())
    for o in out.values():
        o['frac'] = float(o['n1'] / tot)
    return out


# ------------------------------------------------------------------------------------------------ partial waves (Yukawa)
def sigma_born(kap, s):
    """Born transport cross section / a^2 for V = +-(e^2/eps) exp(-ks r)/r, kap = k a, s = ks a, a = eps hbar^2/(m e^2)."""
    a, b = 2 * kap ** 2, s ** 2
    return 2 * np.pi * 4 * (np.log1p(2 * a / b) - 2 * a / (2 * a + b)) / a ** 2


def sigma_pw(kap, s, sign):
    """Exact transport cross section / a^2 from variable-phase partial waves; sign +1 repulsive, -1 attractive."""
    lmax = int(min(260, 12 + 6 * kap / s + 4 * kap))
    ls = np.arange(lmax + 2)
    xmax = 45.0 / s
    zmin = np.maximum.reduce([np.full(len(ls), 1e-3), 0.05 * ls, ls - 5 * (ls + 0.5) ** (1 / 3)])   # l does not feel V below
    x0 = 1e-3 / kap                             # (ĵ_l(0.05 l)^2 < 1e-30 for l >= 8; neglected piece of l = 0: < 1e-6 relative)

    def rhs(x, d):
        z = kap * x
        on = z > zmin
        zz = np.where(on, z, 1.0)
        jh = zz * spherical_jn(ls, zz)
        nh = zz * spherical_yn(ls, zz)
        U = sign * 2 * np.exp(-s * x) / x
        with np.errstate(invalid='ignore', over='ignore'):
            r = np.where(on, -(U / kap) * (jh * np.cos(d) - nh * np.sin(d)) ** 2, 0.0)
        return np.nan_to_num(r, nan=0.0, posinf=0.0, neginf=0.0)

    sol = solve_ivp(rhs, (x0, xmax), np.zeros(len(ls)), method='RK45', rtol=1e-7, atol=1e-10)
    d = sol.y[:, -1]
    return float(4 * np.pi / kap ** 2 * np.sum((ls[:-1] + 1) * np.sin(d[:-1] - d[1:]) ** 2))


_PW = {}


def pw_ratio_table(sign):
    """Table of sigma_exact / sigma_Born on log grids of kap = k a and s = ks a (cached on disk)."""
    if sign in _PW:
        return _PW[sign]
    path = os.path.join(os.path.expanduser(os.environ.get('DMT_WORK', '~/work')), 'pcc_fp', f'pw_ratio_{"rep" if sign > 0 else "att"}.npz')
    kg, sg = np.logspace(np.log10(0.02), np.log10(12), 34), np.logspace(np.log10(0.01), np.log10(12), 30)
    if os.path.exists(path):
        z = np.load(path); R = z['R']
    else:
        R = np.array([[sigma_pw(k, s, sign) / sigma_born(k, s) for s in sg] for k in kg])
        os.makedirs(os.path.dirname(path), exist_ok=True)
        np.savez(path, kg=kg, sg=sg, R=R)
    f = RegularGridInterpolator((np.log(kg), np.log(sg)), np.log(R), bounds_error=False, fill_value=None)
    _PW[sign] = lambda kap, s: np.exp(f(np.column_stack([np.log(np.clip(kap, kg[0], kg[-1])),
                                                         np.log(np.clip(s, sg[0], sg[-1]))])))
    return _PW[sign]


# ------------------------------------------------------------------------------------------------ electron gas
def electron_gas(N, T):
    """Free-electron density (cm^-3), reduced Fermi level and screening wavevector ks (1/A) from cce_models' FD/Mott statistics."""
    eta, Nc = cm.fermi_eta(np.atleast_1d(np.asarray(N, float)), T)
    F12 = cm.fermi_eta.__F12__
    n = Nc * F12(eta)
    de = 1e-3
    dndmu = Nc * (F12(eta + de) - F12(eta - de)) / (2 * de) / (KB * T) * 1e-24       # 1/(A^3 eV)
    ks = np.sqrt(4 * np.pi * E2 / EPS * dndmu)
    return n, eta, ks


# ------------------------------------------------------------------------------------------------ scattering rates
def lindhard_L(eta, T, qmax=1.0, nq=400):
    """Static finite-T Lindhard screening of the 6-valley electron gas, as L(q) = chi(q, T)/chi(0, T), so that the screened
    Coulomb is 4 pi e^2 / (eps (q^2 + ks^2 L(q))) with ks^2 = 4 pi e^2/eps dn/dmu. Isotropic mass M_E per valley, 2 x 6 copies.
    chi(q, mu, T) = int dmu' chi0(q, mu', T=0) / (4 kT cosh^2((mu - mu')/2kT)) (Maldague), chi0 = D(mu') F(q / 2 k_F(mu')),
    F(x) = 1/2 + (1 - x^2)/(4x) ln|(1 + x)/(1 - x)|. Returns a function of q (1/A)."""
    kT = KB * T
    mu = eta * kT
    lo = max(mu - 40 * kT, 0.0)
    m_ = np.linspace(lo, max(mu, 0) + 40 * kT, 1200)[1:]
    w = 1 / (4 * kT * np.cosh(np.clip((mu - m_) / (2 * kT), -300, 300)) ** 2)
    kf = np.sqrt(2 * M_E * m_ / HB2M0)
    D = 2 * NV * M_E * kf / (2 * np.pi ** 2 * HB2M0)
    q = np.linspace(1e-6, qmax, nq)
    x = q[:, None] / (2 * kf[None, :])
    with np.errstate(divide='ignore', invalid='ignore'):
        F = 0.5 + (1 - x ** 2) / (4 * x) * np.log(np.abs((1 + x) / (1 - x)))
    F = np.where(np.abs(x - 1) < 1e-9, 0.5, F)
    chi = np.trapezoid(D[None, :] * F * w[None, :], m_, axis=1)
    L = chi / chi[0]
    return lambda qq: np.interp(qq, q, L, right=L[-1])


def rate_ionized(E, mb, other, NI, ks, band, L=None):
    """Born rate with hole overlap factors x (exact/Born) for repulsive donors. E (eV, array), mb: this band's DOS mass,
    other: the other j=3/2 band's mass (None for SO: scalar intraband). NI in 1/A^3, ks in 1/A. Returns 1/s."""
    k = np.sqrt(2 * mb * E / HB2M0)
    ct = np.linspace(-1, 1, 201)
    Lq = (lambda q2: 1.0) if L is None else (lambda q2: L(np.sqrt(q2)))
    V = lambda q2: 4 * np.pi * E2 / EPS / (q2 + ks ** 2 * Lq(q2))                     # eV A^3

    def term(m2, G):
        kp = np.sqrt(2 * m2 * E / HB2M0)
        q2 = k[:, None] ** 2 + kp[:, None] ** 2 - 2 * k[:, None] * kp[:, None] * ct
        g1 = m2 * kp / (2 * np.pi ** 2 * HB2M0)                                        # states / (eV A^3), one state
        ang = np.trapezoid(V(q2) ** 2 * G(ct) * (1 - (kp[:, None] / k[:, None]) * ct), ct, axis=1) / 2
        return 2 * np.pi / HBAR * NI * g1 * ang

    if other is None:
        born = term(mb, lambda c: np.ones_like(c))
    else:
        born = term(mb, lambda c: (1 + 3 * c ** 2) / 4) + term(other, lambda c: 3 * (1 - c ** 2) / 4)
    a = EPS * HB2M0 / (mb * E2)                                                           # A
    return born * pw_ratio_table(+1)(k * a, np.full_like(k, ks * a))


def rate_eh(mb, eta, T, ks):
    """Slow-hole friction in the 6-valley electron gas (energy independent). Returns 1/s."""
    kT = KB * T
    mu = M_E * mb / (M_E + mb)
    a = EPS * HB2M0 / (mu * E2)
    eps_max = max(eta * kT, 0) + 25 * kT
    p = np.linspace(1e-5, np.sqrt(2 * M_E * eps_max / HB2M0), 600)
    e = HB2M0 * p ** 2 / (2 * M_E)
    x = np.clip(e / kT - eta, -700, 700)
    mdf = np.exp(x) / (1 + np.exp(x)) ** 2 / kT                                          # -df/de, 1/eV
    krel = (mu / M_E) * p
    sig = sigma_born(krel * a, ks * a * np.ones_like(p)) * a ** 2 * pw_ratio_table(-1)(krel * a, ks * a * np.ones_like(p))
    ve = HB2M0 * p / (M_E * HBAR)
    integrand = p ** 2 / (2 * np.pi ** 2) * mdf * HB2M0 * p * krel * ve * sig           # hbar^2 p k_rel -> HB2M0 p k_rel (eV, x m0)
    return 2 * NV / (3 * mb) * np.trapezoid(integrand, p)


def rate_eh_E(E, mh, eta, T, ks, xs='coulomb', pauli=True, nP=48, nA=24, nU=40, nF=16, L=None):
    """Energy-resolved momentum-relaxation rate (1/s) of a hole of energy E (eV, array) and mass mh in the electron gas.

    Full two-body kinematics: the hole moves at V = sqrt(2E/mh), each electron (Fermi-Dirac, eta, isotropic mass M_E per
    valley, 2 spins x 6 valleys) collides with relative velocity g = V - v_e, scatters in the CM frame by (chi, phi) with the
    screened-Coulomb Born cross section times the exact/Born transport ratio (attractive partial waves, reduced mass), and the
    final electron state is Pauli-blocked by (1 - f). Rate = (hole momentum lost per unit time along V) / (mh V).
    This is the standard transport rate 1/tau(k) = sum W f (1 - f') (1 - k'.k/k^2) for inelastic two-body collisions.
    xs='maxwell' replaces the cross section by an isotropic one with g sigma_tr = 1 A^3/s (test: nu = n mu / mh exactly)."""
    E = np.atleast_1d(np.asarray(E, float))
    kT = KB * T
    M = M_E + mh
    mu = M_E * mh / M
    a = EPS * HB2M0 / (mu * E2)
    eps_max = max(eta * kT, 0) + 32 * kT
    pmax = np.sqrt(2 * M_E * eps_max / HB2M0)
    xp, wp = np.polynomial.legendre.leggauss(nP)
    p, wp = 0.5 * pmax * (xp + 1), 0.5 * pmax * wp
    ca, wa = np.polynomial.legendre.leggauss(nA)
    xu, wu = np.polynomial.legendre.leggauss(nU)
    lu = 0.5 * (np.log(2.0) - np.log(1e-9)) * (xu + 1) + np.log(1e-9)
    u, wu = np.exp(lu), 0.5 * (np.log(2.0) - np.log(1e-9)) * wu * np.exp(lu)      # du = u dlog u
    ph = (np.arange(nF) + 0.5) * 2 * np.pi / nF
    wph = 2 * np.pi / nF
    cchi, schi = 1 - u, np.sqrt(np.clip(u * (2 - u), 0, None))
    vfac = HB2M0 / HBAR                                                    # v = vfac k / m  (A/s)
    def occ(e):
        return 0.5 * (1 - np.tanh(0.5 * (e / kT - eta)))
    ve = vfac * p / M_E                                                   # (nP,)
    sa = np.sqrt(1 - ca ** 2)
    vex, vez = ve[:, None] * sa[None, :], ve[:, None] * ca[None, :]       # (nP, nA)
    w_e = (2 * NV / (4 * np.pi ** 2)) * (p ** 2 * wp * occ(HB2M0 * p ** 2 / (2 * M_E)))[:, None] * wa[None, :]
    out = np.zeros(len(E))
    for i, Ei in enumerate(E):
        V = vfac * np.sqrt(2 * mh * Ei / HB2M0) / mh
        gx, gz = -vex, V - vez
        g = np.sqrt(gx ** 2 + gz ** 2)
        g = np.maximum(g, 1e-12 * max(V, 1.0))
        hx, hz = gx / g, gz / g                                           # g-hat in the xz plane; e1 = (hz, 0, -hx), e2 = y
        krel = mu * HBAR * g / HB2M0                                      # (nP, nA)
        if xs == 'maxwell':
            dsig = (1.0 / g / (4 * np.pi))[..., None] * np.ones_like(u)   # isotropic, g sigma_tr = 1
        else:
            R = pw_ratio_table(-1)(krel.ravel() * a, np.full(krel.size, ks * a)).reshape(krel.shape)
            q2 = 2 * krel[..., None] ** 2 * u
            scr = ks ** 2 if L is None else ks ** 2 * L(np.sqrt(q2))
            dsig = 4.0 / a ** 2 / (q2 + scr) ** 2 * R[..., None]
        # g' = g (cchi g_hat + schi cos(phi) e1 + schi sin(phi) y);  (g - g')_z = g (u hz + schi cos(phi) hx)
        gzp = g[..., None, None] * (cchi[:, None] * hz[..., None, None] - schi[:, None] * np.cos(ph)[None, :] * hx[..., None, None])
        dz = gz[..., None, None] - gzp                                    # (nP, nA, nU, nF)
        if pauli:
            gxp = g[..., None, None] * (cchi[:, None] * hx[..., None, None] + schi[:, None] * np.cos(ph)[None, :] * hz[..., None, None])
            gyp = g[..., None, None] * (schi[:, None] * np.sin(ph)[None, :])
            vcx, vcz = M_E * vex / M, (mh * V + M_E * vez) / M
            vx = vcx[..., None, None] - (mh / M) * gxp
            vy = -(mh / M) * gyp
            vz = vcz[..., None, None] - (mh / M) * gzp
            ep = 0.5 * M_E * HBAR ** 2 * (vx ** 2 + vy ** 2 + vz ** 2) / HB2M0
            block = 1 - occ(ep)
        else:
            block = 1.0
        integ = (w_e * g)[..., None, None] * dsig[..., None] * block * mu * dz / (mh * V) * wu[:, None] * wph
        out[i] = integ.sum()
    return out


M_C = 3 / (1 / ML + 2 / MT)            # electron conductivity mass (plasma frequency)


def rate_plasmon(E, mh, n_cm3, ks, T):
    """Momentum-relaxation rate (1/s) of a hole of energy E (eV, array) by emission and absorption of plasmons of the electron
    gas: plasmon-pole coupling |M|^2 = 2 pi e^2 hbar w_p / (eps q^2 V) (the full screening of the background-screened Coulomb
    interaction, as in Pines' treatment), (hbar w_p)^2 = 4 pi n e^2 hbar^2 / (eps m_c), Bose occupation at T, and only q < ks
    (beyond it the plasmon dissolves into the particle-hole continuum: Landau damping; ks = Debye or Thomas-Fermi wavevector).
    Momentum weight (1 - k'.k/k^2). Static screening of the e-h collisions (rate_eh_E) covers the continuum part."""
    E = np.atleast_1d(np.asarray(E, float))
    kT = KB * T
    hw = np.sqrt(4 * np.pi * n_cm3 * 1e-24 * E2 * HB2M0 / (EPS * M_C))
    Nb = 1 / np.expm1(hw / kT)
    k = np.sqrt(2 * mh * E / HB2M0)
    out = np.zeros_like(E)
    for sgn, occ in ((+1, Nb + 1), (-1, Nb)):                       # emission, absorption
        Ef = E - sgn * hw
        ok = Ef > 0
        kf = np.sqrt(2 * mh * np.where(ok, Ef, 0) / HB2M0)
        # angular integral, closed form: int_{c1}^{1} (1 - (kf/k) c) / (k^2 + kf^2 - 2 k kf c) dc over q < ks
        qmin2, qmax2 = (k - kf) ** 2, np.minimum(ks ** 2, (k + kf) ** 2)
        allowed = ok & (qmin2 < qmax2) & (k > 0) & (kf > 0)
        B = np.where(allowed, 2 * k * kf, 1.0)
        c1 = np.where(allowed, (k ** 2 + kf ** 2 - qmax2) / B, 1.0)
        alpha = (k ** 2 - kf ** 2) / (2 * np.maximum(k, 1e-12) ** 2)
        Ic = np.where(allowed, alpha / B * np.log(np.maximum(qmax2, 1e-300) / np.maximum(qmin2, 1e-300))
                      + (1 - c1) / (2 * np.maximum(k, 1e-12) ** 2), 0.0)
        out += np.where(allowed, (2 * np.pi / HBAR) * (2 * np.pi * E2 * hw / EPS) * occ * (mh * kf / (4 * np.pi ** 2 * HB2M0)) * Ic, 0.0)
    return out


def rate_plasmon_mb(mh, n_cm3, ks, T):
    """Plasmon momentum-relaxation rate (1/s) of a drifting Boltzmann hole population (displaced Maxwellian, linearized):
    nu = <E Gamma_m(E)> / <E>. The per-energy Gamma_m of rate_plasmon can be negative (absorbing a forward plasmon speeds a
    hole up along its motion: a relaxation time is not defined for this strongly inelastic process); the momentum balance of
    the whole population is positive by detailed balance (checked). Used as an energy-independent rate."""
    kT = KB * T
    hw = np.sqrt(4 * np.pi * n_cm3 * 1e-24 * E2 * HB2M0 / (EPS * M_C))
    E = np.linspace(1e-5 * kT, hw + 40 * kT, 8001)       # past hw, so every absorption has its emission partner on the grid
    w = E * np.sqrt(E) * np.exp(-E / kT)
    nu = np.trapezoid(w * rate_plasmon(E, mh, n_cm3, ks, T), E) / np.trapezoid(w, E)
    assert nu >= -1e-6 * abs(np.trapezoid(w * np.abs(rate_plasmon(E, mh, n_cm3, ks, T)), E) / np.trapezoid(w, E)) - 1e-30, nu
    return max(float(nu), 0.0)


A_D = E2 / EPS / (2 * E_D)                       # hydrogenic radius of the P donor from its binding energy (13.7 A)
XC_D0 = 2.0                                      # polarization cutoff / atomic radius: fixed by positron-hydrogen (below)
_D0 = {}


def sigma_d0(kap, d, xc_over_d=XC_D0):
    """Momentum-transfer cross section / a_h^2 of a hole (Bohr radius a_h) on a neutral hydrogenic donor of radius d a_h.
    The hole is distinguishable from the donor electron (no exchange): adiabatic potential = static field of the atom
    (repulsive core + attractive 1s cloud) + its polarization, -alpha/(2 r^4) with alpha = 4.5 a_d^3, cut off as
    1 - exp(-(r/r_c)^6), r_c = 2.0 a_d. With d = 1 this is positron-hydrogen: it gives the scattering length -2.104 a0 (exact
    -2.10, Bhatia et al.) and static-only +0.58 a0 (textbook); s-wave phases at k = 0.1-0.7 within 0.02 rad of the exact ones."""
    xc = xc_over_d * d
    lmax = int(min(120, 8 + 4 * kap * max(d, 1) + 6 * kap * d))
    ls = np.arange(lmax + 2)
    xmax = max(80 * max(d, 1), 40 / kap)
    zmin = np.maximum.reduce([np.full(len(ls), 1e-4), 0.05 * ls, ls - 5 * (ls + 0.5) ** (1 / 3)])

    def rhs(x, dl):
        z = kap * x
        on = z > zmin
        zz = np.where(on, z, 1.0)
        jh = zz * spherical_jn(ls, zz)
        nh = zz * spherical_yn(ls, zz)
        U = 2 * (1 / x + 1 / d) * np.exp(-2 * x / d) - 4.5 * d ** 3 / x ** 4 * (1 - np.exp(-(x / xc) ** 6))
        with np.errstate(invalid='ignore', over='ignore'):
            r = np.where(on, -(U / kap) * (jh * np.cos(dl) - nh * np.sin(dl)) ** 2, 0.0)
        return np.nan_to_num(r, nan=0.0, posinf=0.0, neginf=0.0)

    sol = solve_ivp(rhs, (1e-5, xmax), np.zeros(len(ls)), method='RK45', rtol=1e-8, atol=1e-11)
    dl = sol.y[:, -1]
    return float(4 * np.pi / kap ** 2 * np.sum((ls[:-1] + 1) * np.sin(dl[:-1] - dl[1:]) ** 2))


def d0_table(d):
    key = round(float(d), 3)
    if key in _D0:
        return _D0[key]
    path = os.path.join(os.path.expanduser(os.environ.get('DMT_WORK', '~/work')), 'pcc_fp', f'd0_sigma_{key:.3f}.npz')
    kg = np.geomspace(0.01, 8.0, 44)
    if os.path.exists(path):
        sg = np.load(path)['s']
    else:
        sg = np.array([sigma_d0(k, key) for k in kg])
        os.makedirs(os.path.dirname(path), exist_ok=True)
        np.savez(path, kg=kg, s=sg)
    _D0[key] = (kg, sg)
    return _D0[key]


def rate_d0(E, mb, N0):
    """Energy-resolved rate (1/s) of a hole of band mass mb on N0 (1/A^3) neutral donors, from sigma_d0."""
    a_h = EPS * HB2M0 / (mb * E2)
    kg, sg = d0_table(A_D / a_h)
    k = np.sqrt(2 * mb * np.asarray(E, float) / HB2M0)
    sig = np.exp(np.interp(np.log(np.clip(k * a_h, kg[0], kg[-1])), np.log(kg), np.log(np.maximum(sg, 1e-300)))) * a_h ** 2
    return N0 * HB2M0 * k / (mb * HBAR) * sig


def rate_neutral(N0, mb):
    a_d = E2 / EPS / (2 * E_D)
    return 20 * N0 * a_d * HB2M0 / (mb * HBAR)                                           # 20 N0 a hbar / m


# ------------------------------------------------------------------------------------------------ mobility
def mu_phonon_placeholder(T):
    return 470.0 * (T / 300.0) ** -2.2


def load_phonon(path):
    if not path:
        return mu_phonon_placeholder, 'PLACEHOLDER: measured lattice mobility of pure Si, 470 (T/300)^-2.2 (not first principles)'
    d = json.load(open(path))
    o = np.argsort(d['T_K'])
    lT, lm = np.log(np.asarray(d['T_K'], float)[o]), np.log(np.asarray(d['mu_cm2_Vs'], float)[o])
    sl = (lm[1] - lm[0]) / (lT[1] - lT[0]), (lm[-1] - lm[-2]) / (lT[-1] - lT[-2])

    def mu(T):
        x = np.log(T)
        if x < lT[0]:
            return float(np.exp(lm[0] + sl[0] * (x - lT[0])))
        if x > lT[-1]:
            return float(np.exp(lm[-1] + sl[1] * (x - lT[-1])))
        return float(np.exp(np.interp(x, lT, lm)))
    src = f"user first-principles phonon-limited mobility ({os.path.basename(path)}: {d.get('source', '')})"
    if len(lT) >= 2:
        src += f'; power law T^{sl[1]:.2f} beyond {np.exp(lT[-1]):.0f} K and T^{sl[0]:.2f} below {np.exp(lT[0]):.0f} K (EXTRAPOLATED)'
    return mu, src


PHONON_INFO = {}
PHONON_RATES = None          # set by --phonon-rates: {T (float): {'HH'|'LH'|'SO': (E_eV, rate_1/s)}} from the user's EPW tables


def load_phonon_rates(path):
    """Energy-resolved total phonon rates 1/tau(E) per band (0 HH, 1 LH, 2 SO) from the user's MC tables
    (hole_phonon_rates_*.json, EPW imaginary self-energy). Only the SHAPE is used: the scale is set by mu_L(T)."""
    d = json.load(open(path))
    E = np.asarray(d['E_meV'], float) * 1e-3
    out = {}
    for T, t in d['temps'].items():
        bands = {}
        for b, name in enumerate(('HH', 'LH', 'SO')):
            r = np.asarray(t['rate_per_band'][b], float); nd = np.asarray(t['dos_per_band'][b], float)
            ok = np.isfinite(r) & (r > 0) & (nd > 0)
            bands[name] = (E[ok], r[ok])
        out[float(T)] = bands
    return out


def phonon_shape(T, name, E):
    """(rate shape at E, label). Tabulated per-band rate at T if a table exists within 1 K, else (E/kT)^1/2."""
    if PHONON_RATES:
        for Tt, bands in PHONON_RATES.items():
            if abs(Tt - T) < 1.0:
                e, r = bands[name]
                return np.exp(np.interp(E, e, np.log(r))), 'table'     # constant continuation outside the table
    return np.sqrt(E / (KB * T)), 'sqrtE'


def mobility(Nlist, T, mu_L, stats=None, parts=False, neutral=True, variants=False):
    """Minority-hole mobility (cm^2/Vs) for donor densities Nlist (cm^-3) at T. neutral: NEUTRAL_MODEL or off.
    variants=True also returns the mobility with each neutral-donor model ('d0', 'erginsoy', 'none') in r['mu_neutral']."""
    kT = KB * T
    st = stats or band_stats(T)
    W = sum(o['w'].sum() for o in st.values())
    # phonon rate r_ph = c * shape_b(E), c set so that phonons alone give mu_L: mu_L = 1e-16/kT <v^2/3 / (c shape)>
    shp = {name: phonon_shape(T, name, np.maximum(o['E'], 1e-9 * kT)) for name, o in st.items()}
    acc = sum((o['w'] / shp[name][0] * o['v2'] / 3).sum() for name, o in st.items()) / W
    c_ph = 1e-16 * acc / (kT * mu_L(T))
    PHONON_INFO[float(T)] = dict(shape=shp['HH'][1], scale=float(c_ph),
                                 mu_unscaled=float(1e-16 / kT * acc) if shp['HH'][1] == 'table' else None)
    n, eta, ks = electron_gas(Nlist, T)
    Ns = np.atleast_1d(np.asarray(Nlist, float))
    res = []
    for i, N in enumerate(Ns):
        NI = n[i] * 1e-24; N0 = max(N - n[i], 0.0) * 1e-24
        num = 0.0; prt = dict(ionized=0.0, eh=0.0, neutral=0.0, phonon=0.0)
        numv = dict(d0=0.0, erginsoy=0.0, none=0.0)
        Lq = lindhard_L(eta[i], T) if SCREEN == 'lindhard' else None
        for name, o in st.items():
            m = o['mdos']; other = st['LH']['mdos'] if name == 'HH' else (st['HH']['mdos'] if name == 'LH' else None)
            E = np.maximum(o['E'], 1e-6 * kT)
            Eg = np.logspace(np.log10(1e-3 * kT), np.log10(40 * kT), 60)
            r_ion = np.interp(np.log(E), np.log(Eg), np.log(rate_ionized(Eg, m, other, NI, ks[i], name, L=Lq)))
            r_ion = np.exp(r_ion)
            if EH_MODEL == 'slow':
                r_eh = rate_eh(m, eta[i], T, ks[i])
            else:
                Eh = np.logspace(np.log10(1e-2 * kT), np.log10(40 * kT), 18)
                r_eh = np.exp(np.interp(np.log(E), np.log(Eh), np.log(rate_eh_E(Eh, m, eta[i], T, ks[i], L=Lq))))
            rn_all = dict(d0=rate_d0(E, m, N0) if N0 > 0 else 0.0, erginsoy=rate_neutral(N0, m), none=0.0)
            r_n = rn_all[NEUTRAL_MODEL] if neutral else 0.0
            r_ph = c_ph * shp[name][0]
            r_pl = rate_plasmon_mb(m, n[i], ks[i], T) if PLASMONS else 0.0
            r_eh = r_eh + r_pl
            tau = 1 / (r_ion + r_eh + r_n + r_ph)
            num += (o['w'] * tau * o['v2'] / 3).sum()
            if variants:
                for kk, rv in rn_all.items():
                    numv[kk] += (o['w'] / (r_ion + r_eh + rv + r_ph) * o['v2'] / 3).sum()
            for key, r in (('ionized', r_ion), ('eh', r_eh), ('neutral', r_n), ('phonon', r_ph)):
                rb = np.broadcast_to(np.asarray(r, float), E.shape)
                if np.all(rb > 0):
                    prt[key] += (o['w'] * o['v2'] / 3 / rb).sum()
        mu = 1e-16 / kT * num / W
        if parts:
            res.append(dict(N=float(N), n=float(n[i]), ks=float(ks[i]), mu=float(mu),
                            mu_only={k: (float(1e-16 / kT * v / W) if v > 0 else None) for k, v in prt.items()}))
            if variants:
                res[-1]['mu_neutral'] = {k: float(1e-16 / kT * v / W) for k, v in numv.items()}
                res[-1]['mu_no_neutral'] = res[-1]['mu_neutral']['none']
        else:
            res.append(float(mu))
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--phonon', default='', help='json {"T_K": [...], "mu_cm2_Vs": [...]} with the phonon-limited hole mobility')
    ap.add_argument('--phonon-rates', default=os.path.join(HERE, 'hole_phonon_rates_gwsqp_k20_f1.json'), help="json of energy-resolved phonon rates per band (hole_phonon_rates_*.json); "
                    "shape only, scale from --phonon. Default: tau ~ E^-1/2")
    ap.add_argument('--tag', default='', help='suffix of the output names (variants), e.g. _placeholder')
    a = ap.parse_args()
    mu_L, src = load_phonon(a.phonon)
    global PHONON_RATES
    if a.phonon_rates:
        PHONON_RATES = load_phonon_rates(a.phonon_rates)
        src += (f'; energy shape of the phonon rate from {os.path.basename(a.phonon_rates)} at '
                + '/'.join(f'{t:.0f}' for t in sorted(PHONON_RATES)) + ' K (elsewhere tau ~ E^-1/2)')
    else:
        src += '; phonon rate shape tau ~ E^-1/2 (assumed)'
    Ns = np.logspace(15, 20.6, 24)
    out = dict(phonon_source=src, gamma=GAMMA, dso_eV=DSO, m_e_valley=M_E, eps=EPS, T={})
    for T in tuple(float(x) for x in os.environ.get('HM_TS', '300,135').split(',')):   # HM_TS: optional temperature list
        st = band_stats(T)
        tab = mobility(Ns, T, mu_L, st, parts=True, variants=True)
        out['T'][f'{T:.0f}'] = dict(mu_L=mu_L(T), phonon_rate=PHONON_INFO.get(T), bands={k: dict(frac=v['frac'], mdos=v['mdos']) for k, v in st.items()},
                                    table=tab, arora_majority_same_N=[float(cm.mobility_p(N, T)) for N in Ns])
        print(f'T = {T:.0f} K: phonon rate {PHONON_INFO.get(T)}')
        print(f'T = {T:.0f} K: mu_L {mu_L(T):.0f}; bands ' + ', '.join(f"{k} {v['frac']:.3f} m {v['mdos']:.3f}" for k, v in st.items()))
        for r, ar in zip(tab, out['T'][f'{T:.0f}']['arora_majority_same_N']):
            print(f"  N {r['N']:.2e} n {r['n']:.2e}: mu_min {r['mu']:7.1f}   (Arora majority {ar:6.1f}, ratio {r['mu'] / ar:4.2f})")
    out.update(screening=SCREEN, eh_model=EH_MODEL, N=Ns.tolist())
    os.makedirs(RES, exist_ok=True)
    json.dump(out, open(os.path.join(RES, f'hole_mobility_fp{a.tag}.json'), 'w'), indent=1)
    if a.tag:
        return
    plot(out)


def plot(out):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(1, 2, figsize=(10.5, 4.0), sharey=False)
    Ns = np.array(out['N'])
    for ax, T in zip(axs, ('300', '135')):
        d = out['T'][T]
        mu = np.array([r['mu'] for r in d['table']])
        mnn = np.array([r['mu_no_neutral'] for r in d['table']])
        merg = np.array([r['mu_neutral']['erginsoy'] for r in d['table']])
        ar = np.array(d['arora_majority_same_N'])
        ax.loglog(Ns, mu, color='#1f5fa8', lw=2, label='minority holes, this calculation')
        if T == '135':
            ax.loglog(Ns, mnn, '--', color='#1f5fa8', lw=1.2, label='same, neutral-donor scattering off')
            ax.loglog(Ns, merg, ':', color='#1f5fa8', lw=1.4, label="same, Erginsoy's electron formula for neutral donors")
        ax.loglog(Ns, ar, color='0.45', lw=1.2, label='majority holes (Arora fit, empirical)')
        if T == '300':
            ax.fill_between(Ns, 1.8 * ar, 2.2 * ar, where=Ns > 3e18, color='#b2452c', alpha=0.15, lw=0,
                            label='measured minority ~2x majority (del Alamo & Swanson)')
        ax.set_xlabel('donor density N (cm$^{-3}$)'); ax.set_ylabel('hole mobility (cm$^2$/Vs)')
        ax.set_title(f'{T} K  (phonon part: ' + ('placeholder' if 'PLACEHOLDER' in out['phonon_source'] else 'user first-principles') + ')',
                     fontsize=9)
        ax.set_xlim(1e15, 4e20)
        ax.legend(fontsize=7.5, loc='lower left')
        ax.grid(True, which='major', color='0.9', lw=0.6)
    fig.suptitle('Minority-hole mobility in n-type Si from DFT hole bands, partial-wave Coulomb scattering, two-body e-h collisions',
                 fontsize=9.5)
    fig.tight_layout()
    os.makedirs(FIG, exist_ok=True)
    fig.savefig(os.path.join(FIG, 'hole_mobility_fp.png'), dpi=150)


if __name__ == '__main__':
    main()
