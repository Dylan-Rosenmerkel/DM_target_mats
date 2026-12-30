"""Coulomb enhancement of eeh Auger with q-dependent (static, finite-T RPA = Lindhard) screening instead of Thomas-Fermi.

Same physics as coulomb_enh.py (contact amplitude |psi(0)|^2 of the e-h pair, attractive; of the e-e pair, repulsive), but the
screened potential is V(r) = -/+ 2 s(r)/r Ry* (r in a*), s(r) = (2/pi) int_0^inf dq sin(q r) / (q eps(q)),
eps(q) = 1 + (4 pi e^2 / eps_b q^2) chi(q): 6 isotropic valleys (DOS mass 1.08 m0 -> 0.327 m0 per valley), static Lindhard
function per valley, finite T by Maldague's integral over the Fermi level. TF is the q -> 0 limit (chi -> dn/dmu), so TF
overscreens at q ~ 2 k_F; Lindhard leaves the short-range attraction / repulsion stronger.
Check: eps = 1 + kappa^2/q^2 gives s = exp(-kappa r) and reproduces coulomb_enh.py.
Spin: the e-e contact factor applies to the spatially symmetric (singlet-like) part; same-spin pairs are already antisymmetrised
in |M_d - M_x|^2. Here g_ee multiplies everything: a lower estimate of the eeh enhancement (stated). -> results/coulomb_enh_lindhard.json
"""
import json, os
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import expit
import coulomb_enh as CE
HERE = os.path.dirname(os.path.abspath(__file__))
MV = CE.MDOS / 6 ** (2 / 3)
HB2M0 = 3.80998                                   # hbar^2/(2 m0) in eV A^2


def chi_valley_T0(q, nv):
    """per-valley static Lindhard (both spins), q in 1/A, nv in A^-3 -> eV^-1 A^-3."""
    kF = (3 * np.pi ** 2 * nv) ** (1 / 3); NF = MV * kF / (2 * np.pi ** 2 * HB2M0) * 1.0   # N(E_F) = m kF/(pi^2 hbar^2), both spins
    y = np.clip(q / (2 * kF), 1e-9, None)
    F = 0.5 + (1 - y ** 2) / (4 * y) * np.log(np.abs((1 + y) / np.where(np.abs(1 - y) < 1e-12, 1e-12, 1 - y)))
    return NF * F


def chi_valley_T(q, n_cm3, T):
    """finite-T static Lindhard per valley by Maldague: chi_T(mu) = int dE chi_0(q; E_F=E) / (4 kT cosh^2((mu-E)/2kT))."""
    kT = CE.KB * T; eta = CE.eta_of(n_cm3, T); mu = eta * kT
    E = np.linspace(1e-5, max(mu, 0) + 30 * kT, 600)
    kF = np.sqrt(E / (HB2M0 / MV)); nv = kF ** 3 / (3 * np.pi ** 2)
    w = 1 / (4 * kT * np.cosh(np.clip((mu - E) / (2 * kT), -300, 300)) ** 2)
    ch = np.array([chi_valley_T0(q, x) for x in nv])                  # (E, q)
    return np.trapezoid(ch * w[:, None], E, axis=0)


def s_of_r(n_cm3, T, r_ab, tf=False):
    """screening function s(r) on r grid (units of a*)."""
    AB = CE.AB * 1e8                                                  # a* in A
    q = np.concatenate([np.linspace(1e-4, 2.0, 4000), np.linspace(2.0, 60.0, 6000)[1:]])   # q in 1/a*
    if tf:
        kap, _ = CE.kappa_ab(n_cm3, T); one_m = kap ** 2 / (q ** 2 + kap ** 2)
    else:
        chi = 6 * chi_valley_T(q / AB, n_cm3, T)                      # eV^-1 A^-3
        vq = 4 * np.pi * 14.3996 / CE.EPS / (q / AB) ** 2             # eV A^3 (e^2 = 14.3996 eV A)
        eps = 1 + vq * chi; one_m = 1 - 1 / eps
    # s(r) = 1 - (2/pi) int sin(qr)/q (1 - 1/eps) dq
    S = 1 - (2 / np.pi) * np.trapezoid(np.sin(np.outer(r_ab, q)) / q * one_m, q, axis=1)
    return np.clip(S, -1.0, 1.0)


def g_E_tab(E, rg, sg, mratio=1.0, sgn=1.0):
    """|psi(0)|^2 ratio for a pair of reduced mass mratio*mu at energy E (Ry*), V = -sgn 2 s(r)/r (Ry*)."""
    k = np.sqrt(mratio * E); rmax = rg[-1]
    sf = lambda r: np.interp(r, rg, sg)
    rhs = lambda r, y: [y[1], -mratio * (sgn * 2 * sf(r) / max(r, 1e-12) + E) * y[0]]
    s = solve_ivp(rhs, [1e-8, rmax], [1e-8, 1.0], rtol=1e-8, atol=1e-12, max_step=min(0.05, 0.3 / k))
    u, up = s.y[0, -1], s.y[1, -1]
    return float(1 / ((u ** 2 + (up / k) ** 2) * k ** 2))


def g_pair(n, T, kind, tf=False):
    kap, eta = CE.kappa_ab(n, T)
    rg = np.linspace(0, max(60.0, 40 / max(kap, 1e-3)), 3000); sg = s_of_r(n, T, rg, tf)
    kT = CE.KB * T / CE.RY
    Ee = np.linspace(1e-4, max(eta, 0) * kT + 12 * kT, 50); we = np.sqrt(Ee) * expit(eta - Ee / kT)
    if kind == 'eh':
        Eh = np.linspace(1e-4, 10 * kT, 30); wh = np.sqrt(Eh) * np.exp(-Eh / kT)
        Erel = (CE.MU / CE.ME) * Ee[:, None] + (CE.MU / CE.MH) * Eh[None, :]; W = we[:, None] * wh[None, :]; mr, sgn = 1.0, 1.0
    else:   # e-e: reduced mass m_e/2; relative energy (in Ry*) = (E1 + E2)/2 for equal masses
        Erel = 0.5 * (Ee[:, None] + Ee[None, :]); W = we[:, None] * we[None, :]; mr, sgn = (CE.ME / 2) / CE.MU, -1.0
    Eg = np.geomspace(Erel.min(), Erel.max(), 36)
    gg = np.array([g_E_tab(x / mr if False else x, rg, sg, mr, sgn) for x in Eg])
    G = np.exp(np.interp(np.log(Erel), np.log(Eg), np.log(np.maximum(gg, 1e-300))))
    return float((G * W).sum() / W.sum())


if __name__ == '__main__':
    print('check TF limit vs coulomb_enh.py at 135 K / 1e19:  g_eh TF-tab', round(g_pair(1e19, 135, 'eh', tf=True), 3),
          ' coulomb_enh', round(CE.g_thermal(1e19, 135)[0], 3), flush=True)
    rg = np.linspace(0, 10, 6); print('s(r) Lindhard vs TF at 135 K / 1e19:', np.round(s_of_r(1e19, 135, rg), 3), np.round(s_of_r(1e19, 135, rg, True), 3), flush=True)
    out = {'model': __doc__.split('->')[0].strip(), 'rows': []}
    for T in (100, 135, 185, 250, 300):
        for n in np.logspace(17, np.log10(3e20), 15):
            geh = g_pair(n, T, 'eh'); gee = g_pair(n, T, 'ee')
            out['rows'].append(dict(T=T, n=float(n), g=geh, g_ee=gee, g_eeh=geh * gee))
            print(f'T={T} n={n:.2e}: g_eh {geh:6.3f}  g_ee {gee:6.3f}  g_eeh {geh * gee:6.3f}', flush=True)
        json.dump(out, open(os.path.join(HERE, '..', 'results', 'coulomb_enh_lindhard.json'), 'w'), indent=1)
