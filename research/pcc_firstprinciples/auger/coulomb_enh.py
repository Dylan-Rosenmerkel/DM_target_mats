"""Coulomb (electron-hole correlation) enhancement of eeh Auger vs temperature and electron density.

Auger needs the hole and the electrons at the same place: the rate scales with the e-h pair density at contact, |psi(0)|^2.
Their attraction raises it (Sommerfeld factor); free electrons screen the attraction (Yukawa potential, screening length from the
electron gas). Model (stated so it can be checked):
- relative e-h motion, reduced mass mu = 1/(1/m_e + 1/m_h), m_e = 0.26 (conductivity), m_h = 0.36 m0 (density-of-states-weighted
  hole mass, light + heavy); eps = 11.7 -> effective Bohr radius a* and Rydberg Ry* (= 15.4 meV, near the 14.7 meV exciton);
- V(r) = -e^2/(eps r) exp(-kappa r), kappa^2 = 4 pi e^2/eps dn/dmu (Fermi-Dirac electrons, 6 valleys, DOS mass 1.08 m0; holes
  are minority); continuum s-wave only (excitons are ionized at >1e17 by the screening = Mott transition);
- g(E) = |psi_E(0)|^2 / |psi_free(0)|^2 from the radial Schroedinger equation; thermal average over the relative energy with the
  hole thermal and the electron from the Fermi-Dirac distribution (E_rel = mu/m_e E_e + mu/m_h E_h).
- e-e repulsion (would reduce the eeh enhancement) is left out: an upper estimate.
Check: kappa = 0 reproduces the Sommerfeld factor 2 pi eta / (1 - exp(-2 pi eta)).
Compared with Altermatt et al., J. Appl. Phys. 82, 4938 (1997): g_eeh = 1 + (g_max - 1)(1 - tanh((n/3.3e17)^0.66)),
g_max = 235548 T^-1.5013 (empirical). -> results/coulomb_enh.json
"""
import json, os
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import expit
KB = 8.617333e-5; HERE = os.path.dirname(os.path.abspath(__file__))
ME, MH, EPS, MDOS = 0.26, 0.36, 11.7, 1.08
MU = 1 / (1 / ME + 1 / MH)
RY = 13.6057 * MU / EPS ** 2                     # eV
AB = 0.529177e-8 * EPS / MU                      # cm


def nc(T): return 2 * (MDOS * 9.109e-31 * 1.380649e-23 * T / (2 * np.pi * 1.0546e-34 ** 2)) ** 1.5 * 1e-6  # cm^-3 (MDOS includes the 6 valleys)


def fd_int(eta, j):
    s = np.linspace(0, np.sqrt(max(eta, 0) + 40), 4000)            # x = s^2 removes the x^-1/2 end point
    return np.trapezoid(2 * s ** (2 * j + 1) * expit(eta - s ** 2), s)


def eta_of(n, T):
    lo, hi = -40, 200
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if nc(T) * 2 / np.sqrt(np.pi) * fd_int(mid, 0.5) < n: lo = mid
        else: hi = mid
    return 0.5 * (lo + hi)


def kappa_ab(n, T):
    """screening wavenumber in units of 1/a*: kappa^2 = 4 pi e^2/eps * dn/dmu (Gaussian units -> via a*, Ry*)."""
    eta = eta_of(n, T); kT = KB * T
    dn_dmu = nc(T) * 2 / np.sqrt(np.pi) * fd_int(eta, -0.5) * 0.5 / kT     # cm^-3 / eV  (d/deta F_1/2 = 1/2 F_-1/2)
    # 4 pi e^2/eps in eV cm: e^2 = 1.43996e-7 eV cm
    k2 = 4 * np.pi * 1.43996e-7 / EPS * dn_dmu                              # cm^-2
    return np.sqrt(k2) * AB, eta


def g_E(E, kap, rmax=None, sgn=1.0):
    """|psi(0)|^2 ratio at relative energy E (Ry*), screened potential -sgn 2 exp(-kap r)/r (Ry*, r in a*); sgn=+1 attraction."""
    k = np.sqrt(E); rmax = rmax or max(60.0, 40 / max(kap, 1e-3), 30 / k)
    rhs = lambda r, y: [y[1], -(sgn * 2 * np.exp(-kap * r) / max(r, 1e-12) + E) * y[0]]
    s = solve_ivp(rhs, [1e-8, rmax], [1e-8, 1.0], rtol=1e-8, atol=1e-12, max_step=min(0.05, 0.3 / k))
    u, up = s.y[0, -1], s.y[1, -1]
    if kap < 1e-6:                               # Coulomb tail: amplitude from the WKB local wavenumber
        kl = np.sqrt(max(E + sgn * 2 / rmax, 1e-6)); A2 = u ** 2 + (up / kl) ** 2; return float(1 / (A2 * k * kl))
    A2 = u ** 2 + (up / k) ** 2
    return float(1 / (A2 * k ** 2))


def g_thermal(n, T):
    kap, eta = kappa_ab(n, T); kT = KB * T / RY
    Ee = np.linspace(1e-4, max(eta, 0) * kT * RY / RY + 12 * kT, 60)     # electron energy (Ry*), FD-weighted
    we = np.sqrt(Ee) * expit(eta - Ee / kT)
    Eh = np.linspace(1e-4, 10 * kT, 40); wh = np.sqrt(Eh) * np.exp(-Eh / kT)
    Erel = (MU / ME) * Ee[:, None] + (MU / MH) * Eh[None, :]
    Eg = np.geomspace(Erel.min(), Erel.max(), 50); gg = np.array([g_E(x, kap) for x in Eg])
    G = np.exp(np.interp(np.log(Erel), np.log(Eg), np.log(gg)))
    W = we[:, None] * wh[None, :]
    return float((G * W).sum() / W.sum()), float(kap), float(eta)


def g_ee_thermal(n, T):
    """Electron-electron repulsion at contact (reduces eeh Auger): repulsive screened Sommerfeld factor for the relative motion
    of two electrons (reduced mass m_e/2: in units of the e-h a*, Ry*: potential 2 (mu_ee/mu) exp(-kap r)/r after rescaling),
    both electrons Fermi-Dirac. Done in the e-e's own units: a_ee = a* mu/mu_ee, Ry_ee = Ry* mu_ee/mu."""
    kap, eta = kappa_ab(n, T); mee = ME / 2; s = mee / MU            # a_ee = a*/s, Ry_ee = Ry* s
    kap_ee = kap / s; kT = KB * T / (RY * s)
    E1 = np.linspace(1e-4, max(eta, 0) * KB * T / (RY * s) + 12 * kT, 50); w1 = np.sqrt(E1) * expit(eta - E1 / kT)
    Erel = 0.5 * (E1[:, None] + E1[None, :])                         # relative energy of two electrons (equal masses), average
    Eg = np.geomspace(Erel.min(), Erel.max(), 40); gg = np.array([g_E(x, kap_ee, sgn=-1.0) for x in Eg])
    G = np.exp(np.interp(np.log(Erel), np.log(Eg), np.log(np.maximum(gg, 1e-300))))
    W = w1[:, None] * w1[None, :]
    return float((G * W).sum() / W.sum())


def altermatt(n, T):
    gmax = 235548 * T ** -1.5013
    return 1 + (gmax - 1) * (1 - np.tanh((n / 3.3e17) ** 0.66))


if __name__ == '__main__':
    # check: unscreened Sommerfeld
    for E in (0.1, 1.0, 4.0):
        x = 2 * np.pi / np.sqrt(E); print(f'check E={E} Ry*: g={g_E(E, 0.0, rmax=400):.3f}  Sommerfeld={x / (1 - np.exp(-x)):.3f}')
    print(f'Ry* = {RY*1e3:.1f} meV, a* = {AB*1e8:.1f} A')
    for E in (0.5, 2.0):
        x = 2 * np.pi / np.sqrt(E); print(f'check repulsive E={E}: g={g_E(E, 0.0, rmax=400, sgn=-1.0):.4f}  Sommerfeld={x / (np.exp(x) - 1):.4f}')
    fine = os.environ.get('CE_FINE')
    NS = np.logspace(17, np.log10(3e20), 15) if fine else (1e16, 1e17, 1e18, 1e19, 3e19, 1e20, 2e20)
    out = {'model': __doc__.split('->')[0].strip(), 'rows': []}
    for T in (100, 135, 185, 250, 300):
        for n in NS:
            g, kap, eta = g_thermal(n, T)
            gee = g_ee_thermal(n, T) if fine else None
            out['rows'].append(dict(T=T, n=float(n), g=g, g_ee=gee, g_eeh=(g * gee if gee else None), kappa_a=kap, eta=eta,
                                    altermatt=float(altermatt(n, T))))
            print(f'T={T} n={n:.2e}: kappa a*={kap:6.2f} eta_F={eta:6.2f}  g_eh={g:6.3f}  g_ee={gee if gee else float("nan"):6.3f}  Altermatt {altermatt(n, T):7.3f}', flush=True)
        json.dump(out, open(os.path.join(HERE, '..', 'results', 'coulomb_enh_fine.json' if fine else 'coulomb_enh.json'), 'w'), indent=1)
