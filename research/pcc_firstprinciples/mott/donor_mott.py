"""Phosphorus donors in Si across the Mott transition, calculated: binding energy E_d(N), localized fraction b(N), free electrons n(N).

Replaces the two empirical inputs of the collection model's electron statistics (cce_models.fermi_eta: E_d = 45.5 meV/(1 + (N/3e18)^2)
and Altermatt's localized fraction b = 1/(1 + (N/6e18)^2.3)) by one self-consistent calculation with no fitted parameter.

1. Bound state. Kohn-Luttinger envelope psi ~ exp(-sqrt((x^2 + y^2)/b^2 + z^2/a^2)) in one valley of masses (ml, mt), variational
   in (a, b), in the donor potential V(q) = -4 pi e^2 / (eps_b(q) q^2 + 4 pi e^2 chi_e(q)):
     eps_b(q): valence screening of Si from DFT (GPAW RPA with local fields, Lebedev angular average; bgn_rpa.eps_ratio, 'dft'),
               its fall towards large q is the part of the central-cell correction that screening explains;
     chi_e(q): static finite-T Lindhard response of the free electrons (6 valleys; hole_mobility.lindhard_L) at density n.
   E = <T> + <V>, <T> = (hbar^2/2m0)(1/3)(1/(ml a^2) + 2/(mt b^2)), <V> = int d^3q/(2 pi)^3 V(q) rho(q),
   rho(q) = [1 + (a^2 q_z^2 + b^2 q_perp^2)/4]^-2. E_d = -min E (0 when no bound state).
   NOT included: valley-orbit splitting of the 1s(A1) state (the intervalley part of the central cell). Its effect is the
   difference to the measured 45.59 meV and is reported as such; the variant --central anchored (VO_ANCHOR) keeps the calculated
   envelope and sets the bound level to the measured 45.59 meV (a benchmark-anchored bracket; a Gaussian central-cell potential
   of range R_CC = 1.18 A strong enough to give 45.59 meV collapses the envelope and is not used).
1b. How density lowers the ionization energy (MODE). 'continuum' (default): the many-body picture of the Mott effect
   (Zimmermann, Kremp; excitons in e-h plasmas): dynamic screening and Pauli blocking of the bound state nearly cancel, so the bound
   level stays put while the conduction-band edge moves down by Delta E_c(n) = mu_x + mu_c + mu_ei, the electron part of our RPA
   gap narrowing (bgn/run_bgn.py, results/bgn_rpa.json): E_d(n) = E_b - |Delta E_c(n)|. Static screening by free electrons is
   not appropriate here because their plasma energy (~20 meV at 1e18) is below the binding. 'static': the bound state in the
   statically screened potential (upper bound on the lowering; kept as a bracket).
2. Polarization of the neutral donors (Clausius-Mossotti, the Herzfeld route to the Mott transition): the long-wavelength
   background becomes eps_b (1 + 2x)/(1 - x), x = (4 pi/3) N0 alpha~, alpha~ = 4.5 a_eff^3 (hydrogenic polarizability volume
   of the computed envelope, a_eff = (a b^2)^(1/3)), applied for q below 1/a_eff. x -> 1 is the polarization catastrophe.
3. Localized fraction. Default 'es': Edwards-Sienko n_c^(1/3) a_eff = 0.26 with the calculated a_eff, spread by local-density
   (Poisson) fluctuations (localized_fraction). The first attempt, kept as LOC = 'hubbard' (Mott-Hubbard on random donor sites): a donor's electron is localized when its local bandwidth
   B_i = 2 sum_j t(R_ij) is smaller than the on-site repulsion U = E_d - E(D-) = (1 - 0.0555) E_d (hydrogenic H- ratio),
   with the 1s transfer integral t(R) = 2 E_d (1 + R/a_eff) exp(-R/a_eff) (Bhatt). b(N) = fraction of donors with B_i < U,
   from Poisson-distributed (random) donor positions. Benchmark: the measured Si:P metal-insulator transition 3.74e18 cm^-3.
4. Self-consistency at each (N, T): n = N [1 - b / (1 + exp(-eta - E_d/kT)/2)], eta from Fermi-Dirac (Nc of cce_models),
   E_d and b from 1-3 with that n and N0 = N - n, iterated.

Run: python mott/donor_mott.py [--central none|anchored] [--T 135] -> results/donor_mott[_anchored].json, figures/donor_mott.png
"""
from __future__ import annotations

import argparse
import json
import os
import sys

import numpy as np
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'bgn')); sys.path.insert(0, os.path.join(HERE, '..', 'transport'))
import bgn_rpa as B  # noqa: E402
import hole_mobility as hm  # noqa: E402

cm = hm.cm
KB = 8.617333e-5
HB2M0 = 7.619964                    # hbar^2/m0, eV A^2
EPS = 11.7
E2V = 14.39964                      # e^2/(4 pi eps0), eV A
ML, MT = hm.ML, hm.MT
ED_MEAS = 0.04559                   # P in Si, 1s(A1) (benchmark only)
NC_MOTT_MEAS = 3.74e18              # Si:P metal-insulator transition (benchmark only)
B.BG_MODEL = 'dft'

# q-space quadrature (q in 1/A, mu = cos theta to the valley axis)
_xq, _wq = np.polynomial.legendre.leggauss(160)
_xm, _wm = np.polynomial.legendre.leggauss(24)
MU = 0.5 * (_xm + 1); WMU = 0.5 * _wm


def qgrid(scale):
    """Gauss-Legendre in t on q = scale * t/(1 - t), t in (0, 1): resolves q ~ 1/size up to the short-range tail."""
    t = 0.5 * (_xq + 1); w = 0.5 * _wq
    q = scale * t / (1 - t)
    return q, w * scale / (1 - t) ** 2


class Screening:
    """Static screened Coulomb 4 pi e^2/(eps(q) q^2 + 4 pi e^2 chi_e(q)) for a free-electron density n and N0 neutral donors."""

    def __init__(self, n_cm3=0.0, T=135.0, N0_cm3=0.0, a_pol=None):
        self.ks2, self.L = 0.0, None
        if n_cm3 > 1e10:
            nv = n_cm3 * 1e-24 / 6
            eta = B.eta_of_density(nv, T)
            de = 1e-3
            dn = 6 * (B.Valley(eta + de, T).n - B.Valley(eta - de, T).n) / (2 * de * KB * T)   # 1/(A^3 eV)
            self.ks2 = 4 * np.pi * E2V / EPS * dn
            self.L = hm.lindhard_L(eta, T, qmax=3.0, nq=600)
        self.x = 0.0; self.a_pol = a_pol
        if N0_cm3 > 0 and a_pol:
            self.x = min(4 * np.pi / 3 * N0_cm3 * 1e-24 * 4.5 * a_pol ** 3, 0.999)

    def eps_b(self, q):
        e = EPS * B.eps_ratio(q)
        if self.x > 0:
            cmf = (1 + 2 * self.x) / (1 - self.x)
            e = e * (1 + (cmf - 1) / (1 + (q * self.a_pol) ** 2))
        return e

    def V(self, q):
        """Attractive donor potential in q space (eV A^3), negative."""
        scr = self.ks2 * EPS * (self.L(q) if self.L is not None else 1.0)
        return -4 * np.pi * E2V / (self.eps_b(q) * q ** 2 + scr)


R_CC = 1.18          # A: range of the anchored central-cell Gaussian (half the Si-Si bond)


def energy(ab, scr, contact=0.0):
    a, b = np.exp(ab)
    T = HB2M0 / 2 / 3 * (1 / (ML * a * a) + 2 / (MT * b * b))
    q, wq = qgrid(1.0 / min(a, b))
    Q, M = q[:, None], MU[None, :]
    rho = 1 / (1 + (a * a * Q ** 2 * M ** 2 + b * b * Q ** 2 * (1 - M ** 2)) / 4) ** 2
    Vq = scr.V(q)[:, None] - contact * np.exp(-(q * R_CC) ** 2 / 4)[:, None]     # + Gaussian central cell (anchored only)
    V = np.sum(wq[:, None] * WMU[None, :] * Q ** 2 * Vq * rho) * 2 / (2 * np.pi) ** 2     # int d^3q/(2pi)^3, mu in [0,1] x2
    return T + V


def bound_state(scr, contact=0.0, guess=(14.0, 24.0)):
    r = minimize(energy, np.log(guess), args=(scr, contact), method='Nelder-Mead', options=dict(xatol=1e-4, fatol=1e-7))
    a, b = np.exp(r.x)
    E = float(r.fun)
    return dict(Ed=max(-E, 0.0), a=float(a), b=float(b), a_eff=float((a * b * b) ** (1 / 3)), E=E, bound=E < 0)


LOC = 'es'          # 'es': Edwards-Sienko n_c^(1/3) a_eff = 0.26 + local-density fluctuations; 'hubbard': local bandwidth vs U
ES_CONST, K_NEIGH = 0.26, 6


def localized_fraction(N_cm3, Ed, a_eff, nsamp=4000, seed=1):
    """Localized fraction of the donors. 'es' (default): the Mott criterion n_c^(1/3) a* = 0.26 (Edwards & Sienko: universal across
    doped semiconductors, NOT fitted to Si:P; the one empirical constant here) with the calculated envelope radius a_eff; a donor is
    localized when its neighbourhood (the sphere holding K_NEIGH donors on average at n_c) holds fewer than K_NEIGH others:
    b = P(Poisson(K N/n_c) < K). 'hubbard': local bandwidth 2 sum t(R) < U (overcounts close pairs; kept for reference)."""
    if Ed <= 0:
        return 0.0
    if LOC == 'es':
        from scipy.stats import poisson
        n_c = (ES_CONST / (a_eff * 1e-8)) ** 3
        return float(poisson.cdf(K_NEIGH - 1, K_NEIGH * N_cm3 / n_c))
    return _hubbard_fraction(N_cm3, Ed, a_eff, nsamp, seed)


def _hubbard_fraction(N_cm3, Ed, a_eff, nsamp=4000, seed=1):
    """Fraction of donors whose local Hubbard bandwidth 2 sum_j t(R_ij) is below U, random (Poisson) donor positions."""
    if Ed <= 0:
        return 0.0
    rng = np.random.default_rng(seed)
    N = N_cm3 * 1e-24
    U = (1 - 0.0555) * Ed
    Rmax = a_eff * 25.0
    lam = N * 4 / 3 * np.pi * Rmax ** 3
    Bw = np.empty(nsamp)
    for i in range(nsamp):
        k = rng.poisson(lam)
        R = Rmax * rng.random(k) ** (1 / 3)
        Bw[i] = 2 * np.sum(2 * Ed * (1 + R / a_eff) * np.exp(-R / a_eff))
    return float(np.mean(Bw < U))


MODE = 'continuum'
_DEC = {}


def delta_Ec(n_cm3, T):
    """Conduction-band edge shift (eV, negative) at free-electron density n from the RPA gap narrowing table."""
    key = f'{T:.0f}'
    if key not in _DEC:
        d = json.load(open(os.path.join(HERE, '..', 'results', 'bgn_rpa.json')))['T'][key]
        ln = np.log([r['n_cm3'] for r in d]); de = np.array([r['mu_x'] + r['mu_c'] + r['mu_ei'] for r in d])
        o = np.argsort(ln); _DEC[key] = (ln[o], de[o])
    ln, de = _DEC[key]
    x = np.log(max(n_cm3, 1.0))
    if x < ln[0]:                                           # below the table: Debye-like sqrt(n) continuation
        return float(de[0] * np.exp(0.5 * (x - ln[0])))
    return float(np.interp(x, ln, de))


def solve(N_cm3, T, contact=0.0, iters=30):
    """Self-consistent (n, E_d, b, eta) at donor density N."""
    kT = KB * T
    Nc = 2.8e19 * (T / 300) ** 1.5
    F12 = None
    cm.fermi_eta(np.array([1e18]), T); F12 = cm.fermi_eta.__F12__
    n = 0.5 * N_cm3
    st = bound_state(Screening(0.0, T), contact)
    hist = []
    if VO_ANCHOR:                                            # valley-orbit: rigid shift of the level, envelope kept
        st['Ed'] = ED_MEAS
    iso = dict(st)
    b_iso = localized_fraction(N_cm3, iso['Ed'], iso['a_eff'])       # donor-donor (Hubbard) part: no free carriers in it
    for it in range(iters):
        N0 = max(N_cm3 - n, 0.0)
        if MODE == 'continuum':
            st = dict(iso); st['Ed'] = max(iso['Ed'] + delta_Ec(n, T), 0.0); st['bound'] = st['Ed'] > 0
            b = b_iso if st['bound'] else 0.0
        else:
            st = bound_state(Screening(n, T, N0, st['a_eff'] if st['bound'] else None), contact,
                             guess=(st['a'], st['b']) if st['bound'] else (14.0, 24.0))
            b = localized_fraction(N_cm3, st['Ed'], st['a_eff']) if st['bound'] else 0.0
        lo, hi = -60.0, 60.0
        for _ in range(80):
            m = 0.5 * (lo + hi)
            f = Nc * F12(m) - N_cm3 * (1 - b / (1 + np.exp(min(-m - st['Ed'] / kT, 700)) / 2))
            lo, hi = (m, hi) if f < 0 else (lo, m)
        eta = 0.5 * (lo + hi)
        n_new = float(Nc * F12(eta))
        hist.append(n_new)
        if abs(n_new - n) < 1e-4 * N_cm3:
            n = n_new
            break
        n = 0.5 * n + 0.5 * n_new                           # damped
    return dict(N=N_cm3, n=n, eta=float(eta), Ed=st['Ed'], b=b, dEc=delta_Ec(n, T), a=st['a'], b_env=st['b'], a_eff=st['a_eff'], iters=it + 1,
                x_pol=float(Screening(0.0, T, max(N_cm3 - n, 0), st['a_eff'] if st['bound'] else None).x))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--central', default='none', choices=('none', 'anchored'))
    ap.add_argument('--T', type=float, default=135.0)
    ap.add_argument('--mode', default='continuum', choices=('continuum', 'static'))
    a = ap.parse_args()
    global MODE
    MODE = a.mode
    iso = bound_state(Screening())
    iso_const = None
    B.BG_MODEL = 'const'; iso_const = bound_state(Screening()); B.BG_MODEL = 'dft'
    contact = 0.0
    global VO_ANCHOR
    if a.central == 'anchored':
        VO_ANCHOR = True
        iso = dict(iso); iso['Ed'] = ED_MEAS
    print(f"isolated donor: E_d {1e3 * iso['Ed']:.2f} meV (const eps: {1e3 * iso_const['Ed']:.2f}; measured 45.59), "
          f"a {iso['a']:.1f} A, b {iso['b']:.1f} A, a_eff {iso['a_eff']:.1f} A; central-cell strength {contact:.3f} eV A^3")
    Ns = np.logspace(16, 20, 33)
    rows = []
    for N in Ns:
        r = solve(N, a.T, contact)
        r['Ed_cce'] = float(0.0455 / (1 + (N / 3e18) ** 2)); r['b_cce'] = float(1 / (1 + (N / 6e18) ** 2.3))
        r['n_cce'] = float(cm.free_electrons_fd(np.array([N]), a.T)[0])
        rows.append(r)
        print(f"N {N:.2e}: n {r['n']:.3e} (cce {r['n_cce']:.3e})  E_d {1e3 * r['Ed']:6.2f} meV (cce {1e3 * r['Ed_cce']:5.2f})  "
              f"b {r['b']:.3f} (cce {r['b_cce']:.3f})  a_eff {r['a_eff']:.1f}  x_pol {r['x_pol']:.2f}  it {r['iters']}")
    bs = np.array([r['b'] for r in rows])
    i = np.argmax(bs < 0.5)
    n_half = float(np.exp(np.interp(0.5, bs[[i, i - 1]], np.log(Ns[[i, i - 1]])))) if 0 < i else None
    out = dict(note=__doc__.strip().split('\n')[0], loc=LOC, n_c_es=float((ES_CONST / (iso['a_eff'] * 1e-8)) ** 3), T=a.T, central=a.central, mode=a.mode, contact_eVA3=contact, masses=dict(ml=ML, mt=MT),
               isolated=dict(Ed=iso['Ed'], a=iso['a'], b=iso['b'], a_eff=iso['a_eff'], Ed_const_eps=iso_const['Ed']),
               benchmarks=dict(Ed=ED_MEAS, n_mott=NC_MOTT_MEAS), N_half_localized=n_half, rows=rows)
    tag = ('' if a.central == 'none' else '_anchored') + ('' if a.mode == 'continuum' else '_static')
    if a.T != 135.0:
        tag += f'_{a.T:.0f}K'
    json.dump(out, open(os.path.join(HERE, '..', 'results', f'donor_mott{tag}.json'), 'w'), indent=1)
    print(f"b = 1/2 at N = {n_half:.2e} (Altermatt 6e18; measured metal-insulator transition 3.74e18)" if n_half else 'b never 1/2')


if __name__ == '__main__':
    main()
