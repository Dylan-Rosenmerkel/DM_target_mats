"""Dynamic screening of the Auger Coulomb factors (e-h pair and the three-body e-e-h coalescence), plasmon-pole estimate.

The default g3 (coulomb_3body.py) uses STATIC (Lindhard) screening: the electron gas is assumed to rearrange instantly while the
pair moves. It cannot follow faster than its plasma frequency. In the plasmon-pole approximation (one collective mode,
1/eps(q, w) = 1 + w_pl^2 / (w^2 - w_q^2),  w_q^2 = w_pl^2 (1 + q^2/kappa^2) + (hbar q^2 / 2 m_e)^2, which reproduces the static
Thomas-Fermi/Debye limit and the f-sum rule), exchanging one retarded plasmon while the pair's relative energy changes by
E_q = hbar^2 q^2 / 2 m_r gives the standard effective (Shindo / Zimmermann) two-particle interaction
        W_eff(q) = V(q) [1 - w_pl^2 / (w_q (w_q + E_q))]            (static plasmon pole: E_q -> 0, W = V [1 - w_pl^2 / w_q^2]).
Screening is lost where the pair's own energy change E_q is comparable with hbar w_q. m_r = reduced mass of the pair (e-h: mu;
e-e: m_e/2), so the e-e repulsion is less dynamically reduced than the e-h attraction.

Estimate: F = g(dynamic plasmon pole) / g(static plasmon pole), same everything else, for the e-h pair (exact Sommerfeld factor,
FD electrons, Boltzmann holes, as coulomb_lindhard.g_pair) and for the three-body g3 (PIMC at T_eff, as coulomb_3body.py, M = 128).
The corrected factor is g3(Lindhard, default) x F3: a correction factor, so the static model's own error largely cancels.
Units: Ry*, a* of the e-h pair (coulomb_enh.py). -> results/coulomb_dynamic.json
"""
import json, os, sys, time
import numpy as np
from scipy.special import expit
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import coulomb_enh as CE
import coulomb_lindhard as CL
import coulomb_3body as C3

HB2M0_EVCM2 = 7.619964e-16                       # hbar^2/m0, eV cm^2
E2_EVCM = 1.43996e-7                             # e^2, eV cm


def wpl_ry(n):
    return np.sqrt(4 * np.pi * n * E2_EVCM * HB2M0_EVCM2 / (CE.EPS * CE.ME)) / CE.RY


def s_ppa(n, T, rg, m_r, dynamic):
    """s(r) of the plasmon-pole screened potential for a pair of reduced mass m_r (units of m0)."""
    kap, _ = CE.kappa_ab(n, T); wp = wpl_ry(n)
    q = np.concatenate([np.linspace(1e-4, 2.0, 4000), np.linspace(2.0, 80.0, 8000)[1:]])
    wq = np.sqrt(wp ** 2 * (1 + q ** 2 / kap ** 2) + ((CE.MU / CE.ME) * q ** 2) ** 2)
    Eq = (CE.MU / m_r) * q ** 2 if dynamic else 0.0
    one_m = wp ** 2 / (wq * (wq + Eq))
    S = 1 - (2 / np.pi) * np.trapezoid(np.sin(np.outer(rg, q)) / q * one_m, q, axis=1)
    return np.clip(S, -1.0, 1.0)


def g_pair_s(n, T, rg, sg, kind):
    """as coulomb_lindhard.g_pair, with a given s(r)."""
    kap, eta = CE.kappa_ab(n, T); kT = CE.KB * T / CE.RY
    Ee = np.linspace(1e-4, max(eta, 0) * kT + 12 * kT, 50); we = np.sqrt(Ee) * expit(eta - Ee / kT)
    if kind == 'eh':
        Eh = np.linspace(1e-4, 10 * kT, 30); wh = np.sqrt(Eh) * np.exp(-Eh / kT)
        Erel = (CE.MU / CE.ME) * Ee[:, None] + (CE.MU / CE.MH) * Eh[None, :]; W = we[:, None] * wh[None, :]; mr, sgn = 1.0, 1.0
    else:
        Erel = 0.5 * (Ee[:, None] + Ee[None, :]); W = we[:, None] * we[None, :]; mr, sgn = (CE.ME / 2) / CE.MU, -1.0
    Eg = np.geomspace(Erel.min(), Erel.max(), 36)
    gg = np.array([CL.g_E_tab(x, rg, sg, mr, sgn) for x in Eg])
    G = np.exp(np.interp(np.log(Erel), np.log(Eg), np.log(np.maximum(gg, 1e-300))))
    return float((G * W).sum() / W.sum())


class Pot2:
    """pair potentials with separate s(r) for e-h (Z < 0) and e-e (Z > 0)."""
    def __init__(self, rg, s_eh, s_ee):
        self.rg, self.s_eh, self.s_ee = rg, s_eh, s_ee

    def V(self, r, lam2, Z):
        return C3.kelbg(r, lam2, Z) * np.interp(r, self.rg, self.s_eh if Z < 0 else self.s_ee)


if __name__ == '__main__':
    M = int(os.environ.get('M3', 128)); N = int(os.environ.get('N3', 100000))
    pts = [(135, 1e18), (135, 3e18), (135, 1e19), (135, 3e19), (135, 1e20), (135, 2e20), (300, 1e18), (300, 1e19), (300, 1e20)]
    if os.environ.get('QUICK') == '1':
        pts, N = [(135, 1e19)], 20000
    out = dict(model=__doc__.split('->')[0].strip(), rows=[])
    rg = np.linspace(0, 80, 8001)
    for T, n in pts:
        t0 = time.time(); row = dict(T=T, n=n, hbar_wpl_meV=1e3 * wpl_ry(n) * CE.RY)
        s = {}
        for dyn in (False, True):
            s[('eh', dyn)] = s_ppa(n, T, rg, CE.MU, dyn); s[('ee', dyn)] = s_ppa(n, T, rg, CE.ME / 2, dyn)
        s_lind = CL.s_of_r(n, T, rg)
        for lab, dyn in (('static_ppa', False), ('dynamic_ppa', True)):
            row[lab] = dict(g_eh=g_pair_s(n, T, rg, s[('eh', dyn)], 'eh'), g_ee=g_pair_s(n, T, rg, s[('ee', dyn)], 'ee'))
        row['lindhard'] = dict(g_eh=g_pair_s(n, T, rg, s_lind, 'eh'), g_ee=g_pair_s(n, T, rg, s_lind, 'ee'))
        b = CE.RY / (CE.KB * C3.T_eff(n, T))
        for lab, dyn in (('static_ppa', False), ('dynamic_ppa', True)):
            pot = Pot2(rg, s[('eh', dyn)], s[('ee', dyn)])
            g2 = C3.g_pimc(pot, b, M, N, three=False, seed=11); g3 = C3.g_pimc(pot, b, M, N, three=True, seed=12)
            row[lab].update(pimc_g_eh=g2, pimc_g3=g3)
        st, dy = row['static_ppa'], row['dynamic_ppa']
        row['F_eh'] = dy['g_eh'] / st['g_eh']
        row['F3'] = dy['pimc_g3'][0] / st['pimc_g3'][0]
        row['F3_err'] = row['F3'] * np.hypot(dy['pimc_g3'][1] / dy['pimc_g3'][0], st['pimc_g3'][1] / st['pimc_g3'][0])
        out['rows'].append(row)
        print(f"T={T} n={n:.0e} hbar w_pl {row['hbar_wpl_meV']:.0f} meV | g_eh Lindhard {row['lindhard']['g_eh']:.2f} static-PPA {st['g_eh']:.2f} "
              f"dynamic-PPA {dy['g_eh']:.2f} (F_eh {row['F_eh']:.3f}) | PIMC g3 static {st['pimc_g3'][0]:.2f} dynamic {dy['pimc_g3'][0]:.2f} "
              f"F3 {row['F3']:.3f}+-{row['F3_err']:.3f}  ({time.time() - t0:.0f} s)", flush=True)
        json.dump(out, open(os.path.join(HERE, '..', 'results', os.environ.get('OUTD', 'coulomb_dynamic.json')), 'w'), indent=1)
