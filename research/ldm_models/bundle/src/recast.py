"""Limits from the published DAMIC-M 2025 data (PRL 135 (2025) 071002, arXiv:2503.14617) for any signal spectrum.

Inputs from the paper (data set D2, 1.257 kg-day):
  Table 1: observed candidates and expected backgrounds per charge, patterns summed (3e = {21}+{111}; 4e = {31}+{22}+{211});
  pattern efficiencies for 2, 3, 4 e-: 38, 65, 79 %;
  charge yield: Ramanathan & Kurinsky 2020, 100 K (the p100K table that CCDarkSens ships);
  halo: rho 0.3 GeV/cm^3, v0 238, vE 250.2, vesc 544 km/s.
Statistic: one-sided profile-likelihood ratio over the 2-4 e- bins combined, its distribution from toys (as the paper does, following
Cowan et al. 2011), no background nuisance. With these inputs the code reproduces DAMIC-M's own published limits to 1.13-1.27 (Migdal)
and 0.82-1.33 (hidden-photon absorption); see the report, App. "Validation".

Use:  E, R = <model>.spectrum(...)                     # dR/dE per unit coupling, events/kg/yr/eV
      ul = damicm_limit(bin_rates(E, R, rk_probs(E)))   # 90 % CL limit on the coupling the spectrum is linear in
For a line at omega = m (absorption): damicm_limit(rate_total * rk_probs(np.array([m]))[0]).
"""
import os

import numpy as np
from scipy.optimize import brentq
from scipy.stats import poisson

HERE = os.path.dirname(os.path.abspath(__file__))
P100K = os.path.join(HERE, '..', 'data', 'p100K_table.csv')

DAMICM_HALO = dict(v0_kms=238., vE_kms=250.2, vesc_kms=544.)
DAMICM_EXPO = 1.257 / 365.25                                  # kg-yr
DAMICM_EFF = {2: 0.38, 3: 0.65, 4: 0.79}
DAMICM_OBS = {2: (144, 141.4 + 0.039), 3: (0, 0.111 + 0.039 + 0.042 + 0.016), 4: (1, 0.019 + 0.052 + 2.5e-5 + 0.011 + 5.8e-5 + 0.035)}


def rk_probs(E, table=None):
    """Ramanathan & Kurinsky 2020 100 K charge yield P(n|E), n = 1..20 (column n), interpolated linearly in E."""
    t = np.loadtxt(table or os.environ.get('LDM_P100K_TABLE', P100K), delimiter=',')
    E = np.atleast_1d(np.asarray(E, float))
    P = np.zeros((len(E), 21))
    for n in range(1, 21):
        P[:, n] = np.interp(E, t[:, 0], t[:, n], left=0.0, right=t[-1, n])
    return P


def bin_rates(E, dRdE, P):
    """events/kg/yr in each charge bin n (index n), from dR/dE [events/kg/yr/eV]."""
    if len(E) < 2:
        return np.zeros(P.shape[1])
    return np.trapezoid(dRdE[:, None] * P, E, axis=0)


def poisson_ul_bkg(n, b, cl=0.9):
    """Classical (CL_s+b) Poisson upper limit on the signal mean for n observed and known background b."""
    f = lambda s: poisson.cdf(n, s + b) - (1 - cl)
    return brentq(f, 0.0, 50 + 10 * n) if f(0.0) > 0 else 0.0


def combined_ul(sig, obs, bkg, cl=0.9, n_toys=4000, seed=1):
    """Neyman (CL_s+b) upper limit on a common scale mu for Poisson bins with expected mu*sig_k + b_k and observed n_k: one-sided
    profile-likelihood-ratio statistic (0 <= mu_hat <= mu), distribution from toys. Returns mu_UL."""
    sig, obs, bkg = (np.asarray(x, float) for x in (sig, obs, bkg))
    keep = sig > 0
    sig, obs, bkg = sig[keep], obs[keep], bkg[keep]
    rng = np.random.default_rng(seed)

    def qstat(mu, n):
        n = np.atleast_2d(n).astype(float)
        g = mu * np.r_[0.0, np.geomspace(1e-4, 1.0, 400)]
        lam = g[None, :, None] * sig[None, None, :] + bkg[None, None, :] + 1e-300
        nl = np.sum(lam - n[:, None, :] * np.log(lam), axis=2)
        return 2 * (nl[:, -1] - nl.min(axis=1))

    def p_value(mu):
        q0 = qstat(mu, obs)[0]
        toys = rng.poisson(mu * sig + bkg, size=(n_toys, len(sig)))
        return np.mean(qstat(mu, toys) >= q0 - 1e-9)

    single = [poisson_ul_bkg(int(n), b) / s for s, n, b in zip(sig, obs, bkg)]
    hi = min(single) * 1.05
    lo = hi / 20
    for _ in range(14):
        mid = np.sqrt(lo * hi)
        if p_value(mid) < 1 - cl:
            hi = mid
        else:
            lo = mid
    return np.sqrt(lo * hi)


def damicm_limit(rates_per_kgyr):
    """Charge-bin rates (events/kg/yr, index = n_e) at unit coupling -> 90 % CL limit on the coupling (rate linear in it), or None."""
    k = sorted(DAMICM_OBS)
    sig = [rates_per_kgyr[n] * DAMICM_EFF[n] * DAMICM_EXPO for n in k]
    if max(sig) <= 0:
        return None
    return float(combined_ul(sig, [DAMICM_OBS[n][0] for n in k], [DAMICM_OBS[n][1] for n in k]))


def limit_from_spectrum(E, R):
    """Convenience: 90 % CL DAMIC-M 2025 limit for a spectrum dR/dE (unit coupling), or None if it produces no 2-4 e- events."""
    if len(E) < 2 or not np.any(np.asarray(R) > 0):
        return None
    return damicm_limit(bin_rates(np.asarray(E), np.asarray(R), rk_probs(E)))


def load_curve(path):
    """Two-column published limit curve (mass, limit); comment/header lines skipped."""
    rows = []
    for line in open(path):
        line = line.strip().replace(',', ' ')
        if not line or line[0] in '#ma':
            continue
        try:
            rows.append([float(x) for x in line.split()[:2]])
        except ValueError:
            continue
    d = np.array(rows)
    d = d[np.argsort(d[:, 0])]
    return d[:, 0], d[:, 1]
