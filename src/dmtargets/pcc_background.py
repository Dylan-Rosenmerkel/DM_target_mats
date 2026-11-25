"""Backside partial-charge-collection (PCC) background in n_e space (backgrounds research path 1; input to CCDarkSens patch 0005).

Physics. An ionizing deposit E at depth z creates n pairs (mean E/eps, Fano F). In the back ~w um of the CCD the collection is
partial: each carrier reaches the pixels with probability eta(z) (the user's Fe-55 analysis round 2, 45 V: linear ramp, w = 3.1 um,
plus an unobservable dead layer). A keV-scale deposit there is read out as k << n electrons, so it feeds the few-electron bins that the DM
search uses. The collected charge is binomially thinned,
    P(k | E, z) = sum_n P(n | E) Bin(k; n, eta(z)),
and the rate into bin k is
    B(k) = exposure * sum_sources int dE int dz  R_s(E) rho_s(z) P(k | E, z).
Sources:
  bulk    : radiogenic deposits uniform in depth, rho(z) = 1/d, flat in E (rate in events / (kg year keV)) between E_lo and E_hi;
  surface : deposits at the back surface with depth density rho(z') = exp(-z'/lam)/lam, z' = d - z (e.g. 210Pb beta / conversion
            electrons, plate-out), rate per kg-year (the CCD's mass normalises a per-area activity), flat in E between E_lo and E_hi.
Only deposits above the signal-energy range (E_lo, default 50 eV, where the yield table ends) are included: lower deposits are already
in CCDarkSens' own flat background, and their PCC correction is O(w/d) ~ 1e-2.

Analytic check (bulk, linear ramp, no dead layer, n >> k): eta is uniform on [0, 1] over a fraction w/d of the mass, so
P(k | E) ~ (w/d) / n(E) for 1 <= k << n, and
    B(k) ~ R * eps * (w/d) * ln(E_hi/E_lo)   per unit exposure, independent of k   (used in the tests).
"""
from __future__ import annotations

import numpy as np
from scipy.stats import binom, norm

from .transport import pcc_efficiency


def k_distribution(E_eV, eta, eps_eV=3.75, fano=0.119, kmax=30):
    """P(k | E, eta) for k = 0..kmax: n ~ Normal(E/eps, F E/eps) (discretised), then Bin(k; n, eta). Vectorised over eta."""
    mu = E_eV / eps_eV
    sd = max(np.sqrt(fano * mu), 0.5)
    n = np.arange(max(0, int(mu - 6 * sd)), int(mu + 6 * sd) + 2)
    pn = norm.pdf(n, mu, sd); pn /= pn.sum()
    k = np.arange(kmax + 1)
    eta = np.atleast_1d(eta)
    out = np.zeros((len(eta), kmax + 1))
    for i, e in enumerate(eta):
        out[i] = (pn[:, None] * binom.pmf(k[None, :], n[:, None], e)).sum(0)
    return out


def pcc_ne_spectrum(sources, thickness_um=669.0, w_um=3.1, dead_um=0.0, eps_eV=3.75, fano=0.119, kmax=30, nE=200):
    """Expected counts per kg-year in n_e bins k = 0..kmax from deposits in the PCC region (eta < 1), for a LINEAR ramp.
    Exact over depth: with z' = dead + eta*w the depth integral becomes an integral over eta, and for n created pairs
        int_0^1 Bin(k; n, eta) f(eta) d eta = E_{eta ~ Beta(k+1, n-k+1)}[f(eta)] / (n + 1)        (k <= n),
    with f the mass (or probability) per unit eta: bulk f = w/d (constant -> exactly (w/d)/(n+1) per bin); surface source with depth
    density exp(-z'/lam)/lam, f = (w/lam) exp(-(dead + eta w)/lam) -> E_Beta[exp(-a eta)] = 1F1(k+1; n+2; -a), a = w/lam.
    sources: list of {'kind': 'bulk', 'rate_per_kg_year_keV', 'E_lo_eV', 'E_hi_eV'} or
             {'kind': 'surface', 'rate_per_kg_year', 'lambda_um', 'E_lo_eV', 'E_hi_eV'} (flat in E; rate is the total over E).
    The dead layer (eta = 0) only feeds k = 0. Returns dict(k, total, per_source)."""
    from scipy.special import hyp1f1
    k = np.arange(kmax + 1)
    total = np.zeros(kmax + 1); per = []
    for s in sources:
        E = np.geomspace(s['E_lo_eV'], s['E_hi_eV'], nE + 1)
        Ec, dE = np.sqrt(E[1:] * E[:-1]), np.diff(E)
        rE = (s['rate_per_kg_year_keV'] * dE / 1000.0 if s['kind'] == 'bulk'
              else s['rate_per_kg_year'] * dE / (s['E_hi_eV'] - s['E_lo_eV']))
        B = np.zeros(kmax + 1)
        for e, r in zip(Ec, rE):
            mu = e / eps_eV; sd = max(np.sqrt(fano * mu), 0.5)
            n = np.arange(max(0, int(mu - 6 * sd)), int(mu + 6 * sd) + 2)
            pn = norm.pdf(n, mu, sd); pn /= pn.sum()
            nn, kk = np.meshgrid(n, k, indexing='ij')
            ok = kk <= nn
            if s['kind'] == 'bulk':
                Ef = np.full(nn.shape, w_um / thickness_um)
            else:
                a = w_um / s['lambda_um']
                Ef = (w_um / s['lambda_um']) * np.exp(-dead_um / s['lambda_um']) * hyp1f1(kk + 1.0, nn + 2.0, -a)
            Pk = np.where(ok, Ef / (nn + 1.0), 0.0)
            B += r * (pn[:, None] * Pk).sum(0)
        per.append(B); total += B
    return dict(k=k, total=total, per_source=per)


def write_template(path, spec, kmin=1):
    """CSV 'n_e,counts_per_kg_year' for CCDarkSens backgrounds.ne_templates (patch 0005)."""
    with open(path, 'w') as f:
        f.write('# n_e,counts_per_kg_year  (backside partial-charge-collection feed, dmtargets.pcc_background)\n')
        for k, v in zip(spec['k'], spec['total']):
            if k >= kmin:
                f.write(f'{int(k)},{v:.6e}\n')
