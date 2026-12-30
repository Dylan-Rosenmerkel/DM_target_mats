"""External validation by recast: rebuild published Si Skipper-CCD limits from each paper's own exposure, counts and conventions with
this package's rate code, and compare with the published curves (CCDarkSens data/previous_limits, digitized or collaboration data).

Inputs taken from the papers (numbers quoted in audit/VALIDATION.md, with page/table references):
  SENSEI@MINOS 2020, Barak et al., PRL 125 (2020) 171802, arXiv:2004.11378, Table I: 90% CL efficiency-corrected rate limits
    R_1e < 525.2, R_2e < 4.449, R_3e < 0.255, R_4e < 0.253 per g-day; step ionization 1 + floor((E - 1.2 eV)/3.8 eV), no Fano;
    rho = 0.3 GeV/cm^3, v0 = 230, vE = 240, vesc = 600 km/s.
  DAMIC-M 2025, PRL 135 (2025) 071002, arXiv:2503.14617, Table 1 (data set D2, 1.257 kg-day): pattern counts / backgrounds;
    pattern efficiencies (2,3,4,5) e- ~ (38, 65, 79, 86)%; charge yield Ramanathan & Kurinsky 2020 (p100K); halo of Baxter et al. 2021
    (rho 0.3, v0 238, vE 250.2, vesc 544); limits from a toy-MC profile likelihood (we use per-bin classical Poisson, best bin).

Default: all charge bins combined in a toy-MC one-sided profile likelihood (both collaborations' method, nuisance-free here);
--single-bin gives the best single-bin classical Poisson limit (brackets the combined one from above). Agreement within a factor ~1.5 at m >= 2 MeV is the pass criterion (DM-e) because the
published curves use QEdark/QCDark crystal form factors and ours uses the screened ELF (Hochberg et al. 2021, Knapen et al. 2021
report ELF / QEdark differences up to a factor ~2-3 at low mass). Writes audit/validation_recasts.json.
Run: python research/ldm_models/audit/validation_recasts.py"""
import json, os, sys
import numpy as np
from scipy.optimize import brentq
from scipy.stats import poisson

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))
from ldm import core, absorption as AB, migdal_phonon as MP   # noqa: E402

PREV = os.path.join(core.CCDARKSENS_ROOT, 'data', 'previous_limits')
GDAY = 1.0 / (1000 * 365.25)          # g-day in kg-yr
resp = core.default_response()          # QCDark2 (the CCDarkSens Si response)

SENSEI_HALO = dict(v0_kms=230., vE_kms=240., vesc_kms=600.)
SENSEI_RUL = {1: 525.2, 2: 4.449, 3: 0.255, 4: 0.253}         # per g-day, efficiency corrected (Table I)
SENSEI_EXPO = {1: 1.38, 2: 2.09, 3: 9.03, 4: 9.10}            # g-day, efficiency corrected (Table I)
SENSEI_OBS = {1: 758, 2: 5, 3: 0, 4: 0}                       # 1e: 1311.7 minus the 2-sigma low spurious charge (554), as in the text
COMBINED = '--single-bin' not in sys.argv
DAMICM_HALO = dict(v0_kms=238., vE_kms=250.2, vesc_kms=544.)
DAMICM_EXPO = 1.257 / 365.25                                  # kg-yr
DAMICM_EFF = {2: 0.38, 3: 0.65, 4: 0.79}
# Table 1 (D2): observed candidates and total expected background per charge (patterns summed: 3e = {21}+{111}; 4e = {31}+{22}+{211})
DAMICM_OBS = {2: (144, 141.4 + 0.039), 3: (0, 0.111 + 0.039 + 0.042 + 0.016), 4: (1, 0.019 + 0.052 + 2.5e-5 + 0.011 + 5.8e-5 + 0.035)}


def step_probs(E, eps=3.8, e0=1.2, nmax=20):
    """SENSEI 2020 step model: P(n|E) = 1 for n = 1 + floor((E - e0)/eps)."""
    n = np.where(E >= e0, 1 + np.floor((E - e0) / eps), 0).astype(int)
    P = np.zeros((len(E), nmax + 1))
    ok = (n >= 1) & (n <= nmax)
    P[np.arange(len(E))[ok], n[ok]] = 1.0
    return P


def rk_probs(E):
    """Ramanathan & Kurinsky 2020 100 K charge-yield table as shipped with CCDarkSens (data/p100K_table.csv): P(n|E), n = 1..20."""
    t = np.loadtxt(os.path.join(core.CCDARKSENS_ROOT, 'data', 'p100K_table.csv'), delimiter=',')
    P = np.zeros((len(E), 21))
    for n in range(1, 21):
        P[:, n] = np.interp(E, t[:, 0], t[:, n], left=0.0, right=t[-1, n])
    return P


def bin_rates(E, dRdE, P):
    """events/kg/yr in each charge bin n (index n), from dR/dE [events/kg/yr/eV]."""
    if len(E) < 2:
        return np.zeros(P.shape[1] if P is not None else 21)
    return np.trapezoid(dRdE[:, None] * P, E, axis=0)


def poisson_ul_bkg(n, b, cl=0.9):
    """Classical (CL_s+b) Poisson upper limit on the signal mean for n observed and known background b."""
    f = lambda s: poisson.cdf(n, s + b) - (1 - cl)
    return brentq(f, 0.0, 50 + 10 * n) if f(0.0) > 0 else 0.0


def combined_ul(sig, obs, bkg, cl=0.9, n_toys=4000, seed=1):
    """Classical (Neyman, CL_s+b) upper limit on a common scale mu for Poisson bins with expected mu*sig_k + b_k and observed n_k:
    one-sided profile-likelihood-ratio statistic (0 <= mu_hat <= mu), its distribution from toys (as both SENSEI 2020 and
    DAMIC-M 2025 do, following Cowan et al. 2011, no asymptotics). Returns mu_UL (sig in events per unit mu)."""
    sig, obs, bkg = (np.asarray(x, float) for x in (sig, obs, bkg))
    keep = sig > 0
    sig, obs, bkg = sig[keep], obs[keep], bkg[keep]
    rng = np.random.default_rng(seed)

    def nll(mu, n):
        lam = mu * sig + bkg + 1e-300
        return np.sum(lam - n * np.log(lam), axis=-1)

    def qstat(mu, n):
        """vectorised over toys: one-sided mu_hat on a fine grid in [0, mu]."""
        n = np.atleast_2d(n).astype(float)
        g = mu * np.r_[0.0, np.geomspace(1e-4, 1.0, 400)]
        lam = g[None, :, None] * sig[None, None, :] + bkg[None, None, :] + 1e-300
        nl = np.sum(lam - n[:, None, :] * np.log(lam), axis=2)          # (toys, grid)
        return 2 * (nl[:, -1] - nl.min(axis=1))

    def p_value(mu):
        q0 = qstat(mu, obs)[0]
        toys = rng.poisson(mu * sig + bkg, size=(n_toys, len(sig)))
        return np.mean(qstat(mu, toys) >= q0 - 1e-9)

    # bracket with the single-bin Poisson limits, then bisect in log mu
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


def load_prev(rel, mass_scale=1.0):
    p = os.path.join(PREV, rel)
    rows = []
    for line in open(p):
        line = line.strip().replace(',', ' ')
        if not line or line[0] in '#ma':
            continue
        try:
            rows.append([float(x) for x in line.split()[:2]])
        except ValueError:
            continue
    d = np.array(rows)
    d = d[np.argsort(d[:, 0])]
    return d[:, 0] * mass_scale, d[:, 1]


def interp_prev(curve, m):
    x, y = curve
    if m < x[0] or m > x[-1]:
        return None
    return float(np.exp(np.interp(np.log(m), np.log(x), np.log(y))))


# ------------------------------------------------------------------------------------------------- SENSEI@MINOS 2020: DM-e
def sensei_sigma(m_MeV, m_med):
    E, R = core.spectrum(resp, m_MeV * 1e6, halo=SENSEI_HALO, m_med_eV=m_med)
    r = bin_rates(E, R, step_probs(E)) * GDAY                    # events / g-day per sigma = 1 cm^2
    lim = {n: SENSEI_RUL[n] / r[n] for n in (1, 2, 3, 4) if r[n] > 0}
    nb = min(lim, key=lim.get)
    if COMBINED:
        # 1e and 2e carry un-modelled excesses (no background model in the paper's table): a joint b = 0 likelihood would let them
        # pull mu_hat up and weaken the 3e/4e exclusion, so combine only the zero-count 3e + 4e bins and keep 1e, 2e single-bin
        c34 = combined_ul([r[n] * SENSEI_EXPO[n] for n in (3, 4)], [0, 0], [0.0, 0.0]) if r[3] + r[4] > 0 else np.inf
        best = min([(lim.get(1, np.inf), 1), (lim.get(2, np.inf), 2), (c34, 34)])
        return best
    return lim[nb], nb


# ------------------------------------------------------------------------------------------------- SENSEI at SNOLAB (2023)
# arXiv:2312.13342v2 (PRL 134 (2025) 011804), Table 1, combined (hidden + commissioning) data: per-charge effective exposure
# [g-day], observed events and pileup background; 1e not used; QEDark rates, Ramanathan-Kurinsky-type ionization model (their
# Ref. [89]) and halo of their Ref. [88] (taken here as Baxter et al. 2021); toy-MC likelihood ratio with known background.
SNOLAB_EXPO = {2: 46.61, 3: 57.71, 4: 63.03, 5: 65.56, 6: 67.31, 7: 68.53, 8: 69.52, 9: 70.30, 10: 70.89}
SNOLAB_OBS = {2: (55, 48.62), 3: (4, 0.07), **{k: (0, 0.0) for k in range(4, 11)}}


def sensei2023_sigma(m_MeV, m_med):
    E, R = core.spectrum(resp, m_MeV * 1e6, halo=DAMICM_HALO, m_med_eV=m_med)
    r = bin_rates(E, R, rk_probs(E)) * GDAY
    k = sorted(SNOLAB_EXPO)
    return combined_ul([r[n] * SNOLAB_EXPO[n] for n in k], [SNOLAB_OBS[n][0] for n in k], [SNOLAB_OBS[n][1] for n in k]), 0


# ------------------------------------------------------------------------------------------------- DAMIC-M 2025
def damicm_limit(rates_per_kgyr):
    """rates: events/kg/yr per charge bin for unit coupling -> classical limit on the coupling scale (linear in rate)."""
    if COMBINED:
        k = sorted(DAMICM_OBS)
        sig = [rates_per_kgyr[n] * DAMICM_EFF[n] * DAMICM_EXPO for n in k]
        return (combined_ul(sig, [DAMICM_OBS[n][0] for n in k], [DAMICM_OBS[n][1] for n in k]), 0) if max(sig) > 0 else None
    best = None
    for n, (obs, b) in DAMICM_OBS.items():
        s = rates_per_kgyr[n] * DAMICM_EFF[n] * DAMICM_EXPO
        if s > 0:
            v = poisson_ul_bkg(obs, b) / s
            if best is None or v < best[0]:
                best = (v, n)
    return best


def damicm_dme(m_MeV, m_med):
    E, R = core.spectrum(resp, m_MeV * 1e6, halo=DAMICM_HALO, m_med_eV=m_med)
    return damicm_limit(bin_rates(E, R, rk_probs(E)))


def damicm_hp(m_eV):
    # absorption deposits omega = m: P(n|E = m) times the total rate (kappa = 1)
    r = AB.rate_vector(m_eV, 1.0) * rk_probs(np.array([m_eV]))[0]
    v = damicm_limit(r)
    return (np.sqrt(v[0]), v[1]) if v else None


def damicm_migdal(m_MeV, gpaw):
    sf = MP.LatticeSF()
    rr = MP.darkelf_gpaw_response() if gpaw else resp
    E, R = MP.spectrum(rr, m_MeV * 1e6, 1.0, sf=sf, zion='darkelf' if gpaw else 'slater', halo=DAMICM_HALO)
    return damicm_limit(bin_rates(E, R, rk_probs(E)))


def compare(name, masses, fn, curve, unit):
    rows = []
    for m in masses:
        v = fn(m)
        if not v:
            continue
        ref = interp_prev(curve, m)
        rows.append(dict(m=m, ours=v[0], bin=int(v[1]), ref=ref, ratio=(v[0] / ref if ref else None)))
    print(f'\n{name}  [{unit}]')
    for r in rows:
        print(f"  m={r['m']:<8g} ours={r['ours']:.3e} (best bin {r['bin']}e)  published={r['ref'] or float('nan'):.3e}  "
              f"ours/published={r['ratio'] or float('nan'):.2f}")
    return rows


if __name__ == '__main__':
    out = {}
    mm = [1.0, 2.0, 5.0, 10.0, 30.0, 100.0, 1000.0]
    out['sensei2020_heavy'] = compare('SENSEI@MINOS 2020, DM-e heavy mediator (sigma_e)', mm, lambda m: sensei_sigma(m, np.inf),
                                      load_prev('heavy_mediator/SENSEI.csv'), 'cm^2')
    out['sensei2020_light'] = compare('SENSEI@MINOS 2020, DM-e light mediator (sigma_e)', mm, lambda m: sensei_sigma(m, 0.0),
                                      load_prev('light_mediator/SENSEI.csv'), 'cm^2')
    out['sensei2023_heavy'] = compare('SENSEI at SNOLAB 2023, DM-e heavy (vs the CCDarkSens SENSEI curve)', mm,
                                      lambda m: sensei2023_sigma(m, np.inf), load_prev('heavy_mediator/SENSEI.csv'), 'cm^2')
    out['sensei2023_light'] = compare('SENSEI at SNOLAB 2023, DM-e light (vs the CCDarkSens SENSEI curve)', mm,
                                      lambda m: sensei2023_sigma(m, 0.0), load_prev('light_mediator/SENSEI.csv'), 'cm^2')
    out['damicm2025_heavy_vs_QEdark'] = compare('DAMIC-M 2025, DM-e heavy (published QEdark curve)', mm, lambda m: damicm_dme(m, np.inf),
                                                load_prev('heavy_mediator/DAMIC-M_2025_QEDark_DMe_heavymediator.txt'), 'cm^2')
    out['damicm2025_light_vs_QEdark'] = compare('DAMIC-M 2025, DM-e ultralight (published QEdark curve)', mm, lambda m: damicm_dme(m, 0.0),
                                                load_prev('light_mediator/DAMIC-M_2025_QEDark_DMe_ulightmediator.txt'), 'cm^2')
    out['damicm2025_hp'] = compare('DAMIC-M 2025, hidden-photon absorption (kappa)', [3.0, 5.0, 8.0, 12.0, 16.0, 20.0], damicm_hp,
                                   load_prev('dark_photon/DAMIC-M_2025_DAMICmodel_HP.txt'), 'kappa')
    mig = load_prev('Migdal_heavy/DAMIC-M_2025_DMn-Migdal_heavymediator.txt')
    out['damicm2025_migdal_gpaw'] = compare('DAMIC-M 2025, Migdal heavy (sigma_n), DarkELF GPAW ELF as DAMIC-M', [2.0, 5.0, 10.0, 20.0, 30.0],
                                            lambda m: damicm_migdal(m, True), mig, 'cm^2')
    out['damicm2025_migdal_ours'] = compare('DAMIC-M 2025, Migdal heavy (sigma_n), our ELF', [2.0, 5.0, 10.0, 20.0, 30.0],
                                            lambda m: damicm_migdal(m, False), mig, 'cm^2')
    json.dump(out, open(os.path.join(HERE, 'validation_recasts%s.json' % ('' if COMBINED else '_singlebin')), 'w'), indent=1)
