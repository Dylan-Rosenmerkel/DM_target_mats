"""Luminous / de-excitation iDM with eV splittings: limits from DAMIC-M 2025 and SENSEI@SNOLAB 2023 data and a 1 kg-yr CCDarkSens
projection (pattern_lowdc, p100K). Physics and approximations: ldm/luminous.py (module docstring).

Signal: chi1 up-scatters (dark photon; coherent screened-atom + electron excitations) in the CCD surroundings / rock / Earth, chi2
decays chi2 -> chi1 gamma, the photon (omega = delta) is absorbed in the CCD bulk: a line at delta. Limits are on sigma_e-bar
(repository convention, heavy dark photon) for a given lifetime tau, plus the self-consistent magnetic-iDM case (limit on mu).

Because the line shape does not depend on m_chi, each data set gives one rate limit R_UL(delta) [events/kg/yr in the line], and
sigma_UL(m) = R_UL / R_line(m, sigma_e = 1).
Output: gaps/luminous/results/luminous.json (+ CCDarkSens work files in $DMT_WORK/ldm/gaps/luminous)
Run:    python -I research/ldm_models/gaps/luminous/run_luminous.py [--no-ccd]   (after source scripts/env.sh; -I needs PYTHONPATH
        unused, so the script sets its own paths)
"""
import json
import os
import sys
import time

import numpy as np
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, 'audit'))
NO_CCD = '--no-ccd' in sys.argv
sys.argv = sys.argv[:1]
from ldm import core, luminous as LU, ccdarksens as C   # noqa: E402
import validation_recasts as V   # noqa: E402
import sensei_models as S   # noqa: E402

HALO = V.DAMICM_HALO
DELTAS = [6.0, 10.0, 14.0, 20.0, 30.0]                       # eV: 2e ... 8e lines
MASSES = np.geomspace(1.0, 1000.0, 25)                         # MeV
TAU_REF = 1.0                                                  # s (L = 300 km: inside the plateau, see geometry scan)
MU_EWPT = 3.2e-6                                               # mu_B, electroweak precision (Chu, Pradler & Semmelrock 2019)
MU_LEP = 1.3e-5                                                # mu_B, LEP mono-photon (same paper)
OUT = os.path.join(HERE, 'results')
WORK = os.path.join(core.dmt_expand(os.environ.get('DMT_WORK', '~/work')), 'ldm', 'gaps', 'luminous')


def unit_line(delta):
    return LU.line_spectrum(delta, 1.0)


def R_UL_damicm(delta):
    r = V.rk_probs(np.array([delta]))[0]                       # unit line rate (1 event/kg/yr) per charge bin
    v = V.damicm_limit(r)
    return float(v[0]) if v else None


def R_UL_sensei(delta):
    return S.snolab(*unit_line(delta))


def sigma_thermal(m_eV):
    """Thermal pseudo-Dirac target y ~ 1e-10 (m/100 MeV)^2 (Baryakhtar et al. 2006.13918), alpha_D = 0.5, m_A' = 3 m (same
    function as scripts/plot_models.sigma_thermal)."""
    mu = m_eV * core.ME / (m_eV + core.ME)
    y = 1e-10 * (m_eV / 1e8) ** 2
    return 16 * np.pi * core.ALPHA * mu ** 2 * y / m_eV ** 4 * core.HBARC_EV_CM ** 2


def production(m_eV, delta, resp, electrons=True):
    p = {mat: LU.atomic_rate_kg(m_eV, delta, mat, HALO) for mat in ('Si', 'SiO2', 'Fe')}
    pe = LU.electron_rate_kg(resp, m_eV, delta, HALO) if electrons else 0.0
    return p, pe


def line_from_p(p, pe, delta, tau):
    q = {k: v + (pe if k != 'Fe' else 0.0) for k, v in p.items()}
    D, g = LU.decay_density(q, tau)
    return D / (LU.RHO_SI * 1e3) * LU.f_absorbed(delta), g


def midm_limit(m_eV, delta, R_UL):
    """Self-consistent magnetic iDM: smallest mu [mu_B] whose line rate (dipole production, tau = pi/(mu^2 delta^3)) reaches R_UL."""
    p1 = {mat: LU.dipole_rate_kg(m_eV, delta, mat, LU.MU_B, HALO) for mat in ('Si', 'SiO2', 'Fe')}   # at mu = 1 mu_B
    if p1['Si'] <= 0:
        return None, None

    def rate(lmu):
        mu = 10 ** lmu
        q = {k: v * mu ** 2 for k, v in p1.items()}
        tau = LU.tau_dipole_s(mu * LU.MU_B, delta)
        return LU.decay_density(q, tau)[0] / (LU.RHO_SI * 1e3) * LU.f_absorbed(delta)
    try:
        l = brentq(lambda x: np.log(rate(x) / R_UL), -12, 0, xtol=1e-4)
    except ValueError:
        return None, None
    return 10 ** l, LU.tau_dipole_s(10 ** l * LU.MU_B, delta)


def ccd_projection(delta, rates_by_m):
    """1 kg-yr CCDarkSens projection (pattern_lowdc, ionization variant p100K) on sigma_e, plus the classical recalibration."""
    tag = f'Lum{delta:g}'
    wd = os.path.join(WORK, f'lum_d{delta:g}')
    gs = np.geomspace(1e-54, 1e-30, 24 * 6 + 1)
    ms = np.array([m for m in MASSES if rates_by_m[m] > 0])
    C.write_rate_grid(lambda m: LU.line_spectrum(delta, rates_by_m[min(rates_by_m, key=lambda x: abs(x - m))]), 'Si', tag, ms, gs,
                      os.path.join(wd, 'rates'), note=f'luminous iDM line delta={delta:g} eV, tau={TAU_REF:g} s, per sigma_e')
    out = C.scan(C.SI_CARD, f'luminous_d{delta:g}_p100K', tag, ms, gs, os.path.join(wd, 'rates'), os.path.join(wd, 'pattern_lowdc_p100K'),
                 analysis='pattern_lowdc', variant='p100K')
    ul = [u if u < 0.9 * gs[-1] else None for u in out['UL']]
    res = dict(mchi_MeV=out['mchi_MeV'], UL_asymptotic=ul)
    try:
        cl = C.classical_limits(out['root_file'])
        res['UL_classical'] = [u if (u and f in ('ok', 'poor_fit')) else None for u, f in zip(cl['UL'], cl['flag'])]
        res['flag'] = cl['flag']
    except Exception as e:   # noqa: BLE001
        res['classical_error'] = str(e)
    return res


def baryakhtar_check(resp):
    """Baryakhtar et al. Eq. (5.1)-(5.2): R ~ 60/(t yr) (f_inel/1e-5)(sigma_p/1e-37)(GeV/m)(100 s/tau), with
    Phi*/Phi ~ f_inel sigma_p/5e-34 cm^2. Compare at m = 1 GeV, delta = 6 eV (f_inel ~ 1), tau = 100 s."""
    m = 1e9
    sp = 1e-37
    mup = m * 938.272e6 / (m + 938.272e6)
    se = sp * (LU.reduced_mass(m, core.ME) / mup) ** 2
    p, pe = production(m, 6.0, resp, electrons=False)
    R, _ = line_from_p(p, 0.0, 6.0, 100.0)
    return dict(m_GeV=1, sigma_p=sp, sigma_e=se, ours_per_kg_yr=R * se, baryakhtar_per_kg_yr=60 * 1e5 / 1e3,
                note='Baryakhtar Eq. 5.2 with f_inel = 1 (delta = 6 eV << m v^2/2); their estimate is order-of-magnitude')


def main():
    os.makedirs(OUT, exist_ok=True)
    resp = core.default_response()
    t0 = time.time()
    res = dict(doc=__doc__.split('Output')[0].strip(), halo=HALO, tau_ref_s=TAU_REF, v_star_kms=300.0, depth_m=1700.0,
               masses_MeV=MASSES.tolist(), deltas_eV=DELTAS, per_delta={}, mu_bounds_muB=dict(EWPT=MU_EWPT, LEP=MU_LEP))
    # existing endothermic electron-recoil limits on the same sigma_e from the same DAMIC-M data (audit/idm_damicm2025.json)
    J = json.load(open(os.path.join(ROOT, 'audit', 'idm_damicm2025.json')))
    res['direct_endo_damicm2025'] = dict(masses_MeV=J['masses_MeV'], delta3=J['limits']['+3'], delta10=J['limits']['+10'])
    res['sigma_thermal'] = [sigma_thermal(m * 1e6) for m in MASSES]
    res['baryakhtar_check'] = baryakhtar_check(resp)
    print('Baryakhtar check', res['baryakhtar_check'], flush=True)
    for d in DELTAS:
        rd, rs = R_UL_damicm(d), R_UL_sensei(d)
        P = V.rk_probs(np.array([d]))[0]
        tau_ewpt = LU.tau_dipole_s(MU_EWPT * LU.MU_B, d)
        rows = dict(R_UL_damicm=rd, R_UL_sensei=rs, P_n={int(n): float(P[n]) for n in range(1, 21) if P[n] > 0.005},
                    f_abs=LU.f_absorbed(d), l_abs_nm=float(LU.absorption_length_m(d) * 1e9), tau_EWPT_s=tau_ewpt,
                    R_line=[], p_atomic_Si=[], p_electron_Si=[], geom=[], sigma_UL_damicm=[], sigma_UL_sensei=[],
                    R_line_tauEWPT=[], geom_tauEWPT=[], sigma_UL_damicm_tauEWPT=[], ceiling_above=[], ceiling_below=[],
                    mu_UL_midm_damicm=[], tau_at_mu_UL=[], gamma_down_tau=[])
        rates = {}
        for m in MASSES:
            p, pe = production(m * 1e6, d, resp)
            R, g = line_from_p(p, pe, d, TAU_REF)
            R2, g2 = line_from_p(p, pe, d, tau_ewpt)
            rates[m] = R
            ca, cb = LU.ceiling(m * 1e6, d, HALO) if R > 0 else (None, None)
            su = rd / R if (R > 0 and rd) else None
            # collisional de-excitation competition at the limit: tau * Gamma_down (atomic, SiO2) at sigma = sigma_UL
            pdn = LU.atomic_rate_kg(m * 1e6, -d, 'SiO2', HALO)
            gd = LU.gamma_per_chi(pdn, 2.7, m * 1e6, su) * TAU_REF if su else None
            mu_ul, tau_ul = midm_limit(m * 1e6, d, rd) if rd else (None, None)
            for k, v in (('R_line', R), ('p_atomic_Si', p['Si']), ('p_electron_Si', pe), ('geom', g), ('sigma_UL_damicm', su),
                         ('sigma_UL_sensei', rs / R if (R > 0 and rs) else None), ('R_line_tauEWPT', R2), ('geom_tauEWPT', g2),
                         ('sigma_UL_damicm_tauEWPT', rd / R2 if (R2 > 0 and rd) else None), ('ceiling_above', ca),
                         ('ceiling_below', cb), ('mu_UL_midm_damicm', mu_ul), ('tau_at_mu_UL', tau_ul), ('gamma_down_tau', gd)):
                rows[k].append(None if v is None else float(v))
        print(f'delta={d:g}: R_UL DAMIC-M={rd}, SENSEI={rs}; best sigma_UL={min([x for x in rows["sigma_UL_damicm"] if x] or [np.nan]):.2e}'
              f' ({time.time() - t0:.0f} s)', flush=True)
        if not NO_CCD:
            try:
                rows['ccd_1kgyr'] = ccd_projection(d, rates)
            except Exception as e:   # noqa: BLE001
                rows['ccd_1kgyr'] = dict(error=str(e))
                print('CCDarkSens failed:', e, flush=True)
        res['per_delta'][f'{d:g}'] = rows
        json.dump(res, open(os.path.join(OUT, 'luminous.json'), 'w'), indent=1)
    # lifetime dependence (m = 100 MeV, delta = 10 eV): geometry factor relative to the CCD-local production
    taus = np.geomspace(1e-9, 1e9, 55)
    p, pe = production(1e8, 10.0, resp)
    res['tau_scan'] = dict(m_MeV=100.0, delta_eV=10.0, tau_s=taus.tolist(),
                           geom=[line_from_p(p, pe, 10.0, t)[1] for t in taus])
    json.dump(res, open(os.path.join(OUT, 'luminous.json'), 'w'), indent=1)
    print('done', f'{time.time() - t0:.0f} s')


if __name__ == '__main__':
    main()
