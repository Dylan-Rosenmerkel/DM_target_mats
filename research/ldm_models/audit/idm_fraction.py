"""Excited fraction of thermal pseudo-Dirac DM from the Boltzmann equation (ldm/idm_boltzmann.py), and the resulting projected
and real-data limits in units of the thermal target y.

For each delta and alpha_D (m_A' = 3 m_chi): f_today(m) from the Boltzmann solution and from the scaling estimate of the report
(Baryakhtar et al. Eq. 3.5, prefactor 3e-4). A limit on f sigma_e-bar becomes a limit on y through sigma_e-bar = 16 pi alpha mu^2 y /
m^4 (heavy A'); we report y_UL / y_thermal (< 1: the thermal target is probed). Projections: results/limits.json
'idm_exo<d>|<analysis>@p100K' for each analysis in ANALYSES present (1, 3, 10 kg-yr pattern; n_e 1-20 low DC);
data: audit/idm_damicm2025.json. f is only interpolated inside the 5 MeV - 1 GeV grid (masses outside give None).
Thermal ratios are given for every alpha_D: the limit on f sigma_e-bar does not depend on alpha_D, and y_thermal depends on it
only weakly, so alpha_D enters through f.
Output: audit/idm_fraction.json. Run: python audit/idm_fraction.py
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))
from ldm.idm_boltzmann import IDM, ALPHA, ME, Y_THERMAL

HBARC_CM = 1.97327e-5                       # eV cm
DELTAS = [2.0, 5.0, 10.0, 20.0, 50.0]
ALPHAS = [0.5, 0.1]
MASSES = np.geomspace(5e6, 1e9, 31)
ANALYSES = ['pattern_lowdc', 'pattern_lowdc_3kgyr', 'pattern_lowdc_10kgyr', 'ne20_lowdc', 'ne20_dc1e3']


def f_at(mm, fb):
    fb = np.maximum(np.asarray(fb), 1e-300)
    ff = np.exp(np.interp(np.log(mm), np.log(MASSES), np.log(fb)))
    return np.where((mm >= MASSES[0] * 0.999) & (mm <= MASSES[-1] * 1.001), ff, 0.0)


def y_over_target(m, fsig_cm2, f):
    """y limit / thermal y from a limit on f*sigma_e-bar [cm^2]."""
    if fsig_cm2 is None or f <= 0:
        return None
    mu = ME * m / (ME + m)
    sig_per_y = 16 * np.pi * ALPHA * mu ** 2 / m ** 4 * HBARC_CM ** 2      # cm^2 per unit y
    return float(fsig_cm2 / f / sig_per_y / (Y_THERMAL * (m / 100e6) ** 2))


L = json.load(open(os.path.join(HERE, '..', 'results', 'limits.json')))
L = L.get('limits', L)
DD = json.load(open(os.path.join(HERE, 'idm_damicm2025.json')))
out = dict(doc=__doc__.strip(), masses_MeV=(MASSES / 1e6).tolist(), runs={})
for aD in ALPHAS:
    for d in DELTAS:
        key = f'aD{aD}_d{d:g}'
        fb, fe, st = [], [], []
        for m in MASSES:
            M = IDM(m, d, alpha_D=aD)
            f, sol = M.f_today()
            fb.append(f); fe.append(M.f_estimate()); st.append(int(sol.status))
        r = dict(alpha_D=aD, delta_eV=d, f_boltzmann=fb, f_estimate=fe, solver_status=st)
        for an in ANALYSES:
            lim = L.get(f'idm_exo{d:g}|{an}@p100K')
            if lim:
                mm = np.array(lim['mchi_MeV']) * 1e6
                r['projection_' + an] = dict(mchi_MeV=lim['mchi_MeV'], y_over_thermal=[
                    y_over_target(m, u, f) for m, u, f in zip(mm, lim['UL'], f_at(mm, fb))])
        if 'projection_pattern_lowdc' in r:
            r['projection'] = r['projection_pattern_lowdc']
        dl = DD['limits'].get(f'-{d:g}')
        if dl:
            mm = np.array(DD['masses_MeV']) * 1e6
            r['damicm2025'] = dict(mchi_MeV=DD['masses_MeV'],
                                   y_over_thermal=[y_over_target(m, u, f) for m, u, f in zip(mm, dl, f_at(mm, fb))])
        out['runs'][key] = r
        best = {an[11:]: min([x for x in r[an]['y_over_thermal'] if x] or [np.nan]) for an in r if an.startswith('projection_')}
        print(key, 'f(100MeV)=%.3g est %.3g' % (np.interp(np.log(1e8), np.log(MASSES), fb), np.interp(np.log(1e8), np.log(MASSES), fe)),
              'min proj y/y_th', {k: round(v, 3) for k, v in best.items()}, 'fails=%d' % sum(s != 0 for s in st), flush=True)
        json.dump(out, open(os.path.join(HERE, 'idm_fraction.json'), 'w'), indent=1)
print('DONE')
