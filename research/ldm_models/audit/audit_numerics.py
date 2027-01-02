"""Audit C2 (grid convergence) and C3 (spectrum truncation at Emax = 50 eV / table omega_max) for research/ldm_models.
Writes audit/numerics.json. Run: python research/ldm_models/audit/audit_numerics.py"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..')); sys.path.insert(0, os.path.join(HERE, '..', 'scripts'))
from ldm import core, higgs_portal as H, migdal_phonon as MP, fermionic_absorption as FA, inelastic as I   # noqa: E402

resp = core.si_response()
E = np.array([1.5, 3.0, 6.0, 12.0, 25.0, 45.0])
out = {'C2': {}, 'C3': {}}


def rel(a, b):
    a, b = np.asarray(a), np.asarray(b)
    m = (a > 0) | (b > 0)
    return float(np.max(np.abs(a[m] / np.where(b[m] > 0, b[m], 1) - 1))) if m.any() else 0.0


# C2: double the grids
for m in (1e6, 10e6, 100e6, 1e9):
    out['C2'][f'core_heavy_m{m/1e6:g}MeV'] = rel(core.dRdomega(resp, E, m), core.dRdomega(resp, E, m, nq=1200))
    out['C2'][f'core_light_m{m/1e6:g}MeV'] = rel(core.dRdomega(resp, E, m, m_med_eV=0.0), core.dRdomega(resp, E, m, m_med_eV=0.0, nq=1200))
for m, d in ((1e5, -10.0), (10e6, -10.0), (10e6, 3.0)):
    out['C2'][f'idm_m{m/1e6:g}MeV_d{d:g}'] = rel(core.dRdomega(resp, E, m, delta_eV=d, nq=800), core.dRdomega(resp, E, m, delta_eV=d, nq=1600))
for m in (30e6, 300e6):
    out['C2'][f'migdal_impulse_m{m/1e6:g}MeV'] = rel(H.migdal_dRdomega(resp, E, m), H.migdal_dRdomega(resp, E, m, nv=800))
sf = MP.LatticeSF()
sf2 = MP.LatticeSF(dE=5e-4)
for m in (2e6, 10e6, 100e6):
    a = MP.dRdomega(resp, E, m, sf=sf)
    out['C2'][f'migdal_phonon_m{m/1e6:g}MeV_qkc'] = rel(a, MP.dRdomega(resp, E, m, sf=sf, nq=320, nk=480, nc=48))
    out['C2'][f'migdal_phonon_m{m/1e6:g}MeV_dE'] = rel(a, MP.dRdomega(resp, E, m, sf=sf2))
    out['C2'][f'migdal_phonon_m{m/1e6:g}MeV_qsplit'] = rel(a, MP.dRdomega(resp, E, m, sf=sf, q_split=100e3))

# C3: fraction of the rate above 50 eV that the 50 eV window drops (computed up to the table end, 60 eV) and spectra that are
# still large at the window edge
top = resp['omega_max_eV']


def frac_cut(spec):
    Eg = np.arange(resp['E_gap_eV'], top, 0.05)
    R = spec(Eg)
    tot = np.trapezoid(R, Eg)
    return float(np.trapezoid(R[Eg > 50], Eg[Eg > 50]) / tot) if tot > 0 else 0.0, float(R[np.argmin(abs(Eg - 50))] / R.max()) if R.max() > 0 else 0.0


for m in (10e6, 100e6, 1e9):
    out['C3'][f'elastic_heavy_m{m/1e6:g}MeV'] = frac_cut(lambda e: core.dRdomega(resp, e, m))
    out['C3'][f'migdal_phonon_m{m/1e6:g}MeV'] = frac_cut(lambda e: MP.dRdomega(resp, e, m, sf=sf))
for m in (5e3, 7e3, 10e3, 20e3):
    out['C3'][f'fabs_m{m/1e3:g}keV'] = frac_cut(lambda e: FA.dRdomega(resp, e, m))
out['C3']['idm_exo50_m1MeV'] = frac_cut(lambda e: core.dRdomega(resp, e, 1e6, delta_eV=-50.0, nq=800))
out['C3']['_doc'] = '(fraction of the 1.1-60 eV rate above 50 eV, dR/dE(50 eV)/max)'
json.dump(out, open(os.path.join(HERE, 'numerics.json'), 'w'), indent=1)
for k, v in out.items():
    print(k)
    for kk, vv in v.items():
        print(f'  {kk:36s} {vv}')
