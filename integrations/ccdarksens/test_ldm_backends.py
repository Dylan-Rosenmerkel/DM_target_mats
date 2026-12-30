"""Regression test of the light-dark-matter CCDarkSens backends (python/ccdarkphys/{higgs_portal, inelastic, electric_dipole, magnetic_dipole, anapole,
vector_absorption, alp_absorption, fermionic_absorption}) against the report's own code (research/ldm_models/ldm), spectrum by
spectrum: integrals must agree to 1e-6 (they are the same physics, vendored; any difference means the copy drifted).
Usage: CCDARK_SENS_QCDARK2_EPSILON=<Si_comp.h5> CCDARK_SENS_DARKELF_DIR=<DarkELF> python3 test_ldm_backends.py
(defaults: research/ldm_models/data/ext/Si_comp.h5; Si_pDoS.dat from research/ldm_models/data/ext via a temporary DarkELF-like folder)."""
import os, sys, tempfile, numpy as np
S = os.path.dirname(os.path.abspath(__file__)); L = os.path.join(S, '..', '..', 'research', 'ldm_models')
os.environ.setdefault('CCDARK_SENS_QCDARK2_EPSILON', os.path.join(L, 'data', 'ext', 'Si_comp.h5'))
if 'CCDARK_SENS_DARKELF_DIR' not in os.environ:
    d = tempfile.mkdtemp(); os.makedirs(os.path.join(d, 'data', 'Si'))
    for f in ('Si_pDoS.dat', 'Si_Zion.dat'):
        os.symlink(os.path.abspath(os.path.join(L, 'data', 'ext', f)), os.path.join(d, 'data', 'Si', f))
    os.environ['CCDARK_SENS_DARKELF_DIR'] = d
sys.path.insert(0, os.path.join(S, 'python')); sys.path.insert(0, L)
WORST = [0.0]
from ldm import core as RC, inelastic as RI, higgs_portal as RH, migdal_phonon as RMP, absorption as RAB, fermionic_absorption as RFA, eft as REFT
import importlib
E = lambda b: importlib.import_module(f'ccdarkphys.{b}.entry')
H = dict(v0_kms=238.0, vE_kms=253.7, vesc_kms=544.0)
resp = RC.default_response()
def cmp(tag, new, Er, Rr):
    En, Rn = new['E_eV'], new['dRdE_kg_year_eV']
    if len(Er) == 0:
        print(f'{tag:28s} ref empty, new max {Rn.max():.3g}'); return
    Rni = np.interp(Er, En, Rn); ok = Rr > 1e-6 * Rr.max()
    WORST[0] = max(WORST[0], abs(np.trapezoid(Rn, En) / np.trapezoid(Rr, Er) - 1))
    print(f'{tag:28s} integral new/ref {np.trapezoid(Rn, En) / np.trapezoid(Rr, Er):.6f}   max |rel dev| {np.max(np.abs(Rni[ok] / Rr[ok] - 1)):.2e}', flush=True)
for m in (3e6, 30e6, 300e6):
    cmp(f'inelastic d=-10 m={m/1e6:g}MeV', E('inelastic').compute_dRdE('Si', m, 1.0, -10.0, H), *RI.spectrum(resp, m, -10.0, halo=H))
    cmp(f'edm m={m/1e6:g}MeV', E('electric_dipole').compute_dRdE('Si', m, 1.0, H),
        *RC.spectrum(resp, m, halo=H, extra_q_weight=lambda q: (RC.Q0 / q) ** 2))
    for b in ('magnetic_dipole', 'anapole'):
        cmp(f'{b} m={m/1e6:g}MeV', E(b).compute_dRdE('Si', m, 1.0, H), *REFT.spectrum_sigma(resp, m, b, 1.0, halo=H))
for m in (1.5e3, 2.5e3, 5e3):
    cmp(f'fabs m={m/1e3:g}keV', E('fermionic_absorption').compute_dRdE('Si', m, 1.0), *RFA.spectrum(resp, m))
for m in (5.0, 16.4, 30.0):
    for b, f in (('vector_absorption', RAB.rate_vector), ('alp_absorption', RAB.rate_pseudoscalar)):
        r = E(b).compute_dRdE('Si', m, 1.0)
        WORST[0] = max(WORST[0], abs(np.trapezoid(r["dRdE_kg_year_eV"], r["E_eV"]) / f(m, 1.0) - 1)); print(f'{b + " m=" + str(m):28s} line area/ref rate {np.trapezoid(r["dRdE_kg_year_eV"], r["E_eV"]) / f(m, 1.0):.6f}')
sf = RMP.LatticeSF()
for m in (3e6, 30e6, 1e9):
    dE = 0.05; Eg = np.arange(resp['E_gap_eV'], 50 + 0.5 * dE, dE); R = np.zeros_like(Eg)
    Em, Rm = RMP.spectrum(resp, m, 1.0, dE=dE, sf=sf, halo=H)
    if len(Em): R += np.interp(Eg, Em, Rm, left=0, right=0)
    En, Rn = RH.nuclear_ee_spectrum(m, 1.0, dE=dE, halo=H, quench=lambda e: RH.measured_quenching(e, 'impact')); R += np.interp(Eg, En, Rn, left=0, right=0)
    Ee, Re = RC.spectrum(resp, m, dE=dE, sigma_e_cm2=RH.sigma_e_over_sigma_n(m, 1e12), halo=H)
    if len(Ee): R += np.interp(Eg, Ee, Re, left=0, right=0)
    i1 = np.where(R > 0)[0][-1] + 1
    cmp(f'higgs_portal m={m/1e6:g}MeV', E('higgs_portal').compute_dRdE('Si', m, 1.0, H, 1e12), Eg[:i1], R[:i1])
print(f'worst integral deviation {WORST[0]:.1e}')
assert WORST[0] < 1e-6, 'backend drifted from research/ldm_models'
print('PASS')
