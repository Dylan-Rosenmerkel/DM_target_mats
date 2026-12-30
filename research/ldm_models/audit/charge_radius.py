"""Charge-radius dark matter (Dirac fermion; the fourth electromagnetic form factor after charge, dipoles and anapole).

L = b chi-bar gamma^mu chi d^nu F_mu,nu  ->  DM vertex  e-less  b (q^2 gamma^mu - q^mu q-slash).
The q^2 cancels the photon propagator, so electron scattering is a contact vector interaction G = e b:
    sigma_e-bar = mu_e^2 e^2 b^2 / pi,    F_DM(q) = 1,    <r^2> = 6 b.
The exchanged boson is the photon, so the in-medium rate is the screened Im[-1/eps] response, i.e. exactly the heavy-mediator
elastic model already computed ('elastic_heavy'). A Majorana fermion has no vector current, so b = 0 for it.
Inputs: results/limits.json 'elastic_heavy|<analysis>@p100K' (projections) and audit/validation_qcdark2.json (our QCDark2 recast of
the DAMIC-M 2025 heavy-mediator data; 'ref' is the published QEdark curve). Output: audit/charge_radius.json.
Run: python audit/charge_radius.py
"""
import json, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
ALPHA, ME, HBARC_CM = 1 / 137.036, 0.51099895e6, 1.97327e-5          # -, eV, eV cm
E = np.sqrt(4 * np.pi * ALPHA)
ANALYSES = ['pattern_lowdc', 'pattern_lowdc_3kgyr', 'pattern_lowdc_10kgyr', 'ne20_lowdc']


def convert(m_MeV, sig_cm2):
    m = np.asarray(m_MeV, float) * 1e6
    s = np.array([np.nan if x is None else x for x in sig_cm2], float) / HBARC_CM ** 2        # eV^-2
    mu = ME * m / (ME + m)
    b = np.sqrt(np.pi * s) / (E * mu)                                                         # eV^-2
    return dict(mchi_MeV=list(map(float, m_MeV)), sigma_e_cm2=list(map(float, s * HBARC_CM ** 2)),
                b_GeVm2=(b * 1e18).tolist(), r2_cm2=(6 * b * HBARC_CM ** 2).tolist())


L = json.load(open(os.path.join(HERE, '..', 'results', 'limits.json')))
L = L.get('limits', L)
out = dict(doc=__doc__.strip(), limits={})
for an in ANALYSES:
    k = f'elastic_heavy|{an}@p100K'
    if k in L:
        out['limits']['projection_' + an] = convert(L[k]['mchi_MeV'], L[k]['UL'])
R = json.load(open(os.path.join(HERE, 'validation_qcdark2.json')))['recasts_with_qcdark2']['damicm_heavy']
out['limits']['damicm2025_qcdark2'] = convert([r['m'] for r in R], [r['ours'] for r in R])
out['limits']['damicm2025_published_qedark'] = convert([r['m'] for r in R], [r['ref'] for r in R])
json.dump(out, open(os.path.join(HERE, 'charge_radius.json'), 'w'), indent=1)
for k, v in out['limits'].items():
    i = int(np.nanargmin(v['r2_cm2']))
    print(f"{k:32s} best <r^2> = {v['r2_cm2'][i]:.2e} cm^2 at {v['mchi_MeV'][i]:g} MeV  (b = {v['b_GeVm2'][i]:.2e} GeV^-2)")
