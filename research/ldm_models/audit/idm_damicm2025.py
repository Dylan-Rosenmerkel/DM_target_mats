"""Inelastic (pseudo-Dirac) DM limits from the published DAMIC-M 2025 data (caveat 8 of the report: no real-data iDM result).

Same machinery as the DAMIC-M recasts in validation_recasts.py, which reproduce the collaboration's Migdal limit to 1.13-1.27 and
hidden-photon limit to 0.82-1.33: data set D2 (1.257 kg-day), Table-1 pattern counts and backgrounds for 2-4 e-, pattern
efficiencies (38, 65, 79) %, Ramanathan-Kurinsky 100 K charge yield, Baxter et al. halo, all bins in one one-sided profile
likelihood with toy-built distribution (no radiogenic-background nuisance). Silicon response: QCDark2 (CCDarkSens).
Signal: core.spectrum with inelastic kinematics, heavy dark photon. Limits are on f * sigma_e (f = fraction of the halo in the
incoming state). Output: audit/idm_damicm2025.json
Run: python research/ldm_models/audit/idm_damicm2025.py"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..')); sys.path.insert(0, HERE)
sys.argv = sys.argv[:1]
from ldm import inelastic as I   # noqa: E402
import validation_recasts as V   # noqa: E402
from ldm import massgrid as MG   # noqa: E402

MASSES = np.geomspace(0.003, 1000.0, 23)      # MeV


def limit(m_MeV, delta):
    E, R = I.spectrum(V.resp, m_MeV * 1e6, delta, halo=V.DAMICM_HALO)
    if len(E) < 2:
        return None
    v = V.damicm_limit(V.bin_rates(E, R, V.rk_probs(E)))
    return float(v[0]) if v else None


DELTAS = (0.0, -2.0, -5.0, -10.0, -20.0, -50.0, 1.0, 3.0, 10.0)

if __name__ == '__main__':
    # one shared adaptive mass grid for all splittings (ldm/massgrid.py), so readers keep a single masses_MeV list
    ms, vals = MG.refine(lambda m: [limit(m, d) for d in DELTAS], MASSES, tol=0.03, max_depth=4, thr_ratio=1.05)
    out = dict(doc=__doc__.split('Output')[0].strip(), masses_MeV=list(ms), limits={})
    for i, d in enumerate(DELTAS):
        ul = [vals[m][i] for m in ms]
        out['limits'][f'{d:+g}'] = ul
        print(f'delta {d:+g} eV:', ' '.join(f'{m:.3g}:{u:.2e}' for m, u in zip(ms, ul) if u), flush=True)
    json.dump(out, open(os.path.join(HERE, 'idm_damicm2025.json'), 'w'), indent=1)
