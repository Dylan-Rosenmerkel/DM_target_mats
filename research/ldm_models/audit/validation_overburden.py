"""Overburden ceiling vs DAMIC-M 2025 (PRL 135, 071002, arXiv:2503.14617), whose Earth-shielding ceilings were computed with
Monte-Carlo transport (verne, dark-photon mediator) at Modane: heavy mediator 2e-27 cm^2 at 1 MeV to 7e-36 cm^2 at 1 GeV;
ultralight mediator above 1e-27 cm^2. Ours: overburden.sigma_ceiling_threshold (fastest particles must keep >= E_min = 3.1 eV,
the Ramanathan-Kurinsky 2 e- onset; DAMIC-M halo) and the older v_E criterion. Writes audit/validation_overburden.json."""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))
from ldm import core, overburden as O   # noqa: E402
HALO = dict(v0_kms=238., vE_kms=250.2, vesc_kms=544.)
r = core.si_response()
out = {}
for m, ref in ((1.0, 2e-27), (1000.0, 7e-36)):
    th = O.sigma_ceiling_threshold(r, m * 1e6, E_min_eV=3.1, halo=HALO)
    old = O.sigma_ceiling(r, m * 1e6)
    out[f'heavy_{m:g}MeV'] = dict(ours_threshold=th, ours_vE=old, damicm_verne=ref, ratio=th / ref)
    print(f'heavy m={m:g} MeV: threshold-aware {th:.2e} (ratio {th / ref:.2f}), v_E criterion {old:.2e}, DAMIC-M {ref:.0e}')
ul = {m: O.sigma_ceiling_threshold(r, m * 1e6, E_min_eV=3.1, halo=HALO, m_med_eV=0.0) for m in (1.5, 3.0, 10.0, 100.0, 1000.0)}
out['ultralight'] = dict(ours=ul, damicm='above 1e-27 cm^2')
print('ultralight:', {k: f'{v:.1e}' for k, v in ul.items()}, '(DAMIC-M: ~1e-27)')
json.dump(out, open(os.path.join(HERE, 'validation_overburden.json'), 'w'), indent=1)
