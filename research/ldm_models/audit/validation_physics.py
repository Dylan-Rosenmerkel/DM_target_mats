"""External validation of ingredients that do not need a full recast (writes audit/validation_physics.json):
  V-L  Lindhard quenching vs Si measurements: Izraelevitch et al. 2017 (1.8-20 keVnr), Chavarria et al. 2016 (0.7-2.3 keVnr)
       and IMPACT 2023 (PRL 131, 091801; 0.1-3.9 keVnr)
       (tables in audit/ref/si_quenching_*.csv);
  V-H  eta(v_min) closed form vs a Monte-Carlo integral of the truncated boosted Maxwellian (Lewin & Smith 1996; Savage, Freese
       & Gondolo 2006);
  V-S  Poisson 90% limits vs textbook values (PDG Statistics review; Feldman & Cousins 1998 Table IV, n = 0, b = 0: 2.44);
       Asimov formula of Cowan, Cranmer, Gross & Vitells 2011 Eq. (97) behind the CCDarkSens threshold.
Run: python research/ldm_models/audit/validation_physics.py"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))
from ldm import core, higgs_portal as H, ccdarksens as C   # noqa: E402

out = {}
# V-L
iz = np.loadtxt(os.path.join(HERE, 'ref', 'si_quenching_izraelevitch2017.csv'), delimiter=',', comments='#')
ch = np.loadtxt(os.path.join(HERE, 'ref', 'si_quenching_chavarria2016.csv'), delimiter=',', comments='#')
L_iz = H.lindhard_quenching(iz[:, 0] * 1e3)
q_ch, L_ch = ch[:, 0] / ch[:, 1], H.lindhard_quenching(ch[:, 1] * 1e3)
dq_ch = q_ch * np.hypot(ch[:, 2], 0.5 * (ch[:, 3] + ch[:, 4])) / ch[:, 1]
out['lindhard'] = dict(
    izraelevitch2017=[dict(E_keVnr=e, data=q, err=float(np.hypot(s1, s2)), lindhard=float(l), ratio=float(l / q))
                      for (e, q, s1, s2), l in zip(iz, L_iz)],
    chavarria2016=[dict(E_keVnr=e, data=float(q), err=float(d), lindhard=float(l), ratio=float(l / q))
                   for e, q, d, l in zip(ch[:, 1], q_ch, dq_ch, L_ch)])
im = np.loadtxt(os.path.join(HERE, 'ref', 'si_quenching_impact2023.csv'), delimiter=',', comments='#')
out['lindhard']['impact2023'] = [dict(E_keVnr=float(e), data=float(q), err=float(0.5 * (u + d)), lindhard=float(H.lindhard_quenching(e * 1e3)),
                                      impact_fit=float(H.measured_quenching(e * 1e3, 'impact')),
                                      chavarria_model=float(H.measured_quenching(e * 1e3, 'chavarria')))
                                 for e, q, u, d in im]
print('IMPACT 2023: E, data, Lindhard/data, IMPACT-fit/data, Chavarria-model/data:')
for r in out['lindhard']['impact2023']:
    print(f"  {r['E_keVnr']:.2f} {r['data']:.3f} {r['lindhard'] / r['data']:.2f} {r['impact_fit'] / r['data']:.2f} {r['chavarria_model'] / r['data']:.2f}")
print('Lindhard / measured  (Izraelevitch 2017):', ' '.join(f'{e:.1f}:{l/q:.2f}' for (e, q, *_), l in zip(iz, L_iz)))
print('Lindhard / measured  (Chavarria 2016):   ', ' '.join(f'{e:.2f}:{l/q:.2f}' for e, q, l in zip(ch[:, 1], q_ch, L_ch)))

# V-H
rng = np.random.default_rng(3)
v0, vE, vesc = core.halo_c(None)
n = 4_000_000
v = rng.normal(0, v0 / np.sqrt(2), size=(n, 3))
v = v[np.linalg.norm(v, axis=1) < vesc]                       # galactic frame, truncated
s = np.linalg.norm(v - np.array([0, 0, vE]), axis=1)          # lab frame speed (Earth moving +z through the halo)
vmin = np.linspace(0, vE + vesc, 25)[:-1]
mc = np.array([np.mean(np.where(s > x, 1 / s, 0)) for x in vmin])
cf = core.eta_shm(vmin, v0, vE, vesc)
rel = np.abs(cf / mc - 1)
ok = mc > 1e-3 * mc[0]
out['eta'] = dict(vmin_kms=list(vmin * 2.998e5), mc=list(mc), closed=list(cf), max_rel_dev=float(rel[ok].max()))
print(f'eta closed form vs MC (eta > 1e-3 eta(0)): max |dev| = {rel[ok].max():.4f}')

# V-S
out['stats'] = dict(clsb_b0=C.cls_upper_limit(0.0), poisson_ul_n0=core.poisson_ul(0), feldman_cousins_n0_b0=2.44,
                    cls_b1=C.cls_upper_limit(1.0, method='cls'), asimov_threshold_events=float(1.6424 / 2))
print('stats', out['stats'])
json.dump(out, open(os.path.join(HERE, 'validation_physics.json'), 'w'), indent=1)
