"""Design numbers for a thermal-neutron capture (CRAB-like) Si nuclear-recoil calibration on a DAMIC-M CCD. 2026-11-27.
28Si(n,g)29Si recoils from the gamma cascade give isolated nuclear recoils of 0.14-1.2 keVnr (22-257 eVee with Lindhard, edge at ~290 eVee;
lee_candidate_budget.py), exactly the LEE energy range and the near-threshold quenching region (measured Si quenching below 1 keVnr is
uncertain by tens of %). Captures per CCD per day = Phi_th x Sigma_Si x V, Sigma_Si = 0.171 b x 4.99e22 /cm^3.
A DAMIC-M CCD: 6144 x 6144 pixels of 15 um, 675 um thick -> 9.2 x 9.2 x 0.0675 cm, 13.4 g.
Accompanying gammas: each capture emits ~2 gammas of 3.5-8.5 MeV; their interaction probability in 675 um of Si is ~0.5 % each, so the
recoil is isolated (no coincident deposit in the same CCD) in >99 % of captures. Ambient gammas from the source/moderator add Compton
events: they must be measured with a gamma-only run (same source, cadmium shield) and subtracted.
Output: data/benchmarks/capture_calibration_design.json
"""
import json, os
import numpy as np
R = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
SIG = 0.171e-24 * 4.99e22                         # 1/cm
V = 9.2 * 9.2 * 0.0675                            # cm^3
mass_g = V * 2.33
per_flux_day = SIG * V * 86400.0                  # captures / CCD / day per n/cm^2/s
mu_gamma = 0.030 * 2.33                            # 1/cm, Si total attenuation at ~5 MeV (~0.030 cm^2/g)
p_int = 1 - np.exp(-mu_gamma * 0.0675)
out = dict(doc=__doc__.split('Output')[0].strip(), ccd_mass_g=mass_g, captures_per_ccd_day_per_unit_flux=per_flux_day,
           gamma_interaction_prob_each=p_int, plans={})
for N, days in ((1e3, 1), (1e4, 1), (1e4, 7)):
    phi = N / (per_flux_day * days)
    out['plans'][f'{int(N)}_captures_in_{days}d'] = dict(thermal_flux_cm2_s=phi)
    print(f'{int(N):6d} captures in {days} d per CCD: thermal flux {phi:.3g} n/cm^2/s')
print(f'CCD {mass_g:.1f} g; {per_flux_day:.1f} captures/day per n/cm^2/s; each capture gamma interacts with p = {p_int*100:.2f} % (recoil isolated)')
# SNOLAB/LSM ambient (unshielded) for reference
amb = 4145 / 1e4 / 86400.0
out['ambient_lab_captures_per_ccd_day'] = per_flux_day * amb
print(f'ambient SNOLAB-lab thermal flux gives {per_flux_day*amb:.3f} captures/CCD/day (inside a shield: much less)')
json.dump(out, open(os.path.join(R, 'data', 'benchmarks', 'capture_calibration_design.json'), 'w'), indent=1)
