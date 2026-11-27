"""Low-energy excess (LEE) of Si Skipper-CCDs: a quantitative budget of candidate sources. 2026-11-27.

Target (DAMIC at SNOLAB, arXiv:2306.01717, PRD 109, 062007 (2024)): ~10 (+4/-3.4) events/kg/day of point-like clusters, uniform in the
bulk, with an exponential spectrum of decay energy eps = 89 (+36/-24) eVee above ~50 eVee (2020 detector: 5.1 /kg/day, 67 eVee).
For each candidate: its rate in 50-200 eVee per kg/day (or why it cannot make bulk clusters at all), and its spectrum shape.
  1. Compton mismodelling (compton_si_lowE.py): ab initio = impulse approximation at 23-50 eV; RIA measured to OVERestimate (Norcini 2022).
     Rate of the whole Compton background in 50-200 eVee at the DAMIC-SNOLAB level of a few dru (events/keV/kg/day).
  2. Back-surface 210Pb/210Bi partial collection (best_estimate_2026-11-27.json): rate in 13-30 e- (50-112 eVee; the MC stops at 30).
  3. Near-gap light (subgap_light.py): every photon makes ONE isolated electron far from the source: no clusters.
  4. Thermal-neutron capture 28Si(n,g)29Si: recoil from the gamma cascade (two-step 3539 + 4934 keV, ~63 %; single 8474 keV; E_R = p^2/2M
     with isotropic relative emission: flat in E_R between the min and max), quenched with Lindhard (k = 0.146). Rate = Phi_th * Sigma * V:
     sigma_th(Si) = 0.171 b, n = 4.99e22 /cm^3; SNOLAB open-lab thermal flux 4145 n/m^2/day (= 4.8e-6 /cm^2/s; quoted in
     arXiv:2607.16151); inside 42 cm of polyethylene the thermal flux is suppressed by orders of magnitude (diffusion length ~2.1 cm).
  5. Heat-only releases (stress relaxation, micro-fracture, defect annealing): energy goes to phonons; the phonon LEEs of cryogenic
     calorimeters have NO ionization signal (heat-only events in ionization-readout detectors), so they cannot make a CCD cluster unless
     they ionize; a nuclear-recoil-like release would need 0.2-1.1 keVnr per event (lee_nr_interpretation.json).
  6. Solar-neutrino CEvNS (8B): order-of-magnitude rate in Si above ~0.3 keVnr.
Output: data/benchmarks/lee_candidate_budget.json
"""
import json, os
import numpy as np
R = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
B = os.path.join(R, 'data', 'benchmarks')
TARGET = 10.0
MSI = 29 * 931.494e3                                        # keV (29Si)


def lindhard(Er_keV, Z=14, A=28, k=0.146):
    e = 11.5 * Er_keV * Z ** (-7 / 3)
    g = 3 * e ** 0.15 + 0.7 * e ** 0.6 + e
    return k * g / (1 + k * g)


def capture_recoils(n=200000, seed=3):
    rng = np.random.default_rng(seed)
    u = rng.random(n)
    Er = np.empty(n)
    two = u < 0.63                                           # 3539 + 4934 keV, isotropic relative angle
    p1, p2 = 3539.0, 4934.0
    c = rng.uniform(-1, 1, two.sum())
    Er[two] = (p1 ** 2 + p2 ** 2 + 2 * p1 * p2 * c) / (2 * MSI)
    one = (u >= 0.63) & (u < 0.66)                           # single 8474 keV gamma (~3 %)
    Er[one] = 8474.0 ** 2 / (2 * MSI)
    rest = u >= 0.66                                         # other multi-step cascades: approximate by three ~2.8 MeV gammas, isotropic
    m = rest.sum(); v = rng.normal(size=(m, 3, 3)); v /= np.linalg.norm(v, axis=2, keepdims=True)
    P = (v * (8474.0 / 3)).sum(axis=1)
    Er[rest] = (P ** 2).sum(axis=1) / (2 * MSI)
    return Er, Er * lindhard(Er) * 1000.0                    # keVnr, eVee


def main():
    out = dict(doc=__doc__.split('Output')[0].strip(), target_per_kg_day=TARGET, target_eps_eVee=89.0, candidates={})
    # 1 Compton
    for dru in (1.0, 5.0):
        pass
    out['candidates']['compton_mismodelling'] = dict(
        rate_50_200eVee_per_kg_day=[0.15 * 1.0, 0.15 * 5.0], assumption='flat Compton level 1-5 dru',
        verdict='ruled out: the whole Compton rate in 50-200 eVee is x13-67 below the excess, and the measured correction (RIA overestimates by up to 20 %, Norcini 2022; ab initio = IA above 23 eV) has the wrong sign')
    # 2 back-surface 210Pb/210Bi
    import glob
    P = os.path.join(R, 'data', 'pcc')
    tr = json.load(open(os.path.join(P, 'pcc_track_mc_joy_outer_h4_dead3.3.json')))['tracks']['H4_135K']
    bi = json.load(open(os.path.join(P, 'pcc_bi210_mc_outer_h4_dead3.3.json')))['bi210']['H4_135K']
    r = (sum(tr[13:31]) + sum(bi[13:31])) / 365.25
    out['candidates']['back_surface_210Pb_210Bi'] = dict(rate_13_30e_per_kg_day=r, verdict=f'ruled out: {r:.3g} /kg/day (x{TARGET / r:.0f} short) '
                                                         'and back-surface events have the largest diffusion width, not bulk-like')
    # 3 near-gap light
    out['candidates']['near_gap_light'] = dict(verdict='ruled out by topology: each photon makes one isolated electron (no clusters); '
                                                        'underground rate 2e-8 e-/pixel/day (subgap_light.py)')
    # 4 thermal neutron capture
    Er, Eee = capture_recoils()
    Sigma = 0.171e-24 * 4.99e22; V = 1000.0 / 2.33
    per_flux = Sigma * V * 86400.0                           # captures / kg / day per (n/cm^2/s)
    phi_lab = 4145.0 / 1e4 / 86400.0
    frac = float(np.mean((Eee >= 50) & (Eee <= 200)))
    out['candidates']['thermal_neutron_capture'] = dict(
        captures_per_kg_day_per_unit_flux=per_flux, snolab_lab_thermal_flux_cm2_s=phi_lab,
        rate_unshielded_per_kg_day=per_flux * phi_lab, fraction_in_50_200eVee=frac,
        flux_needed_for_target_cm2_s=TARGET / (per_flux * frac),
        recoil_keVnr_10_50_90=np.percentile(Er, [10, 50, 90]).tolist(), eVee_10_50_90=np.percentile(Eee, [10, 50, 90]).tolist(),
        eVee_max=float(Eee.max()),
        verdict='ruled out as the main source: unshielded SNOLAB lab flux gives ~1.5 captures/kg/day (x0.15 of the excess in total); '
                'inside 42 cm polyethylene the thermal flux is orders of magnitude lower; the spectrum is box-like up to ~250 eVee '
                '(edge from the 8.5 MeV single-gamma recoil), not exponential. A useful CALIBRATION (CRAB-like) and a check: '
                'the excess should scale with the thermal flux if capture contributed.')
    # 5 heat-only releases
    nr = json.load(open(os.path.join(B, 'lee_nr_interpretation.json')))
    out['candidates']['heat_only_releases'] = dict(nr_equivalent=nr['2023_lindhard'], verdict=
        'cannot ionize unless the release is nuclear-recoil-like (0.2-1.1 keVnr, ~10 /kg/day); stress/annealing phonon bursts are '
        'heat-only in calorimeters with ionization readout, so a CCD LEE needs a different (ionizing) origin')
    # 6 CEvNS
    out['candidates']['solar_neutrino_CEvNS'] = dict(rate_per_kg_day_order=1e-3, verdict='ruled out: ~1e-3 /kg/day above ~0.3 keVnr in Si')
    json.dump(out, open(os.path.join(B, 'lee_candidate_budget.json'), 'w'), indent=1)
    for k, v in out['candidates'].items():
        print(f'{k:28s}', v['verdict'][:150])
    t = out['candidates']['thermal_neutron_capture']
    print('capture: %.3g /kg/day per n/cm2/s; unshielded %.2f /kg/day; %.0f %% in 50-200 eVee; recoil 10/50/90 %% %s keVnr -> %s eVee (max %.0f); '
          'flux needed %.2g n/cm2/s' % (t['captures_per_kg_day_per_unit_flux'], t['rate_unshielded_per_kg_day'], 100 * t['fraction_in_50_200eVee'],
                                       np.round(t['recoil_keVnr_10_50_90'], 2), np.round(t['eVee_10_50_90'], 0), t['eVee_max'], t['flux_needed_for_target_cm2_s']))
    print('back surface: %.3g /kg/day' % out['candidates']['back_surface_210Pb_210Bi']['rate_13_30e_per_kg_day'])


if __name__ == '__main__':
    main()
