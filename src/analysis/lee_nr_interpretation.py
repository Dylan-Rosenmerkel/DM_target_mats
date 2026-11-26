"""Is the DAMIC low-energy excess consistent with localized, nuclear-recoil-like energy releases? (2026-11-26)

Idea (from the phonon-detector LEE literature: stress relaxation, defect annealing, Nordlund et al. arXiv:2408.07518): a release of
energy E_nr localized on the atomic scale ionizes like a nuclear recoil of the same energy, E_ee = Y(E_nr) E_nr with Y ~ 0.1-0.25, while a
delocalized (phonon) release does not ionize at all. DAMIC at SNOLAB's excess: dR/dE_ee = (r/eps) exp(-E_ee/eps), r = 10 /kg/day,
eps = 89 eVee (2023; 2020: 5.1 /kg/day, 67 eVee). Map it back to E_nr with two yield models:
  Lindhard (k = 0.146 for Si);
  Lindhard x adiabatic cutoff 1 - exp(-E_nr/E_a), E_a = 0.3 keV (mimics the reduced yield measured below ~1 keV, e.g. DAMIC 2016).
Outputs: the implied E_nr spectrum (mean release, the 10-90 % range) and the energy-release rate per kg per day; the exponential release
scale eps_nr that best reproduces the eVee spectrum. -> data/benchmarks/lee_nr_interpretation.json
"""
import json, os
import numpy as np
R = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))


def lindhard(E_keV, Z=14, A=28.09):
    k = 0.133 * Z ** (2 / 3) / np.sqrt(A)
    e = 11.5 * E_keV * Z ** (-7 / 3)
    g = 3 * e ** 0.15 + 0.7 * e ** 0.6 + e
    return k * g / (1 + k * g)


YIELDS = {'lindhard': lindhard, 'lindhard_adiabatic0.3keV': lambda E: lindhard(E) * (1 - np.exp(-E / 0.3))}
Enr = np.geomspace(0.01, 50.0, 4000)                          # keV_nr
out = {}
for tag, (r, eps) in {'2023': (10.0, 89.0), '2020': (5.1, 67.0)}.items():
    for yname, Y in YIELDS.items():
        Eee = Y(Enr) * Enr * 1000.0                             # eVee
        dEee_dEnr = np.gradient(Eee, Enr)                       # eV per keV_nr
        dR_dEnr = (r / eps) * np.exp(-Eee / eps) * dEee_dEnr     # events / kg / day / keV_nr (above the analysis threshold ~ 23-50 eVee)
        sel = Eee > 23.0                                         # skipper analysis threshold 23 eVee
        w = dR_dEnr * sel
        c = np.cumsum(w * np.gradient(Enr)); c /= c[-1]
        mean = float(np.trapezoid(Enr * w, Enr) / np.trapezoid(w, Enr))
        rate_E = float(np.trapezoid(Enr * w, Enr))              # keV_nr / kg / day released above threshold
        # exponential release spectrum dR/dE_nr ~ exp(-E_nr/eps_nr): which eps_nr reproduces the observed eVee slope?
        Eee_grid = np.linspace(30, 400, 60)
        best = None
        for enr_s in np.geomspace(0.05, 10, 200):
            pdf_nr = np.exp(-Enr / enr_s)
            dens = np.interp(Eee_grid, Eee, pdf_nr / np.maximum(dEee_dEnr, 1e-12))
            slope = np.polyfit(Eee_grid, np.log(np.maximum(dens, 1e-300)), 1)[0]
            d = abs(-1 / slope - eps)
            if best is None or d < best[0]:
                best = (d, enr_s)
        out[f'{tag}_{yname}'] = dict(r_per_kg_day=r, eps_eVee=eps, mean_Enr_keV=mean,
                                     Enr_10_90_keV=[float(np.interp(0.1, c, Enr)), float(np.interp(0.9, c, Enr))],
                                     energy_release_keVnr_per_kg_day=rate_E, exponential_release_scale_keVnr=float(best[1]))
        o = out[f'{tag}_{yname}']
        print(f'{tag} {yname:24s}: mean release {mean:.2f} keV_nr (10-90 % {o["Enr_10_90_keV"][0]:.2f}-{o["Enr_10_90_keV"][1]:.2f}), '
              f'{rate_E:.1f} keV_nr/kg/day, equivalent exponential release scale {best[1]:.2f} keV_nr', flush=True)
json.dump(out, open(os.path.join(R, 'data', 'benchmarks', 'lee_nr_interpretation.json'), 'w'), indent=1)
