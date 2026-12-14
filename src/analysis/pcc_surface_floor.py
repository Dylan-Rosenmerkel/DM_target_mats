"""How much does the back-SURFACE collection efficiency eps0 matter for the few-electron PCC feed? (2026-11-26)

Literature (outside the DM-projection literature, X-ray/Skipper-CCD response modelling):
  Rodrigues et al. arXiv:2305.09005 (back-illuminated Skipper-CCD, 200 um, ITO/ZrO2/SiO2 backside, 123 K; F and Al K-alpha):
     eps(z) = 1 - (1 - eps0) exp(-z/tau),  eps0 ~ 0.42 at the surface, tau ~ 0.23-0.45 um.
  XMM EPIC-pn partial-event model: a parameter for the minimum collected fraction for absorption in Si (also > 0).
  Fernandez-Moroni et al. arXiv:2007.04201 (PRApplied 15, 064026): DAMIC-type 675 um CCD with the 1 um ISDP gettering layer has a
     few-um recombination region (phosphorus migrating into the bulk); thin-ISDP backsides reduce it below 1 um.
For k << n the PCC feed into bin k needs eta ~ (k+1)/n (<~ 2 % for keV deposits): any collection FLOOR eta(0) = eps0 above that cuts
the feed off except for the lowest-energy deposits. Profiles here: the user's physics-model shape (Gumbel fit to 10/50/90 % at
1.7/3.1/4.0 um, eta(0) = 1.1 %) with a floor, eta = eps0 + (1 - eps0) eta_G(z'), for eps0 = 0 ... 0.42; and the Rodrigues form with
their numbers (eps0 0.42, tau 0.45 um) as the thin-backside reference. 210Pb source as in si_pcc_scans.py.
2026-12-14 (user): the Fe-55 depths count from the OUTER surface (1.45 um of dead oxides + poly above the Si), so in z' below the
poly/Si interface the Gumbel goes through FE55_SI_UM = 0.25/1.65/2.55 um and its own eta(0) is 7.3 %.
Output: data/pcc/pcc_surface_floor.json and templates data/pcc/pcc_template_pb210_floor<eps0>.csv.
"""
import json, os, sys
import numpy as np
R = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..')); sys.path.insert(0, os.path.join(R, 'src'))
from dmtargets.pcc_background import pcc_ne_spectrum_profile, gumbel_profile, write_template   # noqa: E402
from dmtargets.cce_models import FE55_SI_UM   # noqa: E402
PB = 56e-9 * 86400 * 38.0 / (2.33 * 38.0 * 0.0675 / 1000.0) * 365.25
SRC = [dict(kind='surface', rate_per_kg_year=PB, lambda_um=3.0, E_lo_eV=1000.0, E_hi_eV=60000.0)]
g = gumbel_profile(*FE55_SI_UM)


def floor_inv(eps0):
    # eta = eps0 + (1-eps0) eta_G(z)  ->  z = z_G((eta - eps0)/(1 - eps0)); below eps0 nothing is collected that low (z pinned at 0)
    return lambda e: 0.0 if e <= eps0 else g['z_of_eta'](min((e - eps0) / (1 - eps0), 1 - 1e-12))


def rodrigues_inv(eps0, tau):
    return lambda e: 0.0 if e <= eps0 else -tau * np.log(max((1 - e) / (1 - eps0), 1e-300))


if __name__ == '__main__':
    out = dict(source='210Pb 56 nBq/cm2, lambda 3 um, 1-60 keV flat', k=[1, 2, 3, 5, 10, 20], feeds={})
    cases = [(f'gumbel_floor{e0:g}', floor_inv(e0)) for e0 in (0.0, 0.003, 0.01, 0.03, 0.1, 0.42)] + [('rodrigues_0.42_0.45um', rodrigues_inv(0.42, 0.45))]
    for lab, inv in cases:
        sp = pcc_ne_spectrum_profile(SRC, inv, kmax=30, nE=80)
        out['feeds'][lab] = dict(per_k=[float(sp['total'][k]) for k in out['k']], sum_1_5=float(sp['total'][1:6].sum()), sum_1_20=float(sp['total'][1:21].sum()))
        if lab.startswith('gumbel_floor') and lab != 'gumbel_floor0':
            write_template(os.path.join(R, 'data', 'pcc', f'pcc_template_pb210_{lab.replace("gumbel_", "")}.csv'), sp)
        print(f'{lab:24s} feed k=1,2,3,5,10,20: {[float("%.3g" % sp["total"][k]) for k in out["k"]]}  sum 1-5 {sp["total"][1:6].sum():.3g}  1-20 {sp["total"][1:21].sum():.3g}', flush=True)
    json.dump(out, open(os.path.join(R, 'data', 'pcc', 'pcc_surface_floor.json'), 'w'), indent=1)
