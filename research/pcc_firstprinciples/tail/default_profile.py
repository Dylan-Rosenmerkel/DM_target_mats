"""Default back-side doping profile. Where we have data: the measured ToF-SIMS of this CCD in the silicon, smoothed in log N by a
Gaussian of SIGMA_UM (about the SIMS depth resolution; removes digitization wiggles). Past the end of our SIMS: phosphorus in-diffusion
(Fair-Tsai, tail/p_tail.py -> results/p_tail.json), calibrated to our SIMS only, at the equivalent anneal T_C = 1050 C. 950-1050 C all
fit our SIMS; 1050 C was chosen with an independent SIMS of an older CCD, not with the Fe-55 data.

TAIL = 'eag' (variant): the shape of that older SIMS, slid in depth to join ours. It needs a data file that is not public.

Usage: from default_profile import default_table; tab = default_table(z_grid)  ->  (z, N) for cce_models.cce(table=...),
z = depth below the poly/Si interface (um), N = phosphorus minus N_BULK (cm^-3), as cce_models.sims_doping_table returns.
"""
import importlib.util
import json
import os

import numpy as np
from scipy.ndimage import gaussian_filter1d

HERE = os.path.dirname(os.path.abspath(__file__))
TOP = os.path.dirname(HERE)
ROOT = os.path.abspath(os.path.join(TOP, '..', '..'))
SIMS = os.path.join(ROOT, 'data', 'pcc', 'sims_back_P_digitized.json')
T_C, SIGMA_UM = 1050, 0.06
TAIL = 'fair_tsai'                                  # Dec 18 (user): our own P in-diffusion at 1050 C; 'eag' = Dec 16-17
EAG = os.path.join(TOP, 'data', 'sims_back_P_eag2019_digitized.json')
EAG_LAST_UM = 0.45          # fit window of the continuation slope
EAG_FLOOR = 1.5e17          # use the older SIMS down to here, then continue with its steady slope; None = its own last slope
EAG_STEADY_TOP = 1e19

_spec = importlib.util.spec_from_file_location('pdp', os.path.join(ROOT, 'src', 'analysis', 'p_diffusion_profile.py'))
pdp = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(pdp)


def _cm():
    import sys
    sys.path.insert(0, os.path.join(ROOT, 'src'))
    from dmtargets import cce_models as cm
    return cm


def sims_in_si():
    cm = _cm()
    d = json.load(open(SIMS)); z, N = np.array(d['depth_um']), np.array(d['P_cm3'])
    lg = np.convolve(np.log(N), np.ones(5) / 5, mode='same')          # as tail/p_tail.py (same calibration input)
    m = (z >= cm.D_STACK_UM) & (z <= cm.SIMS_END_UM)
    return z[m] - cm.D_STACK_UM, np.exp(lg[m])


def tail_profile(T=T_C):
    """Fair-Tsai profile (zg, C) at the SIMS-calibrated anneal time for T (Cs = the SIMS surface value)."""
    zs, Ns = sims_in_si()
    runs = json.load(open(os.path.join(TOP, 'results', 'p_tail.json')))['current']['runs']
    cand = [x for x in runs if x['model'] == 'fair_tsai' and x['T_C'] == T]
    # exact SIMS surface value for the default interface; a moved interface (budget row) has no calibrated run of its own:
    # take the closest Cs (default_table rescales the tail to join the SIMS end, so only the shape is used)
    row = min(cand, key=lambda x: abs(x['Cs'] - float(Ns[0])))
    return pdp.zg, pdp.diffuse(T, row['t_min'], row['Cs'], 'fair_tsai', nt=400)


def eag_tail(z_join, N_join, z_max=40.0):
    """(z, N) past z_join with the EAG SIMS shape: EAG slid so it passes N_join at z_join; then its last slope to z_max."""
    d = json.load(open(EAG)); ze, Ne = np.array(d['depth_um']), np.array(d['P_cm3'])
    i = int(np.argmax(Ne)); ze, Ne = ze[i:], Ne[i:]                   # falling side
    if EAG_FLOOR:
        st = (Ne <= EAG_STEADY_TOP) & (Ne >= EAG_FLOOR)
        lam = float(-1 / np.polyfit(ze[st], np.log(Ne[st]), 1)[0])
        keep = Ne >= EAG_FLOOR; ze, Ne = ze[keep], Ne[keep]
    else:
        lam = float(-1 / np.polyfit(ze[ze >= ze[-1] - EAG_LAST_UM], np.log(Ne[ze >= ze[-1] - EAG_LAST_UM]), 1)[0])
    z0 = float(np.interp(-np.log(N_join), -np.log(Ne), ze))          # EAG depth at the join concentration
    m = ze > z0
    zt = np.r_[z_join + ze[m] - z0]; Nt = Ne[m]
    zx = np.arange(zt[-1] + 0.01, z_max, 0.01)
    return np.r_[zt, zx], np.r_[Nt, Nt[-1] * np.exp(-(zx - zt[-1]) / lam)], lam


def default_table(z_grid=None, T=T_C, sigma_um=SIGMA_UM, tail=None):
    cm = _cm()
    tail = tail or TAIL
    zs, Ns = sims_in_si()
    dz = zs[1] - zs[0]
    lN = gaussian_filter1d(np.log(Ns), sigma_um / dz, mode='nearest') if sigma_um > 0 else np.log(Ns)
    if tail == 'eag':
        zt, Nt, _ = eag_tail(zs[-1], float(np.exp(lN[-1])), z_max=max(40.0, z_grid[-1] if z_grid is not None else 0))
        z = np.concatenate([zs, zt]); N = np.concatenate([np.exp(lN), Nt + cm.N_BULK])
        if z_grid is not None and z_grid[-1] > z[-1]:
            z = np.r_[z, z_grid[-1]]; N = np.r_[N, N[-1]]
        return z, np.maximum(N - cm.N_BULK, 1.0)
    zt, Nt = tail_profile(T)
    k = np.exp(lN[-1]) / np.interp(zs[-1], zt, Nt)                   # continuous join at the end of the SIMS
    m = zt > zs[-1]
    z = np.concatenate([zs, zt[m]]); N = np.concatenate([np.exp(lN), Nt[m] * k])
    if z_grid is not None and z_grid[-1] > z[-1]:                     # beyond the diffusion grid: bulk only
        z = np.r_[z, z_grid[-1]]; N = np.r_[N, N[-1]]
    return z, np.maximum(N - cm.N_BULK, 1.0)
