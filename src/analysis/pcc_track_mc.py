"""210Pb partial-charge-collection feed with electron TRACKS instead of point deposits (2026-11-26).

The point model (dmtargets.pcc_background) put each decay's whole energy at one depth z' below the back surface. Real 210Pb decays emit
electrons whose CSDA range in Si is comparable to the PCC layer, so a track samples many collection values eta(z') and electrons heading
out of the back surface leave only part of their energy. Model (simple, documented):
  decay scheme (NNDC/ENSDF, rounded): 84 % beta- to the 46.5 keV level of 210Bi (Q = 17.0 keV), which de-excites mostly by internal
     conversion: conversion electron 30.2 keV (L, 58 % per decay) or 42.5 keV (M+, 21 %), otherwise a 46.5 keV gamma (escape or
     deposit far away: ignored), plus the Auger electrons of the Bi vacancy (see electrons(); corrected 2026-11-27); 16 % beta- to the ground state (Q = 63.5 keV). 210Bi (Q = 1.16 MeV, through-going) is not included.
  beta spectrum: allowed shape N(T) ~ p E (Q - T)^2 F(Z,T) with a nonrelativistic Fermi factor.
  source depth: z0 ~ exponential with lambda = 3 um below the back surface (DAMIC at SNOLAB fit, as in the point model).
  transport: CSDA straight line, isotropic direction, Kanaya-Okayama range R(T) = 0.0318 T^1.67 um (T in keV, Si), residual energy
     T(s) = T0 (1 - s/R)^(1/1.67); energy deposited in 0.02 um steps; electrons crossing z' < 0 leave the CCD (energy lost).
     Straight lines overstate penetration (real tracks are diffusive): an upper bound on how much tracks smear the collection.
  collection: each step's pairs n_i = dE_i / 3.75 eV collected with probability eta(z'_i) (binomial); k = sum.
Profiles: linear w = 3.1 um; the user's physics profile (Gumbel through the Fe-55 points, which count from the OUTER surface: in this
z' (below the poly/Si interface) they sit at FE55_SI_UM = 0.25/1.65/2.55 um and eta(0) = 7.3 %; until 2026-12-14 they were applied at
z' itself, eta(0) = 1.1 %); physics profile + 1 % / 3 % surface floor.
Output: data/pcc/pcc_track_mc.json (feed per bin, counts/kg-yr, k = 0..30, tracks vs points) and track templates
data/pcc/pcc_template_pb210_track_<profile>.csv (bulk radiogenic term added as in the point templates).
"""
import json, os, sys
import numpy as np
R = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..')); sys.path.insert(0, os.path.join(R, 'src'))
OUTD = os.environ.get('DMT_PCC_OUT') or os.path.join(R, 'data', 'pcc')   # results dir (smoke tests write elsewhere)
from dmtargets.pcc_background import gumbel_profile, pcc_ne_spectrum, write_template   # noqa: E402
from dmtargets.cce_models import FE55_SI_UM   # noqa: E402
rng = np.random.default_rng(20261126)
PB = 56e-9 * 86400 * 38.0 / (2.33 * 38.0 * 0.0675 / 1000.0) * 365.25      # decays / kg / yr
EPS, LAM, NDEC, DS = 3.75, 3.0, int(os.environ.get('NDEC', 400000)), 0.02
MODEL = os.environ.get('TRACK_MODEL', 'csda')          # 'csda' (straight lines) or 'joy' (single-scattering MC: elastic scattering +
SRC = os.environ.get('PB_SOURCE', 'si')                # 'si' (exp(3 um) in Si) | 'coating' (uniform in a 0.9 um dead coating) | 'outer'
T_DEAD = float(os.environ.get('T_DEAD_UM', 0.9)) if SRC != 'si' else 0.0
PSET = os.environ.get('PROFILE_SET', 'std')            # 'std' (linear / physics / floors) | 'cce' (H0-H3 back-contact models, pcc_cce_models.py)
SFX = ('' if MODEL == 'csda' else '_' + MODEL) + ('' if SRC == 'si' else '_' + SRC) + ('' if PSET == 'std' else '_' + PSET) + \
      ('' if SRC == 'si' or T_DEAD == 0.9 else f'_dead{T_DEAD:g}')      # measured stack (oxides + poly, SIMS) 1.45 um = cce_models.D_STACK_UM            #  backscatter, dmtargets.electron_mc; validated: Si backscatter 0.17)
g = gumbel_profile(*FE55_SI_UM)


def eta_gumbel(z, floor=0.0):
    e = 1 - np.exp(-np.exp((z - g['mu']) / g['beta']))
    return floor + (1 - floor) * e


PROFILES = {'linear3.1': lambda z: np.clip(z / 3.1, 0, 1), 'phys': eta_gumbel,
            'phys_floor0.01': lambda z: eta_gumbel(z, 0.01), 'phys_floor0.03': lambda z: eta_gumbel(z, 0.03)}
PSET_FILE = {'cce': 'cce_models.json', 'ppc': 'cce_ppc.json', 'h4': 'cce_h4_manybody.json', 'pdiff': 'cce_pdiff.json'}
if PSET in PSET_FILE:                 # cce: our H0-H3 solver; ppc: P. Perez Cobo's curves (digitized); h4: FD + many-body BGN model
    _c = json.load(open(os.path.join(R, 'data', 'pcc', PSET_FILE[PSET])))
    _zc = np.array(_c['z_um'])
    PROFILES = {m: (lambda zz, _p=np.array(_c['cce'][m]): np.interp(zz, _zc, _p, right=1.0)) for m in _c['cce']}


def beta_sample(Q, n):
    T = np.linspace(0.05, Q - 0.05, 2000); me = 511.0
    E = T + me; p = np.sqrt(E ** 2 - me ** 2)
    eta_s = 83 * 0.0072973525693 * E / p                       # Z(210Bi) = 83, nonrelativistic Fermi function 2 pi eta / (1 - e^-2 pi eta)
    F = 2 * np.pi * eta_s / (1 - np.exp(-2 * np.pi * eta_s))
    w = p * E * (Q - T) ** 2 * F; c = np.cumsum(w); c /= c[-1]
    return np.interp(rng.random(n), c, T)


def electrons(n):
    """(beta, conversion electron, Auger electron) kinetic energies in keV per decay (0 = none).
    Corrected 2026-11-27 (physics audit): the ENSDF/DDEP conversion intensities, L 58 % and M+ 18-21 % PER DECAY (gamma 46.5 keV 4.25 %),
    were applied as fractions of the 84 % excited-state branch, giving L 48.7 % and M+ 15.1 % per decay with 20 % of the excited decays
    wrongly emitting no electron. Now, per 46.5 keV transition: L 0.690, M+ 0.255, gamma 0.055 (alpha_total ~ 18). Each L conversion
    leaves a Bi L vacancy: Auger electron ~8.5 keV with probability 0.6 (L fluorescence yield ~0.4; the L X-rays, 10-13 keV, are
    ignored); each M+ conversion: ~2.5 keV of M Auger/cascade electrons, emitted as one electron."""
    br = rng.random(n)
    to_exc = br < 0.84
    t_beta = np.where(to_exc, beta_sample(17.0, n), beta_sample(63.5, n))
    u = rng.random(n)
    isL = to_exc & (u < 0.690); isM = to_exc & (u >= 0.690) & (u < 0.945)
    ce = np.where(isL, 30.2, np.where(isM, 42.5, 0.0))
    au = np.where(isL & (rng.random(n) < 0.6), 8.5, np.where(isM, 2.5, 0.0))
    return t_beta, ce, au


def track_deposits(T0, z0):
    """Depth (below back surface) and energy of each step of a straight CSDA track starting at depth z0 with kinetic energy T0."""
    Rr = 0.0318 * T0 ** 1.67
    mu = rng.uniform(-1, 1)                                      # cos(angle) w.r.t. the inward normal (+: into the CCD)
    s = np.arange(0.0, Rr + DS, DS); s = s[s <= Rr]
    if len(s) < 2:
        return np.array([z0]), np.array([T0 * 1000.0])
    T = T0 * np.clip(1 - s / Rr, 0, 1) ** (1 / 1.67)
    dE = -np.diff(T) * 1000.0                                    # eV per step
    z = z0 + mu * 0.5 * (s[1:] + s[:-1])
    keep = np.cumprod(z >= 0).astype(bool)                       # once the track leaves through the back surface it is gone
    return z[keep], dE[keep]


KMAX = 30
hist = {p: np.zeros(KMAX + 1) for p in PROFILES}
tb, ce, au = electrons(NDEC)
z0s = (rng.exponential(LAM, NDEC) if SRC == 'si' else rng.uniform(-T_DEAD, 0.0, NDEC) if SRC == 'coating'
       else np.full(NDEC, -T_DEAD + 1e-4))
for i in range(NDEC):
    zs, es = [], []
    for T0 in (tb[i], ce[i], au[i]):
        if T0 > 0.05:
            if MODEL == 'joy':
                from dmtargets.electron_mc import track as joy_track
                z, e, _ = joy_track(T0, z0s[i], rng.uniform(-1, 1), rng, t_dead=T_DEAD)
            elif MODEL == 'elf':             # discrete losses from our DFT energy-loss function (dmtargets.elf_electron_mc)
                from dmtargets.elf_electron_mc import track as elf_track
                z, e, _ = elf_track(T0, z0s[i], rng.uniform(-1, 1), rng, t_dead=T_DEAD)
            else:
                z, e = track_deposits(T0, z0s[i])
            zs.append(z); es.append(e)
    if not zs:
        continue
    z = np.concatenate(zs); e = np.concatenate(es)
    n_i = rng.poisson(e / EPS)                                    # pairs per step (Fano ~0.12 neglected per step: conservative spread)
    for p, f in PROFILES.items():
        k = int(rng.binomial(n_i, np.where(z < 0, 0.0, np.clip(f(z), 0, 1))).sum())   # dead coating: no collection
        if k <= KMAX:
            hist[p][k] += 1
    if (i + 1) % 100000 == 0:
        print(f'{i+1} decays', flush=True)
scale = PB / NDEC
out = dict(n_decays=NDEC, rate_per_kg_year=PB, k=list(range(KMAX + 1)), tracks={p: (h * scale).tolist() for p, h in hist.items()},
           tracks_stat_err={p: (np.sqrt(h) * scale).tolist() for p, h in hist.items()})
# point model for the same profiles (as used so far), for comparison
from dmtargets.pcc_background import pcc_ne_spectrum_profile   # noqa: E402
pt = {'linear3.1': lambda e: 3.1 * e, 'phys': g['z_of_eta']}
if PSET in PSET_FILE:
    pt = {m: (lambda e, _p=np.maximum.accumulate(np.array(_c['cce'][m])): np.interp(e, _p + 1e-12 * np.arange(len(_p)), _zc)) for m in _c['cce']}
src = [dict(kind='surface', rate_per_kg_year=PB, lambda_um=LAM, E_lo_eV=1000.0, E_hi_eV=60000.0)]
out['points'] = {p: pcc_ne_spectrum_profile(src, f, kmax=KMAX, nE=60)['total'].tolist() for p, f in pt.items()}
out['model'] = MODEL
json.dump(out, open(os.path.join(OUTD, f'pcc_track_mc{SFX}.json'), 'w'), indent=1)
bulk = pcc_ne_spectrum([dict(kind='bulk', rate_per_kg_year_keV=1.0, E_lo_eV=50.0, E_hi_eV=20000.0)], w_um=3.1, kmax=KMAX)['total']
for p, h in hist.items():
    write_template(os.path.join(OUTD, f'pcc_template_pb210_track{SFX}_{p}.csv'), dict(k=np.arange(KMAX + 1), total=h * scale + bulk))
for p in PROFILES:
    t = np.array(out['tracks'][p]); er = np.array(out['tracks_stat_err'][p])
    line = f'{p:16s} tracks k=1..5 sum {t[1:6].sum():.3g} +- {np.sqrt((er[1:6]**2).sum()):.2g};  k=1,2,5,10,20: ' + ', '.join(f'{t[k]:.3g}' for k in (1, 2, 5, 10, 20))
    if p in out['points']:
        q = np.array(out['points'][p]); line += f'  | points 1..5 sum {q[1:6].sum():.3g}'
    print(line, flush=True)
