"""210Bi (daughter of 210Pb, same activity in equilibrium, T1/2 = 5.0 d) as a back-surface PCC source (2026-11-26).

210Bi decays beta- (Q = 1162 keV) days after the parent decay, so its decays are SEPARATE events at the 210Pb rate. Most electrons go deep
and give large, fully collected events, but outward-going ones leave a small deposit in the lossy layer before escaping (the mechanism
found for 210Pb). Transport: Joy single-scattering MC (dmtargets.electron_mc), tracks stopped once deeper than Z_STOP = 20 um (all the
remaining energy is then collected: k >> 30). Spectrum: allowed shape times the MEASURED shape factor of this first-forbidden
non-unique transition, S(W) = 1 - 0.4363 W + 0.0523 W^2 (arXiv:2005.08481; default since 2026-11-27, audit O3: mean 347 instead of
423 keV, 1.5x more electrons below 100 keV); BI_SHAPE=allowed reproduces the earlier runs.
210Po (alpha 5.3 MeV + 103 keV recoil) is not simulated: whichever way the alpha goes, the event collects far more than 20 electrons (an
inward alpha deposits MeV; an outward alpha still loses tens-hundreds of keV crossing the lossy layer in the same event as the recoil).
Output: data/pcc/pcc_bi210_mc{_<src>}.json (feed per bin k = 0..30, counts/kg-yr) and the combined 210Pb + 210Bi templates
data/pcc/pcc_template_pbbi_track_joy{_<src>}_<profile>.csv.
"""
import json, os, sys
import numpy as np
R = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..')); sys.path.insert(0, os.path.join(R, 'src'))
OUTD = os.environ.get('DMT_PCC_OUT') or os.path.join(R, 'data', 'pcc')   # results dir (smoke tests write elsewhere)
from dmtargets.electron_mc import track                       # noqa: E402
from dmtargets.pcc_background import gumbel_profile, write_template   # noqa: E402
from dmtargets.cce_models import FE55_SI_UM   # noqa: E402
rng = np.random.default_rng(210)
PB = 56e-9 * 86400 * 38.0 / (2.33 * 38.0 * 0.0675 / 1000.0) * 365.25
EPS, LAM, NDEC, Z_STOP = 3.75, 3.0, int(os.environ.get('NDEC', 100000)), 20.0
SRC = os.environ.get('PB_SOURCE', 'si'); T_DEAD = float(os.environ.get('T_DEAD_UM', 0.9)) if SRC != 'si' else 0.0
PSET = os.environ.get('PROFILE_SET', 'std')            # as pcc_track_mc.py: std | cce | ppc | h4 | pdiff
SHAPE = os.environ.get('BI_SHAPE', 'measured')          # 'measured' (default since 2026-11-27, audit item O3) | 'allowed' (earlier runs)
SFX = ('' if SRC == 'si' else '_' + SRC) + ('' if PSET == 'std' else '_' + PSET) + \
      ('' if SRC == 'si' or T_DEAD == 0.9 else f'_dead{T_DEAD:g}')
g = gumbel_profile(*FE55_SI_UM)          # Fe-55 points from the outer surface -> z' below the poly/Si interface
eta_g = lambda z, fl=0.0: fl + (1 - fl) * (1 - np.exp(-np.exp((z - g['mu']) / g['beta'])))
PROFILES = {'linear3.1': lambda z: np.clip(z / 3.1, 0, 1), 'phys': eta_g, 'phys_floor0.01': lambda z: eta_g(z, 0.01),
            'phys_floor0.03': lambda z: eta_g(z, 0.03)}
PSET_FILE = {'cce': 'cce_models.json', 'ppc': 'cce_ppc.json', 'h4': 'cce_h4_manybody.json', 'pdiff': 'cce_pdiff.json'}
if PSET in PSET_FILE:
    _c = json.load(open(os.path.join(R, 'data', 'pcc', PSET_FILE[PSET])))
    _zc = np.array(_c['z_um'])
    PROFILES = {m: (lambda zz, _p=np.array(_c['cce'][m]): np.interp(zz, _zc, _p, right=1.0)) for m in _c['cce']}


def beta_sample(Q, n, Zd=84):
    T = np.linspace(0.5, Q - 0.5, 4000); me = 511.0
    E = T + me; p = np.sqrt(E ** 2 - me ** 2); es = Zd * 0.0072973525693 * E / p
    F = 2 * np.pi * es / (1 - np.exp(-2 * np.pi * es)); w = p * E * (Q - T) ** 2 * F
    if SHAPE == 'measured':        # first-forbidden non-unique 1- -> 0+: measured shape factor S(W) = 1 - 0.4363 W + 0.0523 W^2
        W = E / me                 # (W = total energy / m_e c^2; Si(Li) spectrometer, arXiv:2005.08481, agrees with Grau Carles 1996)
        w = w * (1 - 0.4363 * W + 0.0523 * W ** 2)
    c = np.cumsum(w); c /= c[-1]
    return np.interp(rng.random(n), c, T)


def track_cut(T0, z0):
    """Joy track, stopped at Z_STOP (rest deposited there, fully collected)."""
    zs, es, _ = track(T0, z0, rng.uniform(-1, 1), rng, t_dead=T_DEAD, max_steps=5000)
    return zs, es


T = beta_sample(1162.0, NDEC)
z0s = rng.exponential(LAM, NDEC) if SRC == 'si' else (rng.uniform(-T_DEAD, 0, NDEC) if SRC == 'coating' else np.full(NDEC, -T_DEAD + 1e-4))
KMAX = 30
hist = {p: np.zeros(KMAX + 1) for p in PROFILES}
for i in range(NDEC):
    z, e = track_cut(T[i], z0s[i])
    deep = z > Z_STOP
    if deep.any():                                              # beyond Z_STOP: fully collected, already > KMAX electrons
        continue
    n_i = rng.poisson(e / EPS)
    for p, f in PROFILES.items():
        k = int(rng.binomial(n_i, np.where(z < 0, 0.0, np.clip(f(z), 0, 1))).sum())
        if k <= KMAX:
            hist[p][k] += 1
    if (i + 1) % 20000 == 0:
        print(f'{i+1} decays', flush=True)
scale = PB / NDEC
out = dict(n_decays=NDEC, source=SRC, shape=SHAPE, k=list(range(KMAX + 1)), bi210={p: (h * scale).tolist() for p, h in hist.items()},
           bi210_stat_err={p: (np.sqrt(h) * scale).tolist() for p, h in hist.items()})
json.dump(out, open(os.path.join(OUTD, f'pcc_bi210_mc{SFX}.json'), 'w'), indent=1)
pb = json.load(open(os.path.join(OUTD, f'pcc_track_mc_joy{SFX}.json')))
for p in PROFILES:
    tb = np.array(out['bi210'][p]); tp = np.array(pb['tracks'][p])
    print(f'{SRC:7s} {p:15s} 210Bi feed k 1-5: {tb[1:6].sum():.3g}  (210Pb {tp[1:6].sum():.3g}); k=1,2,5,10,20: ' + ', '.join(f'{tb[k]:.3g}' for k in (1, 2, 5, 10, 20)), flush=True)
    pbt = np.loadtxt(os.path.join(OUTD, f'pcc_template_pb210_track_joy{SFX}_{p}.csv'), delimiter=',', comments='#')
    ks = pbt[:, 0].astype(int)
    write_template(os.path.join(OUTD, f'pcc_template_pbbi_track_joy{SFX}_{p}.csv'), dict(k=ks, total=pbt[:, 1] + tb[ks]))
