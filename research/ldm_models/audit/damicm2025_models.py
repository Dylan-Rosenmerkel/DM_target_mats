"""Limits on the report's further models from the published DAMIC-M 2025 data (real data, this work).

Same machinery as validation_recasts.py (which reproduces DAMIC-M's own Migdal limit to 1.13-1.27 and hidden-photon limit to
0.82-1.33) and idm_damicm2025.py: data set D2 (1.257 kg-day), Table-1 pattern counts and backgrounds for 2-4 e-, pattern
efficiencies (38, 65, 79) %, Ramanathan-Kurinsky 100 K charge yield, DAMIC-M halo (238, 250.2, 544 km/s), all bins in one
one-sided profile likelihood with toy-built distribution (no radiogenic-background nuisance). Si response: QCDark2.

Models (the quantity each limit is on):
  hp      Higgs portal, heavy scalar: phonon-aware Migdal + nuclear recoils with IMPACT quenching            sigma_n [cm^2]
  hp_mig  the same, Migdal only (the channel DAMIC-M analysed; check against their published curve)        sigma_n [cm^2]
  edm     electric-dipole DM, |F_DM|^2 = (alpha m_e/q)^2                                                    sigma_e [cm^2]
  fabs    fermionic absorption chi e -> nu e (vector operator)                                              sigma_e [cm^2]
  vec     vector DM absorption (dark photon / B-L / L_e), measured optical constants                         kappa = g_e/e
  alp     ALP DM absorption (axioelectric), measured optical constants                                      g_aee
Output: audit/damicm2025_models.json
Run: python research/ldm_models/audit/damicm2025_models.py
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..')); sys.path.insert(0, HERE)
_ARGS, sys.argv = sys.argv[1:], sys.argv[:1]
from ldm import core, higgs_portal as H, migdal_phonon as MP, fermionic_absorption as FA, absorption as AB   # noqa: E402
import validation_recasts as V   # noqa: E402
import jsonio   # noqa: E402
from ldm import massgrid as MG   # noqa: E402

HALO = V.DAMICM_HALO
SF = MP.LatticeSF()


def lim(E, R):
    if len(E) < 2 or not np.any(R > 0):
        return None
    v = V.damicm_limit(V.bin_rates(E, R, V.rk_probs(E)))
    return float(v[0]) if v else None


def hp(m_MeV, nuclear=True, quench='impact'):
    m = m_MeV * 1e6
    dE = 0.05
    E = np.arange(1.2, 50.0 + 0.5 * dE, dE)
    R = np.zeros_like(E)
    Em, Rm = MP.spectrum(V.resp, m, 1.0, dE=dE, sf=SF, halo=HALO)
    if len(Em):
        R += np.interp(E, Em, Rm, left=0.0, right=0.0)
    if nuclear:
        En, Rn = H.nuclear_ee_spectrum(m, 1.0, dE=dE, halo=HALO, quench=lambda e: H.measured_quenching(e, quench))
        R += np.interp(E, En, Rn, left=0.0, right=0.0)
    return lim(E, R)


def edm(m_MeV):
    E, R = core.spectrum(V.resp, m_MeV * 1e6, halo=HALO, extra_q_weight=lambda q: (core.Q0 / q) ** 2)
    return lim(E, R)


def fabs(m_MeV):
    E, R = FA.spectrum(V.resp, m_MeV * 1e6)
    return lim(E, R)


def absorb(rate_fn, m_eV):
    r = rate_fn(m_eV, 1.0) * V.rk_probs(np.array([m_eV]))[0]
    v = V.damicm_limit(r)
    return float(np.sqrt(v[0])) if v else None


MODELS = dict(
    hp=(np.geomspace(0.4, 1000.0, 19), hp, 'sigma_n [cm^2]'),
    hp_mig=(np.geomspace(0.4, 1000.0, 19), lambda m: hp(m, nuclear=False), 'sigma_n [cm^2]'),
    edm=(np.geomspace(0.4, 1000.0, 19), edm, 'sigma_e [cm^2]'),
    fabs=(np.geomspace(1.2e-3, 20e-3, 13), fabs, 'sigma_e [cm^2]'),
    vec=(np.geomspace(1.5, 48.0, 31) * 1e-6, lambda m: absorb(AB.rate_vector, m * 1e6), 'kappa = g_e/e'),
    alp=(np.geomspace(1.5, 48.0, 31) * 1e-6, lambda m: absorb(AB.rate_pseudoscalar, m * 1e6), 'g_aee'),
)

if __name__ == '__main__':
    # Adaptive mass grid (ldm/massgrid.py): the base grids above are refined until no curve has a sampling kink.
    # Usage: python damicm2025_models.py [model,model,...]   (parallel jobs fill the same json under a lock)
    keys = _ARGS[0].split(',') if _ARGS else list(MODELS)
    f = os.path.join(HERE, 'damicm2025_models.json')
    for k in keys:
        ms0, fn, cpl = MODELS[k]
        ms, vals = MG.refine(fn, ms0, tol=0.03, max_depth=4, thr_ratio=1.05)
        ul = [vals[m] for m in ms]
        print(k, len(ms0), '->', len(ms), 'masses;', ' '.join(f'{m:.3g}:{u:.2e}' for m, u in zip(ms, ul) if u), flush=True)

        def put(d, k=k, ms=ms, ul=ul, cpl=cpl):
            d.setdefault('doc', __doc__.split('Output')[0].strip())
            d.setdefault('models', {})[k] = dict(mchi_MeV=list(ms), UL=ul, coupling=cpl)
        jsonio.update(f, put)
