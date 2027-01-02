"""Gap A(1): electron-current (W2-W4) correction for magnetic-dipole and anapole DM in Si, transferred from QEdark-EFT.

Source of the full-response rates: DEDD (Catena & Urdshals, arXiv:2403.07053, PRD 111 L011702; MIT licence), a feed-forward network
trained on QEdark-EFT (Catena, Emken, Matas, Spaldin, Urdshals arXiv:2105.02233) rates R_i (i = 1-4 e-h pairs; Egap 1.2 eV, eps 3.8 eV,
SHM v0 238, vE 250.5, vesc 544 km/s), which include all five crystal responses W1-W5. QEdark-EFT itself ships no response tables (repo
checked 2026-12-10: only Fortran sources and input decks), so the network weights (data/ext/DEDD/Si.h5) are the only public
full-response output. We evaluate the network with our own numpy forward pass (weights read as data with h5py; their code not run).

Double ratio (cancels the QEdark vs QCDark2 DFT difference, binning and halo normalisation):
    D_w(m, i)  = DEDD(pure-W1 operator with q-weight w) / ours(same operator, unscreened Im eps, their halo and bins)
    W1-only in QEdark-EFT terms = DEDD(pure-W1 part of the model) + D_w * ours(DM-velocity part)
    K(m, i)    = DEDD(full model) / W1-only
  anapole: pure-W1 part = c9 (q^2 weight); DM-velocity part = c8 v_perp^2 (q^0 weight -> D from c1s)
  magnetic dipole: pure-W1 part = c1 + c4 + c6 (all q^0); DM-velocity part = c5 v_perp^2 q^-2 (-> D from c11 long range, q^-2)
Variants for the systematic: (b) pure-W1 part also from ours x D (D_c9 / D_c1); (c) c8 and c5 weighting with D of the neighbouring weight.
Output: gaps/eft/current_correction.json.  Run: python -I gaps/eft/current_correction.py
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
RM = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, RM); sys.path.insert(0, os.path.join(RM, 'audit'))
import h5py   # noqa: E402
from ldm import eft, core   # noqa: E402
from ldm.core import ME, ALPHA   # noqa: E402

DEDD_H5 = os.path.join(RM, 'data', 'ext', 'DEDD', 'Si.h5')
HALO = dict(v0_kms=238., vE_kms=250.5, vesc_kms=544.)
EGAP, EPS = 1.2, 3.8
QREF = ALPHA * ME
ORDER = ['c1', 'c3', 'c4', 'c5', 'c6', 'c7', 'c8', 'c9', 'c10', 'c11', 'c12', 'c13', 'c14', 'c15']
# rescaling of the network inputs (DEDD functions.py: q/me -> 1/137, v -> 1e-3, Eq. 3 of 2403.07053)
_S = dict(c3=137e3, c5=137e3, c6=137. ** 2, c7=1e3, c8=1e3, c9=137., c10=137., c11=137., c12=1e3, c13=137e3, c14=137e3, c15=137e3 * 137)
WEIGHT = np.array([_S.get(k, 1.0) for k in ORDER] * 2)


def _load():
    with h5py.File(DEDD_H5, 'r') as f:
        g = f['model_weights']
        return [(g[f'{n}/{n}/kernel:0'][()], g[f'{n}/{n}/bias:0'][()]) for n in ['dense'] + [f'dense_{i}' for i in range(1, 7)]]


LAYERS = _load()


def dedd(c, m_MeV):
    """Rates [events/kg/yr] in the 1-4 e-h pair bins for couplings c = {('c8','s'): value, ('c5','l'): value, ...} (2403.07053 Eq. 2)."""
    if not 4.0 <= m_MeV <= 1000.0:
        raise ValueError('outside DEDD training range')
    x = np.zeros(28)
    for (k, r), v in c.items():
        x[ORDER.index(k) + (14 if r == 'l' else 0)] = v
    x = x / WEIGHT
    cmax = np.max(abs(x)) * 1.1
    h = np.concatenate([x / cmax, [-2 * np.log(m_MeV / 1e3) / np.log(4.0 / 1e3) + 1]])
    for i, (Wk, b) in enumerate(LAYERS):
        h = h @ Wk + b
        if i < len(LAYERS) - 1:
            h = np.maximum(h, 0.0)
    return np.exp(h[0]) * np.exp(h[1:5]) * cmax ** 2


# ---------------------------------------------------------------------------------------------------- our rates (QCDark2), same bins
RESP = eft.attach_unscreened(core.default_response())
RESP_U = dict(RESP); RESP_U['table'] = RESP['table_unscreened']          # everything unscreened, as in QEdark-EFT
_coeffs0 = eft.coeffs
eft.coeffs = lambda model, m, G=1.0: model if isinstance(model, dict) else _coeffs0(model, m, G)
EDGES = EGAP + EPS * np.arange(5)


def ours(c, m_MeV, resp=RESP_U, mode='dm', dE=0.02):
    """Rates in the same four bins from ldm/eft.py, couplings in the same convention (long range: c (q_ref/q)^2)."""
    cc = {}
    for (k, r), v in c.items():
        cc[k] = (lambda q, v=v: v * QREF ** 2 / q ** 2) if r == 'l' else v
    E = np.arange(EDGES[0] + dE / 2, EDGES[-1], dE)
    R = eft.dRdomega(resp, E, m_MeV * 1e6, cc, halo=HALO, vperp_mode=mode, q_tail='none')   # as run (pre-tail code)
    return np.array([R[(E >= a) & (E < b)].sum() * dE for a, b in zip(EDGES[:-1], EDGES[1:])])


def model_c(model, m_MeV, G):
    """2403.07053 Eqs. 9, 11 (same as eft.coeffs): G = g/Lambda^2 [eV^-2] or g/Lambda [eV^-1]."""
    e, m = eft.E_CHARGE, m_MeV * 1e6
    if model == 'anapole':
        return {('c8', 's'): 8 * e * ME * m * G, ('c9', 's'): -8 * e * ME * m * G}
    return {('c1', 's'): 4 * e * ME * G, ('c4', 's'): 16 * e * m * G, ('c5', 'l'): 16 * e * ME ** 2 * m * G / QREF ** 2,
            ('c6', 'l'): -16 * e * ME ** 2 * m * G / QREF ** 2}


def sub(c, keys):
    return {k: v for k, v in c.items() if k[0] in keys}


MASSES = np.geomspace(4.0, 1000.0, 25)

if __name__ == '__main__':
    out = dict(doc=__doc__.split('Output')[0].strip(), masses_MeV=MASSES.tolist(), bins_eV=EDGES.tolist(), rows={})
    Gs = dict(anapole=1e-18, magnetic_dipole=1e-9)          # 1 GeV^-2, 1 GeV^-1 (rates scale out)
    for m in MASSES:
        r = {}
        unit = 1e-6
        D1 = dedd({('c1', 's'): unit}, m) / ours({('c1', 's'): unit}, m)
        D9 = dedd({('c9', 's'): unit}, m) / ours({('c9', 's'): unit}, m)
        D11l = dedd({('c11', 'l'): unit}, m) / ours({('c11', 'l'): unit}, m)
        D1l = dedd({('c1', 'l'): unit}, m) / ours({('c1', 'l'): unit}, m)
        r['D'] = dict(c1s=D1.tolist(), c9s=D9.tolist(), c11l=D11l.tolist(), c1l=D1l.tolist())
        # consistency of the network with the spin algebra: c4 alone = 3/16 c4^2 W1 = (3/16) x c1 alone at equal coupling
        r['c4_over_c1'] = (dedd({('c4', 's'): unit}, m) / dedd({('c1', 's'): unit}, m)).tolist()
        # anapole
        c = model_c('anapole', m, Gs['anapole'])
        full = dedd(c, m)
        flip = dedd({('c8', 's'): c[('c8', 's')], ('c9', 's'): -c[('c9', 's')]}, m)
        c9 = dedd(sub(c, ['c9']), m); c8 = dedd(sub(c, ['c8']), m)
        o8, o9 = ours(sub(c, ['c8']), m), ours(sub(c, ['c9']), m)
        r['anapole'] = dict(dedd_full=full.tolist(), dedd_flip_sign=flip.tolist(), dedd_c8=c8.tolist(), dedd_c9=c9.tolist(),
                            ours_c8_dm_unscr=o8.tolist(), ours_c9_unscr=o9.tolist(),
                            K=(full / (c9 + D1 * o8)).tolist(), K_b=(full / (D9 * o9 + D1 * o8)).tolist(),
                            K_c=(full / (c9 + D9 * o8)).tolist(), K8_alone=(c8 / (D1 * o8)).tolist())
        # magnetic dipole
        c = model_c('magnetic_dipole', m, Gs['magnetic_dipole'])
        full = dedd(c, m)
        flip = dedd({**c, ('c5', 'l'): -c[('c5', 'l')]}, m)
        w1 = dedd(sub(c, ['c1', 'c4', 'c6']), m); c5 = dedd(sub(c, ['c5']), m)
        o5, oA = ours(sub(c, ['c5']), m), ours(sub(c, ['c1', 'c4', 'c6']), m)
        r['magnetic_dipole'] = dict(dedd_full=full.tolist(), dedd_flip_c5=flip.tolist(), dedd_A=w1.tolist(), dedd_c5=c5.tolist(),
                                    ours_c5_dm_unscr=o5.tolist(), ours_A_unscr=oA.tolist(),
                                    K=(full / (w1 + D11l * o5)).tolist(), K_b=(full / (D1 * oA + D11l * o5)).tolist(),
                                    K_c=(full / (w1 + D1l * o5)).tolist(), K5_alone=(c5 / (D11l * o5)).tolist())
        out['rows'][f'{m:.4g}'] = r
        print(f'm={m:7.3g}  D1={np.round(D1, 2)}  ana K={np.round(r["anapole"]["K"], 2)}  mdm K={np.round(r["magnetic_dipole"]["K"], 2)}'
              f'  c4/c1={np.round(r["c4_over_c1"], 3)}', flush=True)
        json.dump(out, open(os.path.join(HERE, 'current_correction.json'), 'w'), indent=1)
