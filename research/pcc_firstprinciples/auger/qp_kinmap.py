"""G0W0 quasiparticle kinetic-energy maps for the Auger calculation (opt-in AUGER_QP=g0w0 in phonon_auger.py, Dec 19).

Copied from DM_target_mats/src/dmtargets/qp_bands.py (qp_maps, unchanged logic) with its data file
data/benchmarks/ii_g0w0_kinmap.json -> ../data/qp_kinmap_ii_g0w0.json (our own plasmon-pole G0W0 of Si, bands 0-17, 8^3 grid).
x_QP = m(x): kinetic energy from the band edge, PBE -> QP, separately for electrons ('c') and holes ('v'); m(0) = 0, so the gap
stays the one set by the scissor. Orbitals (hence matrix elements) stay PBE, as in qp_bands.py.
"""
import json
import os

import numpy as np

_KINMAP = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data', 'qp_kinmap_ii_g0w0.json')
LAM = 3.0


def qp_maps(path=None):
    """{'c': (m, dm), 'v': (m, dm)}: kinetic-energy maps PBE -> QP and their derivatives (vectorised).
    m(x) = x r(x), r = monotone cubic (PCHIP) through the binned G0W0 ratios of ii_g0w0_kinmap.json; r held below the first node
    (m linear at the edge, m(0) = 0 exactly); above the last node the slope relaxes from m'(x_last) to 1 over LAM eV."""
    from scipy.interpolate import PchipInterpolator
    km = json.load(open(path or _KINMAP))['maps']
    out = {}
    for key in ('c', 'v'):
        X = np.asarray(km[key]['x'], float); R = np.asarray(km[key]['r'], float)
        f = PchipInterpolator(X, R, extrapolate=False); fd = f.derivative()
        x0, xl = X[0], X[-1]
        ml = float(xl * R[-1]); sl = float(R[-1] + xl * fd(xl))

        def r_(x, f=f, x0=x0, xl=xl, R=R):
            return np.where(x < x0, R[0], f(np.clip(x, x0, xl)))

        def m(x, r_=r_, xl=xl, ml=ml, sl=sl):
            x = np.asarray(x, float); t = np.maximum(x - xl, 0.0)
            hi = ml + t + (sl - 1.0) * LAM * (1.0 - np.exp(-t / LAM))
            return np.where(x <= xl, x * r_(x), hi)

        def d(x, r_=r_, fd=fd, x0=x0, xl=xl, sl=sl):
            x = np.asarray(x, float); t = np.maximum(x - xl, 0.0); xc = np.clip(x, x0, xl)
            inner = np.where(x < x0, r_(x), r_(x) + xc * fd(xc))
            return np.where(x <= xl, inner, 1.0 + (sl - 1.0) * np.exp(-t / LAM))
        xs = np.linspace(0.0, xl + 5 * LAM, 4000)
        if (d(xs) <= 0).any() or (np.diff(m(xs)) <= 0).any():
            raise ValueError(f'G0W0 kinetic map {key} not monotonic')
        out[key] = (m, d)
    return out


