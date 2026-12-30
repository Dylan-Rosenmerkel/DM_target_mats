"""G0W0 quasiparticle band energies for the Si cascade: one remap shared by every consumer (completeness item M2, doc sec. 8n).

The G0W0 energies of src/analysis/ii_g0w0.py (data/benchmarks/ii_g0w0.json: plasmon-pole G0W0, bands 0-17, 8^3 grid, PPA
outliers masked) give, per band group, the ratio r = x_QP / x_PBE of kinetic energies measured from the band edges; its bin means
(data/benchmarks/ii_g0w0_kinmap.json, sem 0.001-0.006) are joined by a monotone cubic:

    electron:  x_QP = m_c(x) = x r_c(x)          hole:  x_QP = m_v(x) = x r_v(x)          (m(0) = 0: the edge is the ab initio gap)

(2026-12-18: the anchored global quadratic of ii_g0w0.json 'fits' overstated the near-edge stretch by 1-2 % for electrons and
2-4 % for holes; it is no longer used.) m_c, m_v are checked monotonic in qp_maps(). Orbitals stay PBE: at the G0W0 level the quasiparticle wave
functions of Si are the DFT ones to < 1 % overlap deficit (Hybertsen & Louie, PRB 34, 5390 (1986)), so pair densities, optical and
e-ph matrix elements are kept and only the energies move.

Consumers (each opt-in through abinitio_switch.QPBANDS, i.e. DMT_EXC ending in '_qp'):
  levels()          absolute band energies on a k grid (exact rates, pair spectra, full-band grid, band tables)
  dos()             a DOS on the kinetic-energy axis: g_QP(m(x)) = g(x) / m'(x)
  rate_per_state()  an out-scattering rate tabulated per state vs kinetic energy: states keep their coupling, the final-state
                    density at fixed energy scales as 1 / m'(x), and the state moves to m(x)
"""
from __future__ import annotations

import json
import os

import numpy as np

# beyond the last G0W0 node (electrons 20.0 eV, holes 11.0 eV, i.e. the valence band bottom) the slope relaxes from its end value to 1
# (a constant shift: free-electron-like states) over LAM eV; slope-continuation would compress a 130 eV state by ~24 eV. Only the
# DOS mass and loss-function rates above ~20 eV see this choice.
LAM = 3.0
_KINMAP = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data', 'benchmarks', 'ii_g0w0_kinmap.json')


def qp_maps(path=_KINMAP):
    """{'c': (m, dm), 'v': (m, dm)}: kinetic-energy maps PBE -> QP and their derivatives (vectorised).
    m(x) = x r(x), r = monotone cubic (PCHIP) through the binned G0W0 ratios of ii_g0w0_kinmap.json; r held below the first node
    (m linear at the edge, m(0) = 0 exactly); above the last node the slope relaxes from m'(x_last) to 1 over LAM eV."""
    from scipy.interpolate import PchipInterpolator
    km = json.load(open(path))['maps']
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


def inverse(m, y, xmax=200.0):
    """x with m(x) = y (monotonic m), by interpolation on a fine grid."""
    xs = np.linspace(0.0, xmax, 200001)
    return np.interp(np.asarray(y, float), m(xs), xs)


def levels(E, nv, vbm, cbm, maps=None):
    """Band energies E[..., nb] (absolute, eV) remapped: conduction bands (index >= nv) about cbm, valence about vbm. vbm / cbm are
    the reference edges the consumer uses for kinetic energies (they are kept fixed)."""
    mp = maps or qp_maps()
    E = np.array(E, float, copy=True)
    E[..., nv:] = cbm + mp['c'][0](np.maximum(E[..., nv:] - cbm, 0.0))
    E[..., :nv] = vbm - mp['v'][0](np.maximum(vbm - E[..., :nv], 0.0))
    return E


def dos(x, g, kind, maps=None):
    """DOS g(x) on the kinetic axis x (uniform grid, eV) of electrons (kind 'c') or holes ('v') -> the QP DOS on the same grid."""
    mp = maps or qp_maps()
    m, d = mp[kind]
    x = np.asarray(x, float); g = np.asarray(g, float)
    xp = inverse(m, x)                                      # PBE energy of the state now at x
    return np.interp(xp, x, g, left=0.0, right=0.0) / d(xp)


def rate_per_state(x, r, kind, maps=None):
    """A per-state rate r(x) tabulated at PBE kinetic energies x -> (x_QP, r_QP): r / m'(x) at m(x) (fixed coupling, final-state
    density at fixed energy reduced by the stretch)."""
    mp = maps or qp_maps()
    m, d = mp[kind]
    x = np.asarray(x, float)
    return m(x), np.asarray(r, float) / d(x)


def cascade_inputs(d, tables, maps=None):
    """The energy-only cascade's band inputs on QP bands: DOS dict d (Ev, gv, Ec, gc on uniform kinetic axes) and the EPW table
    function tables(T) -> (Tf, {kind: (E, Gamma_em, Gamma_ab, hw)}). Returns (d_QP, tables_QP)."""
    mp = maps or qp_maps()
    dq = dict(d, gc=dos(d['Ec'], d['gc'], 'c', mp), gv=dos(d['Ev'], d['gv'], 'v', mp))

    def tables_qp(T):
        Tf, tab = tables(T)
        out = {}
        for k, key in ((0, 'c'), (1, 'v')):
            Et, em, ab, hw = (np.asarray(x, float) for x in tab[k])
            Eq, emq = rate_per_state(Et, em, key, mp); _, abq = rate_per_state(Et, ab, key, mp)
            out[k] = (Eq, emq, abq, hw)
        return Tf, out
    return dq, tables_qp
