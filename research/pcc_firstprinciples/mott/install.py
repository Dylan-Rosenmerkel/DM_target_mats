"""Install calculated donor statistics (results/donor_mott*.json from donor_mott.py) into cce_models.fermi_eta.

E_d(N) and the localized fraction b(N) replace the empirical 45.5 meV/(1 + (N/3e18)^2) and 1/(1 + (N/6e18)^2.3); the charge
neutrality solve is unchanged. Use: install(cm, 'donor_mott.json'); restore(cm).
Knobs for sensitivity studies (all default to 'as calculated'): Nc300 (conduction-band DOS at 300 K, scaled as T^1.5),
Ed_shift (eV added to E_d(N) where it is > 0), nc_scale (moves the whole Mott transition, b(N) -> b(N / nc_scale)).
"""
from __future__ import annotations

import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, '..', 'results')
KB = 8.617333e-5
NC300 = 2.8e19
_ORIG = {}


def nc_dft():
    """N_c(T) from calc/nc_dft.py (DFT valley box, results/nc_dft.json): log-log interpolation in T; None if not computed."""
    path = os.path.join(RES, 'nc_dft.json')
    if not os.path.exists(path):
        return None
    d = json.load(open(path))['T']
    lt = np.log([float(t) for t in d]); ln = np.log([v['Nc'] for v in d.values()])
    o = np.argsort(lt)
    return lambda T: float(np.exp(np.interp(np.log(T), lt[o], ln[o])))


def tables(name='donor_mott.json'):
    d = json.load(open(os.path.join(RES, name)))
    lN = np.log([r['N'] for r in d['rows']])
    return lN, np.array([r['Ed'] for r in d['rows']]), np.array([r['b'] for r in d['rows']])


def make_fermi_eta(F12, name='donor_mott.json', Nc300='dft', Ed_shift=0.0, nc_scale=1.0, Nc_scale=1.0):
    """Nc300='dft': the calculated N_c(T) (falls back to 2.8e19 (T/300)^1.5 if nc_dft.json is missing); a number: that value
    at 300 K scaled as T^1.5. Nc_scale multiplies either."""
    lN, Ed_t, b_t = tables(name)
    ncf = nc_dft() if Nc300 == 'dft' else None
    if Nc300 == 'dft' and ncf is None:
        Nc300 = NC300

    def fermi_eta(N, T=135.0):
        N = np.asarray(N, float)
        Nc = Nc_scale * (ncf(T) if ncf is not None else Nc300 * (T / 300.0) ** 1.5); kT = KB * T
        x = np.log(np.maximum(N, 1.0))
        Ed = np.interp(x, lN, Ed_t, left=Ed_t[0], right=0.0)
        Ed = np.where(Ed > 0, Ed + Ed_shift, 0.0)
        b = np.interp(x - np.log(nc_scale), lN, b_t, left=1.0, right=0.0)
        lo = np.full_like(N, -60.0); hi = np.full_like(N, 60.0)
        for _ in range(80):
            m = 0.5 * (lo + hi)
            f = Nc * F12(m) - N * (1 - b / (1 + np.exp(np.minimum(-m - Ed / kT, 700)) / 2))
            lo = np.where(f < 0, m, lo); hi = np.where(f >= 0, m, hi)
        return 0.5 * (lo + hi), Nc
    fermi_eta.__F12__ = F12
    return fermi_eta


def original(cm):
    if 'fermi_eta' not in _ORIG:
        _ORIG['fermi_eta'] = cm.fermi_eta
    f0 = _ORIG['fermi_eta']
    f0(np.array([1e18]), 135.0)
    return f0


def install(cm, name='donor_mott.json', **kw):
    f0 = original(cm)
    cm.fermi_eta = make_fermi_eta(f0.__F12__, name, **kw)


def restore(cm):
    if 'fermi_eta' in _ORIG:
        cm.fermi_eta = _ORIG['fermi_eta']
