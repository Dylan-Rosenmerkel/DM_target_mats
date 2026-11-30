"""Shared loaders for the T4 figures (background dielectric constant of SrSn2As2, GPAW r2SCAN RPA).

Data: dft/SrSn2As2/runs/kappa/eps_<run>_<x|z>.csv (columns: omega [eV], NLF Re, NLF Im, LF Re, LF Im) and
kappa_<run>.json written by dft/SrSn2As2/gpaw_eps.py. Tetrahedron runs (kappa_r2scan_expt_k{6,8}_tetra.json) are looked
for in runs/kappa/ and in $GPAW_WORK (default ~/work/SrSn2As2/gpaw); they are used only if present.
"""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..'))
    from dmtargets.paths import expand as dmt_expand
import os, sys, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs  # noqa: E402

ROOT = fs.ROOT
KAPPA_DIR = os.path.join(ROOT, 'dft', 'SrSn2As2', 'runs', 'kappa')
WORK = os.environ.get('GPAW_WORK', dmt_expand('~/work/SrSn2As2/gpaw'))
# fixed categorical order: best estimate first (SERIES[0]), then the others
RUNS = [('r2scan_expt_k8', r'expt. structure, $8^3$'), ('r2scan_k8', r'relaxed, $8^3$'), ('r2scan_k4', r'relaxed, $4^3$')]
TETRA = [('r2scan_expt_k6_tetra', r'expt., $6^3$ tetra'), ('r2scan_expt_k8_tetra', r'expt., $8^3$ tetra')]
COLOR = {'r2scan_expt_k8': fs.SERIES[0], 'r2scan_k8': fs.SERIES[1], 'r2scan_k4': fs.SERIES[2],
         'r2scan_expt_k6_tetra': fs.SERIES[3], 'r2scan_expt_k8_tetra': fs.SERIES[6]}
MARK = {'r2scan_expt_k8': 'o', 'r2scan_k8': 's', 'r2scan_k4': '^', 'r2scan_expt_k6_tetra': 'D', 'r2scan_expt_k8_tetra': 'v'}
WC_PLATEAU = (0.2, 0.4)
WC_REF = 0.3


def find(name):
    for d in (KAPPA_DIR, WORK):
        p = os.path.join(d, name)
        if os.path.exists(p):
            return p
    return None


def spectrum(run, d):
    """omega, eps_NLF (complex), eps_LF (complex) for direction d."""
    p = find(f'eps_{run}_{d}.csv')
    if p is None:
        return None
    a = np.loadtxt(p, delimiter=',')
    return a[:, 0], a[:, 1] + 1j * a[:, 2], a[:, 3] + 1j * a[:, 4]


def kappa_json(run):
    p = find(f'kappa_{run}.json')
    return json.load(open(p)) if p else None


def kappa_bg(w, eps2, wc, wmax=None):
    """1 + (2/pi) int_{wc}^{wmax} eps2/w dw (trapezoid on the GPAW grid, same as gpaw_eps.kappa_bg)."""
    m = (w >= wc) if wmax is None else (w >= wc) & (w <= wmax)
    return float(1 + 2 / np.pi * np.trapezoid(eps2[m] / w[m], w[m]))


def available_tetra():
    return [(r, l) for r, l in TETRA if kappa_json(r) is not None]
