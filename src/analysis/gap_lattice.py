"""Lattice-constant update of the ab initio gap, applied linearly to finished results (2026-12-18, doc sec. 8o).

The whole chain (band tables, loss package, E_g) was built at E_g^ab(T) of si_gap_abinitio.json, whose error contains the
LDA/PBE lattice bracket (0.0374 eV of 0.0628 eV at 135 K). si_lattice_abinitio.py (RPA static lattice + QHA) replaces that
bracket and writes gap_update[by_T][T] = {shift_Eg, sigma_old, sigma_new, sigma_ratio, valid_linear}. Every quantity X was
also computed on the +-1 sigma_old chains (DMT_EG_NSIGMA = +-1), so to first order

    X(E_g^new) = X_c + (shift_Eg / sigma_old) * (X_p1 - X_m1) / 2,      gap error on X = sigma_ratio * |X_p1 - X_m1| / 2.

Valid while |shift_Eg| <= sigma_old (inside the bracket the chains span; flag valid_linear); outside, the chain must be rebuilt at
the new gap (raise). Before the lattice table exists: shift 0, ratio 1 (the result is exactly the old one) and status 'pending'.
"""
import json
import os

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
LAT = os.path.join(ROOT, 'data', 'si_ionization', 'si_lattice_abinitio.json')


def update(T):
    """-> dict(nsig=shift/sigma_old, ratio=sigma_new/sigma_old, status, ...) at temperature T (K), interpolated in T."""
    if os.environ.get('DMT_LATTICE_GAP', '1') in ('0', '') or not os.path.exists(LAT):
        return dict(nsig=0.0, ratio=1.0, status='pending' if not os.path.exists(LAT) else 'off')
    g = json.load(open(LAT)).get('gap_update')
    if not g:
        return dict(nsig=0.0, ratio=1.0, status='pending (lattice table incomplete)')
    Ts = sorted(g['by_T'], key=float); x = np.array([float(t) for t in Ts])
    row = {k: float(np.interp(float(T), x, [g['by_T'][t][k] for t in Ts])) for k in ('shift_Eg', 'sigma_old', 'sigma_new', 'sigma_ratio')}
    nsig = row['shift_Eg'] / row['sigma_old']
    if abs(nsig) > 1.0:
        raise RuntimeError(f'lattice gap shift {row["shift_Eg"]:+.4f} eV at {T} K is outside the +-1 sigma chains: rebuild the chain')
    return dict(nsig=nsig, ratio=row['sigma_ratio'], status='applied', **row)


def apply(xc, xp1, xm1, T):
    """(central shifted, gap error) for arrays on the central / +1 sigma / -1 sigma chains."""
    u = update(T); xc, xp1, xm1 = (np.asarray(v, float) for v in (xc, xp1, xm1))
    half = (xp1 - xm1) / 2
    return xc + u['nsig'] * half, u['ratio'] * np.abs(half), u
