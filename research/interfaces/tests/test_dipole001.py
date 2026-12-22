import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'dft'))
import qe_dipole001 as C                                     # noqa: E402


def test_neutral_fourfold_and_paired():
    for X in ('Si', 'Ge'):
        for cov in (0, 1, 2):
            c, sym, frac, host = C.cell(X, 'Al', 'P', cov)
            assert len(sym) == 48 and sum(C.VAL[s] for s in sym) == 192
            r = np.array(frac) * np.diag(c); L = np.diag(c); nn = []
            for i in range(48):
                d = r - r[i]; d -= L * np.round(d / L); q = np.linalg.norm(d, axis=1)
                nn.append([sym[j] for j in np.flatnonzero((q > .1) & (q < 2.8))])
            assert all(len(x) == 4 for x in nn)
            for s, x in zip(sym, nn):                        # every donor touches as many acceptors as the coverage: charges sit on neighbours
                if s == 'P':
                    assert x.count('Al') == cov


def test_step_of_a_synthetic_dipole():
    """Two opposite charged sheets at each interface: the macroscopic step must come out with the right size and sign."""
    c, sym, frac, host = C.cell('Ge', 'Al', 'P', 1); Lz = c[2][2]; n = 512; z = np.arange(n) * Lz / n
    zp = np.array([f[2] for f in frac]).reshape(-1, 2).mean(axis=1) * Lz
    lo, hi = 0.5 * (zp[11] + zp[12]), 0.5 * (zp[-2] + zp[-1])
    v = np.where((z > lo) & (z < hi), -0.6, 0.0) + 0.3 * np.cos(2 * np.pi * z / C.D['Si']) * (z < lo - 2)
    r = C.step(v, Lz, frac, host, 'Ge')
    assert abs(r['step'] + 0.6) < 0.02 and r['flat_Si'] < 0.05 and r['flat_X'] < 0.02
    c, sym, frac, host = C.cell('Si', 'Al', 'P', 1); Lz = c[2][2]; z = np.arange(n) * Lz / n
    v = np.where((z > 11.5 * C.D['Si']) & (z < 22.5 * C.D['Si']), -0.6, 0.0)
    assert abs(C.step(v, Lz, frac, host, 'Si')['step'] + 0.6) < 0.02
