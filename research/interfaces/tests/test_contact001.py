import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'dft'))
import qe_contact001 as K                                    # noqa: E402


def test_neutral_and_tetrahedral():
    """As and Ga interlayers give no net bond charge; leaving them out does; every atom keeps four bonds of the intended length."""
    from ase import Atoms
    assert abs(K.bond_excess(['Si'] * 5 + ['S', 'Cd', 'S'])) > 1
    for X in ('CdS', 'CdSe'):
        for lay in ('As', 'Ga'):
            c, s, f = K.cell(X, lay, 6.7 if X == 'CdS' else 7.35)
            at = Atoms(s, cell=c, scaled_positions=f, pbc=True).repeat((3, 3, 1))
            D = at.get_all_distances(mic=True); np.fill_diagonal(D, 9)
            assert (np.sum(D < 2.95, axis=1) == 4).all()
            i = s.index(lay) + 4 * len(s)
            assert abs(sorted(D[i])[0] - min(K.BOND[k] for k in K.BOND if lay in k and ('Si' in k or set(k) & set(K.Q.SPECIES[X])) and set(k) <= {lay, 'Si', 'Cd' if lay == 'As' else K.Q.SPECIES[X][1]})) < 1e-6


def test_lineup_recovers_a_known_step():
    """Synthetic potential: atomic oscillations plus a 0.7 eV step between the two slabs."""
    b = dict(c=6.7, Ev_av=4.0, tr_eps=-0.05)
    c, s, f = K.cell('CdS', 'As', b['c']); L = c[2][2]
    z = np.linspace(0, L, 1200, endpoint=False); zf = np.array([p[2] for p in f]) * L
    v = np.zeros_like(z)
    x = np.array([a in ('Cd', 'S') for a in s])
    lo, hi = zf[x].min(), zf[x].max()
    v += np.where((z > lo) & (z < hi), 0.7 + 3 * np.cos(4 * np.pi * (z - lo) / b['c']), 0.0) + np.where(z < zf[10], 5 * np.cos(2 * np.pi * z / (K.A_SI / 4)), 0.0)
    r = K.lineup(v, L, s, f, b, 4.3)
    assert abs(r['dEv_PBE_natural'] - (0.7 + 4.0 + 0.05 - 4.3)) < 0.02 and max(r['flat_X'], r['flat_Si']) < 0.05
