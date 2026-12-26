import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'dft'))
A = pytest.importorskip('acceptor_levels')


def test_marker_uses_the_high_cutoff_only_if_both_have_it():
    r = {'In': {'D': 23.0}, 'Cd': {'D': 23.3, 'ecut90': {'D': 24.1}}}
    assert A.marker(r, 'Cd') == (pytest.approx(0.456), False)
    r['In']['ecut90'] = {'D': 23.9}
    assert A.marker(r, 'Cd') == (pytest.approx(0.356), True)


def test_start_from_bond_moves_only_the_four_neighbours():
    s = A.cell('In'); t = A.start_from_bond(s, 2.54)
    d = np.sort(t.get_distances(0, range(1, 64), mic=True))
    assert np.allclose(d[:4], 2.54) and (np.abs(t.positions - s.positions).max(axis=1) > 1e-9).sum() == 4


def test_text_cutoff():
    s = A.cell('In')
    assert 'ecutwfc=60.0' in A.text('x', s, 'In', 0, 'scf') and 'ecutwfc=90' in A.text('x', s, 'In', 0, 'scf', 90)


def test_max_force_skips_the_total_force_line():
    """Lines copied from a real pw.x output (the first version stopped at 'Total force')."""
    t = ('     atom    1 type  1   force =     0.00000000    0.00000000    0.00000000\n'
         '     atom    2 type  2   force =    -0.00018148   -0.00018148   -0.00018148\n\n'
         '     Total force =     0.004321     Total SCF correction =     0.000012\n')
    assert A.max_force(t, 2) == pytest.approx(0.00018148 * 3 ** .5 * A.RY / 0.529177, rel=1e-6)
