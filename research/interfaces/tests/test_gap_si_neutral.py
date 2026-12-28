import os
import sys

import numpy as np
import pytest
from ase import Atoms
from ase.neighborlist import neighbor_list

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'dft'))
import gap_si_neutral as G  # noqa: E402


@pytest.mark.parametrize('variant', ['V', 'III'])
def test_cell(variant):
    L, sym, frac, plane = G.cell(variant); a = Atoms(sym, scaled_positions=frac, cell=L, pbc=True); q = np.array([{'Si': 0, 'Ga': -1, 'P': 1}[s] for s in sym])
    assert len(sym) == 80 and q.sum() == 0 and sym.count('Si') == 36
    i, j, d = neighbor_list('ijd', a, 2.6); assert (np.bincount(i) == 4).all() and np.allclose(d, G.C.A_SI * 3 ** .5 / 4)
    pair = {tuple(sorted((sym[m], sym[n]))) for m, n in zip(i, j)}; assert ('Ga', 'Ga') not in pair and ('P', 'P') not in pair
    s = np.array([q[plane == p].mean() for p in range(20)]); f = np.cumsum(s)            # field behind each plane, starting inside silicon
    assert f[-1] == pytest.approx(0) and abs(f[8:18].reshape(-1, 2).mean()) < 1e-9        # no field in the film
    v = -np.concatenate([[0], np.cumsum(f)[:-1]]); m = range(10, 16)
    assert np.mean([(v[k] + v[k + 1]) / 2 for k in m]) == pytest.approx(0)                # and no step against silicon
    foreign = [k for k in np.where(np.isin(plane, G.CONTACT))[0] if (sym[k] == 'Si') == (plane[k] in (8, 18))]; assert len(foreign) == 4
    assert not any(n in foreign for m, n in zip(i, j) if m in foreign)                     # the foreign atoms do not touch


def test_line_up():
    _, sym, _, plane = G.cell('V'); s = np.array(sym); V = np.where(s == 'Ga', 1., np.where(s == 'P', 2., 3.)); V[plane > 8] += .4; V[np.isin(plane, (0, 1, 5, 6) + G.CONTACT)] += 9
    d, by, ev = G.line_up(sym, plane, V, dict(Ev=5., Vcat=1., Van=2.), dict(Ev=5.7, Vcat=3.)); assert d == pytest.approx(-.3) and by == pytest.approx([-.3, -.3]) and ev == pytest.approx(5.7)
