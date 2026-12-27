import os
import sys
from collections import Counter

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'dft'))
C = pytest.importorskip('cufes2')


def neighbours(cell, frac, rmax):
    f = np.array(frac); S = np.array(np.meshgrid(*[range(-2, 3)] * 3)).reshape(3, -1).T
    d = np.linalg.norm(((f[:, None, None] - f[None, :, None]) + S[None, None]) @ cell, axis=-1)
    return [[(j, d[i, j, k]) for j in range(len(f)) for k in range(len(S)) if .1 < d[i, j, k] < rmax] for i in range(len(f))]


def test_own_cell_is_antiferromagnetic_chalcopyrite():
    cell, sym, frac = C.own_cell()
    assert Counter(sym) == {'Cu': 2, 'Fe1': 1, 'Fe2': 1, 'S': 4}
    for i, nb in enumerate(neighbours(cell, frac, 2.6)):
        assert len(nb) == 4
        if sym[i] == 'S':
            assert Counter(sym[j] for j, _ in nb) == {'Cu': 2, 'Fe1': 1, 'Fe2': 1}       # the two Fe next to one S have opposite spins


def test_cubic_frame_gives_the_same_order():
    sym, frac, _ = C.zincblende(np.array([.5, .5, 1.]), lambda p: True)
    assert Counter(sym) == {'Cu': 2, 'Fe1': 1, 'Fe2': 1, 'S': 4}
    cell = C.A_SI * np.array([C.T1, C.T2, [.5, .5, 1.]])
    for i, nb in enumerate(neighbours(cell, frac, 2.6)):
        assert len(nb) == 4
        if sym[i] == 'S':
            assert Counter(sym[j] for j, _ in nb) == {'Cu': 2, 'Fe1': 1, 'Fe2': 1}


def test_superlattice_bonds_planes_and_charge():
    cell, sym, frac, plane = C.superlattice(0.96)
    assert len(sym) == 32 and Counter(plane) == {p: 4 for p in range(8)}
    an = np.array([s in ('S', 'P') for s in sym])
    val = {'Cu': 1, 'Fe1': 3, 'Fe2': 3, 'S': 6, 'Ga': 3, 'P': 5}
    assert sum(val[s] for s in sym) == 8 * len(sym) / 2                                   # closed shell
    for p in range(8):
        assert an[plane == p].sum() == 2                                                  # as many anions as cations in each plane
    nb = neighbours(cell, frac, 2.55)
    assert all(len(n) == 4 for n in nb) and all(an[i] != an[j] for i, n in enumerate(nb) for j, _ in n)


def test_offset_arithmetic():
    b = dict(Ev=1.0, Vcat=-10., Van=-20.)
    r = dict(U=3.0, own_U3=dict(b, Ev=1.2), str=b, GaP=dict(Ev=0.5, Vcat=-10., Van=-20.),
             sl=dict(plane=[1, 1, 5, 5], sym=['Cu', 'S', 'Ga', 'P'], V=[-9.7, -19.7, -10., -20.]))
    o = C.offset(r, 4, 4)
    assert o['strained'] == pytest.approx(0.8) and o['own_lattice'] == pytest.approx(1.0)


def test_site_potentials_match_the_orthorhombic_version_and_a_skewed_cell():
    from ase import Atoms
    f = lambda c, n: np.stack(np.meshgrid(*[np.arange(k) / k for k in n], indexing='ij'), -1) @ c      # noqa: E731
    c = np.diag([4., 5., 6.]); n = (12, 15, 18); at = Atoms('Si2', scaled_positions=[(.1, .2, .3), (.6, .1, .9)], cell=c, pbc=True)
    r = f(c, n); pot = np.cos(2 * np.pi * r[..., 0] / 4) + .3 * np.sin(2 * np.pi * (r[..., 1] / 5 + r[..., 2] / 6))
    assert np.allclose(C.site_potentials(pot, at), C.Q.site_potentials(pot, at))
    c2 = np.array([[4., 0, 0], [4., 5., 0], [0, 0, 6.]])                                                # same lattice, other vectors
    r = f(c2, n); pot2 = np.cos(2 * np.pi * r[..., 0] / 4) + .3 * np.sin(2 * np.pi * (r[..., 1] / 5 + r[..., 2] / 6))
    at2 = Atoms('Si2', positions=at.positions, cell=c2, pbc=True)
    assert np.allclose(C.site_potentials(pot2, at2), C.site_potentials(pot, at), atol=1e-6)


def test_resume_keeps_the_last_positions(tmp_path):
    out = tmp_path / 'x.out'
    assert C.resume('x', str(tmp_path), 2, 'start') == 'start'
    out.write_text('ATOMIC_POSITIONS (crystal)\nCu 0.1 0.2 0.3\nS 0.4 0.5 0.6\n\n')
    assert C.resume('x', str(tmp_path), 2, 'start') == [[.1, .2, .3], [.4, .5, .6]]
    out.write_text('restarted, no positions yet')
    assert C.resume('x', str(tmp_path), 2, 'start') == [[.1, .2, .3], [.4, .5, .6]]


def test_hybrid_shift():
    h = {'hyb_pbeu': dict(Ev=1.0, gap=.5), 'hyb_pbe': dict(Ev=1.2, gap=.1), 'hyb_hse': dict(Ev=.4, gap=1.7)}
    s = C.hybrid_shift(h, si=-.4)
    assert s['hse'] == pytest.approx(-.2) and s['share'] == pytest.approx(.25) and s['tuned'] == pytest.approx(.4)
    cell, sym, frac = C.own_cell()
    t = C.hybrid(C.text('x', cell, sym, frac, (2, 2, 2), 60, 0, from_file=True).replace(", startingpot='file'", ''), 2, 120.)
    assert "input_dft='hse'" in t and t.count("startingpot='file'") == 1 and 'HUBBARD' not in t and 'tot_magnetization=0' in t
