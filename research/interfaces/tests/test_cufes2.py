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


def test_superlattice001():
    from ase import Atoms
    cell, sym, frac, plane = C.superlattice001(.94)
    a = Atoms([x.rstrip('12') for x in sym], scaled_positions=frac, cell=cell, pbc=True)
    val = {'Cu': 1, 'Fe1': 3, 'Fe2': 3, 'Ga': 3, 'S': 6, 'P': 5}
    assert len(sym) == 32 and sum(val[x] for x in sym) == 8 * 16                        # 8 valence electrons per pair: no charge at the contacts
    assert all(sym.count(x) == n for x, n in (('Cu', 4), ('Fe1', 2), ('Fe2', 2), ('Ga', 8), ('S', 8), ('P', 8)))
    i, j, d = __import__('ase.neighborlist', fromlist=['x']).neighbor_list('ijd', a, 2.9)
    assert (np.bincount(i) == 4).all() and 2.2 < d.min() and d.max() < 2.4
    an = np.array([x in 'SP' for x in sym]); assert (an[i] != an[j]).all()
    near = lambda n: sorted(sym[k].rstrip('12') for k in j[i == n])
    for n in np.where((plane == 3.5) | (plane == 7.5))[0]:
        assert near(n) == ['Cu', 'Fe', 'Ga', 'Ga']                                      # S and P of both contacts see the same neighbours
    for n in np.where(plane == 1.5)[0]:
        assert sorted(sym[k] for k in j[i == n]) == ['Cu', 'Cu', 'Fe1', 'Fe2']          # opposite Fe spins at every S
    b, sb, fb = C.own_cell(C.A_SI, 2 * C.A_SI * .94)
    assert len(sb) == 8 and abs(np.linalg.det(b)) == pytest.approx(C.A_SI ** 3 * .94, rel=1e-6)


def test_offset_planes():
    """Middle planes only, for whole and half-integer plane numbers; a constant step in the potential comes back."""
    cell, sym, frac, plane = C.superlattice001(.94)
    f = plane < 4; an = np.array([x in 'SP' for x in sym]); mid = ((plane >= 1) & (plane <= 2)) | ((plane >= 5) & (plane <= 6))
    V = np.where(f, .7, .2) + np.where(an, 3., 0.) + np.where(mid, 0., 9.)
    ref = dict(Ev=1., Vcat=0., Van=3.)
    o = C.offset(dict(U=2, sl=dict(plane=plane, V=V, sym=sym), str=ref, GaP=ref, own_U2=ref), 4, 4)
    assert o['strained'] == pytest.approx(.5) and o['own_lattice'] == pytest.approx(.5)


def test_minimum():
    assert C.minimum({'0.92': .0009, '0.94': .0001, '0.96': .0001}, .9, .99) == pytest.approx(.95)
    with pytest.raises(ValueError):
        C.minimum({'0.92': -.952, '0.94': -.898, '0.96': -.891}, .9, .99)                # the 60 Ry energies


def test_full_stack():
    from ase import Atoms
    from ase.neighborlist import neighbor_list
    r = C.load(); c = r['c001']
    for cell, sym, frac, plane in (C.full_stack(.92), C.full_start(c, 4, 2, 4)):
        a = Atoms([x.rstrip('12') for x in sym], scaled_positions=frac, cell=cell, pbc=True)
        val = {'Cu': 1, 'Fe1': 3, 'Fe2': 3, 'Ga': 3, 'S': 6, 'P': 5, 'Si': 4}
        assert len(sym) == 48 and sum(val[x] for x in sym) == 8 * 24 and sym.count('Fe1') == sym.count('Fe2') == 2
        i, j, d = neighbor_list('ijd', a, 2.9)
        assert (np.bincount(i) == 4).all() and 2.1 < d.min() and d.max() < 2.5
        near = lambda n: sorted(sym[k].rstrip('12') for k in j[i == n])
        for n in range(48):
            if plane[n] in (3.5, 11.5): assert near(n) == ['Cu', 'Fe', 'Ga', 'Ga'] and sym[n] in 'SP'
            if plane[n] in (5.5, 9.5): assert near(n) == ['Ga', 'Ga', 'Si', 'Si'] and sym[n] in ('P', 'Si')


def test_offset_full():
    cell, sym, frac, plane = C.full_stack(.92); an = np.array([x in 'SP' for x in sym]); f = plane < 4
    mid = ((plane >= 1) & (plane <= 2)) | ((plane >= 7) & (plane <= 8))
    V = np.where(f, .7 + 3. * an, .2) + np.where(mid, 0., 9.)
    g = dict(sl=dict(plane=plane, V=V, sym=sym), Si=dict(Ev=1., Vcat=0., Van=0.))
    c = dict(str=dict(Ev=1., Vcat=0., Van=3.), offset=dict(own_lattice=.1, strained=.12))
    o = C.offset_full(g, c, 4, 2, 4); assert o['strained'] == pytest.approx(.5) and o['own_lattice'] == pytest.approx(.48)


def test_layer_shares():
    _, _, frac, plane = C.full_stack(.92); z = frac[:, 2]; g = np.arange(640) / 640
    near = lambda q: np.exp(-(((g - z[plane == q].mean() + .5) % 1 - .5) / .003) ** 2)
    for q, name in ((0, 'CuFeS2'), (3.5, 'S/P plane'), (11.5, 'S/P plane'), (4.5, 'GaP'), (11, 'GaP'), (5.5, 'P/Si plane'), (9.5, 'P/Si plane'), (6, 'Si at the contact'),
                    (9, 'Si at the contact'), (7.5, 'Si inside')):
        w = C.layer_shares(near(q), z, plane, 4, 2, 4); assert w[name] > .99 and sum(w.values()) == pytest.approx(1, abs=.01)


def test_lifted_stack_is_neutral_with_a_dipole():
    cell, sym, frac, plane = C.lifted001(.922)
    assert Counter(sym) == {'Cu': 4, 'Fe1': 2, 'Fe2': 2, 'S': 6, 'P': 14, 'Ga': 10, 'Si': 2}
    give, need = {'Cu': .25, 'Fe1': .75, 'Fe2': .75, 'Ga': .75, 'Si': 1.}, {'S': 2, 'P': 3}; q = {}
    for i, nb in enumerate(neighbours(cell, frac, 2.7)):
        assert len(nb) == 4 and all((sym[i] in need) != (sym[j] in need) for j, _ in nb)
        if sym[i] in need:
            q.setdefault(plane[i], []).append(sum(give[sym[j]] for j, _ in nb) - need[sym[i]])
    q = {p: np.mean(v) for p, v in q.items()}
    assert sum(q.values()) == pytest.approx(0) and all(abs(q[p] - {3.5: -.25, 9.5: -.25, 4.5: .25, 8.5: .25}.get(p, 0)) < 1e-9 for p in q)      # missing electrons at the film


def test_electron_numbers_match_the_element_files():
    """nbnd is set from ZVAL; Se was entered with 6 instead of 16 electrons (2026-12-28) and pw.x stopped with too few bands."""
    import re
    d = C.Q.env()[2]
    if not os.path.exists(os.path.join(d, 'Se.upf')):
        pytest.skip('element files not installed')
    for e, z in C.ZVAL.items():
        t = open(os.path.join(d, e.rstrip('12') + '.upf'), errors='ignore').read()
        assert float(re.search(r'z_valence\s*=\s*"\s*([\d.Ee+-]+)', t).group(1)) == z, e


def test_mass_input_and_fit():
    cell, sym, frac = C.own_cell(); t = C.k_input('x', cell, sym, frac, np.linalg.inv(cell).T, 2.0)
    assert 'K_POINTS crystal\n3\n 1.00000000 0.00000000 0.00000000 1\n' in t and 'nosym' in t and t.rstrip().endswith('Fe2-3d 2.0')
    rng = np.random.default_rng(0); k0 = np.array([0, .1, 0]); k = k0 + rng.uniform(-.01, .01, (13, 3)); q = 2 * np.pi * (k - k0)
    e = 1 - 3.80998 * (q ** 2 / np.array([.5, 1., 3.])).sum(1)
    assert C.inverse_masses(k, e, k0) == pytest.approx([-.5, -1., -3.], rel=1e-6)


def test_optics():
    a, b = C.optics_inputs(2.0); assert 'nbnd=90, nosym=.true., noinv=.true.' in a and "calculation='nscf'" in a and "prefix='optics'" in b
    n, kap = 3., .1; o = dict(E=[0., 5.], e1=[n * n - kap * kap] * 2, e2=[2 * n * kap] * 2, gap=.55)
    assert C.absorption(o, 1.0) == pytest.approx(4 * np.pi * kap / 1.23984e-4, rel=1e-4)
