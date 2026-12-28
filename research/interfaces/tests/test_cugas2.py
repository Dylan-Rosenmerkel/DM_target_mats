import os
import sys
from collections import Counter

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'dft'))
G = pytest.importorskip('cugas2')


def test_cells_hold_gallium_instead_of_iron():
    cell, sym, frac = G.C.own_cell(*G.P['own'])
    assert Counter(G.ga(sym)) == {'Cu': 2, 'Ga': 2, 'S': 4}
    cell, sym, frac, plane = G.C.superlattice(.96); assert Counter(G.ga(sym)) == {'Cu': 4, 'Ga': 12, 'S': 8, 'P': 8}
    t = G.C.text('x', cell, G.ga(sym), frac, (2, 2, 1), 60, 0)
    assert 'nspin' not in t and 'HUBBARD' not in t and 'ntyp=4' in t


def test_summary():
    r = dict(offset=dict(own_lattice=-.4), hyb_pbe=dict(Ev=5., gap=.8), hyb_hse=dict(Ev=4.3, gap=2.2)); s = G.summary(r)
    assert s['pbe'] == pytest.approx(-.43) and s['hse'] == pytest.approx(-.43 - .7 + .452) and s['measured'] == pytest.approx(-.63)


def test_resume_paths(tmp_path, monkeypatch):
    """The whole sequence with fake pw.x runs: every step stored once, none repeated on a second start."""
    runs = []
    monkeypatch.setattr(G, 'RES', str(tmp_path / 'r.json')); monkeypatch.setattr(G.Q, 'run_pw', lambda t, i, n, w: runs.append(t) or t)
    monkeypatch.setattr(G.Q, 'energy', lambda t: (float(t.split('_')[1]) - .957) ** 2 if t.startswith('str_') else 0.)
    monkeypatch.setattr(G.Q, 'last_positions', lambda t, n: [[0., 0., 0.]] * n); monkeypatch.setattr(G.C, 'edges', lambda t, w: (5., 6.)); monkeypatch.setattr(G.C, 'moment', lambda o: 0.)
    monkeypatch.setattr(G.Q, 'potential_and_atoms', lambda t, w: (G.np.zeros((2, 2, 2)), None)); monkeypatch.setattr(G.C, 'site_potentials', lambda p, a: G.np.zeros(32 if runs[-1] == 'sl' else 8))
    monkeypatch.setattr(G, 'hybrid', lambda i, n, e: i)
    d = tmp_path / 'tmp_hyb_pbe' / 'hyb_pbe.save'; d.mkdir(parents=True); (d / 'charge-density.dat').write_text('x')
    G.main(4, str(tmp_path)); n = list(runs); G.main(4, str(tmp_path))
    assert runs == n == ['own', 'own_ref', 'str_0.94', 'str_0.96', 'str_0.98', 'str_ref', 'hyb_pbe', 'hyb_hse', 'sl'] and G.json.load(open(G.RES))['squeeze'] == pytest.approx(.957)
    assert (tmp_path / 'tmp_hyb_hse' / 'hyb_hse.save' / 'charge-density.dat').exists()


def test_second_pair(monkeypatch):
    for k in ('P', 'RES', 'WORK'):
        monkeypatch.setattr(G, k, getattr(G, k))
    monkeypatch.setattr(G.C, 'A_SI', G.C.A_SI); G.choose('CuInS2')
    cell, sym, frac, plane = G.C.superlattice(.96); sym = G.ga(sym)
    assert Counter(sym) == {'Cu': 4, 'In': 4, 'Zn': 8, 'S': 8, 'Se': 8} and G.RES.endswith('dft_cuins2.json') and G.WORK.endswith('cuins2')
    V = G.np.where(plane >= 4, 1., 0.); ref = dict(Ev=0., Vcat=0., Van=0.)                          # substrate potential 1 eV up
    assert G.C.offset(dict(U=0, sl=dict(plane=plane, V=V, sym=sym), str=ref, GaP=ref, own_U0=ref), 4, 4)['strained'] == pytest.approx(-1.)
    r = dict(offset=dict(own_lattice=.6), hyb_pbe=dict(Ev=5., gap=0.), hyb_hse=dict(Ev=4.3, gap=1.), sub_pbe=dict(Ev=3.), sub_hse=dict(Ev=2.4))
    assert G.summary(r)['hse'] == pytest.approx(.6 - .13 - .7 + .6)
