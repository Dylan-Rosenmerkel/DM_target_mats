"""Ribbons: the strip that is cut, what a run of it says, and the script that computes it."""

import ast

import numpy as np
import pytest
from ase.build import bulk, graphene, mx2

from studio import advisor, edges, estimates, report, result_sections, ribbons, workflow
from studio import structures as S


def layer(at):
    at.pbc = True
    return at


GRAPHENE = layer(graphene(vacuum=6))
BN = layer(graphene('BN', a=2.5, vacuum=6))


def plane(at, name):
    return next(p for p, n in edges.usual(at, S.vacuum_axis(at)) if n == name)


@pytest.mark.parametrize('rows', [1, 4, 7])
@pytest.mark.parametrize(
    'name, period, hydrogen, step', [('zigzag', 2.46, 1, 2.1304), ('armchair', 4.2608, 2, 1.23)]
)
def test_a_graphene_ribbon_has_the_usual_shape(rows, name, period, hydrogen, step):
    r = ribbons.build(GRAPHENE, plane(GRAPHENE, name), rows)
    carbon = r[[a.symbol == 'C' for a in r]]
    assert len(carbon) == 2 * rows and r.info['name'] == name
    assert r.info['period'] == pytest.approx(period, abs=1e-3)
    if name == 'zigzag' or rows > 1:  # one line of pairs alone has more bonds cut
        assert r.info['hydrogen'] == 2 * hydrogen
        i, _, d = S.neighbours(r)
        carbons = np.array([a.symbol == 'C' for a in r])
        bonds = np.bincount(i, minlength=len(r))
        assert (bonds[carbons] == 3).all() and (bonds[~carbons] == 1).all()
        assert np.linalg.norm(d, axis=1).max() < 1.5
    across = {'zigzag': (rows - 1) * step + 0.7101, 'armchair': (rows - 1) * step}[name]
    assert np.ptp(carbon.positions[:, 1]) == pytest.approx(across, abs=1e-3)
    assert r.info['width'] == pytest.approx(across, abs=1e-3)
    assert np.ptp(r.positions[:, 2]) < 1e-9 and S.empty_axes(r) == [1, 2]
    assert ribbons.row_width(GRAPHENE, r.info['plane']) == pytest.approx(step, abs=1e-3)


def test_the_two_edges_of_a_compound():
    r = ribbons.build(BN, plane(BN, 'zigzag'), 4)
    assert sorted(r.info['rims']) == ['B', 'N']
    low, high = ribbons.rim_atoms(r.get_chemical_symbols(), r.positions)
    assert [r[low[0]].symbol, r[high[0]].symbol] == r.info['rims']
    assert ribbons.build(BN, plane(BN, 'armchair'), 4).info['rims'] == ['B, N', 'B, N']
    # the inside keeps the order of the layer: every boron has nitrogen neighbours only
    i, j, _ = S.neighbours(r)
    e = np.array(r.get_chemical_symbols())
    assert not any({e[a], e[b]} == {'B'} or {e[a], e[b]} == {'N'} for a, b in zip(i, j))


def test_a_thick_layer_that_crosses_the_end_of_its_cell():
    at = layer(mx2('MoS2', a=3.18, vacuum=6))
    whole = ribbons.build(at, plane(at, 'zigzag'), 5, cap=False)
    moved = at.copy()
    moved.positions[:, 2] += 0.5 * at.cell[2, 2]
    moved.wrap()
    split = ribbons.build(moved, plane(at, 'zigzag'), 5, cap=False)
    for r in (whole, split):
        assert np.ptp(r.positions[:, 2]) == pytest.approx(np.ptp(at.positions[:, 2]), abs=1e-6)
        assert len(r) == 15 and r.info['hydrogen'] == 0 and r.info['cut_bonds'] == 8
    d = [np.sort(r.get_all_distances(mic=True), axis=None) for r in (whole, split)]
    assert np.allclose(*d, atol=1e-6)


def test_cuts_that_cannot_be_made():
    with pytest.raises(S.StructureError, match='single layer'):
        ribbons.build(bulk('Si'), (1, 0, 0), 4)
    with pytest.raises(S.StructureError, match='hydrogen'):  # two on every atom of a Klein edge
        ribbons.build(GRAPHENE, plane(GRAPHENE, 'zigzag'), 4, where=1)
    assert ribbons.build(GRAPHENE, plane(GRAPHENE, 'zigzag'), 4, where=1, cap=False).info['cut_bonds'] == 4
    with pytest.raises(S.StructureError, match='narrower'):
        ribbons.build(GRAPHENE, plane(GRAPHENE, 'zigzag'), 400)
    with pytest.raises(ValueError, match='last index'):
        ribbons.build(GRAPHENE, (1, 0, 1), 4)


def test_the_moments_start_on_the_two_edges():
    s, x, k = ribbons.ribbon(GRAPHENE, plane(GRAPHENE, 'zigzag'), 6)
    m = np.array(ribbons.start_moments(S.to_dict(s)))
    y = s.positions[:, 1]
    carbon = np.array([a.symbol == 'C' for a in s])
    assert m.sum() == 0 and (m != 0).sum() == 2 and (m[~carbon] == 0).all()
    assert (
        m[np.flatnonzero(carbon)[y[carbon].argmin()]] == 1
        and m[np.flatnonzero(carbon)[y[carbon].argmax()]] == -1
    )
    assert k[1:] == [1, 1] and k[0] > 10


def job(at, name, rows=4, **options):
    s, x, k = ribbons.ribbon(at, plane(at, name), rows)
    p = {
        'functional': 'PBE',
        'engine': 'gpaw',
        'ecut': 400,
        'kpts': k,
        'smearing': 0.05,
        'conv': 1e-6,
        'fmax': 0.03,
    }
    j = {'name': 'test', 'goal': 'ribbon', 'structure': S.to_dict(s), 'params': {**p, 'options': options}}
    return {**j, 'engine': 'gpaw', 'extra': x, 'cores': 1, 'expert': True}


@pytest.mark.parametrize('at, name', [(GRAPHENE, 'zigzag'), (BN, 'zigzag'), (BN, 'armchair')])
@pytest.mark.parametrize('options', [{'edge_moments': True}, {'relax': False}])
def test_the_script(at, name, options):
    j, plan = workflow.prepare(job(at, name, **options))
    text = plan['files']['calc.py']
    ast.parse(text)
    assert ("'dipolelayer': 'xz'" in text) == (at is BN and name == 'zigzag')
    assert text.count("order('") == (3 if options.get('edge_moments') else 1)
    assert ("'relax.log'" in text) == options.get('relax', True)
    assert estimates.estimate(j)['seconds'] > 0


def test_a_ribbon_is_no_crystal_of_molecules():
    r = ribbons.build(GRAPHENE, plane(GRAPHENE, 'armchair'), 7)
    a = advisor.advise(r, 'ribbon')
    assert a['params']['functional'] == 'PBE' and a['params']['kpts'][1:] == [1, 1]
    assert a['params']['kpts'][0] >= 7
    assert not [
        x for x in advisor.validate(r, {**a['params'], 'engine': 'gpaw'}, 'ribbon') if x['level'] == 'error'
    ]
    assert S.path_options(r) == {'pbc': (True, False, False)}


def finished(at, name, energies, moments=None, gap=0.4):
    """A run with these energies above that of its layer and hydrogen: {order: eV}."""
    j = job(at, name, edge_moments=len(energies) > 1)
    s = S.from_dict(j['structure'])
    info = j['extra']['info']
    e = s.get_chemical_symbols()
    low, high = ribbons.rim_atoms(e, s.positions)
    base = info['rows'] * -18.0 + info['hydrogen'] / 2 * -6.7
    runs = []
    for order, extra in energies.items():
        m = np.zeros(len(e))
        if order != 'none' and moments:
            m[low], m[high] = moments, moments * (1 if order == 'parallel' else -1)
        g = {'metal': order == 'none', 'gap': 0.0 if order == 'none' else gap}
        run = {'order': order, 'energy': base + extra, 'gap': g, 'moments': m.tolist()}
        if order != 'none' and moments:
            run['halves'] = [3 * moments, 3 * moments * (1 if order == 'parallel' else -1)]
        runs.append(run)
    k = np.linspace(0, 0.5, 31)
    x = 2 * np.pi / info['period'] * k
    c = 0.5 * np.cos(2 * np.pi * k)
    bands = np.stack(
        [-gap / 2 - 1 + c - 0.5, -gap / 2 - (0.5 - c), gap / 2 + (0.5 - c), gap / 2 + 1.5 - c], axis=1
    )
    share = np.zeros((2, len(k), 4))
    share[0, :, 1], share[1, :, 2] = 0.9, 0.9
    r = {
        'ribbon': {
            'reference': {'layer': -18.0, 'H2': -6.7, 'gap': {'metal': True, 'gap': 0.0}},
            'runs': runs,
            'rims': [low, high],
            'bands': {
                'x': x.tolist(),
                'e': [bands.tolist()] * 2,
                'low': share.tolist(),
                'high': share[::-1].tolist(),
                'first': 0,
                'fermi': 0.0,
            },
        },
        'gap_path': {'metal': False, 'gap': gap, 'vbm': -gap / 2, 'cbm': gap / 2},
        'gap': {'metal': False, 'gap': gap},
        'symbols': e,
        'positions': s.positions.tolist(),
    }
    return j, r


def test_what_a_magnetic_ribbon_says(tmp_path):
    j, r = finished(GRAPHENE, 'zigzag', {'opposite': 1.0, 'parallel': 1.004, 'none': 1.04}, 0.2)
    out = result_sections.sections(j, r, None)
    x = out['extra']['ribbon']
    L = 2 * j['extra']['info']['period']
    assert x['price'] == pytest.approx(1.0 / L) and x['magnetic'] and x['order'] == 'opposite'
    above = {v['order']: v['above'] for v in x['orders']}
    assert above == pytest.approx({'opposite': 0, 'parallel': 2, 'none': 20})  # two edge atoms
    assert x['gap'] == pytest.approx(0.4) and x['at_edge'] == pytest.approx({'filled': 0.9, 'empty': 0.9})
    assert x['profile']['m'][0] == 0.2 and x['profile']['m'][-1] == -0.2
    # two spins, each with one band below and one above the gap: 2 e2/h inside them, nothing in the gap
    E, n = np.array(x['channels']['E']), np.array(x['channels']['n'])
    assert (n[(E > 0.05) & (E < 0.35)] == 0).all() and (n[(E > -0.9) & (E < -0.1)] == 2).all()
    said = {i['label']: i for s in out['sections'] for i in s['items']}
    assert said['Moment of an edge']['value'] == pytest.approx(0.6)
    assert said['Without moments']['value'] == pytest.approx(20) and 'edges' in said['Gap']['note']
    assert ribbons.headline(x) == 'opposite edge moments, gap 0.40 eV'
    text = report.methods(j, r, out['extra'], str(tmp_path))
    assert 'zigzag edges, 4 rows' in text and 'hydrogen molecules' in text and 'dipole' not in text


def test_moments_that_vanish():
    j, r = finished(GRAPHENE, 'armchair', {'opposite': 0.5, 'parallel': 0.5, 'none': 0.5})
    x = result_sections.sections(j, r, None)['extra']['ribbon']
    assert not x['magnetic'] and 'profile' not in x
    assert ribbons.headline(x).startswith('edge 0.059 eV/A')


def test_a_start_that_ends_in_the_other_order():
    """Parallel edges that turned round while the electrons settled are opposite ones."""
    j, r = finished(GRAPHENE, 'zigzag', {'opposite': 1.0, 'parallel': 1.0 - 1e-5}, 0.2)
    r['ribbon']['runs'][1]['moments'] = r['ribbon']['runs'][0]['moments']
    x = ribbons.view(j, r)
    assert x['order'] == 'opposite'


def test_electrons_in_pairs_start_without_moments():
    """The three arrangements as the script asks for them, with a program in the place of GPAW that writes down how it was started."""
    text = workflow.prepare(job(GRAPHENE, 'zigzag', edge_moments=True))[1]['files']['calc.py']
    text = text[text.index('# ---- the ribbon itself') : text.index('# ---- bands along the ribbon')]
    asked = []

    class Program:
        def __init__(self, at):
            self.at, self.moments = at.copy(), at.get_initial_magnetic_moments()
            asked.append(self.moments)

        def get_potential_energy(self, *_, **__):
            return -1.0

        def get_property(self, name, *_, **__):
            return -1.0 if name == 'energy' else np.zeros((len(self.moments), 3))

        def get_forces(self, *_):
            return np.zeros((len(self.moments), 3))

        def get_number_of_spins(self):
            return 2 if self.moments.any() else 1

        def get_magnetic_moments(self):
            return self.moments

        def get_all_electron_density(self, spin, gridrefinement):
            """Every moment on the grid point next to its atom."""
            n = np.zeros((4, 200, 4))
            row = np.rint(self.at.get_scaled_positions()[:, 1] * 200).astype(int) % 200
            np.add.at(n, (0, row, 0), np.maximum(self.moments * (1 - 2 * spin), 0))
            return n * n.size / self.at.get_volume()

        def get_magnetic_moment(self):
            return self.moments.sum()

        def get_number_of_electrons(self):
            return 4

        def get_ibz_k_points(self):
            return [0]

    def attach(at, **_):
        at.calc = Program(at)
        return at.calc

    ribbon_, *_ = ribbons.ribbon(GRAPHENE, plane(GRAPHENE, 'zigzag'), 4)
    space = {
        'np': np,
        'atoms': ribbon_,
        'attach': attach,
        'reference': {},
        'STEPS': 7,
        'KohnShamConvergenceError': ZeroDivisionError,
        'downhill': lambda *a, **k: True,
        **dict.fromkeys(('save', 'progress'), lambda *a, **k: None),
        **dict.fromkeys(('eigenvalues',), lambda c: (0, 0)),
        **dict.fromkeys(('edges', 'fermi_level'), lambda *a: {}),
    }
    exec(text, space)
    opposite, parallel, none = asked[-3:]
    assert opposite.any() and abs(opposite.sum()) < 1e-9 and parallel.sum() > 0.1 and not none.any()
    assert [r['order'] for r in space['runs']] == ['opposite', 'parallel', 'none']
    # each half holds the moments of its own atoms
    y = ribbon_.positions[:, 1]
    lower = y < (y.min() + y.max()) / 2
    for run, m in zip(space['runs'][:2], (opposite, parallel)):
        assert run['halves'] == pytest.approx([m[lower].sum(), m[~lower].sum()]) and max(run['halves']) > 0.1
