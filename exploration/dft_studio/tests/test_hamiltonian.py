"""Hamiltonians that people write themselves: known models with known answers, the gallery, the workbench and a whole run."""

import json
import os
import re
import subprocess
import sys

import numpy as np
import pytest

from studio import config, curvature, own, own_hamiltonians, report, runner, server, server_answers, workflow
from studio import structures as S
from studio.hamiltonian import SIGMA, Hamiltonian

A = 2.46
CELL = [[A, 0], [A / 2, A * 3**0.5 / 2]]
MOS2 = 'example-MoS2-berry'
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def turn(d):
    """+1 for a step between second neighbours that turns one way round the hexagon, -1 for the other."""
    angle = np.degrees(np.arctan2(d[1], d[0])) % 120
    return 1 if min(angle, 120 - angle) < 1 else -1


def honeycomb(mass=0.0, flux=0.0, phase=np.pi / 2, spin=False):
    """Haldane's model; the cell has A and B at (1/3, 1/3) and (2/3, 2/3)."""
    h = Hamiltonian(CELL, [('A', (1 / 3, 1 / 3)), ('B', (2 / 3, 2 / 3))], spin=spin)
    h.pairs(lambda d, a, b: -2.7 if a != b else 0, 1.5).onsite(mass, 'A').onsite(-mass, 'B')
    if flux:
        side = {'A': 1, 'B': -1}
        h.pairs(lambda d, a, b: flux * np.exp(1j * phase * turn(d) * side[a]) if a == b else 0, 2.5)
    return h


def kane_mele(mass, coupling, rashba=0.0):
    h, side = honeycomb(mass, spin=True), {'A': 1, 'B': -1}

    def term(d, a, b):
        if a != b:
            return (
                1j * rashba * (SIGMA[0] * d[1] - SIGMA[1] * d[0]) if np.linalg.norm(d) < 1.5 else 0 * SIGMA[0]
            )
        return 1j * coupling * turn(d) * side[a] * SIGMA[2]

    return h.pairs(term, 2.5)


def dimers(inside, between):
    h = Hamiltonian([[1.0]], [('A', 0.0), ('B', 0.5)])
    return h.hop(inside, 'A', 'B').hop(between, 'B', 'A', (1,))


def kitaev(level):
    h = Hamiltonian([[1.0]], [('a', 0.0)], filled=0).hop(-1.0, 'a', 'a', (1,))
    return h.superconductor(lambda d, a, b: 0.5 * np.sign(d[0]), level=level, reach=1.1)


def square():
    h = Hamiltonian([[1.0, 0], [0, 1.0]], [('s', (0, 0))], filled=0.5)
    return h.hop(-1, 's', 's', (1, 0)).hop(-1, 's', 's', (0, 1))


def random_momenta(n=5, layer=True):
    return np.random.default_rng(0).random((n, 3)) * [1, 1, 0 if layer else 1]


# ---------------------------------------------------------------- bands
def test_graphene():
    h = honeycomb()
    assert h.bands([[0, 0, 0]])[0] == pytest.approx([-8.1, 8.1])
    assert np.abs(h.bands([[1 / 3, 2 / 3, 0]])).max() < 1e-12
    x = h.edges()
    assert abs(x['gap']) < h.closed()
    assert dimers(-1, -0.4).gap() == pytest.approx(1.2)


def test_operations_keep_the_energies():
    k = random_momenta()
    h = honeycomb(0.3, 0.1, 1.0)
    e = h.bands(k)
    folded = [h.bands((k * [2, 3, 1] + [i, j, 0]) / [2, 3, 1]) for i in range(2) for j in range(3)]
    big = honeycomb(0.3, 0.1, 1.0).supercell(2, 3)
    assert np.allclose(big.bands(k * [2, 3, 1]), np.sort(np.concatenate(folded, 1), 1))
    split = honeycomb(0.3, 0.1, 1.0).zeeman((0.1, 0.2, 0.2))
    assert np.allclose(split.bands(k), np.sort(np.concatenate([e - 0.3, e + 0.3], 1), 1))
    # the same model from its formula in k
    inverse = np.linalg.inv(2 * np.pi * np.linalg.inv(h.cell).T)
    other = Hamiltonian(CELL, [('A', (1 / 3, 1 / 3)), ('B', (2 / 3, 2 / 3))])
    assert np.allclose(other.momentum(lambda q: h.matrix(q @ inverse)).bands(k), e)
    assert honeycomb().strain(0.01).bands([[0, 0, 0]])[0, 1] == pytest.approx(8.1 / 1.01**2)


def test_a_model_survives_its_file(tmp_path):
    k, h = random_momenta(), kane_mele(0.1, 0.06, 0.05).note('A sentence')
    h.superconductor(0.05, level=0.4)
    h.save(tmp_path / 'x.npz')
    again = Hamiltonian.load(tmp_path / 'x.npz')
    assert np.allclose(again.bands(k), h.bands(k))
    assert (again.names, again.notes, again.paired, again.moved) == (h.names, ['A sentence'], True, 0.4)


@pytest.mark.parametrize(
    'make, says',
    [
        (lambda: Hamiltonian(CELL, []), 'at least one orbital'),
        (lambda: honeycomb().hop(1, 'A', 'C'), 'no orbital "C"'),
        (lambda: dimers(1, 1).hop(1, 'A', 'B', (0, 1)), 'does not repeat'),
        (lambda: honeycomb().momentum(lambda k: [[k[0]]]), 'must have 2 rows'),
        (lambda: Hamiltonian([[1.0]], [('a', 0)]).momentum(lambda k: [[k[0]]]), 'does not repeat'),
        (lambda: kitaev(1).superconductor(0.1), 'electrons and holes already'),
        (lambda: honeycomb().hop(np.nan, 'A', 'B'), 'not a number'),
    ],
)
def test_mistakes_are_named(make, says):
    with pytest.raises(ValueError, match=says):
        make()


# ---------------------------------------------------------------- phases
@pytest.mark.parametrize(
    'mass, flux, gap, chern', [(0, 0.1, 1.0392, -1), (1, 0.1, 0.9608, 0), (0, -0.1, 1.0392, 1)]
)
def test_haldane(mass, flux, gap, chern):
    h = honeycomb(mass, flux)
    assert h.gap() == pytest.approx(gap, abs=1e-4)  # |2 m +- 6 sqrt(3) t2|
    assert h.chern() == chern and h.reversal() is False
    assert curvature.chern(curvature.of(h), 1) == pytest.approx(chern, abs=0.02)


def test_the_sign_of_a_chern_number_is_the_way_the_electrons_run():
    """Clockwise seen from +z when it is positive: along +x at the rim with the high y."""
    strip = honeycomb(0, -0.1).cut(1, 16)
    k = np.zeros((401, 3))
    k[:, 0] = np.arange(401) / 400
    e, v = np.linalg.eigh(strip.matrix(k))
    y = (strip.at @ strip.cell)[:, 1]
    high = (np.abs(v) ** 2 * (y > y.max() - 4)[None, :, None]).sum(1) > 0.5
    up = (e[:-1] < 0.05) & (e[1:] > 0.05) & high[:-1]
    down = (e[:-1] > 0.05) & (e[1:] < 0.05) & high[:-1]
    assert honeycomb(0, -0.1).chern() == 1
    assert up.sum() - down.sum() == 1


def test_kane_and_mele():
    h = kane_mele(0.1, 0.06, 0.05)
    assert h.reversal() is True and h.z2() == 1
    assert kane_mele(0.6, 0.06, 0.05).z2() == 0
    assert kane_mele(0.1, 0.06, 0.05).zeeman((0, 0, 0.05)).reversal() is False


def test_phases_hold_close_to_where_the_gap_closes():
    """The known borders of both models. A fixed grid of momenta gave the wrong side up to 0.07 eV from them."""
    border = 3 * 3**0.5
    for d in (0.1, 0.05, 1e-3, 1e-4):
        assert [honeycomb(border * 0.1 + x, 0.1).chern() for x in (-d, d)] == [-1, 0]
        assert [kane_mele(border * 0.07 + x, 0.07).z2() for x in (-d, d)] == [1, 0]
        assert [kitaev(2 + x).centre() for x in (-d, d)] == [0.5, 0]
    for touching in (honeycomb(border * 0.1, 0.1).chern, kane_mele(border * 0.07, 0.07).z2, kitaev(2).centre):
        with pytest.raises(ValueError, match='touch'):
            touching()


def test_bands_that_touch_like_parabolas_count_twice():
    """The states turn round fully about such a point, so those on opposite sides of it are the same: easy to miss."""

    def layer(mass):
        def matrix(k):
            c, s = np.cos(k[:2]), np.sin(k[:2])
            x, y, z = c[0] - c[1], s[0] * s[1], mass + 0.5 * (2 - c.sum())
            return [[z, x - 1j * y], [x + 1j * y, -z]]

        return Hamiltonian(np.eye(2), [('a', (0, 0)), ('b', (0, 0))]).momentum(matrix)

    assert abs(curvature.chern(curvature.of(layer(-0.5)), 1, n=200)) == pytest.approx(2, abs=1e-3)
    assert [abs(layer(m).chern()) for m in (-0.5, -0.01, -1e-4, 1e-4, 0.01)] == [2, 2, 2, 0, 0]


def test_the_centre_does_not_depend_on_the_grid():
    h, N = dimers(-1, -0.7).onsite(0.3, 'A').onsite(-0.3, 'B'), 20000
    k = np.zeros((N, 3))
    k[:, 0] = np.arange(N) / N
    u, step = h.states(k)[..., 0], np.exp(-2j * np.pi * h.at[:, 0] / N)
    fine = -np.angle(np.prod((u.conj() * step * np.roll(u, -1, 0)).sum(1))) / (2 * np.pi) % 1
    assert h.centre() == pytest.approx(fine, abs=2e-5)


def test_chains():
    assert [dimers(-1, -0.5).centre(), dimers(-0.5, -1).centre()] == pytest.approx([0.25, 0.75])
    ends = lambda h: np.sort(np.abs(h.cut(0, 40).bands([[0, 0, 0]])[0]))[:2]  # noqa: E731
    assert ends(dimers(-0.5, -1)).max() < 1e-9 < 0.4 < ends(dimers(-1, -0.5)).min()
    # Kitaev, Phys. Usp. 44, 131 (2001): a state without energy at each end while the level lies within the band
    k = np.linspace(0, 1, 7)
    known = np.sqrt((-2 * np.cos(2 * np.pi * k) - 0.7) ** 2 + np.sin(2 * np.pi * k) ** 2)
    assert np.allclose(kitaev(0.7).bands([[x, 0, 0] for x in k])[:, 1], known)
    assert [kitaev(0.7).centre(), kitaev(2.7).centre()] == pytest.approx([0.5, 0], abs=1e-6)
    assert ends(kitaev(0.7)).max() < 1e-6 < 0.5 < ends(kitaev(2.7)).min()


def test_a_crystal_has_a_strong_number():
    parts = [np.kron(SIGMA[0], s) for s in SIGMA] + [np.kron(SIGMA[2], np.eye(2))]

    def model(mass):
        h = Hamiltonian(np.eye(3) * 3, [('p', (0, 0, 0)), ('q', (0, 0, 0))], spin=True)
        return h.momentum(
            lambda k: (
                sum(np.sin(3 * k[i]) * parts[i] for i in range(3)) + (mass - np.cos(3 * k).sum()) * parts[3]
            ),
            points=4,
        )

    assert [(model(m).z2(0), model(m).z2(0.5)) for m in (2, 4)] == [(1, 0), (0, 0)]


def test_a_field_through_a_layer():
    assert square().flux(1, 2).bands([[0, 0, 0]]).max() == pytest.approx(2 * 2**0.5)
    third = square().flux(1, 3)
    e = third.bands(third.zone(24))
    assert [e.min(), e.max()] == pytest.approx([-1 - 3**0.5, 1 + 3**0.5], abs=1e-4)
    third.filled = 1
    assert abs(third.chern()) == 1
    # Landau levels of graphene: v sqrt(2 n) / l, which the model reaches from below as the field weakens
    e = np.unique(honeycomb().flux(1, 200).bands([[0, 0, 0]])[0].round(4))
    speed, length = 2.7 * A * 3**0.5 / 2, (200 * A * A * 3**0.5 / 2 / (2 * np.pi)) ** 0.5
    assert e[e > 1e-3][0] == pytest.approx(speed * 2**0.5 / length, rel=0.01)


def test_a_pair_in_every_state():
    k = random_momenta()
    e = honeycomb(0.3).bands(k)
    pairs = honeycomb(0.3).superconductor(0.05, level=1.0).bands(k)
    assert np.allclose(np.sort(np.abs(pairs), 1)[:, ::4], np.sort(np.sqrt((e - 1) ** 2 + 0.05**2), 1))


# ---------------------------------------------------------------- files
def test_every_file_of_the_gallery_works():
    found = own_hamiltonians.gallery()
    files = {f[:-3] for f in os.listdir(own_hamiltonians.GALLERY) if f.endswith('.py')}
    assert {x['id'] for x in found} == files
    for x in found:
        assert x['name'] and x['what'] and x['options'] and x['tags']
        assert any(x['picture'].values()), x['id']
        for o in x['options'].values():
            assert 'range' not in o or o['range'][0] <= o['value'] <= o['range'][1]


EXPECT = {
    'honeycomb': ('Z2 number', 1),
    'chain': ('Centre of the electrons', 0.75),
    'majorana_wire': ('Majorana states at the ends', 'yes'),
    'topological_crystal': ('Strong Z2 number', 1),
    'square_in_field': ('Chern number', 1),
}


@pytest.mark.parametrize('i', EXPECT)
def test_what_the_gallery_shows(i):
    x = own_hamiltonians.look({'entry': own_hamiltonians.text(i), 'deep': True})
    assert 'broken' not in x and json.dumps(x)
    assert EXPECT[i] in [(v['name'], v['value']) for v in x['invariants']]
    lo, hi = x['window']
    assert lo < x['gap']['vbm'] - x['zero'] < x['gap']['cbm'] - x['zero'] < hi


def guide_examples():
    with open(os.path.join(HERE, 'studio', 'static', 'js', 'guide.js'), encoding='utf-8') as f:
        article = f.read().split("id: 'hamiltonian'")[1].split("id: 'trouble'")[0]
    return re.findall(r'\\`\\`\\`\n(""".*?)\\`\\`\\`', article, re.S)


def test_the_examples_in_the_guide_work(tmp_path, monkeypatch):
    chain, sheet, lattice = guide_examples()
    x = own_hamiltonians.look({'entry': chain, 'options': {'hop': -2.0}})
    e = np.array(x['bands']['e'])
    assert np.ptp(e) == pytest.approx(8, abs=1e-3)  # 4 |t|
    x = own_hamiltonians.look({'entry': sheet, 'base': MOS2})
    assert 'broken' not in x and x['number'] == 36 and x['before']
    r = whole_run(tmp_path, monkeypatch, lattice)[1]
    assert r['own']['numbers'][0][1] == pytest.approx(7.62 / (2 * 16), rel=1e-3)  # hbar^2 / 2 |t| a^2


@pytest.mark.parametrize('kind', [0, 1])
def test_an_empty_page_starts_with_something_that_works(kind):
    x = own_hamiltonians.look({'entry': own_hamiltonians.TEMPLATE[kind], 'base': MOS2 if kind else None})
    assert 'broken' not in x
    assert bool(x.get('before')) == bool(kind)


GOOD = own_hamiltonians.TEMPLATE[0]


@pytest.mark.parametrize(
    'old, new, says',
    [
        ("options['hop']", "options['hope']", r"Line \d+: KeyError: 'hope'"),
        ("'A').onsite", "'C').onsite", r'Line \d+: .*no orbital "C"'),
        ('    return h\n', '    return 3\n', 'must return the Hamiltonian; it returned int'),
        ('    return h\n', '    while h:\n        pass\n    return h\n', 'did not finish within 3 s'),
    ],
)
def test_a_broken_file_says_where(old, new, says, monkeypatch):
    monkeypatch.setattr(own_hamiltonians, 'LIMIT', 3)
    x = own_hamiltonians.look({'entry': GOOD.replace(old, new)})
    assert re.search(says, x['broken']), x['broken']


def test_a_file_that_cannot_be_read_is_refused():
    for text in (
        '',
        'x = 1',
        GOOD.replace("'range': [-3, 0]", "'range': [1, 2]"),
        GOOD.replace('(options):', '(options:'),
    ):
        with pytest.raises(ValueError):
            own_hamiltonians.read(text)


def test_only_the_file_runs_outside_the_server(tmp_path):
    """The server reads a file without running it: nothing of it may happen in this process."""
    mark = tmp_path / 'ran'
    text = GOOD.replace(
        'def build', f'open({str(mark)!r}, "a").write(str(__import__("os").getpid()) + " ")\n\n\ndef build'
    )
    own_hamiltonians.read(text)
    assert not mark.exists()
    own_hamiltonians.look({'entry': text})
    assert mark.exists() and str(os.getpid()) not in mark.read_text().split()


# ---------------------------------------------------------------- a change to a run
def test_before_and_after_share_one_scale():
    text = own_hamiltonians.text('field_and_strain')
    key = next(iter(own_hamiltonians.read(text)['options']))
    x = own_hamiltonians.look({'entry': text, 'base': MOS2, 'options': {key: 0.05}})
    after, before = np.array(x['bands']['e']), np.array(x['before'])
    k = np.argmin([abs(a - t) for a, t in ((a, x['bands']['ticks'][2][0]) for a in x['bands']['x'])])
    top = lambda e: e[k][e[k] < 0.8].max()  # noqa: E731
    assert top(after) == pytest.approx(0, abs=1e-3)
    # Spins at the top point along the field, which lifts them
    assert top(before) == pytest.approx(-0.05, abs=2e-3)
    still = own_hamiltonians.look({'entry': text, 'base': MOS2, 'options': {key: 0.0}})
    assert np.allclose(still['bands']['e'], still['before'], atol=2e-4)


def test_pairs_of_a_run():
    text = own_hamiltonians.text('superconductor')
    x = own_hamiltonians.look({'entry': text, 'base': MOS2, 'options': {'pairing': 0.05, 'level': -0.3}})
    assert x['paired'] and x['zero'] == 0 and x['gap']['gap'] == pytest.approx(0.1, abs=1e-3)
    e, before = np.array(x['bands']['e']), np.array(x['before'])
    assert np.allclose(np.sort(np.abs(e), 1), np.sort(np.abs(-e[:, ::-1]), 1), atol=2e-4)
    near = np.abs(before).min(1)  # sqrt(e^2 + pairing^2)
    assert np.allclose(np.abs(e).min(1), np.hypot(near, 0.05), atol=3e-4)


# ---------------------------------------------------------------- a whole run
def whole_run(tmp_path, monkeypatch, source, options=None, base=None, vary=None):
    monkeypatch.setattr(config, 'WORK', str(tmp_path))
    monkeypatch.setattr(config, 'JOBS', str(tmp_path / 'jobs'))
    q = {
        'goal': 'hamiltonian',
        'params': {'options': options or {}},
        'extra': {'source': source, 'base': base, 'vary': vary or []},
    }
    folder = runner.folder(runner.create(*workflow.prepare(q), start=False))
    p = subprocess.run([sys.executable, 'model.py'], cwd=folder, capture_output=True, text=True)
    assert p.returncode == 0, p.stderr
    with open(os.path.join(folder, 'job.json'), encoding='utf-8') as f:
        job = json.load(f)
    return folder, own_hamiltonians.collect(folder, job), job


def test_a_run_goes_through_an_option(tmp_path, monkeypatch):
    vary = [{'key': 'inside', 'from': -2.4, 'to': 0, 'points': 7}]
    folder, r, job = whole_run(tmp_path, monkeypatch, own_hamiltonians.text('chain'), vary=vary)
    x = r['vary']
    assert x['axes'][0] == pytest.approx(np.linspace(-2.4, 0, 7))
    assert x['gap'] == pytest.approx([2 * abs(1.6 - v) for v in np.linspace(2.4, 0, 7)], abs=1e-6)
    assert x['kind'][0] == 'centre' and [x['number'][0], x['number'][-1]] == pytest.approx([0.25, 0.75])
    page = own_hamiltonians.page(job, r, folder)
    titles = [s['id'] for s in page['sections']]
    assert titles[:3] == ['hamiltonian', 'vary', 'gap'] and 'levels' in titles
    levels = next(s for s in page['sections'] if s['id'] == 'levels')
    assert next(i['value'] for i in levels['items'] if i['label'] == 'States in the gap') == 2
    assert own_hamiltonians.headline(r) == 'gap 1.6 eV'
    # states per eV and cell: two electrons in each of two bands
    dos = r['dos']
    assert np.sum(dos['total'][0]) * (dos['e'][1] - dos['e'][0]) == pytest.approx(4, rel=1e-3)
    assert set(dos['parts']) == {'A', 'B'}


def test_the_number_changes_its_kind_with_the_symmetry(tmp_path, monkeypatch):
    vary = [{'key': 'haldane', 'from': 0, 'to': 0.2, 'points': 2}]
    source = own_hamiltonians.text('honeycomb')
    _, r, _ = whole_run(tmp_path, monkeypatch, source, {'rashba': 0.0}, vary=vary)
    assert r['vary']['kind'] == ['z2', 'chern']
    assert r['vary']['number'][0] == 1 and abs(r['vary']['number'][1]) == 2


def test_the_run_of_a_layer(tmp_path, monkeypatch):
    folder, r, job = whole_run(tmp_path, monkeypatch, own_hamiltonians.text('honeycomb'))
    page = own_hamiltonians.page(job, r, folder)
    assert {'edges', 'berry'} <= {s['id'] for s in page['sections']}
    edges = {i['label']: i['value'] for s in page['sections'] if s['id'] == 'edges' for i in s['items']}
    assert edges['Protected on the zigzag edge'] == 'yes'
    assert set(r['dos']['parts']) == {'A', 'B'}
    assert not page['extra'].get('problems')
    assert own_hamiltonians.trust(job, r, {'status': 'done'}, page['extra'])
    words = json.dumps(report.methods(job, r, page['extra'], folder))
    assert all(x in words for x in ('Graphene and its relatives', '[@flow]', '[@lopezsancho]'))


def test_a_run_can_be_changed_again(tmp_path, monkeypatch):
    """The model of a Hamiltonian is a base like that of a DFT run, with the top of its filled bands at zero."""
    folder, _, job = whole_run(tmp_path, monkeypatch, own_hamiltonians.text('honeycomb'))
    h = own_hamiltonians.model_of(folder)
    assert h.edges()['top'] == pytest.approx(0, abs=1e-6)


@pytest.mark.parametrize(
    'vary, says',
    [
        ([{'key': 'nothing', 'from': 0, 'to': 1}], 'number'),
        ([{'key': 'mass', 'from': 1, 'to': 1}], 'the same'),
        (
            [
                {'key': 'mass', 'from': 0, 'to': 1, 'points': 200},
                {'key': 'inside', 'from': 0, 'to': 1, 'points': 200},
            ],
            '10,000',
        ),
        ([{'key': 'mass', 'from': 0, 'to': 1}] * 2, 'different'),
    ],
)
def test_values_to_go_through_are_checked(vary, says):
    options = own_hamiltonians.read(own_hamiltonians.text('chain'))['options']
    with pytest.raises(ValueError, match=says):
        own_hamiltonians._vary(options, vary)


# ---------------------------------------------------------------- drawing and serving
def test_places_of_a_lattice_are_drawn():
    x = own_hamiltonians.look({'entry': own_hamiltonians.text('square_in_field')})
    v = S.view(S.from_dict(x['structure']))
    names = {a[0] for a in v['atoms']}
    assert 'X' not in names
    z = np.array([a[3] for a in v['atoms']])
    assert np.allclose(z, z[0])  # a layer is drawn once, not at both ends of its empty cell
    simple = S.from_dict(
        {
            'cell': [[2, 0, 0], [0, 2, 0], [0, 0, 15]],
            'atoms': [['X', 0.25, 0.25, 0]],
            'axes': [0, 1],
            'labels': ['s'],
        }
    )
    v = S.view(simple)
    assert [a[0] for a in v['atoms']] == ['s'] and len(v['near']) == 4


def test_the_server_offers_it(tmp_path, monkeypatch):
    monkeypatch.setattr(config, 'WORK', str(tmp_path))
    listed = server_answers.GET['hamiltonians']({})
    assert MOS2 in [b['id'] for b in listed['bases']] and len(listed['gallery']) == 10
    x = server_answers.POST['hamiltonian']({'entry': GOOD, 'options': {}})
    assert x['number'] == 2 and server.clean(x)


def test_a_file_of_ones_own(tmp_path, monkeypatch):
    monkeypatch.setattr(config, 'WORK', str(tmp_path))
    assert own.menus()['hamiltonians'] == []
    own.save({'kind': 'hamiltonian', 'entry': GOOD})
    (mine,) = own.menus()['hamiltonians']
    assert mine['name'] == 'My lattice' and mine['own']
    assert own.source({'kind': 'hamiltonian', 'id': mine['id']})['text'] == GOOD
    assert own.source({'kind': 'hamiltonian', 'id': 'chain'})['text'] == own_hamiltonians.text('chain')
    own.delete({'kind': 'hamiltonian', 'id': mine['id']})
    assert own.menus()['hamiltonians'] == []


def test_neighbours_of_an_orbital_written_outside_the_cell():
    """The same crystal, however many cells away the place of an orbital was written."""
    k = [[0, 0, 0], [0.1, 0.2, 0], [0.3, 0.4, 0]]

    def bands(shift):
        h = Hamiltonian(CELL, [('A', (1 / 3, 1 / 3)), ('B', (2 / 3 + shift, 2 / 3 - shift))])
        return h.pairs(lambda d, a, b: -2.7 if a != b else 0, 1.5).bands(k)

    for shift in (3, -1):
        assert bands(shift) == pytest.approx(bands(0))
    assert bands(0)[0] == pytest.approx([-8.1, 8.1])


def test_the_name_of_a_run_cannot_break_its_script():
    text = own_hamiltonians.files('', {}, None, 'C:\\new "try" \\N')['model.py']
    compile(text, 'model.py', 'exec')
