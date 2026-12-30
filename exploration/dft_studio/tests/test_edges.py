"""Edges: against graphene and the model of Kane and Mele, whose edge states and conductance steps are known, and against a chain solved by hand."""

import math

import numpy as np
import pytest

from studio import edges as E

A = 2.46  # A
HONEYCOMB = np.array([[A, 0, 0], [-A / 2, A * math.sqrt(3) / 2, 0], [0, 0, 15]])
SITES = [[1 / 3, 2 / 3, 0.5], [2 / 3, 1 / 3, 0.5]]
SHEET = {'cell': HONEYCOMB.tolist(), 'atoms': [['C', *s] for s in SITES]}
# Cells in which the three neighbours (second site) of the first site lie
NEAR = [(0, 0, 0), (0, 1, 0), (-1, 0, 0)]


def _turn(pos, site, e):
    """+1 or -1: whether the path over the common neighbour of two sites turns left or right, or None if there is no common neighbour."""
    for S in np.ndindex(5, 5):
        mid = pos[1 - site] + np.array([S[0] - 2, S[1] - 2, 0]) @ HONEYCOMB - pos[site]
        if np.linalg.norm(mid) < 1.5 and np.linalg.norm(e - mid) < 1.5:
            return np.sign(np.cross(mid, e - mid)[2])
    return None


def honeycomb(t=-2.7, so=0.0, stagger=0.0):
    """Graphene with one function per atom; so: intrinsic spin-orbit coupling of Kane and Mele (eV), then with both spins."""
    spins = 2 if so else 1
    pos = np.array(SITES) @ HONEYCOMB
    H = {}

    def add(R, m, n, h):
        H.setdefault(R, np.zeros((2 * spins, 2 * spins), complex))[m, n] += h

    for R in np.ndindex(3, 3):
        R = (R[0] - 1, R[1] - 1, 0)
        d = pos[1] + np.array(R) @ HONEYCOMB - pos[0]
        if np.linalg.norm(d) < 1.5:
            for s in range(spins):
                add(R, s, spins + s, t)
                add(tuple(-x for x in R), spins + s, s, t)
    for site in (0, 1) if so else ():
        for R in np.ndindex(3, 3):
            R = (R[0] - 1, R[1] - 1, 0)
            e = np.array(R) @ HONEYCOMB
            if abs(np.linalg.norm(e) - A) > 0.01:
                continue
            turn = _turn(pos, site, e)  # the way over the common neighbour turns left or right
            if turn is not None:
                for s in range(2):
                    add(R, site * 2 + s, site * 2 + s, 1j * so * turn * (1 - 2 * s))
    if stagger:
        for s in range(spins):
            add((0, 0, 0), s, s, stagger)
            add((0, 0, 0), spins + s, spins + s, -stagger)
    return E.Model(HONEYCOMB, np.repeat(SITES, spins, axis=0), H)


def line(n):
    return np.c_[np.linspace(0, 1, n), np.zeros(n)]


# ---------------------------------------------------------------- the lattice
def test_planes_are_crossed_by_one_step():
    for h in np.ndindex(7, 7, 7):
        h = np.array(h) - 3
        if not h.any():
            continue
        g = np.gcd.reduce(h)
        M = E.short(HONEYCOMB, E.cell_along(h))
        assert abs(round(np.linalg.det(M))) == 1 and (M @ (h // g)).tolist() == [0, 0, 1]


def test_turning_and_cutting_leave_the_bands_alone():
    m = honeycomb(so=0.1, stagger=0.2)
    cut = E.Cut(m, SHEET, (2, 1, 0), 1, flat=2)
    k = np.array([0.13, 0.27, 0.0])
    q = cut.M @ k  # the same momentum in the turned cell
    assert np.linalg.eigvalsh(cut.model.matrix(q)) == pytest.approx(np.linalg.eigvalsh(m.matrix(k)))


# ---------------------------------------------------------------- a chain by hand
def test_the_end_of_a_chain():
    """One function per cell, neighbours coupled by t: G at the end is (E - sqrt(E^2 - 4 t^2)) / (2 t^2), deep inside 1 / sqrt(E^2 - 4 t^2)."""
    z = np.array([0.3, 1.1, 2.6]) + 1e-3j
    t = 1.0
    low, high, deep = E.rim(np.zeros((1, 1)), np.array([[t]]), z)
    root = np.sqrt(z - 2 * t) * np.sqrt(z + 2 * t)
    assert low[:, 0, 0] == pytest.approx((z - root) / (2 * t * t), rel=1e-4)
    assert high[:, 0, 0] == pytest.approx(low[:, 0, 0])
    assert deep[:, 0, 0] == pytest.approx(1 / root, rel=1e-4)


# ---------------------------------------------------------------- graphene
def test_the_zigzag_edge_of_graphene_has_a_flat_band():
    """Between 1/3 and 2/3 of the zone, with the share |2 cos(k/2)|^2 lost to every further row (Nakada et al. 1996)."""
    cut = E.Cut(honeycomb(), SHEET, (1, 0, 0), flat=2)
    assert np.linalg.norm(cut.cell[0]) == pytest.approx(A)
    k = np.array([[0.2, 0], [0.45, 0], [0.5, 0]])
    ribbon = E.Ribbon(cut, 40)
    e, low, high = ribbon.bands(k)
    middle = slice(39, 41)
    assert np.abs(e[0, middle]).min() > 0.5
    assert np.abs(e[1:, middle]).max() < E.LEAN
    assert (low + high)[1:, middle] == pytest.approx(1, abs=1e-6)
    s = E.spectrum(cut, k, np.linspace(-0.2, 0.2, 401), 0.002)
    area = s['low'] @ np.full(401, 0.001)
    assert area[0] < 0.01
    x = (2 * math.cos(math.pi * 0.45)) ** 2
    assert area[1] == pytest.approx(1 - x, abs=0.01) and area[2] == pytest.approx(1, abs=0.01)
    assert s['low'] == pytest.approx(s['high'], rel=1e-4)


def test_conductance_of_graphene_ribbons():
    """Zigzag: 1, 3, 5 ... bands. Armchair: metallic if the number of rows is 3 p + 2, otherwise a gap (Brey and Fertig 2006)."""
    zigzag = E.Ribbon(E.Cut(honeycomb(), SHEET, (1, 0, 0), flat=2), 20)
    bands = zigzag.bands(line(601))[0]
    n = E.channels(bands, np.linspace(0.02, 1.2, 60))
    assert n[0] == 1 and set(n.tolist()) <= {1, 3, 5, 7, 9} and (np.diff(n) >= 0).all()
    cut = E.Cut(honeycomb(), SHEET, (1, 1, 0), flat=2)
    assert np.linalg.norm(cut.cell[0]) == pytest.approx(A * math.sqrt(3))
    gap = {}
    for rows in (9, 10, 11, 12, 13, 14):
        e = E.Ribbon(cut, rows).bands(line(201))[0]
        gap[rows] = e[e > 0].min() - e[e < 0].max() if (np.abs(e) > 1e-9).all() else 0.0
    # in this cell a layer adds one row of the ribbon
    assert gap[11] < 1e-6 and gap[14] < 1e-6
    assert min(gap[r] for r in (9, 10, 12, 13)) > 0.3


def test_channels_count_every_climb_once():
    k = np.linspace(0, 1, 401)
    bands = np.sort(np.c_[np.cos(2 * np.pi * k), 0.5 * np.cos(4 * np.pi * k)], axis=1)
    assert E.channels(bands, [0.8, 0.3, -0.7, 2]).tolist() == [1, 3, 1, 0]


# ---------------------------------------------------------------- a topological insulator
def test_edge_states_of_kane_and_mele():
    """A gap of 6 sqrt(3) times the coupling inside, and at every edge a pair of bands that crosses it. A strong stagger removes them."""
    so = 0.12
    gap = 6 * math.sqrt(3) * so
    k = line(161)[:81]
    for plane, layers in (((1, 0, 0), 25), ((1, 1, 0), 60)):
        for stagger in (0.0, 0.2, 1.2):  # the gap closes at half its size without stagger, 0.62
            inside = abs(gap - 2 * stagger) / 2
            cut = E.Cut(honeycomb(so=so, stagger=stagger), SHEET, plane, flat=2)
            found = E.protected(*E.Ribbon(cut, layers).bands(k), -inside, inside)
            assert found == [stagger < 1] * 2, (plane, stagger)
            assert layers * cut.thickness > E.WIDE * E.depth(cut, k[::8], 0.0)
    cut = E.Cut(honeycomb(so=so), SHEET, (1, 0, 0), flat=2)
    bands = E.Ribbon(cut, 25).bands(line(161))[0]
    assert E.channels(bands, [0.1, 0.4]).tolist() == [2, 2]  # one pair of channels at each edge: 2 e^2 / h


def test_strong_and_weak_topological_insulators():
    """Topological layers stacked with little contact: every side face has states, but as a weak topological insulator. Against a strong one, the
    model of four bands on a cube with one inverted momentum (Zhang et al. 2009, simplified)."""
    layer = honeycomb(so=0.3)
    H = {tuple(R): h for R, h in zip(layer.R.tolist(), layer.h)}
    H[0, 0, 1] = 0.05 * np.eye(4)
    stack = E.Cut(E.Model(HONEYCOMB, layer.at, H), SHEET, (1, 0, 0))
    inside = 3 * math.sqrt(3) * 0.3 - 0.1
    assert E.surface(E.Ribbon(stack, 14), -inside, inside) == ([True, True], [True, True])
    # sin k . alpha + (M - 2 sum cos k) beta: M between 2 and 6 inverts the momentum zero alone
    s = [np.array(m, complex) for m in ([[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]])]
    beta, cube = np.kron(s[2], np.eye(2)), {'cell': (3 * np.eye(3)).tolist(), 'atoms': [['X', 0, 0, 0]]}
    H = {(0, 0, 0): 4.0 * beta}
    for i, R in enumerate(np.eye(3, dtype=int)):
        H[tuple(R)] = 2 * (np.kron(s[0], s[i]) / 2j - beta)
    strong = E.Cut(E.Model(cube['cell'], np.zeros((4, 3)), H), cube, (0, 0, 1))
    assert E.surface(E.Ribbon(strong, 14), -0.9, 0.9) == ([True, True], [False, False])


def test_depth_of_edge_states():
    """A chain with one state per cell: outside its band the amplitude falls by exp(-arccosh(|E| / 2 t)) per cell. And near a Dirac point: hbar v / gap."""

    class Chain:
        thickness, reach = 3.0, 1

        def blocks(self, k):
            return np.zeros((1, 1), complex), np.ones((1, 1), complex)

    assert E.depth(Chain(), [[0, 0]], 2.5) == pytest.approx(3.0 / math.acosh(1.25))
    assert E.depth(Chain(), [[0, 0]], 1.0) == math.inf
    cut = E.Cut(honeycomb(stagger=0.05), SHEET, (1, 1, 0), flat=2)
    speed = 2.7 * A * math.sqrt(3) / 2
    assert E.depth(cut, line(21), 0.0) == pytest.approx(speed / 0.05, rel=0.02)


# ---------------------------------------------------------------- the page
@pytest.fixture
def run(tmp_path):
    """The files of a finished run with a given model, as wannier90 writes them."""

    def write(model, nocc, soc):
        H = {tuple(R): h for R, h in zip(model.R.tolist(), model.h)}
        n = model.n
        lines = [f'{v:5d}' for v in [1] * len(H)]
        with open(tmp_path / 'wannier_hr.dat', 'w') as f:
            f.write(f'test\n{n}\n{len(H)}\n')
            f.writelines(' '.join(lines[i : i + 15]) + '\n' for i in range(0, len(H), 15))
            for R, h in H.items():
                f.writelines(
                    f'{R[0]} {R[1]} {R[2]} {a + 1} {b + 1} {h[a, b].real:.12f} {h[a, b].imag:.12f}\n'
                    for b in range(n)
                    for a in range(n)
                )
        with open(tmp_path / 'wannier.wout', 'w') as f:
            f.write(' Final State\n')
            for i, x in enumerate(model.at @ model.cell):
                f.write(
                    f'  WF centre and spread {i + 1:4d}  ( {x[0]:.8f}, {x[1]:.8f}, {x[2]:.8f} )     1.00000000\n'
                )
        job = {
            'goal': 'edges',
            'engine': 'qe',
            'structure': SHEET,
            'params': {'soc': soc},
            'meta': {'plan': {'nocc': nocc, 'first': 0}},
        }
        r = {'wannier': {'window': None}, 'gap': {'metal': False}}
        r['edges'] = E.first(job, r, str(tmp_path))
        return job, r, str(tmp_path)

    return write


def test_the_page_of_a_topological_layer(run, monkeypatch):
    monkeypatch.setattr(E, 'BUDGET', 2)
    so = 0.12
    job, r, folder = run(honeycomb(so=so), 2, True)
    zigzag, armchair = r['edges']
    assert [x['name'] for x in r['edges']] == ['zigzag', 'armchair']
    assert zigzag['period'] == pytest.approx(A) and armchair['period'] == pytest.approx(math.sqrt(3) * A)
    for x in r['edges']:
        assert x['gap'] == pytest.approx(6 * math.sqrt(3) * so, rel=1e-3)
        assert x['protected'] == [True, True] and x['carries'] == 2 and x['wide']
        for low, high in x['in_gap']:  # all through the gap
            assert low < 0.15 * x['gap'] and high > 0.85 * x['gap']
    assert E.headline(r) == 'protected edge states'
    extra = {}
    [s] = E.sections(job, r, folder, extra)
    answers = {i['label']: i for i in s['items']}
    assert s['title'] == 'Where the layer ends'
    assert answers['Protected on the zigzag edge']['value'] == 'yes'
    assert answers['A ribbon along the zigzag edge carries']['value'] == '2 e²/h'
    cut = extra['edges']['cut']
    T = {}
    E.tables(lambda *a: ','.join(map(str, a)), T, extra)
    assert set(T) == {'ribbon_bands', 'ribbon_conductance', 'edge_states'}
    assert len(T['edge_states'].splitlines()) == len(cut['E']) + 1

    # where the edge has its states, the gap of the inside is empty
    e, d = np.array(cut['E']), {a: np.array(v) for a, v in cut['dos'].items()}
    middle = abs(e - cut['gap'] / 2) < 0.1 * cut['gap']
    assert d['low'][middle].min() > 5 * d['inside'][middle].max()


def test_who_does_not_want_to_wait(run, monkeypatch):
    """A cut that takes longer than somebody wants to wait says so instead of starting."""
    monkeypatch.setattr(E, 'BUDGET', 2)
    job, r, folder = run(honeycomb(so=0.12), 2, True)
    with pytest.raises(E.Slow, match='takes about'):
        E.compute(job, r, folder, [2, 1, 0], 0, patience=0)


def test_a_steep_band_is_a_line():
    """Further momenta go where the edge band runs, and every one of them holds what a calculation at it alone gives."""
    cut = E.Cut(honeycomb(so=0.12), SHEET, (1, 0, 0), flat=2)
    x = np.linspace(0, 1, 16)
    k, energies, eta = np.c_[x / 2, 0 * x], np.linspace(-0.6, 0.6, 81), 0.02
    coarse = E.spectrum(cut, k, energies, eta)
    k2, x2, fine = E.refined(cut, k, x, energies, eta, 40)
    assert len(k2) == len(x2) == len(fine['low']) == 56 and (np.diff(x2) > 0).all()
    assert k2[:, 0] == pytest.approx(x2 / 2)
    assert fine['low'] == pytest.approx(E.spectrum(cut, k2, energies, eta)['low'], rel=1e-3)

    # at every energy of the gap some momentum must show the state in the strength it really has there
    dense = E.spectrum(cut, np.c_[np.linspace(0, 0.5, 401), np.zeros(401)], energies, eta)
    strongest = [m['low'][:, abs(energies) < 0.5].max(axis=0) for m in (dense, coarse, fine)]
    assert (strongest[1] / strongest[0]).min() < 0.2 and (strongest[2] / strongest[0]).min() > 0.8


def test_the_page_of_an_ordinary_layer(run, monkeypatch):
    """Two different atoms: the zigzag edges have ordinary states, which end inside the gap, and nothing crosses it."""
    monkeypatch.setattr(E, 'BUDGET', 2)
    job, r, folder = run(honeycomb(stagger=1.0), 1, False)
    for x in r['edges']:
        assert x['gap'] == pytest.approx(2.0, abs=1e-3)
        assert x['carries'] == 0 and 'protected' not in x
    assert r['edges'][1]['in_gap'] == [None, None]
    said = {i['label'] for i in E.sections(job, r, folder, {})[0]['items']}
    assert not any('Protected' in x for x in said)
    notes = []
    E.trust(job, r, {}, lambda *a: notes.append(a[1]))
    assert 'Protection needs spin-orbit coupling' in notes
    with pytest.raises(ValueError, match='stand upright'):
        E.view(job, r, folder, {'plane': [1, 0, 1]})
    with pytest.raises(ValueError, match='filled bands only'):
        E.compute(dict(job, meta={'plan': {'nocc': 2, 'first': 0}}), r, folder, [1, 0, 0], 0)


def test_the_page_of_a_layer_without_a_gap(run, monkeypatch):
    monkeypatch.setattr(E, 'BUDGET', 2)
    job, r, folder = run(honeycomb(), 1, False)
    assert E.headline(r) == 'no gap; edge states overlap with it'
    assert E.sections(job, r, folder, {})[0]['items'][0]['value'] == 'none'


def test_equal_planes_are_offered_once():
    from ase.build import bulk

    def names(at):
        return [p for p, _ in E.usual(at, None)]

    assert names(bulk('Si')) == [(0, 0, 1), (1, 1, 0), (1, 1, 1)]
    hexagonal = bulk('Mg')
    assert names(hexagonal) == [(0, 0, 1), (1, 0, 0), (1, 1, 0), (1, 1, 1)]


def test_alike_rims_share_their_states():
    low, high = np.array([0.5, 0.95, 0.0, 0.3, 0.8]), np.array([0.45, 0.0, 0.9, 0.2, 0.1])
    a, b = E.on_rims(low, high)
    assert a.tolist() == [True, True, False, False, True]
    assert b.tolist() == [True, False, True, False, False]
