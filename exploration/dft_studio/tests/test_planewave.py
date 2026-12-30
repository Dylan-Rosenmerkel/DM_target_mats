"""Our own plane-wave engine against Quantum ESPRESSO 7.6 (numbers in planewave_reference.json) and against itself."""

import json
import os

import numpy as np
import pytest

from studio.planewave import functionals as F
from studio.planewave import library, scf
from studio.planewave.crystal import HARTREE, Crystal
from studio.planewave.forces import forces
from studio.planewave.pseudo import Pseudo, harmonics, simpson
from studio.planewave.reduced import Reduced, Wedge, powers
from studio.planewave.scf import FULL, Energy, Momentum, above, fill, ground_state, lowest
from studio.planewave.transform import Transform, Twins, pairs

HERE = os.path.dirname(os.path.abspath(__file__))
FILE = os.path.join(HERE, '..', '..', '..', 'dft', 'Si_epw', 'pseudo', 'Si_ONCV_PBE-1.0.upf')
with open(os.path.join(HERE, 'planewave_reference.json')) as f:
    REFERENCE = json.load(f)
MEV = 1e-3 / HARTREE
R2SCAN = 'MGGA_X_R2SCAN+MGGA_C_R2SCAN'
libxc = pytest.mark.skipif(library.path('xc') is None, reason='needs libxc')


@pytest.fixture(scope='module')
def silicon():
    return Pseudo(FILE)


def build(p, q, **more):
    return Crystal(q['cell'], q['at'], [p] * len(q['at']), 12.0, **more)


@pytest.fixture(scope='module')
def solved(silicon):
    """Every reference crystal, solved once."""
    out = {}
    for name, q in REFERENCE.items():
        c = build(silicon, q, symmetry=name != 'without symmetry')
        args = {
            'shift': (q['shift'],) * 3,
            'functional': q['xc'],
            'width': q['width'] / 2,
            'smearing': 'cold',
            'bands': q['bands'],
        }
        out[name] = c, ground_state(c, (q['k'],) * 3, tol=1e-11, **args)
    return out


@pytest.mark.parametrize('name', REFERENCE)
def test_agrees_with_quantum_espresso(solved, name):
    q, (c, r) = REFERENCE[name], solved[name]
    assert r['converged'] and len(r['k']) == q['points']
    assert r['energy'] == pytest.approx(q['energy'], abs=0.002 * MEV * len(q['at']))
    bands = np.sort(r['bands'].ravel())
    assert np.allclose(bands[: 3 * len(bands) // 4][::3], q['lowest'], rtol=0, atol=0.02 * MEV)
    assert np.allclose(forces(c, r), q['forces'], rtol=0, atol=2e-6)


def test_the_centre_of_two_atoms(silicon, solved):
    """Between two equal atoms there is always an inversion centre. With the origin there everything is real, and the atoms sit differently on the grid."""
    q = REFERENCE['without symmetry']
    c = build(silicon, q)
    assert c.real_matrix and not solved['without symmetry'][0].real_matrix
    r = ground_state(c, (2, 2, 2), functional='PBEsol', tol=1e-11)
    assert r['states'][0].dtype.kind == 'f' and r['energy'] == pytest.approx(q['energy'], abs=0.03 * MEV)
    assert np.allclose(forces(c, r), q['forces'], rtol=0, atol=1e-5)


def test_forces_are_the_slope_of_the_energy(silicon):
    """The energy of a crystal without any symmetry, some thousandths of a bohr to either side."""
    q = REFERENCE['without symmetry']
    direction, h = np.array([0.3, -0.5, 0.8]), 0.004

    def at(step):
        places = np.array(q['at']) + [[0, 0, 0], step * direction @ np.linalg.inv(np.array(q['cell']))]
        c = Crystal(q['cell'], places, [silicon] * 2, 8.0)
        return c, ground_state(c, (2, 1, 1), tol=1e-12)

    slope = (at(h)[1]['energy'] - at(-h)[1]['energy']) / (2 * h)
    assert forces(*at(0))[1] @ direction == pytest.approx(-slope, abs=2e-6)


def test_an_inversion_centre_that_is_not_quite_there(silicon):
    """Symmetries are found with a tolerance. Atoms a little off must not make the states, which are multiplied in pairs, leak into each other."""
    cell, at = 5.13 * (1 - np.eye(3)), np.array([[0.1, 0.2, 0.3], [0.35, 0.45, 0.55]])
    c = Crystal(cell, at + [[0, 0, 0], [7e-7, -5e-7, 4e-7]], [silicon] * 2, 12.5)
    assert c.real_matrix
    assert np.abs(c.places.sum(axis=0) - np.rint(c.places.sum(axis=0))).max() < 1e-15
    assert np.abs(48 * c.shifts - np.rint(48 * c.shifts)).max() < 1e-13
    _, V, _ = Energy(c)(c.symmetrise(c.from_atoms('density'))[None])
    assert np.abs(V.imag).max() < 1e-15
    p = Momentum(c, [0.25, 0, 0])
    p.set(V)
    p.exact = None  # as in larger crystals, which multiply on the grid
    x = np.random.default_rng(0).normal(size=(p.dimension, 6))
    H = x.T @ p.double(x)
    assert np.abs(H - H.T).max() < 1e-13 * np.abs(H).max()


def test_symmetry_changes_nothing(silicon, solved):
    """The same crystal with every momentum computed and no symmetry used."""
    q = REFERENCE['diamond']
    c = build(silicon, q, symmetry=False)
    assert not c.real_matrix and build(silicon, q).real_matrix
    r = ground_state(c, (4, 4, 4), tol=1e-11)
    assert len(r['k']) == 36 and len(solved['diamond'][1]['k']) == 8
    assert r['energy'] == pytest.approx(q['energy'], abs=0.02 * MEV)


def test_it_does_not_matter_where_the_atoms_were_put(silicon):
    """A crystal without an inversion centre (silicon on the places of selenium), moved by odd fractions and with atoms listed in other cells. The
    grid once became 25 times finer along each side for it, and the ions got the energy of another arrangement."""
    cell = np.array([[8.0, 0, 0], [-4.0, 48**0.5, 0], [0, 0, 9.5]])
    at = np.array([[0.25, 0, 1 / 3], [0, 0.25, 2 / 3], [-0.25, -0.25, 0]])
    far = at + [0.137, 0.211, 0.0494] + np.array([[5, -4, 3], [0, 0, 0], [0, -2, 1]])
    found = []
    for x in (at, far):
        c = Crystal(cell, x, [silicon] * 3, 5.0)
        assert len(c.rotations) == 6 and not c.real_matrix and max(c.grid) <= 27
        r = ground_state(c, (2, 2, 2), width=0.01, smearing='cold', tol=1e-11)
        found.append((r['energy'], forces(c, r)))
    (e, F), (e_, F_) = found
    assert (
        e == pytest.approx(e_, abs=1e-3 * MEV)
        and np.allclose(F, F_, rtol=0, atol=2e-6)
        and np.abs(F).max() > 1e-3
    )


def test_a_cell_that_repeats_a_smaller_one_seven_times(silicon):
    """No product of 2, 3 and 5 has room for sevenths: the search for a grid once went on forever."""
    a = 5.0
    c = Crystal(np.diag([7 * a, a, a]), [[i / 7, 0, 0] for i in range(7)], [silicon] * 7, 3.0)
    assert (
        c.grid[0] % 7 == 0
        and len(c.rotations) == 7 * 16
        and c.ewald == pytest.approx(7 * Crystal(np.eye(3) * a, [[0, 0, 0]], [silicon], 3.0).ewald)
    )


def test_iterative_and_full_diagonalisation(silicon, solved):
    c, r = solved['diamond']
    p = Momentum(c, [0.13, 0.2, -0.31])
    p.set(r['V'])
    e, x, products = lowest(p, 9, tol=1e-7)
    assert x.shape[1] > 9  # the spare ones
    x = x[:, :9]
    assert products and np.allclose(x.conj().T @ x, np.eye(9), atol=1e-9)
    assert np.allclose(e, np.linalg.eigvalsh(p.matrix())[:9], atol=1e-10)


@pytest.mark.parametrize('tol', [1e-3, 1e-6, 1e-9])
@pytest.mark.parametrize('kind', ['f4', 'f8'])
def test_a_rough_start_and_a_strict_goal(silicon, solved, tol, kind):
    """Corrections in single precision once left an error that the search tried to remove forever."""
    c, r = solved['diamond']
    p = Momentum(c, [0, 0, 0])
    p.set(r['V'])
    assert len(p.m) > FULL
    e, x = np.linalg.eigh(p.matrix())
    rough = x[:, :9] + 0.1 * np.random.default_rng(1).normal(size=(len(x), 9)) / np.sqrt(len(x))
    found, y, products = lowest(p, 9, rough.astype(kind), tol)
    assert 0 < products < 30 * 9  # 0 would be the way out: the whole matrix
    y = y[:, :9].astype(float)
    assert np.linalg.norm(p.double(y) - y * found, axis=0).max() < 1.1 * tol
    assert np.allclose(found, e[:9], rtol=0, atol=max(1e-10, 10 * tol**2))


def test_a_search_starts_from_every_symmetry(silicon, solved):
    """At zero momentum of a symmetric crystal a start without a symmetry never leads to the states that have it."""
    c, r = solved['diamond']
    p = Momentum(c, [0, 0, 0])
    p.set(r['V'])
    x = np.linalg.eigh(p.matrix())[1]
    start = scf.guess(p, 8)
    assert np.allclose(start.T @ start, np.eye(8), atol=1e-5)
    share = np.linalg.norm(x.T @ start, axis=1)
    assert share[:8].min() > 0.9 and share[8:30].min() > 1e-4


def test_a_search_that_runs_out_of_rounds(silicon, solved, monkeypatch):
    """The whole matrix gives the states then, unless it is too large."""
    c, r = solved['diamond']
    p = Momentum(c, [0.13, 0.2, -0.31])
    p.set(r['V'])
    e, x, products = lowest(p, 9, tol=1e-9, rounds=2)
    assert not products and np.allclose(e, np.linalg.eigvalsh(p.matrix())[:9], rtol=0, atol=1e-10)
    assert np.linalg.norm(p.double(x) - x * e, axis=0).max() < 1e-9
    monkeypatch.setattr(scf, 'WHOLE', p.dimension - 1)
    with pytest.raises(RuntimeError, match='did not come to an end'):
        lowest(p, 9, tol=1e-9, rounds=2)


def test_states_that_need_not_be_exact(silicon, solved):
    c, r = solved['diamond']
    p = Momentum(c, [0.13, 0.2, -0.31])
    p.set(r['V'])
    e, x, products = lowest(p, 9, tol=1e-8, need=5)
    size = np.linalg.norm(p.double(x[:, :9]) - x[:, :9] * e, axis=0)
    assert size[:5].max() <= 1.1e-8 and 1e-8 < size[5:].max() <= 1.1 * scf.ROUGH
    assert products < lowest(p, 9, tol=1e-8)[2]


@pytest.mark.parametrize('name', ['diamond', 'without symmetry'])
def test_the_states_above_the_filled_ones(silicon, solved, name):
    """The gap is looked for at right angles to the filled states. A filled state that the cycle has missed shows as one below them."""
    c, r = solved[name]
    p = Momentum(c, [0.13, 0.2, -0.31])
    p.set(r['V'])
    assert p.dimension > FULL
    e, x, _ = lowest(p, 10, None, 1e-7)
    for start in (x[:, :0], x[:, 5:8]):
        found, y = above(p, x[:, :4], start, 3, 2e-4)
        assert found == pytest.approx(e[4:7], abs=1e-6)
        assert np.abs(x[:, :4].conj().T @ y).max() < 1e-5
        assert np.linalg.norm(p.double(y[:, :3]) - y[:, :3] * found, axis=0).max() < 2.1e-4
    missed = above(p, x[:, [0, 1, 2, 5]], x[:, :0], 1, 2e-4)[0]
    assert missed == pytest.approx(e[3:4], abs=1e-6)


def test_a_level_that_was_missing_for_some_steps(silicon, monkeypatch):
    """When the search finds a level that it had missed, what the mixing has learned from the steps before is no longer true."""
    q, search, steps, restarts = REFERENCE['diamond'], scf.lowest, [], []

    def blind(p, n, start=None, *more, **others):
        """Skips the highest filled level at zero momentum in the first four steps."""
        if np.abs(p.k).max() > 0 or len(steps) >= 4:
            return search(p, n, start, *more, **others)
        e, x, products = search(p, n + 1, None, *more, **others)
        rest = [i for i in range(x.shape[1]) if i != n - 1]
        return np.delete(e, n - 1), x[:, rest], products

    restart = scf.Mixer.restart
    monkeypatch.setattr(scf, 'lowest', blind)
    monkeypatch.setattr(scf.Mixer, 'restart', lambda self: (restarts.append(len(steps)), restart(self)))
    c = build(silicon, q)
    r = ground_state(c, (2, 2, 2), bands=4, tol=1e-10, log=lambda *a: steps.append(a))
    monkeypatch.undo()
    right = ground_state(c, (2, 2, 2), bands=4, tol=1e-10)
    assert len(restarts) == 1 and restarts[0] >= 4 and r['converged']
    assert r['steps'] <= restarts[0] + right['steps']
    assert r['energy'] == pytest.approx(right['energy'], abs=1e-9)


def test_products_on_the_grid(silicon, solved):
    """The local potential applied on the grid against its matrix <G|V|G'> = V(G - G'), with real and with complex states."""
    for name in ('diamond', 'without symmetry'):
        c, r = solved[name]
        p = Momentum(c, [0.13, 0.2, -0.31])
        p.set(r['V'])
        x = np.random.default_rng(2).normal(size=(len(p.m), 3)).astype(p.kind)
        local = p.between(np.arange(len(p.m))) - np.diag(p.kinetic)
        assert np.allclose(p.potential(x), local @ x, rtol=0, atol=1e-10)
        both = p.double(x)
        p.local = p.exact = None  # as if there were too many waves for the matrix
        assert np.allclose(p.double(x), both, rtol=0, atol=1e-10)
        assert np.allclose(p.single(x.astype(p.thin_kind)), both, rtol=0, atol=2e-3)


@pytest.mark.parametrize('k', [[0, 0, 0], [0.5, 0, -0.5]])
def test_cosines_and_sines(k):
    """A real function times exp(ikr) in both ways of writing it: there and back, its length, its values in space and its slope."""
    rng, k = np.random.default_rng(3), np.array(k)
    m = np.stack(np.meshgrid(*[np.arange(-4, 5)] * 3, indexing='ij'), axis=-1).reshape(-1, 3)
    m = m[((m + k) ** 2).sum(axis=1) < 9]
    twins = Twins(m, k)
    x = rng.normal(size=(len(m), 3))
    y = twins.waves(x)
    assert np.allclose(twins.shares(y), x, rtol=0, atol=1e-13)
    assert np.allclose(np.linalg.norm(y, axis=0), np.linalg.norm(x, axis=0))
    at = rng.random((20, 3))
    wave = np.exp(2j * np.pi * at @ (m + k).T)
    assert np.abs((wave @ y).imag).max() < 1e-12 < 0.1 < np.abs((wave @ y).real).max()
    q = (m + k) @ [0.3, -1.1, 0.7]
    assert np.allclose(twins.waves(twins.slope(x, q)), 1j * q[:, None] * y, rtol=0, atol=1e-12)
    # two real states in one complex column
    assert np.allclose(twins.waves(x[:, :1] + 1j * x[:, 1:2]), y[:, :1] + 1j * y[:, 1:2], rtol=0, atol=1e-12)
    with pytest.raises(ValueError, match='pairs'):
        Twins(m, k + [0.5, 0, 0])


@pytest.mark.parametrize('functional', ['PBE', pytest.param(R2SCAN, marks=libxc)])
def test_real_numbers_only_save_time(silicon, functional):
    """A crystal without an inversion centre, at momenta that time reversal leaves where they are and at others."""
    q, found = REFERENCE['without symmetry'], []
    places = [*q['at'], [0.61, 0.52, 0.83]]
    for twins in (True, False):
        c = Crystal(q['cell'], places, [silicon] * 3, 8.0)
        assert not c.real_matrix
        r = ground_state(c, (2, 1, 3), tol=1e-11, functional=functional, twins=twins, width=0.01)
        kinds = {p.kind.kind for p in r['points'] if np.allclose(2 * p.k, np.rint(2 * p.k))}
        assert kinds == ({'f'} if twins else {'c'}) and len({p.kind.kind for p in r['points']}) == 1 + twins
        assert all(np.iscomplexobj(x) for x in r['states'])  # plane waves, for all that comes after
        found.append((c, r))
    (c, a), (_, b) = found
    assert a['energy'] == pytest.approx(b['energy'], abs=1e-4 * MEV)
    assert np.allclose(a['bands'], b['bands'], rtol=0, atol=1e-3 * MEV)
    assert np.allclose(forces(c, a), forces(c, b), rtol=0, atol=2e-6)
    # each can start from the other
    for before in (a, b):
        r = ground_state(c, (2, 1, 3), tol=1e-9, functional=functional, before=before, width=0.01)
        assert r['steps'] <= 2 and r['energy'] == pytest.approx(b['energy'], abs=1e-3 * MEV)


def test_transform():
    rng = np.random.default_rng(4)
    m = np.unique(rng.integers((-3, -2, 0), (4, 6, 5), (60, 3)), axis=0)
    size = (9, 10, 7)
    change = Transform(m, size)
    x = rng.normal(size=(len(m), 3)) + 1j * rng.normal(size=(len(m), 3))
    r = np.stack(np.meshgrid(*[np.arange(n) / n for n in size], indexing='ij'), -1)
    direct = np.exp(2j * np.pi * r @ m.T) @ x[:, 0]
    assert np.allclose(change.grid(x[:, 0]), direct.transpose(2, 0, 1))
    assert np.allclose(change.waves(change.grid(x[:, 1])), x[:, 1])
    assert [(i, j) for i, j, _ in pairs(x)] == [(0, 1), (1, 2), (2, 3)]
    assert [(i, j) for i, j, _ in pairs(x.real)] == [(0, 2), (2, 3)]


@pytest.mark.parametrize('name', ['diamond', 'without symmetry'])
def test_start_from_a_similar_crystal(silicon, name):
    """Another cell, other places, another cutoff: fewer steps to the same answer."""
    q = REFERENCE[name]
    cell, at = np.array(q['cell']), np.array(q['at'])
    old = ground_state(build(silicon, q, symmetry=name == 'diamond'), (2, 2, 2), tol=1e-11)
    lender = old['crystal']
    at[1] += [0.004, 0, 0] if name != 'diamond' else 0
    c = Crystal(1.02 * cell, at, [silicon] * 2, 12.5, symmetry=lender)
    fresh = ground_state(c, (2, 2, 2), tol=1e-11)
    r = ground_state(c, (2, 2, 2), tol=1e-11, before=old)
    assert r['converged'] and r['steps'] < fresh['steps']
    assert r['energy'] == pytest.approx(fresh['energy'], abs=1e-8)
    assert np.allclose(r['bands'], fresh['bands'], rtol=0, atol=1e-6)


def test_all_states_of_a_degenerate_level(silicon, solved):
    """At the zone centre silicon has levels of three. A solver that starts badly can lose one of them."""
    c, r = solved['diamond']
    p = Momentum(c, [0, 0, 0])
    p.set(r['V'])
    e = lowest(p, 8, tol=1e-6)[0]
    assert np.ptp(e[1:4]) < 1e-9 and np.ptp(e[4:7]) < 1e-9 and e[4] - e[3] > 0.05


@pytest.fixture(scope='module')
def reduced(solved):
    c, r = solved['diamond']
    return Reduced(c, r['V'], 8)


class TestReduced:
    def test_bands_at_any_momentum(self, solved, reduced):
        c, r = solved['diamond']
        assert reduced.basis.shape[1] < 130 and reduced.error < reduced.tol
        k = np.random.default_rng(3).random((12, 3)) * 2 - 1
        for x, e in zip(k, reduced.solve(k)):
            p = Momentum(c, x)
            p.set(r['V'])
            miss = np.abs(lowest(p, 10, tol=1e-6)[0][:8] - e)
            assert miss.max() < 2.0 * MEV and miss[:4].max() < 0.2 * MEV

    def test_the_zone_centre_keeps_its_symmetry(self, reduced):
        """The common set of plane waves has a little less symmetry than the crystal. The correction for its rim restores it."""
        plain, e = reduced.solve([[0, 0, 0]], common=True)[0], reduced.solve([[0, 0, 0]])[0]
        assert np.ptp(e[1:4]) < 0.2 * MEV < 0.8 * MEV < np.ptp(plain[1:4])

    def test_slopes(self, solved, reduced):
        c, _ = solved['diamond']
        k = reduced.wedge([[0.3, 0.17, 0.42]])[0]
        E, v = reduced.solve([k], slopes=True, common=True)
        for d in range(3):
            h = 2e-5 * np.eye(3)[d] @ np.linalg.inv(c.reciprocal)
            up, down = reduced.solve([k + h, k - h], common=True)
            assert np.allclose(v[0, :, d], (up - down) / 4e-5, atol=2e-6)


def test_wedge(silicon):
    """Momenta that symmetry connects have one image, also on the rim of the zone, where several images are equally short."""
    c = build(silicon, REFERENCE['diamond'])
    w = Wedge(c)
    for k in ([0.5, 0.25, 0.75], [0.5, 0.5, 0], [0.5, 0.5, 0.5], [0.11, 0.37, -0.23], [0.375, 0.375, 0.75]):
        images = w(np.array(k) @ w.turns + np.array([1, -2, 1]))
        assert np.ptp(images, axis=0).max() < 1e-9
        assert np.linalg.norm(images[0] @ c.reciprocal) <= np.linalg.norm(np.array(k) @ c.reciprocal) + 1e-9


def test_powers():
    k = np.random.default_rng(1).random((5, 3))
    x, slopes = powers(k, 4)
    assert x.shape == (5, 35)
    for d in range(3):
        h = 1e-5 * np.eye(3)[d]
        assert np.allclose(slopes[d], (powers(k + h, 4)[0] - powers(k - h, 4)[0]) / 2e-5, atol=1e-8)


@pytest.mark.parametrize('l', range(4))
def test_harmonics(l):
    """Orthonormal on the sphere, and the sum of squares is (2l + 1) / 4 pi in every direction."""
    x, w = np.polynomial.legendre.leggauss(8)
    phi = np.arange(16) * np.pi / 8
    s = np.sqrt(1 - x**2)
    v = np.stack([np.outer(s, np.cos(phi)), np.outer(s, np.sin(phi)), np.outer(x, np.ones(16))], -1).reshape(
        -1, 3
    )
    Y = harmonics(l, 3.7 * v)
    assert np.allclose(Y * np.repeat(w, 16) * np.pi / 8 @ Y.T, np.eye(2 * l + 1), atol=1e-12)
    assert np.allclose((Y**2).sum(axis=0), (2 * l + 1) / (4 * np.pi))


@pytest.mark.parametrize('n', [201, 200])
def test_simpson(n):
    r = np.linspace(0, 2, n)
    assert simpson(np.full(n, r[1])) @ np.exp(-r) == pytest.approx(1 - np.exp(-2), abs=1e-7)


def test_uniform_gas():
    """At a density of rs = 2 the correlation energy is -0.0448 Ha (Perdew and Wang 1992, table I: Ceperley and Alder's -0.0448)."""
    n = 3 / (4 * np.pi * 2.0**3)
    correlation = F.perdew_wang(n ** (1 / 3))[0]
    assert correlation == pytest.approx(-0.0448, abs=1e-4)
    e, v, s, _ = F.functional('LDA')(np.array([n]), np.array([0.0]))
    assert e[0] / n == pytest.approx(-0.458165 / 2 + correlation, abs=1e-6) and s[0] == 0


def of_the_papers(name, n, sigma):
    """The energy per volume as Perdew, Burke and Ernzerhof, and Hammer, Hansen and Norskov, write it, also for complex numbers."""
    a, a1, b1, b2, b3, b4 = 0.031091, 0.21370, 7.5957, 3.5876, 1.6382, 0.49294
    r = (3 / (4 * np.pi * n)) ** (1 / 3)
    ec = -2 * a * (1 + a1 * r) * np.log(1 + 1 / (2 * a * (b1 * r**0.5 + b2 * r + b3 * r**1.5 + b4 * r**2)))
    even = -0.75 * (3 / np.pi) ** (1 / 3) * n ** (4 / 3)
    if name == 'LDA':
        return even + n * ec
    beta, kappa, mu = 0.06672455060314922, 0.804, 0.06672455060314922 * np.pi**2 / 3
    beta, kappa, mu = {'PBEsol': (0.046, 0.804, 10 / 81), 'revPBE': (beta, 1.245, mu)}.get(
        name, (beta, kappa, mu)
    )
    gamma, k = (1 - np.log(2)) / np.pi**2, (3 * np.pi**2 * n) ** (1 / 3)
    s2, t2 = sigma / (2 * k * n) ** 2, sigma / (2 * (4 * k / np.pi) ** 0.5 * n) ** 2
    F = (
        1 + kappa * (1 - np.exp(-mu * s2 / kappa))
        if name == 'RPBE'
        else 1 + kappa - kappa / (1 + mu * s2 / kappa)
    )
    A = beta / gamma / (np.exp(-ec / gamma) - 1)
    H = gamma * np.log(1 + beta / gamma * t2 * (1 + A * t2) / (1 + A * t2 + A**2 * t2**2))
    return (0.75 if name == 'PBE0' else 1) * even * F + n * (ec + H)


@pytest.mark.parametrize('name', [x for x in F.FUNCTIONALS if x != 'EXX'])
def test_functionals_and_their_derivatives(name, monkeypatch):
    """Against the papers. The derivative as the imaginary part of f(x + ih) / h has no rounding error, however small h is."""
    n, s = (x.ravel() for x in np.meshgrid(10 ** np.linspace(-9, 2, 60), np.linspace(0, 6, 40)[1:] ** 2))
    sigma, h = s * (2 * (3 * np.pi**2 * n) ** (1 / 3) * n) ** 2, 1e-30
    e, v, w, none = F.functional(name)(n, sigma)
    true = of_the_papers(name, n, sigma)
    assert none is None and np.allclose(e, true, rtol=1e-11, atol=0)
    assert np.allclose(
        n * v, n * of_the_papers(name, n + 1j * h, sigma).imag / h, rtol=0, atol=1e-11 * np.abs(true)
    )
    # sigma is tiny where the density is: the step must be smaller than that
    by = of_the_papers(name, n + 0j, sigma * (1 + 1j * h)).imag / h
    assert np.allclose(sigma * w, by, rtol=0, atol=1e-11 * np.abs(true))
    # the shape of the arrays and their length do not matter, and an empty place gives nothing
    many = np.tile(n, 4)
    many[::7] = 0
    monkeypatch.setattr(F, 'PIECE', 1000)
    again = F.functional(name)(many.reshape(8, -1), np.tile(sigma, 4).reshape(8, -1))[0].ravel()
    assert np.allclose(again, np.where(many > 0, np.tile(e, 4), 0), rtol=1e-14, atol=0)


def test_a_functional_without_a_slope():
    """The electron gas is left, less the share of its exchange that is computed exactly."""
    n = np.array([0.03, 0.2])
    for name, (share, *_) in {
        **dict.fromkeys(('PBE', 'PBEsol', 'revPBE', 'RPBE'), (0,)),
        'PBE0': (0.25,),
    }.items():
        even = F.functional('LDA')(n, 0 * n)[0] + share * 0.75 * (3 / np.pi) ** (1 / 3) * n ** (4 / 3)
        assert F.functional(name)(n, 0 * n)[0] == pytest.approx(even, rel=1e-9)
    assert not np.any(F.functional('EXX')(n, n)[:3])


def test_filling():
    e = np.array([[-1.0, 0.0, 0.3], [-0.9, 0.1, 0.2]])
    f, mu, extra = fill(e, np.array([0.5, 0.5]), 3, 0.01)
    assert np.array([0.5, 0.5]) @ f.sum(axis=1) == pytest.approx(3) and 0 < mu < 0.1 and extra <= 0
    f, top, _ = fill(e, np.array([0.5, 0.5]), 4)
    assert f[:, :2].min() == 2 and top == 0.1
    with pytest.raises(ValueError, match='odd'):
        fill(e, np.array([0.5, 0.5]), 3)


def test_fermi_level_lies_in_the_gap():
    """Cold smearing counts the right number of electrons 0.93 widths above the highest filled band as well. Relaxations did not settle there."""
    e, w = np.array([[-1.0, -0.0003, 0.3], [-0.9, 0.0, 0.2]]), np.array([0.5, 0.5])
    f, mu, extra = fill(e, w, 4, 0.01, 'cold')
    assert np.array_equal(f, [[2, 2, 0], [2, 2, 0]]) and mu == pytest.approx(0.1) and extra == 0
    e[:, 2] = 0.01  # a gap of one width: the smearing stays
    f, mu, extra = fill(e, w, 4, 0.01, 'cold')
    assert w @ f.sum(axis=1) == pytest.approx(4) and f[0, 2] > 0


def test_only_norm_conserving_files(tmp_path):
    with open(FILE) as f:
        text = f.read().replace('is_ultrasoft="F"', 'is_ultrasoft="T"')
    (tmp_path / 'x.upf').write_text(text)
    with pytest.raises(ValueError, match='norm-conserving'):
        Pseudo(str(tmp_path / 'x.upf'))


def test_a_metal_gets_the_bands_that_hold_electrons(silicon):
    """Asked for three bands, where at some momenta a fourth holds electrons too. Without it the energy was wrong by 18 meV."""
    c = Crystal(4.78 * np.eye(3), [[0, 0, 0]], [silicon], 8.0)
    given = {'tol': 1e-10, 'width': 0.1, 'smearing': 'cold'}
    few, many = (ground_state(c, (4, 4, 4), bands=n, **given) for n in (3, 12))
    assert 3 < few['bands'].shape[1] < 12 and few['converged']
    assert few['energy'] == pytest.approx(many['energy'], abs=1e-9)
    assert np.allclose(few['density'], many['density'], rtol=0, atol=1e-6)
    r = ground_state(c, (4, 4, 4), bands=3, width=0.0, tol=1e-6)
    assert r['bands'].shape[1] == 3  # no smearing: as many as asked for


def test_empty_levels_of_a_metal_are_found_with_less_care(silicon, monkeypatch):
    monkeypatch.setattr(scf, 'FULL', 60)  # so that this small crystal needs a search
    c = Crystal(4.78 * np.eye(3), [[0, 0, 0]], [silicon], 8.0)
    given = {'bands': 8, 'tol': 1e-10, 'width': 0.01, 'smearing': 'cold'}
    work, search = ([], []), scf.lowest
    fast = ground_state(c, (4, 4, 4), log=lambda *a: work[0].append(a[3]), **given)
    monkeypatch.setattr(scf, 'lowest', lambda *a, need=None: search(*a))
    full = ground_state(c, (4, 4, 4), log=lambda *a: work[1].append(a[3]), **given)
    assert sum(work[0]) < 0.9 * sum(work[1])
    assert fast['energy'] == pytest.approx(full['energy'], abs=1e-10)
    assert full['occupations'].max(axis=0)[[2, 3]] == pytest.approx([2, 0], abs=1e-6)
    assert np.allclose(fast['bands'][:, :3], full['bands'][:, :3], rtol=0, atol=1e-6)
    assert np.allclose(fast['bands'], full['bands'], rtol=0, atol=scf.ROUGH)


def test_errors_of_the_states_do_not_stop_the_cycle(silicon, monkeypatch):
    """In a crystal with 128 atoms the errors of all states together came to be as large as the change of the density, which then stayed the same for
    good. In this small one the errors are made larger."""
    c, search, rng = (
        build(silicon, REFERENCE['without symmetry'], symmetry=False),
        scf.lowest,
        np.random.default_rng(1),
    )

    def careless(p, n, start, tol, need):
        e, x, products = search(p, n, start, tol, need=need)
        wrong = rng.normal(size=x.shape)
        return e, scf.orthonormal(x + 100 * tol * wrong / np.linalg.norm(wrong, axis=0)), products

    monkeypatch.setattr(scf, 'lowest', careless)
    r = ground_state(c, (2, 2, 2), tol=1e-10)
    monkeypatch.setattr(scf, 'PATIENCE', 1000)
    assert r['converged'] and r['steps'] < 0.8 * ground_state(c, (2, 2, 2), tol=1e-10)['steps']
