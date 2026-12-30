"""Bands, curvature and spin from small matrices around single momenta, against exact solutions at other momenta: their energies, the phase that they pick up
around a small loop, their spins, and how they change from one momentum to the next."""

import itertools

import numpy as np
import pseudo_files
import pytest

from studio import berry
from studio.planewave.crystal import BOHR, HARTREE, Crystal
from studio.planewave.patches import (
    CURLS,
    Centre,
    Current,
    Levels,
    Patch,
    Patches,
    bands,
    inverse_square,
    patches_of,
    spins,
    tensor,
    ways,
)
from studio.planewave.pseudo import Pseudo
from studio.planewave.reduced import Reduced
from studio.planewave.scf import Momentum, ground_state, lowest

FCC = np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]])
AXES = np.eye(3)
BANDS = 14  # of the exact solutions
# without any symmetry, inside and outside of the wedge that the basis is made for
PLACES = ([0.31, 0.12, 0.05], [-0.37, 0.21, 0.17], [0.09, -0.42, 0.3])
SPIN = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])


class Exact:
    """The states of a crystal as plane waves at any momentum, in the potential of its ground state r."""

    def __init__(self, crystal, r):
        self.crystal, self.r = crystal, r

    def at(self, k):
        """(energies, plane waves [spin, wave, state] by the whole numbers of the waves)."""
        p = Momentum(self.crystal, np.array(k))
        p.set(self.r['V'], self.r['W'], shells=self.r['U'])
        e, x = lowest(p, BANDS, tol=1e-9)[:2]
        box = np.zeros((1 + self.crystal.spinor, 21, 21, 21, BANDS), complex)
        for a, part in zip(box, np.split(x[:, :BANDS], len(box))):
            a[tuple(p.m.T)] = part  # negative numbers count from the end
        return e[:BANDS], box.reshape(len(box), -1, BANDS)

    def beside(self, k, step):
        """The same a Cartesian step away."""
        return self.at(np.array(k) + np.array(step) @ np.linalg.inv(self.crystal.reciprocal))


def overlap(a, b):
    return sum(x.conj().T @ y for x, y in zip(a, b))


def around(exact, k, some, h=0.004):
    """Curvature along x, y, z of these states together, from the phase around three small squares."""
    out = []
    for a, b in CURLS:
        corners = [(x * AXES[a] + y * AXES[b]) * h for x, y in ((-1, -1), (1, -1), (1, 1), (-1, 1))]
        x = [exact.beside(k, q)[1][:, :, some] for q in corners]
        turn = np.prod([np.linalg.det(overlap(x[i], x[i - 3])) for i in range(4)])
        out.append(-np.angle(turn) / (2 * h) ** 2)
    return np.array(out)


@pytest.fixture(scope='module')
def zincblende(tmp_path_factory):
    """Two kinds of atoms in the places of diamond, with spin-orbit coupling: no inversion centre."""
    d = tmp_path_factory.mktemp('files')
    kinds = [
        Pseudo(pseudo_files.write(d / 'one.upf', coupling=-0.05)),
        Pseudo(pseudo_files.write(d / 'other.upf', coupling=0.02, core=True)),
    ]
    c = Crystal(5.13 * FCC, [[0, 0, 0], [0.25] * 3], kinds, 10.0, spinor=True)
    r = ground_state(c, (2, 2, 2), functional='PBE', tol=1e-9)
    b = Reduced(c, r['V'], 24, r['W'], r['U'], tol=2e-6)
    e = b.solve(c.kpoints((6, 6, 6))[0], common=True)
    return Exact(c, r), b, [e[:, 7].max(), e[:, 8].min()]


@pytest.fixture(scope='module')
def whole(zincblende):
    _, b, near = zincblende
    return patches_of(b, near, 8, reach=0.1, flat=None, spacing=0.1)[0]


def test_there_is_something_to_see(zincblende):
    exact, _, near = zincblende
    assert not exact.crystal.inversion and near[1] - near[0] > 0.005
    e = exact.at(PLACES[0])[0]
    assert e[7] - e[6] > 1e-4  # the two spins have different energies


@pytest.mark.parametrize('k', PLACES)
def test_against_exact_states(zincblende, whole, k):
    (exact, b, _), model = zincblende, whole
    e, x = exact.at(k)
    found = model.states([k], 8 - model.first, more=('p',))
    ours = slice(8 - 4 - model.first, 8 + 2 - model.first)  # the bands near the gap
    true = slice(8 - 4, 8 + 2)
    # the basis has the waves of many momenta, which lowers its energies a little below those of the few waves at one momentum
    exact_there = b.solve([b.wedge(np.array([k]))[0]], common=True)[0, true]
    assert found['e'][0, ours] / HARTREE == pytest.approx(exact_there, abs=5e-5)
    assert found['e'][0, ours] / HARTREE == pytest.approx(e[true], abs=5e-4)
    h = 1e-3
    slope = np.array([exact.beside(k, h * a)[0] - exact.beside(k, -h * a)[0] for a in AXES]).T / (2 * h)
    assert found['v'][0, ours] / (HARTREE * BOHR) == pytest.approx(slope[true], abs=3e-3)
    s = np.einsum('awn,cab,bwn->nc', x.conj(), SPIN, x).real
    assert found['s'][0, ours] == pytest.approx(s[true], abs=0.02)
    # the curvature of all filled bands, and of the highest one alone
    sea, top = around(exact, k, range(8)), around(exact, k, [7])
    assert found['sea'][0] / BOHR**2 == pytest.approx(sea, abs=0.02)
    assert found['W'][0, 7 - model.first] / BOHR**2 == pytest.approx(top, abs=0.03 * np.linalg.norm(top))


@pytest.mark.parametrize('k', PLACES)
def test_light_that_turns(zincblende, whole, k):
    """How strongly each sense of rotation lifts an electron between the two highest filled and the two lowest empty bands: the change of the states with the
    momentum. The momenta lie outside of the wedge, where a symmetry of the crystal turns the axis of the light as well."""
    exact, h = zincblende[0], 1e-3
    e, x = exact.at(k)
    change = []
    for a in AXES[:2]:
        there = [overlap(x, exact.beside(k, s * h * a)[1])[:, 6:8] for s in (1, -1)]
        # the two filled states continued without turning into each other
        one, two = (w @ np.linalg.inv(w[6:8]) for w in there)
        change.append((one - two)[8:10] / (2 * h))
    across = np.array(change) * (e[6:8] - e[8:10, None])
    expected = np.stack([np.abs(across[0] + s * across[1]) ** 2 for s in (1j, -1j)], axis=-1)
    p = whole.states([k], 8 - whole.first, more=('p',), only=())['p'][0, :2, -2:] / (HARTREE * BOHR) ** 2
    preference = np.abs(expected[..., 0] - expected[..., 1]) / expected.sum(axis=-1)
    assert preference.max() > 0.04
    assert p == pytest.approx(expected, abs=0.02 * expected.max())


def direct(b, k, filled=8):
    """What the filled states add to the current of the spin [spin, current, field] at a momentum in the wedge, from all states of the basis."""
    H, push = next(b.at((k @ b.crystal.reciprocal)[None], True))
    e, y = np.linalg.eigh(H)
    low, up = y[:, :filled], y[:, filled:]
    v = up.conj().T @ np.array(push(low))  # <empty| dH/dk |filled>
    s = spins(b)[:, None]
    back = np.array(push(up))
    # <filled| s v + v s |empty> / 2
    j = low.conj().T @ (s @ back + np.array([push(x[0] @ up) for x in s])) / 2
    over = 1 / (e[filled:] - e[:filled, None]) ** 2
    return -2 * np.einsum('canm,bmn->cab', j * over, v, optimize=True).imag


def test_current_of_the_spin(zincblende):
    """In the gap: the same sum over the same momenta, with the average over the symmetries of the crystal done here one by one."""
    exact, b, near = zincblende
    current, c = patches_of(b, near, 8, reach=0.16, flat=None, spacing=0.08)[1], exact.crystal
    k, w = c.kpoints(current['mesh'])
    turns, signs = ways(c)
    T = np.linalg.inv(c.reciprocal) @ (turns * signs[:, None, None]) @ c.reciprocal
    mean = sum(a * direct(b, q) for a, q in zip(w, b.wedge(k)))
    mean = sum(np.linalg.det(t) * np.einsum('cab,ci,aj,bk->ijk', mean, t, t, t) for t in T) / len(T)
    # e^2 / hbar in siemens, per volume in cubic centimetres, half a quantum of spin for each electron
    expected = [2.434134e-4 / (2 * c.volume * BOHR * 1e-8) * mean[i, a, b] for i, (a, b) in enumerate(CURLS)]
    y = np.array(current['y'])
    middle = y[len(y) // 2]
    assert current['E'][40] / HARTREE == pytest.approx(np.mean(near), abs=1e-6)
    assert np.ptp(middle) < 1e-9 * np.abs(middle).max()  # a cubic crystal
    # it is the rest of contributions as large as those of the bands below, which nearly cancel
    assert middle == pytest.approx(expected, abs=1e-4 * np.abs(y).max())
    inside = (np.array(current['E']) > near[0] * HARTREE + 1e-6) & (
        np.array(current['E']) < near[1] * HARTREE - 1e-6
    )
    assert inside.sum() > 5 and np.ptp(y[inside], axis=0).max() < 1e-9 * np.abs(y).max()


def test_where_the_near_states_end(zincblende):
    """More or fewer states in the matrix, the others folded in: the answers near the gap stay. Patches of different sizes work side by side."""
    _, b, near = zincblende
    S, k, sizes = spins(b), b.wedge(np.array([[0.3, 0.1, 0.0], [0.4, 0.2, 0.1]])) @ b.crystal.reciprocal, []
    for x in k:
        for room in (0.0, 0.3):
            sizes.append(Centre(b, S, x, near[0] - room, near[1] + room).patch())
    q, few, many = np.array([[0.02, -0.01, 0.015]]), *sizes[:2]
    assert len(many.e) > len(few.e)
    one, two = (bands(p, q, 8, ('v', 'W', 's', 'sea', 'p')) for p in (few, many))
    shift = few.first - many.first
    for name in ('e', 'v', 'W', 's'):
        x, y = one[name][0, 7 - few.first], two[name][0, 7 - many.first]
        assert x == pytest.approx(y, abs=0.01 * np.abs(y).max()), name
    assert one['sea'] == pytest.approx(two['sea'], abs=0.01)
    lift = two['p'][:, : len(few.e) - 8 + few.first, shift:]
    assert one['p'] == pytest.approx(lift, abs=0.02 * np.abs(lift).max())
    # as if the zone had two momenta only
    back = np.linalg.inv(b.crystal.reciprocal)
    mixed = Patches(
        b.crystal.reciprocal,
        (2, 1, 1),
        [[0, 0, 0], [0.5, 0, 0]],
        np.eye(3)[None],
        [1],
        level=8,
        flat=None,
        patches=[many, sizes[2]],
    )
    x = mixed.states([q[0] @ back, [0.5, 0, 0] + q[0] @ back], 8 - mixed.first, more=('p',))
    assert mixed.n == min(p.first + len(p.e) for p in mixed.patches) - mixed.first
    assert x['p'].shape == (2, mixed.first + mixed.n - 8, 8 - mixed.first, 2)
    assert x['sea'][0] / BOHR**2 == pytest.approx(two['sea'][0], rel=1e-9)


def test_the_file(whole, tmp_path):
    model, k = whole, np.random.default_rng(3).random((40, 3)) * 3 - 1
    model.save(tmp_path / 'patches.npz')
    again = Patches.load(tmp_path / 'patches.npz')
    assert (again.first, again.n, again.level, again.flat) == (model.first, model.n, 8.0, None)
    one, two = (x.states(k, 8 - model.first, more=('p',)) for x in (model, again))
    for name, x in one.items():
        assert two[name] == pytest.approx(x, abs=2e-5 * np.abs(x).max()), name


def test_the_page_of_a_run(zincblende, whole, tmp_path, monkeypatch):
    """From the files that the engine leaves to the numbers of the page."""
    monkeypatch.setattr(berry, 'BUDGET', 0.3)
    exact, b, near = zincblende
    c = exact.crystal
    whole.save(tmp_path / 'patches.npz')
    k = np.linspace([0, 0, 0], PLACES[0], 12)
    bands_here = {'x': np.linspace(0, 1, 12).tolist(), 'ticks': [[0, 'G'], [1, 'here']], 'kpts': k.tolist()}
    # a current of the spin of 1 (hbar/e) S/cm in the gap, and 3 above it
    E = np.linspace(near[0] * HARTREE - 1, near[1] * HARTREE + 1, 81)
    y = np.where(near[1] * HARTREE > E, 1.0, 3.0)[:, None] * [1, 1, 1]
    spins_flow = {'E': E.tolist(), 'y': y.tolist(), 'error': (0 * y).tolist(), 'mesh': [22, 22, 22]}
    job = {
        'id': 'test',
        'goal': 'berry',
        'engine': 'builtin',
        'name': 'test',
        'structure': {
            'cell': (np.array(c.cell) * BOHR).tolist(),
            'atoms': [['Ga', 0, 0, 0], ['As', 0.25, 0.25, 0.25]],
            'pbc': [True] * 3,
        },
        'params': {'soc': True, 'spin': False, 'functional': 'PBE'},
        'meta': {'kpts': k.tolist()},
    }
    r = {
        'gap': {'metal': False, 'gap': (near[1] - near[0]) * HARTREE},
        'bands_soc': bands_here,
        'patches': {'spin_current': spins_flow, 'momenta': len(whole.start), 'miss': 1e-3},
    }
    x = berry.first(job, r, str(tmp_path))
    assert not (x['metal'] or x['none'] or x['layer']) and x['spin'] and x['whole']
    # the edges of the gap lie between the momenta that `near` was taken from
    top, bottom = (b.solve([x['edges'][side]['k']], common=True)[0] * HARTREE for side in ('top', 'bottom'))
    assert x['zero'] == pytest.approx(top[7], abs=2e-3) and top[7] >= near[0] * HARTREE
    assert x['gap'] == pytest.approx(bottom[8] - top[7], abs=3e-3) and bottom[8] <= near[1] * HARTREE
    there = whole.states([PLACES[0]], 8 - whole.first)['sea'][0]
    assert x['path']['W'][-1] == pytest.approx(there, abs=2e-3)
    assert x['spin_hall']['at'] == pytest.approx([1, 1, 1]) and x['spin_hall']['grid'] == [22, 22, 22]
    said = {}
    for size, value in ((1, 'below 2'), (3, 3.0)):
        x['spin_hall']['at'] = [size] * 3
        [s] = berry.sections(job, {**r, 'berry': x}, str(tmp_path), {})
        said = {i['label']: i['value'] for i in s['items']}
        assert said['Spin Hall conductivity'] == value


def test_what_time_reversal_and_a_crystal_vector_do(whole):
    model, k = whole, np.array(PLACES)
    a, b, c = (model.states(q, 8 - model.first) for q in (k, -k, k + [1, -2, 0]))
    for name, sign in (('e', 1), ('v', -1), ('W', -1), ('s', -1), ('sea', -1)):
        assert b[name] == pytest.approx(sign * a[name], abs=1e-6 * np.abs(a[name]).max()), name
        assert c[name] == pytest.approx(a[name], abs=1e-6 * np.abs(a[name]).max()), name


def test_a_crystal_without_the_coupling(tmp_path):
    """No spins, no current of them; with an inversion centre no curvature either."""
    kind = Pseudo(pseudo_files.write(tmp_path / 'plain.upf'))
    c = Crystal(5.13 * FCC, [[0, 0, 0], [0.25] * 3], [kind] * 2, 6.0)
    r = ground_state(c, (2, 2, 2), functional='PBE', tol=1e-9)
    b = Reduced(c, r['V'], 12, r['W'], r['U'])
    e = b.solve(c.kpoints((4, 4, 4))[0], common=True)
    model, current = patches_of(b, [e[:, 3].max(), e[:, 4].min()], 4, reach=0.15, flat=None, spacing=0.05)
    x = model.states(PLACES, 4 - model.first)
    assert current is None and model.S is None and x['s'] is None
    assert np.abs(x['sea']).max() < 1e-4 * np.abs(x['v']).max()
    there = b.solve([b.wedge(np.array(PLACES[:1]))[0]], common=True)[0]
    assert x['e'][0, 3 - model.first : 5 - model.first] / HARTREE == pytest.approx(there[3:5], abs=1e-4)


def test_the_tensor_of_a_crystal():
    """How many different numbers the current of the spin has: one in a cubic crystal, three in others, where symmetry brings in other components."""
    cube = [
        np.eye(3)[list(p)] * s
        for p in itertools.permutations(range(3))
        for s in itertools.product((1, -1), repeat=3)
    ]
    share, which = tensor(cube)
    assert len(share) == 1 and which.tolist() == [0, 0, 0]
    # an antisymmetric tensor is all that a cube leaves
    signs = np.array(
        [[[np.linalg.det(np.eye(3)[[i, j, k]]) for k in range(3)] for j in range(3)] for i in range(3)]
    )
    x = np.random.default_rng(1).random((3, 3, 3))
    assert (share[0] * x).sum() == pytest.approx((signs * x).sum() / 6)
    turn = lambda a: np.array([[np.cos(a), -np.sin(a), 0], [np.sin(a), np.cos(a), 0], [0, 0, 1]])  # noqa: E731
    hexagon = [m @ turn(i * np.pi / 3) for i in range(6) for m in (np.eye(3), np.diag([1, -1, -1]))]
    mean = sum(np.einsum('ijk,ia,jb,kc->abc', x, t, t, t) for t in hexagon) / 12  # all of them are rotations
    share, which = tensor(hexagon)
    for c, (a, b) in enumerate(CURLS):
        assert (share[which[c]] * x).sum() == pytest.approx(mean[c, a, b])
    share, which = tensor([np.eye(3)])
    assert sorted(which.tolist()) == [0, 1, 2]
    for c, (a, b) in enumerate(CURLS):
        assert np.argwhere(share[which[c]]).tolist() == [[c, a, b]]


def test_how_a_cell_of_the_mesh_fills():
    """Evenly between its lowest and its highest energy, but never inside the gap."""
    e, width = np.array([[-1.0, 1.0]]), np.array([[0.4, 0.2]])
    metal = Levels(np.array([-1.5, -1.2, -1.0, 0.0, 1.1]), 1).below(e, width, 0)[:, 0]
    assert metal == pytest.approx(np.array([[0, 0], [0.25, 0], [0.5, 0], [1, 0], [1, 0.75]]))
    gap = Levels(np.array([-1.0, -0.8, 0.0, 0.9, 1.0]), 1, (-0.9, 0.95)).below(e, width, 0)[:, 0]
    assert gap == pytest.approx(np.array([[0.8, 0], [1, 0], [1, 0], [1, 0], [1, 0.2]]))
    # a matrix that puts the states a little beyond the edges
    wrong, thin = np.array([[-0.85, 0.9]]), np.array([[0.01, 0.01]])
    gap = Levels(np.array([-0.89, 0.0, 0.949, 0.951]), 1, (-0.9, 0.95)).below(wrong, thin, 0)[:, 0]
    assert gap == pytest.approx(np.array([[1, 0], [1, 0], [1, 0], [1, 1]]))


def test_bands_that_meet_fill_together():
    """Two states of nearly one energy add huge numbers of opposite signs. They cancel only if both are as full as each other."""
    e, width = np.array([[0.0, 1e-7]]), np.array([[0.1, 0.3]])
    one, two = Levels(np.array([-0.2, 0.05]), 1).below(e, width, 0)[:, 0].T
    assert one == pytest.approx(two, abs=1e-6) and one[0] == pytest.approx(1 / 6, abs=1e-6)


def test_distances_that_change_within_a_cell():
    """The average of 1 / gap over a normal distribution of the gap, without the point where the gap is zero, over the gap itself."""
    x = np.linspace(-12, 12, 2_400_001)
    for gap in (0.003, 0.02, 0.09):
        s = 0.01
        even = np.exp(-((s * x + gap) ** 2) / (2 * s**2)) - np.exp(-((s * x - gap) ** 2) / (2 * s**2))
        use = x > 0  # what stands at +g and at -g together has no pole
        mean = np.trapezoid(-even[use] / x[use], x[use]) / (s * np.sqrt(2 * np.pi))
        assert inverse_square(np.array(gap), np.array(s**2)) == pytest.approx(mean / gap, rel=1e-3)
    assert inverse_square(np.array([0.05, 1e-9]), np.zeros(2)) == pytest.approx([400, 0])


def test_a_point_of_the_mesh_on_a_crossing():
    """Two bands cross at the middle of a cell. What the cell adds to the current follows from many small cells."""
    zero = np.zeros((3, 2, 2), complex)
    slopes = np.array([[[0, 0.04], [0.04, 0]], [[0, -0.04j], [0.04j, 0]], [[0.5, 0], [0, 0.2]]])
    patch = Patch(
        0, np.array([0, 3e-5]), slopes, np.zeros((6, 2, 2), complex), zero, zero, np.zeros(3), zero, zero
    )
    flow = np.zeros((1, 3, 2, 2), complex)
    flow[0, 0] = [[0, 0.3j], [-0.3j, 0]]  # along x, a quarter of a turn from the slope along x
    current = Current(flow, np.zeros((1, 3, 3, 2, 2)), np.zeros((1, 2, 2)), np.zeros(1))
    levels = Levels(np.array([-0.002, 0.0005, 0.001, 0.003]), 1)

    def share(n):
        edges = 0.02 * np.eye(3) / n
        q = (np.array(list(np.ndindex(n, n, n))) - (n - 1) / 2) @ edges
        e, value, change = current.at(patch, q, edges)
        full = levels.below(e, np.abs(change).sum(axis=0) / 2, 0)
        return np.einsum('lqn,qn->l', full, value[:, 0]) / len(q)

    fine = share(40)
    assert share(20) == pytest.approx(fine, rel=0.03)
    # The point alone cannot know what is around it, but it must not make up more than there is. Taken as it stands it adds 80,000
    assert np.abs(fine).max() < 4000
    assert np.abs(share(1)).max() < np.abs(fine).max()
