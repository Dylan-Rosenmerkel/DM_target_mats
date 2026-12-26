"""The loss function at every momentum in our own plane-wave engine: against direct solutions with all plane waves, against the answer to light, and against sum
rules."""

import json

import numpy as np
import pseudo_files
import pytest
from ase import Atoms
from test_planewave import FILE

from studio import response
from studio import structures as S
from studio.planewave import momenta
from studio.planewave.calculation import Calculation
from studio.planewave.crystal import Crystal
from studio.planewave.dielectric import Transitions, ends, filled_in, kernel, local_kernel, on_waves
from studio.planewave.momenta import Momenta, spinors
from studio.planewave.pseudo import Pseudo
from studio.planewave.reduced import Reduced
from studio.planewave.scf import Momentum, ground_state, lowest

FCC = np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]]) / 2
ENERGIES = np.concatenate([[0], np.geomspace(0.02, 9, 200)])  # Hartree
MESH = (3, 3, 3)


@pytest.fixture(scope='module', params=['two of a kind', 'two kinds', 'spin-orbit coupling'])
def solid(request, tmp_path_factory):
    """With an inversion centre; without one; without one and with spin-orbit coupling."""
    folder = tmp_path_factory.mktemp('files')
    p = Pseudo(pseudo_files.write(folder / 'a.upf', coupling=-0.05))
    other = (
        p
        if request.param == 'two of a kind'
        else Pseudo(pseudo_files.write(folder / 'b.upf', coupling=0.1, core=True))
    )
    c = Crystal(10.26 * FCC, [[0, 0, 0], [0.25] * 3], [p, other], 14.0, spinor='spin' in request.param)
    r = ground_state(c, (2, 2, 2), tol=1e-7)
    b = Reduced(c, r['V'], 24 // c.holds, tol=2e-6)
    return c, r, b


@pytest.fixture
def every_wave(monkeypatch):
    """For exact relations: test_compact_states_keep_their_short_waves looks at what is lost without the shortest ones."""
    monkeypatch.setattr(momenta, 'LOST', 1e-7)


def test_spinors():
    """The turn of a spin moves the three Pauli matrices as the turn moves the axes."""
    from scipy.spatial.transform import Rotation

    pauli = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
    half = [
        Rotation.from_rotvec(np.pi * np.array(a) / np.linalg.norm(a)).as_matrix()
        for a in ([1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 0], [0, 1, -1])
    ]
    P = np.concatenate([Rotation.random(20, random_state=2).as_matrix(), half, [np.eye(3)]])
    for sign in (1, -1):
        for p, U in zip(P, spinors(sign * P)):
            assert np.allclose(U @ U.conj().T, np.eye(2))
            assert np.allclose([U.conj().T @ s @ U for s in pauli], np.einsum('ab,bij->aij', p, pauli))


def test_a_transition_from_its_two_ends():
    """An even spread over the width, on a grid with uneven steps: its area, its place, its flat top, and the part in the answer to a steady field."""
    grid = np.concatenate([np.linspace(0, 1, 101), 1 + np.cumsum(np.linspace(0.01, 0.05, 80))])
    E, wide = (
        np.array([0.503, 0.71, 1.62, 0.004, 2.0, 3.39, 9.0]),
        np.array([0.3, 1e-9, 0.8, 0.1, 5.0, 0.4, 0.1]),
    )
    S = np.zeros((len(grid), len(E)))
    for i, row, weight, share in ends(grid, E, wide):
        np.add.at(S[i], row, weight * (1 - share))
        np.add.at(S[i + 1], row, weight * share)
    filled_in(grid, S)
    assert S.min() > -1e-12
    away = [0, 1, 2, 4]  # from both ends of the grid
    area, centre = S.sum(axis=0), grid @ S / np.maximum(S.sum(axis=0), 1e-9)
    assert np.allclose(area[:5], 1)
    assert np.allclose(centre[away], np.sqrt(E[away] ** 2 + np.minimum(wide, E)[away] ** 2 / 4), rtol=1e-3)
    assert area[6] == 0 and 0.4 < area[5] < 1  # beyond the end of the grid, and cut by it
    steady = (S[1:] / grid[1:, None] ** 2).sum(axis=0)
    assert np.allclose(steady[away], 1 / E[away] ** 2, rtol=5e-3)
    h = (grid[2:] - grid[:-2]) / 2
    top = S[1:-1, 0] / h
    inside = np.abs(grid[1:-1] - centre[0]) < 0.13
    assert inside.sum() > 20 and np.allclose(top[inside], area[0] / 0.3)
    assert np.abs(S[np.abs(grid - centre[0]) > 0.17, 0]).max() < 1e-12


def test_products_of_turned_states(solid, every_wave):
    """Sums over groups of levels of |<n k| exp(-i(q + G)r) |m k + q>|^2, with states from the wedge and with states solved at k and at k + q."""
    c, r, b = solid
    M = Momenta(b, round(c.electrons / c.holds), MESH, ENERGIES, reach=1.7)
    q = np.array([1, 0, 0]) / 3 if c.spinor else np.array([1, 2, 0]) / 3 - [0, 1, 0]
    direct = {}

    def states(k):
        key = tuple(np.round(k, 6))
        if key not in direct:
            p = Momentum(c, k)
            p.set(r['V'])
            e, x, _ = lowest(p, M.E.shape[1], tol=1e-8)
            x = x[:, : len(e)]
            full = np.zeros((len(c.m), p.parts, x.shape[1]), complex)
            full[c.index(p.m)] = x.reshape(p.parts, len(p.m), -1).transpose(1, 0, 2)
            direct[key] = e, full
        return direct[key]

    G = np.array([[0, 0, 0], [1, 0, 0], [0, -1, 1], [1, 1, 1], [0, 1, 0]])
    checked = 0
    for i in np.random.default_rng(5).choice(len(M.k), 9, replace=False):
        j = int(np.flatnonzero(np.abs((M.k[i] + q - M.k + 0.5) % 1 - 0.5).max(axis=1) < 1e-6)[0])
        e, x = states(M.k[i])
        f, y = states(M.k[i] + q)
        assert np.allclose(M.E[M.home[i]], e, atol=3e-4) and np.allclose(M.E[M.home[j]], f, atol=3e-4)
        found = M._amplitudes(i, j, q, G).transpose(1, 0, 2)
        exact = np.empty(found.shape, complex)
        for g, wave in enumerate(G):
            there = c.index(c.m + wave)
            use = there >= 0
            exact[:, :, g] = np.einsum(
                'gsn,gsm->nm', x[use][:, :, : M.low].conj(), y[there[use]][:, :, M.high :]
            )
        # groups of levels that are well apart, because small errors of the basis move strength between neighbours
        ends = [0, *(np.flatnonzero(np.diff(f[M.high :]) > 0.03) + 1)]
        assert len(ends) > 1
        for a, z in zip(ends, ends[1:]):
            ours, theirs = ((np.abs(t[:, a:z]) ** 2).sum(axis=(0, 1)) for t in (found, exact))
            assert np.allclose(ours, theirs, rtol=0.01, atol=2e-3)
            checked += theirs.max() > 0.05
    assert checked >= 9


@pytest.mark.parametrize('solid', ['two of a kind', 'two kinds'], indirect=True)
def test_compact_states_keep_their_short_waves(solid, monkeypatch):
    """A narrow well at every atom holds a state like a 3d shell. Cut at too few waves it is no longer orthogonal to the empty states, and at small momentum
    the crystal then answers to something that is not there."""
    c, r, _ = solid
    c = Crystal(c.cell, c.places, c.kinds, 30.0, spinor=c.spinor)
    r = ground_state(c, (2, 2, 2), tol=1e-6)
    size = 0.45  # bohr
    well = -14 * (np.pi * size**2) ** 1.5 / c.volume * np.exp(-c.g2 * size**2 / 4)
    V = r['V'] + well * np.exp(-2j * np.pi * c.m @ np.transpose(c.places)).sum(axis=1)
    b = Reduced(c, V, 40 // c.holds, tol=2e-6)
    w, found = np.linspace(0, 3, 40), {}
    for lost in (0, momenta.LOST, 0.2):
        monkeypatch.setattr(momenta, 'LOST', lost)
        M = Momenta(b, 12 // c.holds, MESH, ENERGIES, reach=1.5)
        kept = (np.abs(M.x) ** 2).sum(axis=(2, 3))
        assert kept.min() > 1 - lost - 0.02 * bool(lost) - 1e-4
        found[lost] = len(M.near), M.loss([1 / 3, 0, 0], w, 0.03)[1]['RPA'][0]
    (every, all_), (some, right), (few, wrong) = found.values()
    assert few < some < every
    assert np.abs(right - all_).max() < 0.01 * all_.max() and np.abs(wrong - all_).max() > 0.03 * all_.max()


@pytest.mark.parametrize('q', [[0, 0, 0], [1, 0, 0], [1, 1, 0], [1, 2, 0]])
def test_symmetry_only_saves_time(solid, every_wave, q):
    c, r, b = solid
    added = local_kernel(c, r['density'])
    M = Momenta(b, round(c.electrons / c.holds), MESH, ENERGIES, reach=2.5, added=added, faint=-1)
    q = np.array(q) / 3 - (np.array(q) > 1)
    w = np.linspace(0, 2, 60)
    few, found = M.loss(q, w, 0.01)
    symmetries, left = M._little(q)
    M._little = lambda q: ([(0, 1)], [(i, 1) for i in range(len(M.k))])
    whole, reference = M.loss(q, w, 0.01)
    assert len(left) < len(M.k) and sum(n for _, n in left) == len(M.k)
    assert np.allclose(few, whole) and len(few) > 45 and set(found) == {'RPA', 'ALDA'}
    # the reduced basis breaks the symmetry of a momentum: at 14, 20 and 28 hartree these two differ by up to 9e-4, 1.3e-4 and 4e-5 of the peak
    alike = [
        [np.abs(few - sign * v @ M.turns[i].T).sum(axis=1).argmin() for i, sign in symmetries] for v in few
    ]
    assert len(symmetries) > 1
    for name, all_ in reference.items():
        mean = np.array([all_[some].mean(axis=0) for some in alike])
        assert np.allclose(all_, mean, atol=2e-3 * all_.max())
        assert np.allclose(found[name], mean, atol=2e-3 * all_.max())


@pytest.mark.parametrize('q', [[0, 0, 0], [1, 0, 0], [1, 2, 0]])
def test_a_few_patterns_screen_like_all_waves(solid, q):
    """The answer within the patterns that screen best, against the one of all waves together, written down as in a textbook."""
    c, r, b = solid
    q, w = np.array(q) / 3 - (np.array(q) > 1), np.linspace(0, 2, 40)
    f, found, sizes = local_kernel(c, r['density']), {}, []
    for faint in (momenta.FAINT, -1):
        M = Momenta(b, round(c.electrons / c.holds), MESH, ENERGIES, reach=3.0, added=f, faint=faint)
        _, found[faint] = M.loss(q, w, 0.02)
        G, root, U, S, alone = M.strengths(q)
        assert np.allclose(U.conj().T @ U, np.eye(U.shape[1]), atol=1e-6)
        sizes.append(U.shape[1])
    assert sizes[0] < 0.6 * sizes[1] and sizes[1] == len(G)
    few, every = found.values()
    for name, x in every.items():
        assert np.abs(few[name] - x).max() < 3e-3 * x.max()
        assert np.allclose(few[name].sum(axis=1), x.sum(axis=1), rtol=0.02)
    if not q.any():
        return
    S = U @ S @ U.conj().T
    assert np.allclose(np.einsum('eaa->ea', S), alone, atol=1e-4 * alone.max())
    repulsion = root.astype(float)[:, None] * root
    more = on_waves(c, f, G) / repulsion
    for i in (3, 20):
        chi = np.einsum('e,eab->ab', kernel(w[i : i + 1], 0.02, ENERGIES)[0], S)
        for name, act in (('RPA', np.eye(len(G))), ('ALDA', np.eye(len(G)) + more)):
            answer = np.linalg.inv(np.eye(len(G)) - chi @ act) @ chi
            assert np.allclose(-np.diag(answer).imag, every[name][:, i], atol=1e-4 * every[name].max())


def test_no_momentum_is_light(solid, every_wave, monkeypatch):
    """For q -> 0 the average over the directions is that of the answer to light, which dielectric.py gets in another way, in both theories."""
    c, r, _ = solid
    b = Reduced(c, r['V'], 80 // c.holds, tol=2e-6)
    energies = np.concatenate(
        [[0], np.geomspace(0.02, 9, 800)]
    )  # the two write down the spread of a transition in different ways
    # light spreads each of several levels at one energy by its own slope; here it is their average, which makes a difference on so coarse a mesh
    monkeypatch.setattr(momenta, 'CLOSE', 1e-9)
    filled, added, w = round(c.electrons / c.holds), local_kernel(c, r['density']), np.linspace(0, 2, 40)
    v, found = Momenta(b, filled, MESH, energies, reach=2.0, added=added, faint=-1).loss([0, 0, 0], w, 0.02)
    T = Transitions(b, filled, MESH, energies, 2.0**2 / 2)
    assert np.allclose(v[0], 0)
    for name, more in (('RPA', None), ('ALDA', added)):
        eps = T.dielectric(w, 0.02, np.eye(3), 0.0, more)[0]
        light = (-1 / eps).imag.mean(axis=0)
        assert np.allclose(found[name][0], light, atol=2e-3 * light.max())
    assert np.abs(found['RPA'][0] - found['ALDA'][0]).max() > 0.01 * light.max()


def test_what_acts_between_the_electrons_of_a_uniform_gas(solid):
    """The slope of the potential with the density, from the formula of Perdew and Zunger for the correlation (their equations C3 and C4)."""
    c = solid[0]

    def potential(n):
        s = (3 / (4 * np.pi * n)) ** (1 / 3)
        if s >= 1:
            a, b, x = 1.0529, 0.3334, np.sqrt(s)
            return (
                -((3 * n / np.pi) ** (1 / 3))
                - 0.1423 * (1 + 7 / 6 * a * x + 4 / 3 * b * s) / (1 + a * x + b * s) ** 2
            )
        return (
            -((3 * n / np.pi) ** (1 / 3))
            + 0.0311 * np.log(s)
            - 0.048
            - 0.0311 / 3
            + 2 / 3 * 0.0020 * s * np.log(s)
            + (2 * -0.0116 - 0.0020) / 3 * s
        )

    for n in (0.004, 0.03, 0.5):
        density = np.zeros(len(c.m), complex)
        density[c.index(np.zeros((1, 3), int))] = n
        f = on_waves(c, local_kernel(c, density), np.array([[0, 0, 0], [1, 0, 0], [0, 1, -1]]))
        h = 1e-4 * n
        assert np.allclose(
            f, np.eye(3) * (potential(n + h) - potential(n - h)) / (2 * h), rtol=0.02, atol=1e-6
        )
    assert not local_kernel(c, density * 1e-5).any()  # too few electrons


@pytest.mark.parametrize('metal', [False, True])
def test_a_whole_run(metal, tmp_path, monkeypatch):
    """What a run leaves behind: a table that the Rate Lab reads, with all momenta of the mesh, the sum rule and the limit of light in it."""
    monkeypatch.chdir(tmp_path)
    a = 3.7 if metal else 5.43  # silicon with one atom in a dense cell is a metal
    atoms = [('Si', 0, 0, 0), ('Si', 0.25, 0.25, 0.25)][: 1 if metal else 2]
    run = Calculation(a * FCC, atoms, {'Si': FILE}, 'PBE', 300, (4, 4, 4), smearing=0.2 * metal)
    run.optics('x', highest=60, spacing=0.3, reach=4.0, between=0.7)
    with open('planewave.json', encoding='utf-8') as f:
        q = json.load(f)
    about, t = response.tabled(q), response.table('.')
    size, light = np.array(about['mesh']), q['optics']
    assert not response.tabled({'optics': {}}) and size.tolist() == ([5 if metal else 3] * 3)
    assert len(t['w']) == len(light['w'][::2]) and np.allclose(t['w'], light['w'][::2], atol=1e-4)
    assert np.allclose(t['kernels']['RPA'][0], light['directions']['x']['elf'][::2], rtol=1e-3, atol=1e-6)
    far = np.linalg.norm(t['q'], axis=1)
    assert far[0] == 0 and about['n'] == len(far) and 3.5 < far.max() <= 4
    assert far.max() == pytest.approx(about['qmax'])
    # as many momenta as fit into the sphere: all copies by symmetry together, and evenly in all directions
    volume = a**3 / 4
    assert t['weight'].sum() == pytest.approx(4 / 3 * np.pi * 4**3 * volume / (2 * np.pi) ** 3, rel=0.05)
    assert np.allclose(np.linalg.norm(np.einsum('oab,qb->oqa', t['ops'], t['q']), axis=2), far)
    # all outer electrons answer at every momentum: int W w dw = pi / 2 (plasma energy)^2, of which nonlocal forces change a little
    one, electrons = 2 * np.pi**2 * 14.3996 * 7.61996 / volume, 4 * len(atoms)
    for name in ('RPA', 'ALDA'):
        W = t['kernels'][name]
        assert np.isfinite(W).all() and W.min() >= 0 and W[1:].max() > 0.5
        sums = dict(about['f_sum'][name])
        mine = np.trapezoid(W * t['w'], t['w'], axis=1) / one
        near = np.abs(far - 1.5) <= 0.25
        assert sums[1.5] == pytest.approx(np.average(mine[near], weights=t['weight'][near]), rel=1e-3)
        assert 0.8 < sums[1.5] / electrons < 1.1
    # exchange and correlation hold the electrons that move away from each other less, which lowers the energies of the peaks
    first = np.trapezoid(t['kernels']['ALDA'] / np.maximum(t['w'], 0.1), t['w'], axis=1)
    assert (
        first >= np.trapezoid(t['kernels']['RPA'] / np.maximum(t['w'], 0.1), t['w'], axis=1) * 0.999
    ).all()
    # and the Rate Lab finds in it what stands there
    places = [x for _, *x in atoms]
    job = {
        'structure': S.to_dict(Atoms(['Si'] * len(atoms), cell=a * FCC, scaled_positions=places, pbc=True)),
        'name': 'Si',
    }
    job['params'] = {'kpts': [4, 4, 4]}
    source = response.momentum(job, {**q, 'gap': {'metal': metal, 'gap': 0.5}}, '.')
    assert source['kernel'] == 'ALDA' and source['gap'] == (0 if metal else 0.5)
    assert source['W'](0.0, 20.0) == pytest.approx(np.interp(20.0, t['w'], t['kernels']['ALDA'][0]))
