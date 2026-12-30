"""The states near the band edges and their velocities: the counting against crystals whose bands are known, the bands around a momentum against the
reduced basis that they come from."""

import itertools

import numpy as np
import pseudo_files
import pytest

from studio.planewave import functionals as F
from studio.planewave.crystal import HARTREE, Crystal
from studio.planewave.exchange import ground_state_with_exchange
from studio.planewave.flow import BIN, Around, Flow, Window, Zone
from studio.planewave.nearby import Nearby
from studio.planewave.pseudo import Pseudo
from studio.planewave.reduced import Reduced, Wedge
from studio.planewave.scf import ground_state

FCC = 4.0 * np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]])
SIGNS = list(itertools.product((1, -1), repeat=3))
FINER = np.array([0.25, 0.08]) / HARTREE


def count(zone, window, model, near, filled=None, processes=1, **more):
    """Flow.result() for a model(k) -> (energies, slopes, second derivatives), diagonal in its states."""

    class There:
        def __init__(self, i, spin):
            self.k = zone.start[i] @ zone.reciprocal

        def model(self, q, size):
            e, A, B = model(self.k + q)
            near = window.near(e)
            A = np.array([np.diag(x)[:, near] for x in A])
            B = np.array([[np.diag(x[near]) for x in y] for y in B])
            around = Around(window, e, near, (A, 0 * A), (B, 0 * B), size)
            return around.solve(np.zeros((1, 3)), size), around

        def solve(self, q, size):
            return self.model(q[0], size)[0]

    settings = {
        'spins': 1,
        'holds': 2,
        'joined': False,
        'reach': 0.1,
        'spacing': 0.04,
        'finer': FINER,
        **more,
    }
    flow = Flow(zone, window, There, near, filled=filled, **settings)
    return flow.result([flow.count(flow.share(r, processes)) for r in range(processes)])


def irreducible(turns, grid):
    """The momenta of an even grid that the symmetries leave."""
    grid = np.array(grid)
    points = np.array(list(itertools.product(*map(range, grid))))
    label = np.min([np.ravel_multi_index((points @ u.T % grid).T, grid) for u in turns], axis=0)
    return points[np.unique(label)] / grid


@pytest.mark.parametrize('processes', [1, 3])
def test_free_electrons(processes):
    """In an empty crystal the bands are those of free electrons, folded back, with all their crossings: V (2E)^(1/2) / pi^2 states at the energy E,
    which move with v^2 = 2E."""
    reciprocal = 2 * np.pi * np.linalg.inv(FCC).T
    back = np.linalg.inv(reciprocal)
    cubic = [np.diag(s)[list(p)] for p in itertools.permutations(range(3)) for s in SIGNS]
    turns = [np.rint(reciprocal @ R @ back).T.astype(int) for R in cubic]  # for fractions
    G = np.array(list(itertools.product(range(-3, 4), repeat=3))) @ reciprocal
    fermi, volume = 0.6, abs(np.linalg.det(FCC))

    def free(k):
        K = k + G
        e = (K**2).sum(axis=1) / 2
        order = np.argsort(e)
        ones = np.ones(len(G))
        return e[order], K[order].T, [[ones * (a == b) for a in range(3)] for b in range(3)]

    zone = Zone(reciprocal, [4] * 3, irreducible(turns, [4] * 3), turns)
    out = count(zone, Window(fermi - 0.04, fermi + 0.04), free, [fermi], processes=processes)
    e = fermi + out['parts'][0]['start'] / HARTREE + BIN * np.arange(len(out['parts'][0]['dos']))
    dos, v2 = np.array(out['parts'][0]['dos']), np.array(out['parts'][0]['v2'])
    right = volume * np.sqrt(2 * e) / np.pi**2
    # over 27 meV, as wide as the window of the Fermi function at room temperature
    smooth = np.exp(-((e[:, None] - e) ** 2) / (2 * 0.001**2))
    inner = abs(e - fermi) < 0.03
    for y, z in ((dos, right), (v2[0], right * 2 * e / 3)):
        assert (smooth @ y)[inner] == pytest.approx((smooth @ z)[inner], rel=0.02)
    assert np.abs(v2[3:]).max() < 1e-9 * v2[0].max()
    filled = out['below'] + dos[e < fermi].sum() * BIN
    assert filled == pytest.approx(volume * (2 * fermi) ** 1.5 / (3 * np.pi**2), rel=2e-3)


def test_a_semiconductor_with_two_valleys():
    """Bands from cosines: the lowest empty state is a quarter of the way along x, and at the opposite place."""
    a, gap, middle = np.array([5.0, 6.0, 7.0]), 0.05, 0.2
    mass = np.array([0.8, 0.3, 0.5])
    t = 1 / (mass * a**2)
    turns = [np.diag(s) for s in SIGNS]
    fold = np.array([2, 1, 1])  # along x the band has its lowest points at +-pi / 2a

    def bands(k):
        x = k * a * fold
        sign = np.array([-1, 1, 1])
        rise = (t / fold**2 * (1 - sign * np.cos(x))).sum()
        slope, bend = t / fold * a * sign * np.sin(x), t * a**2 * sign * np.cos(x)
        valence = -(0.5 / a**2 * (1 - np.cos(k * a))).sum(), -0.5 / a * np.sin(k * a), -0.5 * np.cos(k * a)
        e = np.array([middle + valence[0], middle + gap + rise])
        A = np.array([valence[1], slope]).T
        B = [[np.array([valence[2][i], bend[i]]) * (i == j) for j in range(3)] for i in range(3)]
        return e, A, B

    zone = Zone(np.diag(2 * np.pi / a), [4, 4, 3], irreducible(turns, [4, 4, 3]), turns)
    out = count(zone, Window(middle - 0.04, middle + gap + 0.04), bands, [middle, middle + gap], filled=[1])
    low, high = out['conduction'], out['valence']
    assert out['gap'] == pytest.approx(gap * HARTREE, abs=1e-6)
    assert np.abs(low['k']) == pytest.approx([0.25, 0, 0], abs=1e-4) and low['valleys'] == 2
    assert low['masses'] == pytest.approx(sorted(mass), rel=1e-4)
    assert high['k'] == pytest.approx([0, 0, 0], abs=1e-4) and high['masses'] == pytest.approx(
        [2] * 3, rel=1e-4
    )
    # carriers at 300 K: 2 valleys (m kT / 2 pi)^(3/2) with the factor 2 of the spin; velocities kT / m along each direction
    kT = 0.025852 / HARTREE
    e = out['parts'][1]['start'] / HARTREE + BIN * np.arange(len(out['parts'][1]['dos']))
    share = np.exp(-e / kT) * BIN
    n = np.array(out['parts'][1]['dos']) @ share
    assert n == pytest.approx(4 * np.prod(a) * np.prod(mass) ** 0.5 * (kT / (2 * np.pi)) ** 1.5, rel=0.06)
    assert np.array(out['parts'][1]['v2'][:3]) @ share / n == pytest.approx(kT / mass, rel=0.06)
    assert out['below'] + sum(out['parts'][0]['dos']) * BIN == pytest.approx(2, abs=1e-3)


# ---------------------------------------------------------------- the bands around a momentum
@pytest.fixture(scope='module')
def files(tmp_path_factory):
    d = tmp_path_factory.mktemp('files')
    return {
        x: Pseudo(pseudo_files.write(d / f'{x}.upf', coupling=-0.05 if x else None, orbitals=True))
        for x in (False, True)
    }


@pytest.mark.parametrize('kind', ['PBE', 'spin-orbit coupling', 'r2SCAN', 'U', 'HSE06', 'PBE0'])
def test_bands_around_a_momentum(files, kind):
    """A few states and second-order perturbation theory. What is left out grows with the third power of the distance, wherever the momentum lies."""
    spinor = 'spin' in kind
    c = Crystal(
        5.13 * np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]]),
        [[0, 0, 0], [0.25] * 3],
        [files[spinor]] * 2,
        10.0,
        spinor=spinor,
        U={'Si': ('3P', 3 / HARTREE)} if kind == 'U' else None,
    )
    n, functional = 16 // c.holds, {'r2SCAN': 'MGGA_X_R2SCAN+MGGA_C_R2SCAN'}.get(kind, 'PBE')
    if kind in ('HSE06', 'PBE0'):
        name = {'HSE06': 'HYB_GGA_XC_HSE06', 'PBE0': 'HYB_GGA_XC_PBEH'}[kind]
        r = ground_state_with_exchange(c, (2, 2, 2), F.functional(name), tol=1e-8)
        b = Reduced(c, r['V'], n, seeds=r['exchange'].inside(Wedge(c), r['points'], r['states']))
        b.exchange(r['exchange'], goal=1e-7)
    else:
        r = ground_state(c, (2, 2, 2), functional=functional, tol=1e-9)
        b = Reduced(c, r['V'], n, r['W'], r['U'])
    back = np.linalg.inv(c.reciprocal)
    level = b.solve([[0, 0, 0]], common=True)[0]
    window = Window(level[0] - 0.01, level[8 // c.holds] + 0.05)
    # inside the wedge and far outside of it, away from the rim, where another image takes over
    for k in ([0.31, 0.12, 0.05], [-0.62, 1.2, 0.17]):
        way, miss = np.array([0.6, -0.5, 0.62]), []
        around = Nearby(b, window, k)
        here, model = around.model(0.01 * way, 0.05)
        for step in (0.02, 0.04):
            first, e, v, _ = model.solve(step * way[None], 0.05)
            K = [
                np.array(k) + (0.01 + step) * way @ back + s * 1e-4 * np.eye(3)[d] @ back
                for d in range(3)
                for s in (0, 1, -1)
            ]
            true = b.solve(K, common=True)[:, first : first + e.shape[1]]
            keep = min(true.shape[1], 6 // c.holds)
            miss.append(np.abs(e[0] - true[0])[:keep].max())
            slope = (true[1::3] - true[2::3]) / 2e-4
            assert np.allclose(v[0, :keep].T, slope[:, :keep], atol=30 * step**2)
        assert here[0] == first and miss[0] < 2e-5 and miss[1] < 12 * miss[0] + 1e-7
