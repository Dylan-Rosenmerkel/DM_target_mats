"""The answer to light in our own plane-wave engine: against Quantum ESPRESSO 7.6, against cases with a known answer, and against itself."""

import json
import os

import numpy as np
import pytest
from test_planewave import FILE

from studio.planewave import dielectric
from studio.planewave.calculation import Calculation
from studio.planewave.crystal import HARTREE, Crystal
from studio.planewave.dielectric import Sea, Transitions, cosets, symmetric, transform
from studio.planewave.pseudo import Pseudo
from studio.planewave.reduced import Reduced
from studio.planewave.scf import ground_state

FCC = np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]]) / 2
ENERGIES = np.concatenate([[0], np.geomspace(0.02, 9, 700)])  # Hartree


def crystal(places, **more):
    return Crystal(10.2612 * FCC, places, [Pseudo(FILE)] * 2, 12.0, **more)


@pytest.fixture(scope='module')
def silicon():
    c = crystal([[0, 0, 0], [0.25, 0.25, 0.25]])
    r = ground_state(c, (4, 4, 4), tol=1e-10)
    return c, r, Reduced(c, r['V'], 54)


def test_static_constant_of_silicon(silicon):
    """ph.x with epsil and lrpa (the random-phase approximation), the same file, cutoff and 4 x 4 x 4 momenta."""
    _, _, b = silicon
    T = Transitions(b, 4, (4, 4, 4), ENERGIES, 5.0)
    full, head = T.dielectric([0], 1e-6, [[1, 0, 0], [0, 0, 1], [1, 1, 1]])
    assert np.allclose(full[:, 0], 22.1701, rtol=1e-3)
    assert np.ptp(full[:, 0].real) < 1e-9  # equal in all directions
    assert (head[:, 0].real > full[:, 0].real + 1).all()  # local fields screen the field


def test_a_few_momenta_at_a_time(silicon, monkeypatch):
    """Large crystals take fewer momenta in one go, down to a single one."""
    _, _, b = silicon
    found = []
    for together in (dielectric.TOGETHER, 1000, 1):
        monkeypatch.setattr(dielectric, 'TOGETHER', together)
        shares = []
        T = Transitions(b, 4, (4, 4, 4), ENERGIES, 2.0, tell=shares.append)
        found.append((len(shares), T.dielectric([0.1], 0.01, [[1, 0, 0]])[0][0, 0]))
        assert shares[0] == 0 and shares == sorted(shares) and shares[-1] < 1
    assert found[0][0] == 1 < found[1][0] < found[2][0] == len(T.k)
    assert np.allclose([x for _, x in found], found[0][1], rtol=1e-6)


def test_spread_of_a_transition(silicon):
    """Over the energies that it takes within its cell of the mesh, while its strength and its part in the answer to a steady field stay the same."""
    T = Transitions(silicon[2], 4, (1, 1, 1), np.linspace(0, 1, 201))
    E = T.energies
    for wide in (0.0, 0.03, 0.2):
        T.strength[:] = 0
        T._gather(np.array([0.5021]), np.array([wide]), np.array([[2.0, 0, 0]]), map)
        dielectric.filled_in(E, T.strength)
        s = T.strength[:, 0, 0].real
        assert s[0] == 0 and (s > -1e-12).all()
        assert (s[1:] / E[1:] ** 2).sum() == pytest.approx(4 / 0.5021**2, rel=1e-3)
        assert s.sum() == pytest.approx(4, rel=1e-4)
        mean, middle = (s * E).sum() / s.sum(), (0.5021**2 + wide**2 / 4) ** 0.5
        assert mean == pytest.approx(middle, abs=1e-4)
        assert ((s * (E - mean) ** 2).sum() / s.sum()) ** 0.5 == pytest.approx(wide / 12**0.5, abs=0.003)
        some = E[s > 1e-9]
        step = E[1]
        assert middle - wide / 2 - 2 * step < some[0] and some[-1] < middle + wide / 2 + 2 * step


def test_strengths_are_the_change_of_the_states(silicon):
    """<m|dH/dk|n> / (E_n - E_m) from the program, and what the filled states at two neighbouring momenta tell about it."""
    c, _, b = silicon
    k, step, way = np.array([0.31, 0.17, 0.07]), 2e-4, np.array([0.9, 0.36, -0.27])
    k = b.wedge(k[None])[0]
    before, here, after = (
        next(iter(b.states(k + s * step * way @ np.linalg.inv(c.reciprocal)))) for s in (-1, 0, 1)
    )
    filled = [x[2][:, :4] @ x[2][:, :4].conj().T for x in (before, after)]
    _, e, y, push = here
    change = y[:, 4:].conj().T @ ((filled[1] - filled[0]) / (2 * step)) @ y[:, :4]
    mine = y[:, 4:].conj().T @ np.einsum('d,dfn->fn', way, push)[:, :4] / (e[:4] - e[4:, None])
    assert np.abs(change).max() > 0.5
    assert np.abs(change - mine).max() < 1e-5


def test_symmetry_only_saves_time(monkeypatch):
    """A crystal without inversion in the origin: the sum over one wedge and the turns against the sum over the whole zone. Without the spread of a
    transition over energies: equal energies leave open which slopes belong to them, and this mesh has little else."""
    whole = dielectric.ends
    monkeypatch.setattr(dielectric, 'ends', lambda energies, E, wide: whole(energies, E, 0 * wide))
    places = [[0.02, 0.05, 0.11], [0.27, 0.30, 0.36]]
    found = []
    for symmetry in (True, False):
        c = crystal(places, symmetry=symmetry)
        r = ground_state(c, (2, 2, 2), tol=1e-9)
        T = Transitions(Reduced(c, r['V'], 12, mesh=2, tol=1e-6), 4, (2, 2, 2), ENERGIES[::3], 2.0)
        w = np.array([0.0, 0.1, 0.5])
        found.append((len(T.k), *T.dielectric(w, 0.01, [[1, 0, 0], [0.3, 0.5, -0.8]])))
    (few, *a), (many, *b) = found
    assert few < many
    for x, y in zip(a, b):
        assert np.allclose(x, y, rtol=2e-3)


def test_symmetries_in_steps(silicon):
    """The averages over a few symmetries one after the other are the average over all."""
    c = silicon[0]
    rng = np.random.default_rng(1)
    f = np.exp(-c.g2) * (rng.normal(size=len(c.m)) + 1j * rng.normal(size=len(c.m)))
    steps, x = cosets(c.rotations, c.shifts), f
    assert np.prod([len(s) for s in steps]) == len(c.rotations) == 48
    for step in steps:
        out = np.zeros_like(x)
        for i in step:
            to, phase = c.turned(i)
            out[to] += x * phase
        x = out / len(step)
    assert np.allclose(x, c.symmetrise(f), rtol=0, atol=1e-12)


def test_transform_of_a_spectrum():
    """Triangles of area 1 on an uneven grid, integrated numerically."""
    E = np.array([0, 0.3, 0.5, 1.1])
    z = np.array([0.4 + 0.05j, 2.0 + 0.01j, -1.0 + 0.2j])
    x = np.linspace(0, 1.1, 400001)
    for i in range(4):
        s = np.interp(x, E, np.eye(4)[i])
        s /= np.trapezoid(s, x)
        true = [np.trapezoid(s / (v - x), x) for v in z]
        assert np.allclose(transform(z, E)[:, i], true, rtol=1e-6)


def test_free_electrons():
    """Electrons without a crystal: the square of the plasma frequency is 4 pi n. A mesh of n^3 momenta misses it by about 1 / n^2."""
    a, count = 6.0, 0.9  # bohr; electrons in a cubic cell. Their sphere just fits into the zone
    for n, error in ((15, 0.05), (31, 0.012)):
        t = (np.arange(n) - n // 2) / n
        k = np.stack(np.meshgrid(t, t, t, indexing='ij'), -1).reshape(-1, 3) * 2 * np.pi / a
        u = (np.arange(6) + 0.5) / 6 - 0.5
        inside = np.stack(np.meshgrid(u, u, u, indexing='ij'), -1).reshape(-1, 3) * 2 * np.pi / a / n
        E, v, w = (k**2).sum(axis=1)[:, None] / 2, k[:, None], np.full(len(k), 1 / len(k))
        sea = Sea(E, v, w, count / 2, inside)
        assert 2 * w @ sea.filled(E, v)[:, 0] == pytest.approx(count, abs=1e-6)
        assert sea.level == pytest.approx((3 * np.pi**2 * count / a**3) ** (2 / 3) / 2, rel=0.02)
        found = 4 * np.pi * 2 / a**3 * np.einsum('k,kn,kna,knb->ab', w, sea.edge(E, v), v, v)
        assert np.allclose(found, 4 * np.pi * count / a**3 * np.eye(3), rtol=error, atol=1e-6)


def test_a_tensor_takes_the_symmetry_of_the_crystal(silicon):
    x = np.random.default_rng(2).normal(size=(3, 3))
    assert np.allclose(symmetric(silicon[0], x), np.trace(x) / 3 * np.eye(3))


@pytest.fixture
def run(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)

    def optics(functional='PBE', smearing=0.0, **more):
        c = Calculation(
            5.43 * FCC,
            [('Si', 0, 0, 0), ('Si', 0.25, 0.25, 0.25)],
            {'Si': FILE},
            functional,
            300,
            (3, 3, 3),
            smearing=smearing,
        )
        c.optics('xz', highest=40, spacing=0.3, **more)
        with open('planewave.json', encoding='utf-8') as f:
            return json.load(f)

    return optics


def test_a_whole_run(run):
    q = run()
    o, gap = q['optics'], q['edges']['cbm'] - q['edges']['vbm']
    x, z = (o['directions'][d] for d in 'xz')
    w, eps = np.array(o['w']), np.array(x['eps1']) + 1j * np.array(x['eps2'])
    assert w[0] == 0 and 39 < w[-1] <= 40 and (np.diff(w) > 0).all()
    assert np.allclose(x['eps1'], z['eps1'], rtol=1e-6)
    assert np.allclose(x['elf'], -(1 / eps).imag)
    assert (eps.imag[1:] > 0).all()
    # Kramers and Kronig: the real part at zero follows from the absorption
    assert 1 + 2 / np.pi * np.trapezoid(eps.imag[1:] / w[1:], w[1:]) == pytest.approx(eps[0].real, rel=0.02)
    # all four outer electrons answer; the nonlocal part of the pseudopotential changes the sum a little
    volume = 5.43**3 / 4
    total = 2 / np.pi * np.trapezoid(w * x['elf'], w)
    assert total == pytest.approx(4 * np.pi * 14.3996 * 7.61996 * 8 / volume, rel=0.1)
    assert o['scissor'] == 0 and 0.3 < gap < 0.8
    assert o['waves'] > 100


def test_shift_of_the_empty_bands(run):
    """The gap is brought to the one that was asked for, and the absorption starts that much later."""
    plain, target = run(), run(gap=1.17)
    gap = plain['edges']['cbm'] - plain['edges']['vbm']
    by = target['optics']['scissor']
    assert by == pytest.approx(1.17 - gap, abs=1e-6)
    a, b = (q['optics']['directions']['x'] for q in (plain, target))
    assert b['eps1'][0] < a['eps1'][0]
    peaks = [
        q['optics']['w'][int(np.argmax(q['optics']['directions']['x']['eps2']))] for q in (plain, target)
    ]
    assert peaks[1] - peaks[0] == pytest.approx(by, abs=0.15)


def test_a_metal_has_free_electrons(tmp_path, monkeypatch):
    """Silicon with one atom in a dense cell is a metal with four electrons. Its response at low energies is that of the free ones."""
    monkeypatch.chdir(tmp_path)
    c = Calculation(3.7 * FCC, [('Si', 0, 0, 0)], {'Si': FILE}, 'PBE', 300, (6, 6, 6), smearing=0.2)
    c.optics('x', highest=40, spacing=0.2)
    with open('planewave.json', encoding='utf-8') as f:
        q = json.load(f)
    o = q['optics']
    x, w, free = o['directions']['x'], np.array(o['w']), o['free_electrons_eV'][0]
    assert q['metal'] and 'edges' not in q
    assert w[0] > 0  # at zero the answer of a metal has no limit
    assert o['scissor'] == 0
    # wp^2 = 4 pi n for all electrons is the upper limit; transitions between bands take the rest
    most = np.sqrt(4 * np.pi * 14.3996 * 7.61996 * 4 / (3.7**3 / 4))
    assert 0.3 * most < free < most
    assert x['eps2'][0] == pytest.approx(free**2 * 0.1 / (w[0] * (w[0] ** 2 + 0.01)), rel=0.05)
    assert os.path.exists('progress.json') and pytest.approx(27.2114, abs=1e-3) == HARTREE
