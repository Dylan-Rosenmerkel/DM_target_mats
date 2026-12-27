"""Berry curvature and spin of a Wannier model against models with known answers and against small loops around a momentum."""

import numpy as np
import pytest

from studio import curvature as C

SIGMA = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]], complex)


def model(cell, hops, at, S=None, r=None):
    """hops: {(R1, R2, R3): matrix}, each given once; at: places of the functions (A)."""
    n = len(at)
    H = {}
    for R, h in hops.items():
        for key, m in ((R, np.array(h, complex)), (tuple(-x for x in R), np.array(h, complex).conj().T)):
            H[key] = H.get(key, 0) + m / 2
    H.setdefault((0, 0, 0), np.zeros((n, n), complex))
    T = np.array(sorted(H))
    pos = np.zeros((len(T), 3, n, n), complex)
    pos[sorted(H).index((0, 0, 0))][:, range(n), range(n)] = np.array(at).T
    for R, x in (r or {}).items():
        pos[sorted(H).index(R)] += x
        pos[sorted(H).index(tuple(-v for v in R))] += np.array(x).conj().swapaxes(1, 2)
    spin = None
    if S is not None:
        spin = np.zeros((len(T), 3, n, n), complex)
        spin[sorted(H).index((0, 0, 0))] = S
    return C.Bloch(cell, T, np.array([H[tuple(t)] for t in T]), pos, spin)


def honeycomb(mass, t2=0.0, phase=0.0, t=-1.0, more=None):
    """Haldane's model; without t2 a layer with two different atoms."""
    a = 2.5
    cell = np.array([[a, 0, 0], [a / 2, a * 3**0.5 / 2, 0], [0, 0, 20]])
    at = [[0, 0, 0], (cell[0] + cell[1]) / 3]
    s = t2 * np.exp(1j * phase)
    hops = {(0, 0, 0): [[mass / 2, t], [t, -mass / 2]]}  # each is added to its own adjoint and halved
    for R in ((-1, 0, 0), (0, -1, 0)):
        hops[R] = [[0, 2 * t], [0, 0]]
    for R in ((1, 0, 0), (-1, 1, 0), (0, -1, 0)):
        hops[R] = np.array(hops.get(R, np.zeros((2, 2))), complex) + 2 * np.diag([s, s.conj()])
    return model(cell, hops, at, r=more)


def around(m, k, band, size=1e-4):
    """The phase of a state carried around a small square, over its area: the definition of the curvature. Uses nothing but the states."""
    B = np.linalg.inv(m.cell).T
    out = []
    for a, b in C.PAIRS:
        steps = size * np.array([[-1, -1], [1, -1], [1, 1], [-1, 1]]) / 2
        corners = [
            np.asarray(k) + m.cell @ (x * np.eye(3)[a] + y * np.eye(3)[b]) / (2 * np.pi) for x, y in steps
        ]
        states = []
        for q in corners:
            phase = np.exp(2j * np.pi * (m.T @ q))
            h = (phase @ m.H).reshape(m.n, m.n)
            states.append(np.linalg.eigh((h + h.conj().T) / 2)[1][:, band])
        x = 1
        for i in range(4):
            u, v = states[i], states[(i + 1) % 4]
            # <u | exp(-i q r) | v> between neighbours: positions of the functions, to first order in the step
            q = (corners[(i + 1) % 4] - corners[i]) @ B * 2 * np.pi
            middle = (corners[(i + 1) % 4] + corners[i]) / 2
            A = np.tensordot(q, (np.exp(2j * np.pi * (m.T @ middle)) @ m.r).reshape(3, m.n, m.n), 1)
            w, V = np.linalg.eigh((A + A.conj().T) / 2)
            x *= u.conj() @ (V * np.exp(-1j * w)) @ V.conj().T @ v
        out.append(-np.angle(x) / size**2)
    return np.array(out)


@pytest.mark.parametrize('k', [(0.1, 0.2, 0), (0.3, 0.31, 0), (0.62, 0.7, 0), (0.45, 0.05, 0.3)])
def test_curvature_is_the_phase_around_a_loop(k):
    """Also with matrix elements of the position between different functions, which every real model has."""
    for more in (None, {(1, 0, 0): np.random.default_rng(3).normal(size=(3, 2, 2)) * 0.2}):
        m = honeycomb(0.8, 0.12, 0.7, more=more)
        x = m.states([k])
        for band in (0, 1):
            assert x['W'][0, band] == pytest.approx(around(m, k, band), rel=2e-3, abs=2e-3)


def test_a_massive_layer():
    """At the corner of the zone the filled band has 2 (hbar v)^2 / gap^2, with opposite signs in the two valleys."""
    mass, t, a = 0.5, 1.0, 2.5
    m = honeycomb(2 * mass)
    v = 3**0.5 / 2 * a * t
    K = [(1 / 3, 1 / 3, 0), (2 / 3, 2 / 3, 0), (1 / 3, 2 / 3, 0), (2 / 3, 1 / 3, 0)]
    e = m.energies(K)
    corner = [k for k, x in zip(K, e) if x[1] - x[0] == pytest.approx(2 * mass, abs=1e-6)]
    assert len(corner) == 2
    x = m.states(corner, 1)
    assert np.abs(x['W'][:, 0, 2]) == pytest.approx(2 * v**2 / (2 * mass) ** 2, rel=1e-5)
    assert x['W'][0, 0, 2] == pytest.approx(-x['W'][1, 0, 2]) and np.allclose(x['sea'], x['W'][:, 0])
    assert abs(C.chern(m, 1)) < 1e-6


@pytest.mark.parametrize(('mass', 'expected'), [(0.0, 1), (0.6, 1), (1.6, 0)])
def test_haldane(mass, expected):
    """A layer that carries a Hall current without a field, until the difference of its atoms wins: |mass| > 3 sqrt(3) t2 sin(phase)."""
    m = honeycomb(2 * mass, 0.2, np.pi / 2)
    assert abs(C.chern(m, 1, 80)) == pytest.approx(expected, abs=2e-3)
    assert C.chern(m, 2, 20) == pytest.approx(0, abs=1e-5)  # all bands together have none
    turned = honeycomb(2 * mass, 0.2, -np.pi / 2)
    assert C.chern(turned, 1, 80) == pytest.approx(-C.chern(m, 1, 80), abs=2e-3)


def test_filled_bands_that_touch():
    """Two copies of a layer with the same energies: each filled state alone is undefined, together they have twice the curvature."""
    one = honeycomb(0.8, 0.12, 0.7)
    T, k = one.T, [(0.31, 0.3, 0), (0.1, 0.4, 0)]
    n, H = len(T), one.H.reshape(-1, 2, 2)
    r = one.r.reshape(n, 3, 2, 2)
    double = C.Bloch(one.cell, T, np.kron(np.eye(2), H), np.kron(np.eye(2), r))
    assert double.states(k, 2)['sea'] == pytest.approx(2 * one.states(k, 1)['sea'], rel=1e-4)


def rashba(alpha, t=1.0, a=4.0):
    """A square lattice with E = k^2 and a spin-orbit term alpha (kx sy - ky sx)."""
    cell = np.diag([a, a, 20.0])
    s, b = -t / 2 * np.eye(2), alpha / (2 * a)
    hops = {(0, 0, 0): 4 * t * np.eye(2) / 2 * 1.0}
    hops[(1, 0, 0)] = 2 * (s - 1j * b * SIGMA[1])
    hops[(0, 1, 0)] = 2 * (s + 1j * b * SIGMA[0])
    return model(cell, hops, [[0, 0, 0]] * 2, S=SIGMA)


def test_spin_lies_across_the_momentum():
    """The two bands of a surface with spin-orbit coupling turn their spins around the centre in opposite directions."""
    m = rashba(0.6)
    for angle in np.linspace(0, 6, 7):
        d = np.array([np.cos(angle), np.sin(angle), 0])
        x = m.states([0.01 * d * 1.0])
        q = 0.01 * d
        way = np.array([-q[1], q[0], 0]) / 0.01
        assert x['s'][0, 0] == pytest.approx(-way, abs=1e-3) and x['s'][0, 1] == pytest.approx(way, abs=1e-3)
    assert np.linalg.norm(m.states([(0.13, 0.29, 0)])['s'], axis=-1) == pytest.approx(1)


def test_strength_of_the_splitting():
    """alpha from the place and the depth of the ring of lowest energy, as it is read off a band structure."""
    alpha, t, a = 0.3, 1.0, 4.0
    m = rashba(alpha, t, a)
    k = np.zeros((4000, 3))
    k[:, 0] = np.linspace(0, 0.1, 4000)
    e = m.energies(k)[:, 0]
    i = int(e.argmin())
    assert C.rashba(e[0] - e[i], 2 * np.pi / a * k[i, 0]) == pytest.approx(alpha, rel=0.02)


def test_slopes():
    m = honeycomb(0.8, 0.12, 0.7)
    k = np.array([0.13, 0.27, 0.0])
    h = 1e-5
    for c in range(3):
        d = h * m.cell @ np.eye(3)[c] / (2 * np.pi)
        slope = (m.energies([k + d]) - m.energies([k - d]))[0] / (2 * h)
        assert m.states([k])['v'][0, :, c] == pytest.approx(slope, abs=1e-4)


def test_hall_conductivity_of_a_stack():
    """Layers with one conductance quantum each, 20 A apart: e^2 / (h c), and none without the broken time reversal."""
    m = honeycomb(0.0, 0.2, np.pi / 2)
    s = C.hall(m, 0.0, (60, 60, 1))[0][0]
    assert (
        abs(s[2]) == pytest.approx(C.CONDUCTANCE / (2 * np.pi) / 20e-8, rel=5e-3)
        and np.abs(s[:2]).max() < 1e-3
    )
    assert np.abs(C.hall(honeycomb(0.6), [-0.9, 0.0], (30, 30, 1))[0]).max() < 1e-3


def kane_mele(so=0.2, mass=0.3):
    """Haldane's layer for one spin and its mirror image for the other: no Hall current, but one of spin."""
    up, down = (honeycomb(2 * mass, so, x * np.pi / 2) for x in (1, -1))
    n = len(up.T)
    both = lambda x, y, rows: np.stack(  # noqa: E731
        [
            np.block([[a, np.zeros((2, 2))], [np.zeros((2, 2)), b]])
            for a, b in zip(x.reshape(-1, 2, 2), y.reshape(-1, 2, 2))
        ]
    ).reshape(n, *rows, 4, 4)
    S = np.zeros((n, 3, 4, 4), complex)
    S[(up.T == 0).all(1).argmax()] = np.kron(SIGMA, np.eye(2)).reshape(3, 4, 4)
    return C.Bloch(up.cell, up.T, both(up.H, down.H, ()), both(up.r, down.r, (3,)), S)


def test_spin_hall_conductivity():
    """The spin carried across the field by the two spins of a two-dimensional topological insulator is e / 2 pi, or e^2 / h in units of hbar / e. An
    electron with spin up takes hbar / 2 of spin along with a charge of -e, so the two currents of up have opposite signs, and down adds as much."""
    m = kane_mele()
    s = C.hall(m, 0.0, (60, 60, 1), spin=True)[0][0]
    up = C.hall(honeycomb(0.6, 0.2, np.pi / 2), 0.0, (60, 60, 1))[0][0]
    assert s[2] == pytest.approx(-up[2], rel=1e-4)
    assert abs(s[2]) == pytest.approx(C.CONDUCTANCE / (2 * np.pi) / 20e-8, rel=5e-3)
    assert np.abs(s[:2]).max() < 1e-3 and np.abs(C.hall(m, 0.0, (30, 30, 1))[0]).max() < 1e-3


def test_uncertainty_of_the_hall_conductivity():
    """In a metal the curvature crowds around a few momenta. The two halves of a grid differ by about as much as the whole is wrong."""
    m = honeycomb(0.1, 0.05, np.pi / 2)
    levels = np.linspace(-1.5, 1.5, 13)
    exact = C.hall(m, levels, (400, 400, 1))[0][:, 2]
    for n in (20, 40):
        y, error = (v[:, 2] for v in C.hall(m, levels, (n, n, 1)))
        wrong = np.sqrt(((y - exact) ** 2).mean())
        assert 0.3 * wrong < np.sqrt((error**2).mean()) < 10 * wrong


@pytest.mark.parametrize('grid', [(20, 20, 1), (20, 21, 1), (21, 21, 1)])
def test_uncertainty_of_a_current_of_spin(grid):
    """Without magnetism k and -k say the same. On a grid with one even side they are an odd number of steps apart: two halves that take turns from one
    momentum to the next would then agree perfectly, and the uncertainty would be nothing. One of each pair is enough."""
    m = kane_mele(0.05, 0.1)
    levels = np.linspace(-1.5, 1.5, 13)
    exact = C.hall(m, levels, (300, 300, 1), spin=True, reversal=True)[0][:, 2]
    y, error = C.hall(m, levels, grid, spin=True)
    wrong = np.sqrt(((y[:, 2] - exact) ** 2).mean())
    assert 0.2 * wrong < np.sqrt((error[:, 2] ** 2).mean()) < 10 * wrong
    for a, b in zip((y, error), C.hall(m, levels, grid, spin=True, reversal=True)):
        assert b == pytest.approx(a, rel=1e-4, abs=1e-4 * np.abs(y).max())


def test_velocity_between_bands():
    """The curvature is also a sum over the other bands, with the whole velocity between them; that holds for a model that is complete."""
    m = honeycomb(0.8, 0.12, 0.7)
    m.S = C.Bloch._flat(np.tile(np.eye(2), (len(m.T), 3, 1, 1)) * (m.T == 0).all(1)[:, None, None, None])
    x = m.states([(0.31, 0.3, 0), (0.1, 0.4, 0)], more=('J',))
    assert x['J'] == pytest.approx(x['W'], rel=1e-4, abs=1e-4)  # a spin of one everywhere: charge itself


def test_light_that_turns():
    """At the two corners of the zone only light of one sense, opposite in the two valleys, lifts electrons over the gap of a layer with two atoms."""
    m = honeycomb(1.0)
    K = [(1 / 3, 1 / 3, 0), (2 / 3, 2 / 3, 0), (1 / 3, 2 / 3, 0), (2 / 3, 1 / 3, 0)]
    K = [k for k, e in zip(K, m.energies(K)) if e[1] - e[0] < 1.001]
    p = m.states(K, 1, ('p',))['p'][:, 0, 0]
    share = (p[:, 0] - p[:, 1]) / p.sum(1)
    assert sorted(share) == pytest.approx([-1, 1], abs=1e-6)
    W = m.states(K)['W'][:, 0, 2]
    assert (np.sign(share) == np.sign(W)).all()  # with two bands, p+ - p- = 2 gap^2 W of the filled one


def test_equal_levels_share():
    e = np.array([[0.0, 0.0002, 1.0], [0.0, 0.5, 0.5]])
    x = np.array([[[2.0], [4.0], [7.0]], [[1.0], [3.0], [-3.0]]])
    assert C.levels(e, x)[..., 0].tolist() == [[3, 3, 7], [1, 0, 0]]


def test_fermi_level():
    m = honeycomb(1.0)
    assert m.energies([(1 / 3, 1 / 3, 0)]).shape == (1, 2)
    assert abs(C.fermi_level(m, 1, (30, 30, 1))) < 0.5
    e = m.energies(C.even((60, 60, 1)))
    assert (e < C.fermi_level(m, 0.7, (60, 60, 1))).sum() == pytest.approx(0.7 * 3600, abs=1)


def test_sideways_speed():
    # 10 A^2 in 1 V per micrometre: e E W / hbar
    assert C.drift(10.0) == pytest.approx(1.602e-19 * 1e6 * 10e-20 / 1.0546e-34, rel=1e-3)
