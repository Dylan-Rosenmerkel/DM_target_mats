"""Pictures of a tunnelling microscope: the sum over states against an exact model, the reading of pw.x's states, and what is said about a picture."""

import json
import struct

import numpy as np
import pytest
import spglib
from ase import Atoms
from ase.build import fcc111, graphene, mx2
from scipy.integrate import solve_ivp

from studio import stm
from studio import structures as S
from studio.engines import tunnel
from studio.engines.qe_waves import States
from studio.engines.tunnel import KINETIC, Microscope, kernel


# ---------------------------------------------------------------- a crystal of soft wells that can be solved exactly
def solve(at, k, cut=40.0):
    """Waves (integers) and the states (energies, coefficients) of a slab whose atoms are Gaussian wells, one depth for each element."""
    B = 2 * np.pi * np.linalg.inv(at.cell[:]).T
    n = [int(np.sqrt(cut / KINETIC) * np.linalg.norm(a) / (2 * np.pi)) + 2 for a in at.cell[:]]
    G = np.stack(np.meshgrid(*[np.arange(-m, m + 1) for m in n], indexing='ij'), -1).reshape(-1, 3)
    kinetic = KINETIC * (((G + k) @ B) ** 2).sum(axis=1)
    G, kinetic = G[kinetic < cut], kinetic[kinetic < cut]
    d = (G[:, None] - G[None]) @ B
    wide, f = 0.6, at.get_scaled_positions()
    H = np.diag(kinetic).astype(complex)
    for z, r in zip(at.numbers, f):
        depth = -30.0 if z == 6 else -18.0
        H += (
            depth
            * (2 * np.pi) ** 1.5
            * wide**3
            / at.get_volume()
            * np.exp(-0.5 * wide**2 * (d**2).sum(-1) - 2j * np.pi * (G[:, None] - G[None]) @ r)
        )
    e, c = np.linalg.eigh(H)
    return G, e, c.T


PLACE = {'tip': 5.0, 'ways': None, 'points': (12, 12)}  # where the tip is, above a surface without symmetry


def scan(at, points, weights, symmetry, grid=(20, 20)):
    """The microscope above the model crystal, from the given k-points."""
    z = at.positions[:, 2]
    heights = np.arange(1.0, 4.01, 0.5)
    scope = Microscope(
        at.cell[:],
        z.min(),
        z.max(),
        (-4.0, -4.0),
        voltages=[-3.0, 2.0],
        heights=heights,
        tip=3.0,
        ways=symmetry,
        points=grid,
        potential=np.zeros(60),
    )
    for k, w in zip(points, weights):
        G, e, c = solve(at, k)
        up = np.exp(2j * np.pi * np.outer(np.arange(-40, 41), scope.z / at.cell[2, 2]))
        for n in np.flatnonzero([scope.wanted(x, 0.01) for x in e]):
            box = np.zeros((*grid, 81), complex)
            box[G[:, 0], G[:, 1], G[:, 2] + 40] = c[n]
            wave = np.fft.ifft2(box @ up, axes=(0, 1)) * grid[0] * grid[1] / at.get_volume() ** 0.5
            scope.add(e[n], w, k, wave)
    full = scope.whole(scope.sum.reshape(2, 2, len(heights), -1).swapaxes(1, 2))
    return scope.picture(full), scope.picture(scope.whole(scope.map)), scope


CRYSTALS = {
    # a zigzag layer: its two sides are related by a turn with a shift
    'zigzag': Atoms(
        'C2',
        scaled_positions=[(0.1, 0.25, 0.53), (0.6, 0.75, 0.47)],
        cell=[3.1, 2.7, 9.0],
        pbc=True,
    ),
    # three-fold: two different sides, edges at 120 degrees
    'triangle': Atoms(
        'CN',
        scaled_positions=[(1 / 3, 2 / 3, 0.54), (2 / 3, 1 / 3, 0.46)],
        cell=[2.9, 2.9, 9.0, 90, 90, 120],
        pbc=True,
    ),
    # a glide in the plane
    'glide': Atoms(
        'C2N',
        scaled_positions=[(0.1, 0.2, 0.5), (0.6, 0.8, 0.5), (0.0, 0.5, 0.58)],
        cell=[3.6, 2.6, 9.0],
        pbc=True,
    ),
}
CRYSTALS['glide'] += Atoms('N', positions=[(1.8, 1.3, 0.58 * 9)])


@pytest.mark.parametrize('name', CRYSTALS)
def test_symmetry_replaces_the_other_k_points(name):
    """The states of the irreducible k-points, turned by the symmetries, give what all k-points give."""
    at, grid = CRYSTALS[name], (3, 4, 1) if name != 'triangle' else (3, 3, 1)
    symmetry = stm.ways(at)
    assert len(symmetry) >= 2
    if name != 'triangle':
        assert any(np.abs(t).max() > 0.4 for _, t, _ in symmetry)
    to, every = spglib.get_ir_reciprocal_mesh(
        grid, (at.cell[:], at.get_scaled_positions(), at.numbers), symprec=1e-3
    )
    every = every / np.array(grid)
    one, count = np.unique(to, return_counts=True)
    assert len(one) < len(every)
    all_of_them = scan(at, every, np.full(len(every), 2 / len(every)), None)
    few = scan(at, every[one], 2 * count / len(every), symmetry)
    for a, b in zip(all_of_them[:2], few[:2]):
        assert a.max() > 1e-4
        assert np.allclose(a, b, atol=1e-6 * a.max())
    # and the picture is not simply flat
    a = all_of_them[0][0, 0, 0]
    assert np.ptp(a) > 0.2 * a.mean()


def test_a_wave_fades_as_in_an_even_barrier():
    """One wave in the plane in front of a wall of constant height: exp(-2 q z) with q^2 = K^2 + (V - E) / (hbar^2 / 2m)."""
    cell, heights = np.diag([4.0, 5.0, 20.0]), np.arange(1, 8.01, 0.25)
    scope = Microscope(
        cell, 8.0, 12.0, (-5.0, -5.0), voltages=[-1.0], heights=heights, potential=np.zeros(200), **PLACE
    )
    k, g, energy = np.array([0.25, 0.1, 0]), (1, 2), -5.4
    K = (k[:2] + g) @ (2 * np.pi * np.linalg.inv(cell[:2, :2]).T)
    q = (K @ K + 5.4 / KINETIC) ** 0.5
    x = np.arange(12) / 12
    plane = np.exp(2j * np.pi * (g[0] * x[:, None] + g[1] * x[None, :]))
    rise = np.r_[heights[: scope.near], heights[: scope.near]]
    scope.add(energy, 2.0, k, plane[:, :, None] * np.exp(-q * rise))
    got = scope.picture(scope.whole(scope.sum.reshape(1, 2, len(heights), -1).swapaxes(1, 2)))[0]
    assert np.allclose(got, (2 * np.exp(-2 * q * heights))[:, None, None, None], rtol=1e-3)


def test_a_wave_fades_as_in_a_rising_barrier():
    """Against the exact solution, where the potential climbs from the surface to its value far away."""
    cell, heights = np.diag([4.0, 5.0, 24.0]), np.arange(1, 8.01, 0.25)
    z = np.arange(480) * 24 / 480
    away = np.maximum(np.abs(z - 12) - 1, 0)  # from the outermost atoms, at 11 and 13 A
    potential = -9 * np.exp(-away / 1.5)
    energy = -4.5
    scope = Microscope(
        cell, 11.0, 13.0, (-4.2, -4.2), voltages=[-1.0], heights=heights, potential=potential, **PLACE
    )

    def slope(h, y):
        return [y[1], y[0] * (-9 * np.exp(-h / 1.5) - energy) / KINETIC]

    # from far away inwards the solution that fades is the stable one
    far = 20.0
    start = [1e-12, -1e-12 * (-energy / KINETIC) ** 0.5]
    q = solve_ivp(slope, (far, 1.0), start, t_eval=heights[::-1], rtol=1e-10, atol=1e-30)
    exact = q.y[0][::-1]
    exact = exact / exact[scope.near - 1]
    rise = np.r_[exact[: scope.near], exact[: scope.near]]
    scope.add(energy, 1.0, (0, 0, 0), np.ones((12, 12, 1)) * rise)
    got = scope.picture(scope.whole(scope.sum.reshape(1, 2, len(heights), -1).swapaxes(1, 2)))[0, :, :, 0, 0]
    assert np.allclose(got, (exact**2)[:, None], rtol=2e-3)


def test_what_a_voltage_shows():
    def share(levels, volts, energy):
        cell = np.diag([3.0, 3.0, 20.0])
        heights = np.arange(1, 6.01, 0.25)
        q = Microscope(
            cell,
            9,
            11,
            levels,
            voltages=volts,
            heights=heights,
            potential=np.zeros(50),
            **{**PLACE, 'tip': 4},
        )
        return q.share(energy, 0.01).round(3).tolist()

    assert share((0.0, 0.0), [-1.0, 1.0], -0.5) == [1, 0]
    assert share((0.0, 0.0), [-1.0, 1.0], 0.5) == [0, 1]
    assert share((0.0, 0.0), [-1.0, 1.0], 0.0) == [0.5, 0.5]
    assert share((0.0, 0.0), [-1.0, 1.0], -1.5) == [0, 0]
    # with a gap from 0 to 2 eV the voltages count from its edges
    assert share((0.0, 2.0), [-1.0, 1.0], -0.5) == [1, 0]
    assert share((0.0, 2.0), [-1.0, 1.0], 2.5) == [0, 1]
    assert share((0.0, 2.0), [-1.0, 1.0], 3.5) == [0, 0]


def test_nothing_in_the_gap_and_nothing_lost():
    """States at the edge of a gap keep their whole weight on their own side of it, however far they are spread."""
    q = Microscope(
        np.diag([3.0, 3.0, 20.0]),
        9,
        11,
        (0.0, 1.0),
        voltages=[-3.0, 3.0],
        heights=[1, 2, 4],
        potential=np.zeros(50),
        step=0.01,
        **{**PLACE, 'tip': 4},
    )
    for energy in (-0.02, 1.02):
        b = q.bell(energy, 0.35)
        inside = (q.energies > 0.001) & (q.energies < 0.999)
        assert (b[inside] == 0).all()
        assert b.sum() * 0.01 == pytest.approx(1, abs=0.03)
    assert np.allclose(q.share(-0.02, 0.35), [1, 0]) and np.allclose(q.share(1.02, 0.35), [0, 1])


def test_a_state_covers_the_energies_of_its_band():
    """Against counting over the region of one k-point, a square, for a band that runs evenly in any direction."""
    u = (np.arange(300) + 0.5) / 300 - 0.5
    for turn in (0, 0.3, np.pi / 4):
        E = (np.cos(turn) * u[:, None] + np.sin(turn) * u[None, :]).ravel()
        spread = (6 * E.var()) ** 0.5
        x = np.linspace(-0.9, 0.9, 37)
        assert np.allclose(tunnel.cover(x, spread, 0.004, below=True), [(y > E).mean() for y in x], atol=0.05)
        x = np.linspace(-1, 1, 2001)
        density = tunnel.cover(x, spread, 0.03)
        assert density.sum() * 0.001 == pytest.approx(1, abs=1e-3)
        assert ((density * x**2).sum() * 0.001) ** 0.5 == pytest.approx(E.std(), rel=0.02)
        assert (density[np.abs(x) > spread + 0.2] < 1e-7).all()


@pytest.mark.parametrize(
    'steps', [[[1, 0], [0, 1]], [[1, 0], [0, 0.6]], [[1, 0], [-0.5, 0.75**0.5]], [[1, 0], [0.8, 0.9]]]
)
def test_the_region_of_a_k_point(steps):
    """The variance of an even slope over the points that lie nearest to one point of the grid, against counting."""
    steps = np.array(steps, float)
    v, c = tunnel.region(steps)
    rng = np.random.default_rng(2)
    x = rng.uniform(-3, 3, (40000, 2))
    grid = np.array([(i, j) for i in range(-6, 7) for j in range(-6, 7)]) @ steps
    mine = x[((x[:, None] - grid) ** 2).sum(axis=2).argmin(axis=1) == 6 * 13 + 6]
    assert len(mine) > 500
    for slope in ([1, 0], [0, 1], [0.6, -0.8]):
        assert (c * (v @ steps @ slope) ** 2).sum() == pytest.approx((mine @ slope).var(), rel=0.12)


@pytest.mark.parametrize('cell', [[3, 3, 12, 90, 90, 90], [3, 3, 12, 90, 90, 120], [3, 4, 12, 90, 90, 90]])
def test_equal_k_points_get_equal_spreads(cell):
    """Symmetry supplies the neighbours that were not computed, and it does not matter which of the equal k-points a program chose."""
    at = Atoms('H', cell=cell, pbc=True)
    grid, ways = (9, 9, 1), stm.ways(at)
    to, every = spglib.get_ir_reciprocal_mesh(grid, (at.cell[:], [[0, 0, 0]], [1]), symprec=1e-3)
    every = every / 9
    # the reciprocal vectors of cells at 120 degrees stand at 60 degrees: (1, 0), (1, 1) and (0, 1) of the real cell are the three equal directions
    star = np.array([[1, 0], [0, 1], [1, 1]] if cell[5] == 120 else [[1, 0], [0, 1]])

    def bands(k):
        return np.stack([np.cos(2 * np.pi * k[:, :2] @ star.T).sum(axis=1), 0 * k[:, 0] + 5], axis=1)

    full = tunnel.spreads(every, bands(every), grid, None, at.cell[:])
    for q in np.unique(to):
        assert np.ptp(bands(every)[to == q, 0]) < 1e-9 and np.ptp(full[to == q, 0]) < 1e-9
    one = np.array([np.flatnonzero(to == q)[-1] for q in np.unique(to)])  # the last of each kind
    assert np.allclose(tunnel.spreads(every[one], bands(every[one]), grid, ways, at.cell[:]), full[one])
    assert np.allclose(full[:, 1], 0.01) and full[:, 0].max() > 0.2


def test_values_between_the_points_of_a_grid():
    rng = np.random.default_rng(1)
    for n in (9, 10):
        z = 7.0 * np.arange(n) / n
        a, b = rng.normal(size=(2, 4))

        def f(x, a=a, b=b):
            return sum(
                a[m] * np.cos(2 * np.pi * m * x / 7) + b[m] * np.sin(2 * np.pi * m * x / 7) for m in range(4)
            )

        x = np.array([0.0, 0.3, 3.33, 6.9])
        assert np.allclose(f(z) @ kernel(n, 7.0, x), f(x))


def test_the_potential_of_an_even_gas():
    """The potential is the slope of the energy: per electron -0.45817 / r - 0.1423 / (1 + 1.0529 sqrt(r) + 0.3334 r) hartree (Perdew and Zunger)."""

    def energy(n):  # hartree per bohr^3
        r = (3 / (4 * np.pi * n)) ** (1 / 3)
        return n * (-0.458165 / r - 0.1423 / (1 + 1.0529 * r**0.5 + 0.3334 * r))

    for n in (0.03, 0.001):
        slope = (energy(1.001 * n) - energy(0.999 * n)) / (0.002 * n)
        assert tunnel.average([1.0], [n / 0.529177210903**3])[0] == pytest.approx(
            1 + 27.211386 * slope, abs=1e-3
        )
    assert tunnel.average([1.0], [0.0])[0] == pytest.approx(1, abs=0.01)


# ---------------------------------------------------------------- states of pw.x
def test_reading_the_states_of_pw(tmp_path):
    """A file without HDF5, once with all waves and once with half of them (real orbitals)."""
    save = tmp_path / 'studio.save'
    save.mkdir()

    def write(name, half, miller, c):
        def record(*parts):
            data = b''.join(parts)
            return struct.pack('i', len(data)) + data + struct.pack('i', len(data))

        with open(save / name, 'wb') as f:
            f.write(
                record(
                    struct.pack('i', 1),
                    np.zeros(3).tobytes(),
                    struct.pack('ii', 1, half),
                    struct.pack('d', 1),
                )
            )
            f.write(record(struct.pack('4i', len(miller), len(miller), 1, len(c))))
            f.write(record(np.eye(3).tobytes()))
            f.write(record(np.array(miller, 'i4').tobytes()))
            for band in c:
                f.write(record(np.array(band, 'c16').tobytes()))

    point = '<ks_energies><k_point weight="{w}">{k}</k_point><eigenvalues>-0.2 0.1</eigenvalues><occupations>1.0 0.0</occupations></ks_energies>'
    (save / 'data-file-schema.xml').write_text(
        '<espresso><output><atomic_structure alat="10.0"><atomic_positions><atom name="H" index="1">1.0 2.0 3.0</atom></atomic_positions>'
        '<cell><a1>10 0 0</a1><a2>0 20 0</a2><a3>0 0 30</a3></cell></atomic_structure><band_structure><lsda>false</lsda><noncolin>false</noncolin>'
        + point.format(w=0.5, k='0 0 0')
        + point.format(w=1.5, k='0.5 0.25 0')
        + '</band_structure></output></espresso>'
    )
    s = 0.5**0.5
    write('wfc1.dat', 1, [(0, 0, 0), (1, 0, 0)], [[0, s], [s, 0.5j]])
    write('wfc2.dat', 0, [(0, 0, 0), (1, 0, 0), (-1, 0, 2)], [[0, s, s], [1, 0, 0]])
    x = States(str(save))
    assert np.allclose(x.k, [[0, 0, 0], [0.5, 0.5, 0]])  # in fractions of the reciprocal vectors
    assert np.allclose(x.weight, [0.5, 1.5])
    assert np.allclose(x.cell, np.diag([10, 20, 30]) * 0.529177210903)
    low, high = x.levels()
    assert (low, high) == pytest.approx((-0.2 * 27.211386, 0.1 * 27.211386))
    miller, c = x.waves(0)
    assert sorted(map(tuple, miller.tolist())) == [(-1, 0, 0), (0, 0, 0), (1, 0, 0)]
    assert np.allclose((np.abs(c) ** 2).sum(axis=-1), 1)
    at = miller.tolist().index([-1, 0, 0])
    assert c[1, 0, at] == pytest.approx(-0.5j)
    miller, c = x.waves(1)
    assert c.shape == (2, 1, 3) and miller.tolist()[2] == [-1, 0, 2]


# ---------------------------------------------------------------- what a job does
def layer(at, vacuum=7.0):
    at = at.copy()
    at.center(vacuum=vacuum, axis=2)
    at.pbc = True
    return at


PARAMS = {'functional': 'PBE', 'ecut': 400, 'kpts': [8, 8, 1], 'options': {}}


def test_voltages_that_are_typed():
    assert stm.voltages('') == [-2.0, -1.0, -0.5, 0.5, 1.0, 2.0]
    assert stm.voltages('1.5, -0.3') == [-1.5, -0.3, 1.5]
    assert stm.voltages('+1; −2') == [-2.0, 1.0]
    for wrong in ('one', '0', '9'):
        with pytest.raises(ValueError):
            stm.voltages(wrong)


def test_what_is_planned():
    x = stm.plan(S.to_dict(layer(graphene())), PARAMS)
    # A multiple of three holds the corner of the zone, where graphene has its states
    assert x['dense'] == [
        18,
        18,
        1,
    ]
    assert x['even'] and len(x['ways']) == 24
    x = stm.plan(S.to_dict(layer(mx2('MoS2', a=3.16, thickness=3.19))), PARAMS)
    assert x['even'] and len(x['ways']) == 12
    x = stm.plan(S.to_dict(layer(Atoms('CO', positions=[(0, 0, 0), (0, 0, 1.1)], cell=[4, 4, 1]))), PARAMS)
    assert not x['even']
    with pytest.raises(ValueError, match='empty space'):
        stm.plan(S.to_dict(layer(graphene(), 2.0)), PARAMS)
    tilted = layer(graphene())
    tilted.cell[2, 0] = 1.0
    with pytest.raises(ValueError, match='upright'):
        stm.plan(S.to_dict(tilted), PARAMS)


def test_a_slab_across_the_border_of_the_cell():
    at = layer(fcc111('Al', (1, 1, 5)))
    moved = at.copy()
    moved.positions[:, 2] -= moved.positions[:, 2].mean() - 1.0
    moved.wrap()
    assert np.ptp(moved.positions[:, 2]) > 10
    back = stm.middle(moved)
    assert np.ptp(back.positions[:, 2]) == pytest.approx(np.ptp(at.positions[:, 2]))
    assert back.positions[:, 2].min() == pytest.approx(back.cell[2, 2] - back.positions[:, 2].max())


# ---------------------------------------------------------------- pictures
def test_height_at_constant_current():
    heights = np.arange(1, 8.01, 0.25)
    bump = 0.3 * np.cos(2 * np.pi * np.arange(12) / 12)[:, None] * np.ones(12)
    current = np.exp(-2.2 * (heights[:, None, None] - bump))
    level = stm.level_for(current, heights, 5.0)
    z = stm.height_of(current, heights, level)
    assert np.allclose(z, 5 + bump, atol=1e-6)
    assert stm.decay(current, heights) == pytest.approx(np.exp(2.2))
    # More current than there is: the tip goes as low as it can
    assert np.allclose(stm.height_of(current, heights, 1e9), 1)
    assert np.allclose(stm.height_of(current, heights, 1e-20), 8)


@pytest.fixture
def folder(tmp_path):
    """A finished run: a layer with a high N and a deeper C; the filled states sit above N, the empty ones above C."""
    at = Atoms('NC', positions=[(1, 1, 6.5), (3, 2, 6.0)], cell=[4, 4, 14], pbc=True)
    heights, n = np.arange(1, 8.01, 0.25), 20
    x = np.arange(n) / n * 4

    def hill(p):
        d = [np.abs((x - q + 2) % 4 - 2) for q in p]
        return 0.4 * np.exp(-(d[0][:, None] ** 2 + d[1][None, :] ** 2))

    current = np.array(
        [np.exp(-2 * (heights[:, None, None] - hill(at.positions[i, :2]))) for i in (0, 1)], 'f4'
    )
    energies = np.linspace(-1, 3, 81)
    spectra = np.ones((81, n, n)) * (np.abs(energies - 1) > 1)[:, None, None]
    np.savez(
        tmp_path / 'stm.npz',
        current=np.stack([current, current], axis=1),
        spectra=np.stack([spectra, spectra], axis=1).astype('f4'),
        voltages=[-1.0, 1.0],
        heights=heights,
        energies=energies,
        tip=5.0,
        blur=0.4,
        cell=at.cell[:],
    )
    r = {
        'symbols': list(at.symbols),
        'positions': at.positions.tolist(),
        'cell': at.cell[:].tolist(),
        'stm': {'levels': [0.0, 2.0], 'reach': 2.5, 'states': 9},
        'relaxed': False,
        'gap': {'gap': 2.0, 'metal': False},
    }
    (tmp_path / 'results.json').write_text(json.dumps(r))
    return tmp_path, r


def test_what_is_said_about_a_picture(folder):
    path, r = folder
    r['pictures'] = stm.summary(r, path)
    extra = {}
    out = stm.sections({}, r, extra)
    shots = extra['stm']['shots']
    assert [q['bright'] for q in shots] == ['N', 'C']
    assert shots[0]['depth'] == pytest.approx(0) and shots[1]['depth'] == pytest.approx(0.5)
    assert shots[0]['relief'] == pytest.approx(0.4, abs=0.02)
    assert len(out[0]['table']['cols']) == len(out[0]['table']['rows'][0])
    assert [q[0] for q in out[0]['table']['rows']] == ['−1', '+1']
    assert [q[2] for q in out[0]['table']['rows']] == ['above N', 'above C, which lies 0.5 Å deeper']
    assert len(extra['stm']['small']['z']) == 256
    said = []
    stm.trust(extra, lambda level, title, text, *_: said.append((level, title, text)))
    assert ('warn', 'States are missing') in [q[:2] for q in said]  # 2.0 + 1.0 V lie above the last band
    assert any(t == 'How the voltage counts' and '2.00 eV' in text for _, t, text in said)
    tables = {}
    stm.tables(lambda *v: ','.join(map(str, v)), tables, extra)
    assert len(tables['tunnel_spectrum'].split('\n')) == 82


def test_seen_from_below(folder):
    """The lower side is a mirror image: what lies clockwise from above lies anticlockwise from below, and atoms and picture move together."""
    import base64

    path, _ = folder
    up, down = stm.view(path, 0), stm.view(path, 1)
    assert np.linalg.det(up['cell']) > 0 > np.linalg.det(down['cell'])
    assert up['current'] == down['current']  # the same on both sides here
    assert [a[0] for a in up['atoms']] == ['N', 'C'] and [a[0] for a in down['atoms']] == ['C', 'N']
    c = np.frombuffer(base64.b64decode(down['current']), '<f4').reshape(2, 29, *down['shape'])
    spot = np.array(np.unravel_index(c[0, 0].argmax(), down['shape'])) / down['shape']
    assert np.allclose(spot, [a[1:3] for a in down['atoms'] if a[0] == 'N'][0])


def test_the_force_that_is_left_in_espresso():
    """pw.x lists the parts of the forces below the forces themselves, in lines of the same shape, and does so at every step of a relaxation."""
    from studio.engines import qe_output

    def lines(rows):
        return ''.join(
            f'     atom {i:4d} type  1   force = {x:14.8f}{y:14.8f}{z:14.8f}\n'
            for i, (x, y, z) in enumerate(rows, 1)
        )

    def step(rows):
        return (
            '!    total energy              =     -15.8 Ry\n     Forces acting on atoms (cartesian axes, Ry/au):\n\n'
            + lines(rows)
            + '     The non-local contrib.  to forces\n'
            + lines([[9, 9, 9]] * len(rows))
            + '     The SCF correction term to forces\n'
            + lines([[0, 0, 0]] * len(rows))
        )

    text = step([[0.5, 0, 0], [-0.5, 0, 0]]) + step([[0, 0, -0.03], [0, 0.01, 0.03]])
    found = qe_output.last_forces(text, 2)
    assert np.allclose(found, np.array([[0, 0, -0.03], [0, 0.01, 0.03]]) * 25.711043, rtol=1e-6)
    assert qe_output.last_forces('no forces here', 2) is None
