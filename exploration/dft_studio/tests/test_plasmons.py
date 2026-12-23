"""Plasmons: against free electrons, whose plasmon is known in closed form, and against the exact response of an electron gas."""

import math

import numpy as np
import pytest
from ase.build import bulk, graphene

from dmtargets import dielectric
from studio import plasmons as P
from studio import structures as S

W = np.linspace(0, 60, 2401)
E0, WIDTH = 15.0, 0.6


def drude(energy=E0, width=WIDTH, background=1.0):
    w = W + 1e-9
    return background - energy**2 / (w * (w + 1j * width))


# ---------------------------------------------------------------- one spectrum
def test_dielectric_function_follows_from_the_loss():
    eps = drude()
    y = P.inverse(W, (-1 / eps).imag)
    inside = (W > 1) & (W < 40)
    assert np.abs(y - 1 / eps)[inside].max() < 0.03 * np.abs(1 / eps).max()
    assert np.abs(y - 1 / eps)[W < 10].max() < 0.01


def test_broadening_moves_nothing_and_adds_twice_itself_to_the_width():
    loss = (-1 / drude()).imag
    i = np.argmax(loss)
    y = P.inverse(W, loss, 0.4)
    x = P.judge(W, y, P.peaks(W, -y.imag)[0], 0.4)
    assert x['E'] == pytest.approx(W[i], abs=0.05)
    assert x['width'] == pytest.approx(WIDTH, abs=0.03)
    # Drude with a larger width is the same function
    wide = 1 / drude(width=WIDTH + 0.8)
    assert np.abs(y.imag - wide.imag)[(W > 5) & (W < 40)].max() < 0.02 * np.abs(wide.imag).max()


def test_free_electrons_have_a_plasmon_and_a_single_transition_has_none():
    y = 1 / drude()
    x = P.judge(W, y, P.peaks(W, -y.imag)[0], 0)
    assert x['plasmon'] and x['zero'] == pytest.approx(E0, abs=0.05)
    assert x['width'] == pytest.approx(WIDTH, abs=0.02)
    weak = 1 + 4 / (10.0**2 - W**2 - 1j * W * 1.0)  # too weak to turn the sign of eps
    x = P.judge(W, 1 / weak, P.peaks(W, (-1 / weak).imag)[0], 0)
    assert not x['plasmon'] and x['E'] == pytest.approx(10.2, abs=0.2)


def test_width_with_one_side_hidden_by_a_neighbour():
    line = lambda e, g: (g / 2) ** 2 / ((W - e) ** 2 + (g / 2) ** 2)  # noqa: E731
    y = line(20, 2.0) + 0.9 * line(22.5, 2.0)
    assert P.width(W, y, int(np.argmax(y))) == pytest.approx(2.0, rel=0.25)


# ---------------------------------------------------------------- other shapes
def test_surface_and_sphere_of_free_electrons():
    eps = drude(width=0.1)
    assert P.highest(W, P.surface(eps)) == pytest.approx(E0 / math.sqrt(2), abs=0.03)
    assert P.highest(W, P.sphere(eps)) == pytest.approx(E0 / math.sqrt(3), abs=0.03)
    for m in (1.8, 4.0):
        assert P.highest(W, P.surface(eps, m)) == pytest.approx(E0 / math.sqrt(1 + m), abs=0.03)
        assert P.highest(W, P.sphere(eps, m)) == pytest.approx(E0 / math.sqrt(1 + 2 * m), abs=0.03)


def test_surface_of_a_crystal_with_one_axis():
    """With eps_z = 4 the surface plasmon lies where the root of eps_x eps_z is -1."""
    eps = drude(width=0.05)
    y = P.surface(np.full(len(W), 4.0 + 0j), 1.0, eps)
    # eps_x = -1/4 has no real root of a product with one sign: the field then leaks into the crystal and no sharp peak is left
    assert y.max() < 1.5
    both = P.surface(eps, 1.0, eps)
    assert np.allclose(both[W > 1], P.surface(eps)[W > 1], atol=1e-6)


def test_plasmon_of_a_metallic_layer_grows_with_the_root_of_the_momentum():
    n, mass = 0.05, 0.5  # electrons per A^2
    w = np.linspace(1e-4, 5, 20001)
    alpha = -n * P.COULOMB * P.H2_M / (mass * w * (w + 0.002j))
    for q in (0.001, 0.004, 0.016):
        y = P.sheet([q], alpha)[0]
        known = math.sqrt(2 * math.pi * n * P.COULOMB * P.H2_M * q / mass)
        assert P.highest(w, -y.imag) == pytest.approx(known, rel=1e-3)
        assert 1000 * known == pytest.approx(P.doped(n * 1e16, mass, 1.0, sheet_q=q)['energy'], rel=1e-9)


def test_a_low_plasmon_is_not_washed_out_by_a_high_peak():
    """A metallic layer has both: free electrons below 1 eV and transitions near 12 eV, whose lines are broadened much more."""
    w = np.linspace(0, 30, 3001)
    x = w + 1e-9
    n, mass, eta = 0.05, 0.5, 0.05
    alpha = -n * P.COULOMB * P.H2_M / (mass * x * (x + 1j * eta)) + 40 / (12.0**2 - x**2 - 2j * x)
    at = graphene(vacuum=7.5)
    at.pbc = True
    height = at.cell[2, 2]
    eps = 1 + 4 * math.pi * alpha / height
    o = {
        'w': w.tolist(),
        'directions': {a: {'eps1': eps.real.tolist(), 'eps2': eps.imag.tolist()} for a in 'xy'},
    }
    job = {'structure': S.to_dict(at), 'params': {}}
    got = P.analyse(job, {'tddft': {'eta': eta}, 'gap': {'metal': True}}, '', o)
    rows = got['lines'][0]['rows']
    assert got['plasmon'] and rows[0]['plasmon']
    thick = P.spread(rows[0]['q'] * got['thickness'])
    screened = 1 + 2 * math.pi * rows[0]['q'] * thick * 40 / 144
    known = math.sqrt(2 * math.pi * n * P.COULOMB * P.H2_M * rows[0]['q'] * thick / mass / screened)
    assert rows[0]['E'] == pytest.approx(known, rel=0.02)
    assert rows[0]['width'] < 0.05


def test_a_thick_layer_answers_like_a_piece_of_crystal():
    assert P.spread(np.array([0.0, 1e-5, 1.01e-4])) == pytest.approx(
        [1, 1 - 1e-5 / 3, 1 - 1.01e-4 / 3], abs=1e-8
    )
    eps, d = drude(), 2000.0
    y = P.sheet([4.0], d * (eps - 1) / (4 * math.pi), d)[
        0
    ]  # a slab of this material, a wave much shorter than its thickness
    assert np.abs(y - 1 / eps)[W > 1].max() < 0.02 * np.abs(1 / eps).max()


# ---------------------------------------------------------------- growing momentum
@pytest.fixture(scope='module')
def gas():
    """Loss of an electron gas with the density of aluminium (r_s = 2.07 bohr), from Lindhard's exact response."""
    n = 3 / (4 * math.pi * (2.07 * 0.529177) ** 3)  # 1/A^3
    w = np.linspace(0.05, 60, 1500)
    q = np.arange(0.1, 2.0, 0.1)
    eps = np.array([dielectric.lindhard(x * P.HBARC, w + 0.1j, n * P.HBARC**3) for x in q])
    k = (3 * math.pi**2 * n) ** (1 / 3)
    return w, q, 1 / eps, math.sqrt(4 * math.pi * P.COULOMB * P.H2_M * n), k


def test_dispersion_and_end_in_an_electron_gas(gas):
    w, q, inv, energy, k = gas
    rows = P.follow(w, q, inv, 0.1)
    E, A = P.dispersion([r for r in rows if r['q'] < 0.75])
    assert pytest.approx(energy, rel=0.01) == E
    fermi = P.H2_M * k * k / 2
    assert pytest.approx(0.6 * fermi / energy, rel=0.12) == A  # small-momentum limit of RPA: 3 E_F / (5 E_p)
    low, high = P.end(rows)
    # the plasmon meets the fastest pair, q k_F + q^2 / 2 (in units of hbar^2 / m)
    x = np.linspace(0.5, 2, 1501)
    curve = np.interp(x, [r['q'] for r in rows], [r['E'] for r in rows])
    true = x[np.argmax(P.H2_M * (x * k + x * x / 2) > curve)]
    assert true < high < 1.2 * true  # the zero of eps outlives this point a little
    assert P.free_end(energy) == pytest.approx(true, rel=0.16)


# ---------------------------------------------------------------- directions
def test_directions_of_momentum():
    fcc = P.directions(bulk('Al', 'fcc', a=4.05), 3)
    assert [n for _, n in fcc] == ['111', '100', '110']
    b = np.linalg.inv(bulk('Al', 'fcc', a=4.05).cell[:]).T
    size = [np.linalg.norm(d @ b) * 4.05 for d, _ in fcc]
    assert size == pytest.approx([math.sqrt(3), 2, math.sqrt(8)])
    for d, n in fcc:  # the name and the vector mean the same direction
        v, m = d @ b, np.array([int(c) for c in n])
        assert np.abs(np.cross(v, m)).max() < 1e-9
    zn = P.directions(bulk('Zn', 'hcp', a=2.66, c=4.95), 2)
    assert [n for _, n in zn] == ['001', '100']
    layer = graphene(vacuum=8)
    layer.pbc = True
    assert S.vacuum_axis(layer) == 2
    assert all(d[2] == 0 for d, _ in P.directions(layer, 3))


# ---------------------------------------------------------------- doped semiconductors and dark matter
def test_doped_gallium_arsenide_mixes_with_its_vibration():
    x = P.doped(1e18, 0.067, 10.9, 33.2, 36.1)
    low, high = x['mixed']
    p, t, l = x['energy'], 33.2, 36.1
    assert low < t < l < high
    assert low * high == pytest.approx(p * t) and low**2 + high**2 == pytest.approx(p**2 + l**2)
    few = P.doped(1e15, 0.067, 10.9, 33.2, 36.1)['mixed']
    assert few[1] == pytest.approx(l, rel=1e-3)
    many = P.doped(1e20, 0.067, 10.9, 33.2, 36.1)['mixed']
    assert many[0] == pytest.approx(t, rel=0.01)
    with pytest.raises(ValueError, match='longitudinal'):
        P.doped(1e18, 0.067, 10.9, 36.1, 33.2)
    with pytest.raises(ValueError, match='positive'):
        P.doped(0, 0.067, 10.9)


def test_width_from_the_mobility():
    x = P.doped(1e19, 0.26, 11.7, mobility=100)
    tau = 100e-4 * 0.26 * 9.1093837e-31 / 1.602176634e-19  # s
    assert x['width'] == pytest.approx(1000 * 6.582119569e-16 / tau, rel=1e-6)


def test_halo_reaches_slow_electrons_only():
    silicon = P.reach(16.7, 1.1)
    assert not silicon['possible'] and silicon['needs_keV'] == pytest.approx(16.7 / silicon['fastest'] / 1000)
    assert 0.0025 < silicon['fastest'] < 0.0027
    doped = P.doped(1e18, 0.26, 11.7, valleys=6)
    assert doped['reach']['possible'] and doped['speed'] < silicon['fastest']
