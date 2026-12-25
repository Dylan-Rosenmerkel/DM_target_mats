"""Event rates: the Rate Lab against the project's own code, and against limits known by hand."""

import math

import numpy as np
import pytest
from ase.build import bulk

from dmtargets import constants as C
from studio import dm
from studio import response as X
from studio import structures as S


def package(name):
    ids = [p['id'] for p in dm.packages() if f'/{name}/' in p['id']]
    if not ids:
        pytest.skip('no response package in this checkout')
    return dm.load(ids[0])


@pytest.mark.parametrize('mediator', ['heavy', 'light'])
@pytest.mark.parametrize('mass', [3e6, 1e7, 1e8])
def test_against_project_rates(mediator, mass):
    from dmtargets.rates import scatter_rate_per_sigma

    r = package('Ge')
    F = dm.form('dark_photon' if mediator == 'heavy' else 'millicharge', {})
    mine = dm.rate(r, mass, F)
    ref = scatter_rate_per_sigma(
        lambda q, w: np.where(w >= r['gap'], r['W'](q, w), 0),
        mass,
        r['density'],
        mediator,
        E_th=r['gap'],
    )
    assert mine == pytest.approx(float(np.ravel(ref)[0]), rel=0.02)


def test_nothing_below_threshold():
    r = package('Ge')
    lightest = 2 * r['gap'] / (C.vE + C.vesc) ** 2
    assert dm.rate(r, 0.99 * lightest, dm.form('dark_photon', {})) == 0
    assert dm.rate(r, 1.5 * lightest, dm.form('dark_photon', {})) > 0


def test_mediator_mass_interpolates():
    q = np.array([10.0, 1e3, 1e5])
    heavy, light = dm.form('dark_photon', {'m_med': 1e12}), dm.form('dark_photon', {'m_med': 1e-6})
    assert np.allclose(heavy(q), 1, rtol=1e-6)
    assert np.allclose(light(q), (dm.Q0 / q) ** 2, rtol=1e-6)


def test_dark_photon_cross_section():
    p = {'eps': 1e-4, 'alpha_D': 0.5, 'm_med': 3e7}
    m = 1e7
    mu = m * C.m_e / (m + C.m_e)
    natural = 16 * math.pi * C.alpha * 0.5 * 1e-8 * mu**2 / ((C.alpha * C.m_e) ** 2 + 9e14) ** 2
    assert dm.sigma_e('dark_photon', p, m) == pytest.approx(natural * dm.HBARC_A**2 * 1e-16, rel=1e-4)


def test_rate_stays_below_the_sum_rule_limit():
    """Causality and electron number bound every rate (exploration/physics/sum_rule_bound.py)."""
    pytest.importorskip('matplotlib')  # the script of the study makes a figure too
    import importlib.util
    import pathlib

    path = pathlib.Path(__file__).resolve().parents[2] / 'physics' / 'sum_rule_bound.py'
    spec = importlib.util.spec_from_file_location('sum_rule_bound', path)
    B = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(B)
    r = package('Ge')
    wp = B.plasma_energy(14, 72.63 * 1.66053907 / r['density'])
    for m in (1e6, 1e7):
        for F in B.MEDIATORS.values():
            assert 0 < dm.rate(r, m, F) < B.bound(m, F, r['density'], wp, r['gap'])


def lindhard(q, w, wp):
    """Loss function of an electron gas for energies far below q times the Fermi velocity, in closed form (hartree atomic units)."""
    kF = (3 * math.pi / 4 * wp**2) ** (1 / 3)
    z = q / (2 * kF)
    static = 1 + 4 * kF / (math.pi * q**2) * (0.5 + (1 - z * z) / (4 * z) * math.log(abs((z + 1) / (z - 1))))
    pairs = 2 * w / q**3
    return pairs / (static**2 + pairs**2)


@pytest.mark.parametrize('q', [0.002, 0.02, 0.3, 1.0])
def test_an_electron_gas_takes_up_little_energy_as_theory_says(q):
    """Dark matter is slower than the electrons of a metal, so this is the part that counts for light masses."""
    w, wp = 0.05 * q, 15.8 / 27.211386
    assert dm._mermin(q, np.array([w]), np.array([wp]))[0] == pytest.approx(lindhard(q, w, wp), rel=0.03)


def test_rates_of_a_metal():
    al = bulk('Al', 'fcc', a=4.05)
    metal = {'structure': S.to_dict(al), 'gap': 0.0, 'name': 'aluminium'}
    for model in ('dark_photon', 'millicharge', 'inelastic'):
        x = dm.run({'model': model, 'source': metal, 'mass': 1e5})
        assert np.isfinite(x['rate']).all() and min(x['rate']) > 0, model
        assert np.isfinite(x['spectrum']['dR']).all() and 'pairs' not in x
    x = dm.run({'model': 'absorb_vector', 'source': metal})
    assert np.isfinite(x['rate']).all() and 'metal' in x['warning']
    r = dm.load(metal)
    q = 0.5 * 0.529177  # 0.5 per Angstrom in atomic units
    there = float(np.ravel(r['W'](0.5 * dm.HBARC_A, 0.05))[0])
    assert 0.8 < there / lindhard(q, 0.05 / 27.211386, r_plasma(al)) < 1.6


def r_plasma(at):
    """Plasma energy of the outer electrons (hartree)."""
    return math.sqrt(4 * math.pi * dm.valence(at) / (at.get_volume() / 0.529177**3))


# ---------------------------------------------------------------- what counts as an event
SILICON = {'model': 'dark_photon', 'source': 'job:example-Si-optics', 'mass': 1e7}


def test_the_headline_counts_from_the_chosen_energy():
    all_, some = dm.run(SILICON), dm.run({**SILICON, 'emin': 10})
    w, d = (np.array(all_['spectrum'][k]) for k in ('w', 'dR'))
    above = np.interp(np.linspace(10, w[-1], 4000), w, d)
    assert some['rate_at_mass'] == pytest.approx(np.trapezoid(above, np.linspace(10, w[-1], 4000)), rel=0.01)
    assert all_['rate_at_mass'] == pytest.approx(np.trapezoid(d, w), rel=0.01)
    assert sum(p['rate'] for p in some['pairs']) < 1.02 * some['rate_at_mass'] < all_['rate_at_mass']
    assert some['m_min'] == pytest.approx(2 * 10 / (C.vE + C.vesc) ** 2)
    light = dm.run({'model': 'absorb_vector', 'source': SILICON['source'], 'emin': 5})
    assert min(light['masses']) == pytest.approx(5)  # an absorbed particle gives up its whole mass
    with pytest.raises(ValueError, match='ends at'):
        dm.run({'model': 'absorb_vector', 'source': SILICON['source'], 'emin': 1e4})


def test_an_indirect_gap_sets_the_lightest_mass_and_the_pairs():
    """The response to light starts at the smallest direct gap; a particle that brings momentum needs the indirect one only."""
    r, x = dm.load(SILICON['source']), dm.run(SILICON)
    assert r['gap'] > r['edge'] + 1
    assert x['m_min'] == pytest.approx(2 * r['edge'] / (C.vE + C.vesc) ** 2)
    w, d = (np.array(x['spectrum'][k]) for k in ('w', 'dR'))
    one = w < 4 * r['edge']  # the second pair costs three gaps more
    assert x['pairs'][0]['rate'] == pytest.approx(float((d * np.gradient(w))[one].sum()))
    assert (
        dm.rate(r, 1.05 * x['m_min'], dm.form('dark_photon', {})) == 0
    )  # what the page then says, in rates.js


def test_a_large_energy_loss_needs_a_heavy_particle():
    x = dm.run({**SILICON, 'model': 'inelastic', 'params': {'delta': 1e5}, 'mass': 1e11})
    assert x['masses'][0] < x['masses'][-1] and x['m_min'] > 1e9


# ---------------------------------------------------------------- the halo
def halo(n, seed=1):
    """Velocities of dark matter in the laboratory, which moves along x: a Maxwell distribution cut at the escape velocity."""
    v = np.random.default_rng(seed).normal(0, C.v0 / math.sqrt(2), (n, 3))
    return v[np.linalg.norm(v, axis=1) < C.vesc] - [C.vE, 0, 0]


def test_the_halo_against_random_velocities():
    from dmtargets.halo import eta

    v = halo(2_000_000)
    speed = np.linalg.norm(v, axis=1)
    for x in (0.2, 0.8, 1.5, 2.4):
        x *= C.v0
        assert eta(x) == pytest.approx((1 / speed)[speed > x].sum() / len(v), rel=0.01)
        for c in (
            -0.9,
            0.0,
            0.6,
        ):  # seen along one direction, at the angle c = cos to the motion of the Earth
            along, step = v @ [c, math.sqrt(1 - c * c), 0], 0.02 * C.v0
            density = (np.abs(along - x) < step / 2).mean() / step
            assert X.h(x, c) == pytest.approx(density, abs=0.02 / C.v0)


# ---------------------------------------------------------------- one phonon
@pytest.fixture(scope='module')
def salt(tmp_path_factory):
    """A lattice of two kinds of nuclei on springs, and the same with springs a million times softer."""
    phonopy = pytest.importorskip('phonopy')
    from phonopy.structure.atoms import PhonopyAtoms
    from test_neutrons import springs

    out, force = [], springs(2, (2, 4, 4)).force_constants
    cell = PhonopyAtoms(
        symbols=['Na', 'Cl'], cell=np.diag([6.0, 3, 3]), scaled_positions=[[0] * 3, [0.5, 0, 0]]
    )
    for softer in (1, 1e-6):
        ph = phonopy.Phonopy(cell, np.diag([2, 4, 4]), primitive_matrix=np.eye(3), log_level=0)
        ph.force_constants = softer * force
        d = tmp_path_factory.mktemp('salt')
        ph.save(d / 'phonopy.yaml', settings={'force_constants': True})
        out.append(str(d))
    return out


def test_one_phonon_takes_the_recoil_of_the_nuclei(salt):
    """Sum over the branches of |sum_j A_j q.e_j / sqrt(m_j)|^2 = q^2 sum_j A_j^2 / m_j, whatever the direction and the springs."""
    q = np.array([3.0, 700.0, 5000.0])
    way = np.array([[1.0, 0, 0], [0.6, 0, 0.8], [0.48, 0.6, 0.64]])
    _, s, u = dm.phonon_modes(salt[0], q, way)
    nuclei = sum(A**2 / (A * 931.49410242e6) for A in u.masses)
    assert s.sum(axis=2) == pytest.approx((q**2 * nuclei)[:, None] * np.ones(3), rel=1e-6)


@pytest.mark.parametrize('carrier', [math.inf, 1.0])
def test_soft_springs_give_the_recoil_of_free_nuclei(salt, carrier):
    """With springs so soft that a phonon costs nothing, the energy that the crystal takes up is that of free nuclei: dR/dE of the textbook,
    rho s_n A^2 / (2 m mu_n^2) F^2 eta(q / 2 mu_N), times E."""
    from dmtargets.halo import eta

    m, sigma, masses = 5e5, 1e-38, np.array([22.98976928, 35.453])
    bins = np.geomspace(
        1e-11, 1e-4, 1500
    )  # with a force of long range most phonons are far softer than the rest
    _, spectrum = dm.phonon_rate(salt[1], [m], sigma, carrier, emin=1e-11, nq=300, ndir=60, bins=bins)
    e, rate = np.array(spectrum['e_meV']), np.array(spectrum['dR'])
    taken = (e / 1000 * rate * np.diff(1000 * bins)).sum()  # eV per kg and year
    q = np.geomspace(1e-3, 2 * m * (C.vE + C.vesc), 20001)
    strength = 1.0 if math.isinf(carrier) else ((carrier**2 + (m * C.v0) ** 2) / (carrier**2 + q**2)) ** 2
    free = 0.0
    for A in masses:
        M = A * 931.49410242e6
        E = q**2 / (2 * M)
        per_mass = (
            C.rho_chi
            * sigma
            * C.cm**2
            * A**2
            / (2 * m * dm.mu(m, 938.918e6) ** 2)
            * strength
            * eta(q / (2 * dm.mu(m, M)))
        )
        free += A / masses.sum() * np.trapezoid(E * per_mass, E) * C.kg * C.year
    assert taken == pytest.approx(free, rel=0.01)


# ---------------------------------------------------------------- the rate through the day
def test_the_daily_rate_of_a_material_with_an_axis(tmp_path):
    """W(q, w) = f(q) g(w) (1 + 0.6 cos^2) around z, against an integral over random velocities instead of formulas."""
    rng = np.random.default_rng(4)
    w = np.linspace(0.5, 12, 60)
    n = 24000
    way = rng.normal(size=(n, 3))
    way /= np.linalg.norm(way, axis=1)[:, None]
    q = 6 * rng.random(n) ** (1 / 3)  # evenly in a sphere of 6 per Angstrom
    f = lambda x: x**2 * np.exp(-((x / 1.5) ** 2))  # noqa: E731
    g = lambda x: np.exp(-(((x - 5) / 2) ** 2))  # noqa: E731
    lean = lambda c: 1 + 0.6 * c**2  # noqa: E731
    for name, size in (('axis', 1), ('none', 0)):
        d = tmp_path / name
        d.mkdir()
        W = (f(q) * (lean(way[:, 2]) if size else 1.2))[:, None] * g(w)
        volume = 4 / 3 * math.pi * 6**3
        np.savez(
            d / 'loss_q.npz',
            w=w,
            q=way * q[:, None],
            weight=np.full(n, volume / n),
            RPA=W,
            ops=np.eye(3)[None],
        )
    x = np.linspace(0, 6, 200)
    source = {'gap': 0.5, 'kernel': 'RPA', 'zone': 1.0, 'qmax_eV': 6 * dm.HBARC_A}
    source['W'] = X.bilinear(x * dm.HBARC_A, w, 1.2 * f(x)[:, None] * g(w))
    m = 2e7
    F = lambda x: np.ones(np.shape(x))  # noqa: E731
    hours = np.array([0, 6, 12, 18])
    _, flat, _ = X.modulation({**source, 'folder': str(tmp_path / 'none')}, m, F, hours=hours)
    assert flat == pytest.approx(1, abs=0.01)
    _, day, _ = X.modulation({**source, 'folder': str(tmp_path / 'axis')}, m, F, hours=hours)
    # the same by counting: q.v = w + q^2/2m fixes the angle between q and v; the angle around v is free
    v = halo(400_000)
    speed = np.linalg.norm(v, axis=1)
    expected = []
    for u in X.wind(hours):
        k, e = 6 * dm.HBARC_A * rng.random(len(v)), rng.uniform(0.5, 12, len(v))
        c = (e / k + k / (2 * m)) / speed
        ok = c < 1
        # the crystal axis in the frame where the wind blows along x
        axis = np.array([u[2], math.sqrt(1 - u[2] ** 2), 0])
        z = v[ok] / speed[ok, None]
        a = np.cross(z, [0, 0, 1.0])
        a /= np.linalg.norm(a, axis=1)[:, None]
        b, p = np.cross(z, a), 2 * math.pi * rng.random(ok.sum())
        s = np.sqrt(1 - c[ok] ** 2)
        d = c[ok, None] * z + s[:, None] * (np.cos(p)[:, None] * a + np.sin(p)[:, None] * b)
        weight = k[ok] ** 3 * f(k[ok] / dm.HBARC_A) * g(e[ok]) / speed[ok]
        expected.append((weight * lean(d @ axis)).sum() / (weight * 1.2).sum())
    assert np.ptp(expected) > 0.05
    assert day == pytest.approx(expected, abs=0.02)
