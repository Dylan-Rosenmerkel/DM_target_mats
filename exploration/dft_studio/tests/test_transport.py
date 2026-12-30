"""Transport: the integrals against crystals whose answers are known on paper, the lifetimes against direct integration and textbook numbers."""

import math
from types import SimpleNamespace

import numpy as np
import pytest
from scipy.integrate import simpson
from scipy.interpolate import CubicSpline
from scipy.special import spherical_jn

from studio import library
from studio import structures as S
from studio import transport as t
from studio.engines import gpaw_transport
from studio.planewave import flow

CELL = 300.0  # bohr^3


def parabolic(gap=1.0, electron=(0.2, 0.2, 0.2), hole=(0.5, 0.5, 0.5), valleys=1, height=None):
    """The transport record of a crystal with one parabolic band on each side: masses along x, y, z."""
    step = 0.0005
    e = (np.arange(2001)) * step
    # number of states up to every energy, so that the first bin holds what belongs to it
    parts = []
    for m, n in ((hole, 1), (electron, valleys)):
        m = np.array(m)
        x = e / t.HARTREE
        if height:
            area = CELL * t.BOHR**3 / height / t.BOHR**2
            dos = n * area * math.sqrt(m[0] * m[1]) / math.pi * (x > -1)
            dos[0] /= 2
            v2 = [dos * x / m[i] if i < 2 else 0 * x for i in range(3)]
        else:
            dos = n * CELL * (2 * np.prod(m) ** (1 / 3)) ** 1.5 / (2 * math.pi**2) * np.sqrt(x)
            v2 = [dos * 2 * x / 3 / m[i] for i in range(3)]
        parts.append((dos, v2 + [0 * x] * 3))
    (a, b), (c, d) = parts
    side = {'valleys': 1, 'masses': None, 'k': [0, 0, 0], 'energy': 0}
    return {
        'metal': False,
        'gap': gap,
        'volume': CELL,
        'electrons': 8.0,
        'below': 0.0,
        'step': step,
        'height': height,
        'valence': side,
        'conduction': {**side, 'valleys': valleys},
        'parts': [
            {'start': -float(e[-1]), 'dos': a[::-1].tolist(), 'v2': [y[::-1].tolist() for y in b]},
            {'start': 0.0, 'dos': c.tolist(), 'v2': [y.tolist() for y in d]},
        ],
    }


def free_gas(step=0.0005, fermi=8.0):
    """Free electrons: a metal with one parabolic band of mass 1."""
    e = np.arange(-2000, 2001) * step
    x = (e + fermi) / t.HARTREE
    dos = CELL * 2**1.5 / (2 * math.pi**2) * np.sqrt(x)
    total = CELL * (2 * fermi / t.HARTREE) ** 1.5 / (3 * math.pi**2)
    below = CELL * (2 * (fermi - 1.0) / t.HARTREE) ** 1.5 / (3 * math.pi**2)
    y = dos * 2 * x / 3
    return {
        'metal': True, 'volume': CELL, 'electrons': total, 'below': below, 'step': step, 'height': None,
        'parts': [{'start': float(e[0]), 'dos': dos.tolist(), 'v2': [y.tolist()] * 3 + [(0 * y).tolist()] * 3}],
    }  # fmt: skip


def test_masses_come_back():
    b = t.Bands(parabolic(electron=(0.2, 0.2, 0.9), valleys=6))
    exact = 6 ** (2 / 3) * (0.2 * 0.2 * 0.9) ** (1 / 3)
    for T in (100, 300, 600):
        assert b.mass(1, T) == pytest.approx(exact, rel=0.01)
        assert b.mass(0, T) == pytest.approx(0.5, rel=0.01)
        r = t.numbers(b, T, 1e15, {'tau': 1.0})
        assert r['mass']['n'] == pytest.approx(3 / (2 / 0.2 + 1 / 0.9), rel=0.01)
        assert t.numbers(b, T, 1e15, {'tau': 1.0}, 2)['mass']['n'] == pytest.approx(0.9, rel=0.01)


def test_drude_and_intrinsic_density():
    x = parabolic(gap=1.12, electron=(0.33,) * 3, hole=(0.5,) * 3)
    b = t.Bands(x)
    r = t.numbers(b, 300, 1e17, {'tau': 50.0})
    assert r['n'] == pytest.approx(1e17, rel=1e-6)
    assert r['mobility']['n'] == pytest.approx(t.E * 50e-15 / (0.33 * t.ME) * 1e4, rel=0.01)
    assert r['sigma'] == pytest.approx(t.E * 1e17 * r['mobility']['n'], rel=1e-3)
    n = lambda m: 2 * (2 * math.pi * m * t.ME * t.KB * 300 / (2 * math.pi * t.HBAR) ** 2) ** 1.5 * 1e-6  # noqa: E731
    exact = math.sqrt(n(0.33) * n(0.5)) * math.exp(-1.12 / (2 * t.K_EV * 300))
    assert t.view(x, {})['intrinsic'] == pytest.approx(exact, rel=0.02)


def test_seebeck_of_a_thin_electron_gas():
    """Constant lifetime, no degeneracy: S = -(k/e) (5/2 - mu/kT)."""
    b = t.Bands(parabolic())
    r = t.numbers(b, 300, 1e15, {'tau': 1.0})
    eta = (r['mu'] - b.gap) / (t.K_EV * 300)
    assert r['seebeck'] == pytest.approx(-1e6 * t.K_EV * (2.5 - eta), rel=0.01)
    assert t.numbers(b, 300, -1e15, {'tau': 1.0})['seebeck'] > 0


def test_free_electrons_of_a_metal():
    x = free_gas()
    r = t.numbers(t.Bands(x), 300, 0.0, {'tau': 10.0})
    n = x['electrons'] / CELL
    assert r['mu'] == pytest.approx(0, abs=0.002)
    assert r['plasma'] == pytest.approx(t.HARTREE * math.sqrt(4 * math.pi * n), rel=1e-3)
    assert r['kappa'] / (r['sigma'] * 100 * 300) == pytest.approx(t.LORENZ, rel=0.01)
    mott = -(math.pi**2) * t.K_EV**2 * 300 / (2 * 8.0) * 1e6  # sigma ~ E^(3/2)
    assert r['seebeck'] == pytest.approx(mott, rel=0.02)


def test_single_layer_counts_per_area():
    x = parabolic(electron=(0.3, 0.3, 1), hole=(0.6, 0.6, 1), height=20.0)
    b = t.Bands(x)
    assert b.mass(1, 300) == pytest.approx(0.3, rel=0.01)
    r = t.numbers(b, 300, 1e12, {'tau': 10.0}, 0)
    assert r['mobility']['n'] == pytest.approx(t.E * 10e-15 / (0.3 * t.ME) * 1e4, rel=0.02)
    assert r['sigma'] == pytest.approx(t.E * 1e12 * r['mobility']['n'], rel=1e-3)
    assert r['plasma'] is None
    with pytest.raises(ValueError, match='single layer'):
        t.view(x, {'material': {'stiffness': 100}})


def test_acoustic_limit_of_bardeen_and_shockley():
    """mu = 2 sqrt(2 pi) e hbar^4 C / (3 m^(5/2) (kT)^(3/2) D^2) for a thin gas."""
    m, D, C, T = 0.3, 9.0, 150.0, 300
    x = parabolic(electron=(m,) * 3)
    r = t.numbers(t.Bands(x), T, 1e14, {'stiffness': C, 'potential_n': D})
    exact = 2 * math.sqrt(2 * math.pi) * t.E * t.HBAR**4 * C * 1e9
    exact /= 3 * (m * t.ME) ** 2.5 * (t.KB * T) ** 1.5 * (D * t.E) ** 2
    assert r['limits']['acoustic'] == pytest.approx(exact * 1e4, rel=0.02)


def golden_rule(energy, T, mass, eps_inf, eps_0, phonon):
    """1/tau for momentum from the Frohlich coupling, integrated over the final directions numerically."""
    m, w = mass * t.ME, phonon * t.E / t.HBAR
    k = math.sqrt(2 * m * energy * t.E) / t.HBAR
    N = 1 / (math.exp(phonon / (t.K_EV * T)) - 1)
    c, weight = np.polynomial.legendre.leggauss(400)
    out = 0
    for gain, number in ((phonon, N), (-phonon, N + 1)):
        if energy + gain <= 0:
            continue
        p = math.sqrt(2 * m * (energy + gain) * t.E) / t.HBAR
        q2 = k * k + p * p - 2 * k * p * c
        coupling = t.E**2 * t.HBAR * w / (2 * t.EPS0) * (1 / eps_inf - 1 / eps_0) / q2
        states = m * p / (4 * math.pi**2 * t.HBAR**2)
        out += number * 2 * math.pi / t.HBAR * states * (weight * coupling * (1 - p / k * c)).sum()
    return out


def test_polar_scattering_follows_from_the_golden_rule():
    for energy in (0.01, 0.03, 0.05, 0.2):
        a = (energy, 300, 0.067, 10.9, 12.9, 0.036)
        assert t.polar(np.array([a[0]]), *a[1:])[0] == pytest.approx(golden_rule(*a), rel=0.02)


def test_impurities_follow_from_the_golden_rule():
    m, eps, N, energy, screening = 0.3, 11.7, 1e17, 0.05, 4e18
    k = math.sqrt(2 * m * t.ME * energy * t.E) / t.HBAR
    q0 = t.E**2 * screening * 1e6 / t.E / (eps * t.EPS0)
    c, weight = np.polynomial.legendre.leggauss(2000)
    V = t.E**2 / (eps * t.EPS0) / (2 * k * k * (1 - c) + q0)
    states = m * t.ME * k / (4 * math.pi**2 * t.HBAR**2)
    exact = N * 1e6 * 2 * math.pi / t.HBAR * states * (weight * V**2 * (1 - c)).sum()
    assert t.impurities(np.array([energy]), m, eps, N, screening)[0] == pytest.approx(exact, rel=1e-3)


def test_electron_mobility_of_gallium_arsenide():
    """Measured: 8500 to 9400 cm2/Vs in pure crystals at 300 K, limited by optical vibrations; about 200 000 at 77 K."""
    x = parabolic(gap=1.42, electron=(0.067,) * 3)
    how = {'eps_inf': 10.9, 'eps_0': 12.9, 'phonon': 36, 'stiffness': 140, 'potential_n': 8.6}
    warm = t.view(x, {'T': 300, 'N': 1e14, 'material': how})['here']
    assert 7000 < warm['mobility']['n'] < 13000
    assert min(warm['limits'], key=warm['limits'].get) == 'polar'
    cold = t.view(x, {'T': 77, 'N': 1e14, 'material': how})['here']
    assert 1e5 < cold['mobility']['n'] < 6e5


def test_questions_that_make_no_sense_are_refused():
    x = parabolic()
    for q, why in (
        ({'T': 2}, 'temperature'),
        ({'N': 1e30}, 'carrier density'),
        ({'tau': -1}, 'positive'),
        ({'direction': 'sideways'}, 'direction'),
        ({'material': {}}, 'at least'),
    ):
        with pytest.raises(ValueError, match=why):
            t.view(x, q)
    with pytest.raises(ValueError, match='metal'):
        t.view(free_gas(), {'material': {'stiffness': 100}})
    assert t.view(x, {'N': 1e22})['here'] is None


def test_wide_gap_without_doping():
    """Hardly one carrier in the universe: the masses must still come out, equal to those of the bands."""
    b = t.Bands(parabolic(gap=9.0))
    r = t.numbers(b, 300, 0.0, {'tau': 10})
    assert 0 < r['n'] < 1e-50 and r['p'] == pytest.approx(r['n'], rel=1e-6)
    assert r['mass'] == {'n': pytest.approx(0.2, rel=0.01), 'p': pytest.approx(0.5, rel=0.01)}


def test_script_measures_itself():
    """The job refuses to go on when its bands miss a neighbour of the k-point grid by more than 0.3 eV."""
    assert 'assert miss < 0.3' in gpaw_transport.BODY


# ---------------------------------------------------------------- the part of the script that carries states away from a k-point, without GPAW
class Projector:
    """One radial function r^l p(r), as GPAW hands them out."""

    def __init__(self, l):
        self.l = l

    def get_angular_momentum_number(self):
        return self.l

    def get_cutoff(self):
        return 2.4  # bohr

    def map(self, r):
        return 10 * (1 - (r / 2.4) ** 2) ** 3


@pytest.fixture
def long_cell(tmp_path, monkeypatch):
    """The functions of the script for two atoms far apart along z, with made-up states."""
    monkeypatch.chdir(tmp_path)
    (tmp_path / 'states').mkdir()
    cell = np.diag([4.0, 4.0, 30.0]) / t.BOHR
    random = np.random.default_rng(5)
    reciprocal = 2 * np.pi * np.linalg.inv(cell).T
    G = np.array([[x, y, z] for x in (-1, 0, 1) for y in (-1, 0, 1) for z in range(-8, 9)]) @ reciprocal
    states = np.linalg.qr(random.normal(size=(len(G), 6)) + 1j * random.normal(size=(len(G), 6)))[0].T
    np.savez('states/0-0.npz', u=states, K=G + 0.01, e=np.linspace(-0.2, 0.3, 6))
    setup = SimpleNamespace(symbol='X', pt_j=[Projector(0), Projector(1)], dO_ii=0.1 * np.eye(4))
    names = {
        'np': np, 'simpson': simpson, 'spherical_jn': spherical_jn, 'CubicSpline': CubicSpline, 'ECUT': 200, 'HARTREE': t.HARTREE,
        'wfs': SimpleNamespace(setups=[setup, setup]), 'position': np.array([[0, 0, 0], [1.0, 2.0, 45.0]]), 'reciprocal': reciprocal,
        'volume': np.linalg.det(cell), 'atoms': [0, 1], 'dH': [[0.3 * np.eye(4)]] * 2, 'tau': None, 'BANDS': 6, 'SOC': False,
        'window': flow.Window(-9.0, 9.0), 'diagonalise': flow.diagonalise, 'dagger': flow.dagger, 'PAIRS': flow.PAIRS, 'Around': flow.Around,
        'CELL': flow.Zone(reciprocal, [4, 4, 2], np.zeros((1, 3)), [np.eye(3, dtype=int)]).cell(),
    }  # fmt: skip
    text = gpaw_transport.BODY
    exec(text[text.index('# ---- the projectors') : text.index('# ---- what is wanted')], names)
    return SimpleNamespace(**names)


def test_atoms_far_from_the_origin(long_cell):
    """The bands around a k-point may not depend on where in a long cell an atom sits. They did: a phase that cancels was fitted with polynomials."""
    s, worst = long_cell, 0
    s.Near.shrink = lambda self: None
    near = s.Near(0, 0)
    for q in sorted(s.CELL, key=np.linalg.norm)[-3:]:
        fitted, exact = near.matrices(q[None]), s.Near(0, 0, q).matrices(q[None])
        for a, b in zip(fitted[:2], exact[:2]):
            worst = max(worst, np.abs(a[0] - b[0]).max())
    assert worst < 1e-7  # Hartree; 4e-4 with the phase


# ---------------------------------------------------------------- the page of a run
def page(x, params, **job):
    extra, said, T = {}, [], {}
    job = {'engine': 'gpaw', 'params': {'functional': 'PBE', **params}, **job}
    x = {**x, 'miss': 0.002}
    s = t.sections(job, {'transport': x}, extra)
    t.trust(job, {'transport': x}, extra, lambda level, title, text: said.append((level, title, text)))
    t.tables({'transport': x}, lambda *v: ','.join(map(str, v)), T, extra)
    return s[0], extra['transport'], said, T


def test_the_page_of_a_semiconductor():
    x = parabolic(gap=0.8, electron=(0.2, 0.2, 0.2), hole=(0.5, 0.5, 0.5), valleys=2)
    # As many as the filled bands hold
    x['electrons'] = x['below'] + sum(x['parts'][0]['dos']) * x['step'] / t.HARTREE
    s, e, said, T = page(x, {}, gap_exp=1.0)
    items = {i['label']: i['value'] for i in s['items']}
    assert items['Electrons: mass that sets the mobility'] == pytest.approx(0.2, abs=0.01)
    assert items['Holes: mass that sets the mobility'] == pytest.approx(0.5, abs=0.01)
    # n p = Nc Nv exp(-gap / kT), with the measured gap
    kt = t.K_EV * 300
    thermal = lambda m, n: 2 * n * (m * t.ME * t.KB * 300 / (2 * math.pi * t.HBAR**2)) ** 1.5 * 1e-6  # noqa: E731
    pure = math.sqrt(thermal(0.2, 2) * thermal(0.5, 1)) * math.exp(-1.0 / 2 / kt)
    assert e['intrinsic'] == pytest.approx(pure, rel=0.01)
    # mobility = e tau / m: 10 fs
    assert f'{10e-15 * t.E / (0.2 * t.ME) * 1e4:.0f} cm' in s['note']
    assert t.headline(e) == 'mass of electrons 0.2, of holes 0.5'
    levels = {title: level for level, title, _ in said}
    assert levels['Number of electrons'] == 'ok' and levels['Corrected gap'] == 'info'
    rows = [
        dict(zip(T['transport'].split('\n')[0].split(','), r.split(',')))
        for r in T['transport'].split('\n')[1:]
    ]
    one = next(r for r in rows if r['temperature_K'] == '300' and float(r['doping_cm3']) == 1e18)
    assert float(one['electrons_cm3']) - float(one['holes_cm3']) == pytest.approx(1e18, rel=1e-6)
    # sigma / tau = n e^2 / m
    drude = 1e24 * t.E**2 / (0.2 * t.ME) * 1e-15 / 100
    assert float(one['sigma_over_tau_S_cm_per_fs']) == pytest.approx(drude, rel=0.01)


def test_the_page_of_a_metal():
    x = free_gas()
    s, e, said, T = page(x, {})
    items = {i['label'].split(',')[0]: i['value'] for i in s['items']}
    density = x['electrons'] / (CELL * t.BOHR**3)  # per cubic Angstrom
    plasma = math.sqrt(4 * math.pi * 14.399645 * 7.6199642 * density)
    assert items['Plasma energy of the free electrons'] == pytest.approx(plasma, rel=0.01)
    drude = density * 1e30 * t.E**2 * 10e-15 / t.ME  # S/m for a collision every 10 fs
    assert items['Resistivity'] == pytest.approx(1e8 / drude, rel=0.01)
    assert items['Seebeck coefficient at 300 K'] == pytest.approx(
        -(t.LORENZ * 300 * 1.5 / 8.0) * 1e6, rel=0.03
    )
    assert items['States at the Fermi level'] == pytest.approx(1.5 * x['electrons'] / 8.0, rel=0.01)
    assert ('ok', 'Heat and charge (Wiedemann-Franz)') in [y[:2] for y in said]
    assert t.headline(e) == f'plasma energy {plasma:.1f} eV'
    assert len(T['transport'].split('\n')) == 7 and len(T['transport_spectrum'].split('\n')) > 100


@pytest.mark.parametrize(
    ('material', 'kpts', 'soc', 'waves', 'points', 'seconds'),
    [
        ('cur-Al-fcc', (20, 20, 20), False, 421, 256, 49),
        ('cur-Cu-fcc', (16, 16, 16), False, 299, 145, 28),
        ('cur-Si-diamond', (11, 11, 11), False, 1016, 56, 58),
        ('cur-MgO-rocksalt', (13, 13, 13), False, 474, 84, 39),
        ('cur-GaAs-zincblende', (10, 10, 10), False, 1146, 47, 73),
        ('cur-GaAs-zincblende', (6, 6, 6), True, 1146, 16, 28),
        ('cur-ZnO-wurtzite', (12, 12, 7), False, 1209, 112, 254),
    ],
)
def test_the_estimated_time_is_that_of_real_runs(material, kpts, soc, waves, points, seconds):
    """Measured on one core from the end of the ground state to the end of the run."""
    at = S.primitive(S.from_dict(library.get(material)))
    p = {'kpts': kpts, 'soc': soc, 'options': {}}
    assert 0.7 < gpaw_transport.seconds(at, p, waves, points) / seconds < 1.4
