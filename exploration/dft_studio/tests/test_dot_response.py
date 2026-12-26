"""Steps between the levels of a quantum dot at finite momentum: from the waves to the rate of dark matter."""

import ast
import itertools
import math
import types

import numpy as np
import pytest
from ase import Atoms, units
from ase.build import bulk
from test_dot_levels import SI, request, result

from dmtargets import constants as C
from dmtargets.halo import eta
from studio import dm, dot_response
from studio import structures as S
from studio.engines import gpaw, gpaw_dots

WORLD = types.SimpleNamespace(rank=0, size=1, sum=lambda x: None)


def parts(**more):
    """The names that the script of a dot defines for its steps, ready to be used without a run."""
    pytest.importorskip('gpaw')
    text = gpaw.build(request(options={'scatter': True}, params={'soc': True}))['files']['calc.py']
    tree = ast.parse(text)
    tree.body = [
        x
        for x in tree.body
        if isinstance(x, (ast.FunctionDef, ast.ClassDef))
        and x.name in ('missing', 'thinned', 'Steps', 'Mixtures')
    ]
    space = {'np': np, 'itertools': itertools, 'world': WORLD, 'Bohr': units.Bohr, **more}
    exec('\n'.join(['from scipy.special import spherical_jn', *gpaw_dots.ANGLES]), space)
    exec(compile(tree, 'calc.py', 'exec'), space)
    return space


class Radial:
    """A radial grid like that of GPAW: integrals run over all of space."""

    r_g = np.linspace(0, 12, 6001)

    def integrate(self, f):
        return 4 * math.pi * np.trapezoid(f * self.r_g**2, self.r_g, axis=-1)


def kind(l_j, full, smooth):
    ni = sum(2 * l + 1 for l in l_j)
    data = types.SimpleNamespace(phi_jg=np.array(full), phit_jg=np.array(smooth))
    return types.SimpleNamespace(rgd=Radial(), l_j=l_j, ni=ni, data=data)


def test_only_dots_that_stand_alone_get_the_steps():
    assert 'complete = min(' in gpaw.build(request(options={'scatter': True}))['files']['calc.py']
    film = request(film='square', options={'scatter': True})
    assert 'complete = min(' not in gpaw.build(film)['files']['calc.py']
    assert gpaw_dots.plan(film)['far'] == 0
    assert gpaw_dots.plan(request(options={'scatter': True}))['far'] == 26  # Si10H16


def test_the_part_around_the_nuclei():
    """<a| exp(i q r) |b> for s and p waves with the shape of a Gaussian, whose Fourier transform is known."""
    r, width = Radial.r_g, 0.7
    s = 2 * (2 / math.pi) ** 0.25 * width**-1.5 * np.exp(-((r / width) ** 2)) * math.sqrt(2)
    p = s * r / width * 2 / math.sqrt(3)
    missing = parts()['missing']
    q = np.array([[0, 0, 0], [0.4, -1.1, 0.8], [2.0, 1.0, -0.5]])
    found = missing(kind([0, 1], [s, p], [0 * s, 0 * p]), q)
    assert np.allclose(found[0], np.eye(4), atol=1e-6)
    fall = np.exp(-((q**2).sum(axis=1)) * width**2 / 8)
    assert np.allclose(found[:, 0, 0], fall, atol=1e-6)
    # p waves in the order y, z, x: the derivative of the s wave, so one factor i q width / 2 for each
    axes = q[:, [1, 2, 0]] * width / 2
    assert np.allclose(found[:, 0, 1:], 1j * axes * fall[:, None], atol=1e-6)
    both = (np.eye(3) - axes[:, :, None] * axes[:, None, :]) * fall[:, None, None]
    assert np.allclose(found[:, 1:, 1:], both, atol=1e-6)


def springs(spins=1):
    """The three lowest states along x of electrons on springs, in a dot that lies across the border of its cell: (calculator, atoms, a). With two spin
    directions the second one has the states in the opposite order."""
    a, cell = 1.3, np.diag([14.0, 12.0, 13.0])
    n = (56, 48, 52)
    at = Atoms('He2', positions=[(-0.5, 0.3, 6), (0.7, 0.3, 6)], cell=cell, pbc=True)
    middle = at.positions.mean(axis=0)
    x, y, z = ((np.arange(m) * L / m - c + L / 2) % L - L / 2 for m, L, c in zip(n, cell.diagonal(), middle))
    ground = (math.pi * a**2) ** -0.75
    ground = ground * np.exp(-(x[:, None, None] ** 2 + y[:, None] ** 2 + z**2) / (2 * a**2))
    u = x[:, None, None] / a
    waves = [ground, math.sqrt(2) * u * ground, (2 * u**2 - 1) / math.sqrt(2) * ground]
    empty = kind([0], [0 * Radial.r_g], [0 * Radial.r_g])
    calc = types.SimpleNamespace(
        get_pseudo_wave_function=lambda band, spin, **kw: waves[band if spin == 0 else 2 - band],
        get_number_of_spins=lambda: spins,
        wfs=types.SimpleNamespace(setups=[empty, empty], kpt_u=[]),
    )
    return calc, at, a


Q = np.array([[0.001, 0, 0], [0.9, 0, 0], [-0.9, 0.4, 0], [2.0, -0.6, 1.1]])


def test_steps_of_a_harmonic_dot():
    calc, at, a = springs()
    q = Q
    step = parts()['Steps'](calc, at, 0, 0, np.array([0]), np.array([1, 2]), 3.0)
    fall = np.exp(-((q**2).sum(axis=1)) * a**2 / 4)
    k = q[:, 0] * a
    for j, m in step(q):
        assert m[0, 0] == pytest.approx(1j * k[j] / math.sqrt(2) * fall[j], abs=1e-5)
        assert m[0, 1] == pytest.approx(-(k[j] ** 2) / (2 * math.sqrt(2)) * fall[j], abs=1e-5)


@pytest.mark.parametrize('spins', [1, 2])
def test_steps_between_mixed_levels(spins):
    """Levels with spin-orbit coupling are mixtures of the three states with both spin directions; the result is the same mixture of the exact numbers."""
    calc, at, a = springs(spins)
    random = np.random.default_rng(3)
    mix = np.linalg.qr(random.normal(size=(6, 6)) + 1j * random.normal(size=(6, 6)))[0]
    step = parts()['Mixtures'](calc, at, 0, mix, np.arange(2), np.arange(2, 6), 3.0)
    low, high = mix[:2].reshape(2, 3, 2).conj(), mix[2:].reshape(4, 3, 2)
    for j, m in step(Q):
        t, fall = Q[j, 0] * a, math.exp(-(Q[j] @ Q[j]) * a**2 / 4)
        up = np.diag([1, 1 - t**2 / 2, 1 - t**2 + t**4 / 8]).astype(complex)
        up[0, 1] = up[1, 0] = 1j * t / math.sqrt(2)
        up[0, 2] = up[2, 0] = -(t**2) / (2 * math.sqrt(2))
        up[1, 2] = up[2, 1] = 0.5j * t * (2 - t**2 / 2)
        up = up * fall - np.eye(3)
        down = up if spins == 1 else up[::-1, ::-1]
        both = low[:, :, 0] @ up @ high[:, :, 0].T + low[:, :, 1] @ down @ high[:, :, 1].T
        assert np.allclose(m, both, atol=1e-5)


# ---------------------------------------------------------------- the response and the rate
def run(square=0.6, energy=2.0, complete=5.0):
    """A dot with one step: its strength divided by the square of the momentum falls as a Gaussian."""
    job = request()
    r = result(job, e=(-6.0, -5.0, -5.0 + energy, 0.0))
    q = np.geomspace(0.05, 8, 60)
    slices = np.zeros((len(q), int(complete / 0.02) + 2))
    slices[:, round(energy / 0.02)] = square * np.exp(-(q**2) / 2)
    r['dots']['momentum'] = {
        'q': q.tolist(),
        'first': 0,
        'step': 0.02,
        'complete': complete,
        'square': slices.tolist(),
    }
    return job, r


def test_screening_has_the_right_limits():
    density, eps = 32 / 5.431**3, 11.7
    far = 40.0
    plasma = 4 * math.pi * units._e / (4 * math.pi * units._eps0) * 1e10 * density * dot_response.KINETIC
    assert dot_response.screening(0, density, eps) == pytest.approx(eps)
    assert dot_response.screening(far, density, eps) - 1 == pytest.approx(
        4 * plasma / (dot_response.KINETIC * far**2) ** 2, rel=0.02
    )
    # eps_cappellini() in research/pcc_firstprinciples/auger/direct_eeh.py gives these numbers for silicon
    assert dot_response.screening([0.3, 1.0], density, eps) == pytest.approx([8.923110, 2.978780], rel=1e-6)


def test_light_is_the_limit_of_small_momentum():
    """The loss function holds the oscillator strength of the step: int w W0 dw = (pi / 2) f times the square of the plasma energy of one electron per dot."""
    job, r = run()
    _, w, W = dot_response.bare(job, r['dots']['momentum'])
    volume = dot_response.body(job)[0]
    assert volume == pytest.approx(10 * SI.get_volume() / 2)
    strength = 2 * 2.0 * 0.6 / dot_response.KINETIC  # 2 m w |x|^2 / hbar^2, both spin directions in 0.6
    plasma = 4 * math.pi * dot_response.E2 * dot_response.KINETIC / volume
    assert (w * W[0]).sum() * 0.02 == pytest.approx(math.pi / 2 * plasma * strength, rel=2e-3)


@pytest.mark.parametrize('mass', [1.2e6, 3e6])
def test_rate_of_one_step(mass, monkeypatch):
    """Against the rate of a single target: R = rho_x s / (2 m_x mu^2 rho V)  int q dq F^2 |f|^2 eta(v_min) / eps^2 (Trickle et al., JHEP 03 (2020) 036)."""
    job, r = run()
    volume, density = dot_response.body(job)
    electrons = dm.valence(S.from_dict(job['structure']))
    source = dot_response.source(job, r, dm.estimate, electrons, eps=9.0)
    q = np.geomspace(50, 15000, 20000)  # eV
    k = q / dm.HBARC_A
    step = 0.6 * np.exp(-(0.05**2) / 2) * k**2 * np.where(k > 0.05, np.exp(-(k**2) / 2 + 0.05**2 / 2), 1)
    step /= dot_response.screening(k, electrons / volume, 9.0) ** 2
    reach = eta(2.02 / q + q / (2 * mass))  # the line at the gap moves up by one slice
    one = np.trapezoid(q * step * reach, q)
    target = density * C.gram / C.cm**3 * volume / dm.HBARC_A**3
    want = C.rho_chi * C.cm**2 / (2 * mass * dm.mu(mass) ** 2 * target) * one * C.kg * C.year
    monkeypatch.setitem(source, 'W', lambda q, w, W=source['W']: np.where(w < 5, W(q, w), 0))
    assert dm.rate(source, mass, lambda q: np.ones_like(q)) == pytest.approx(want, rel=0.02)


def test_the_rate_lab_takes_a_finished_dot(work, monkeypatch):
    import json
    import os

    from studio import config

    job, r = run()
    folder = os.path.join(config.JOBS, 'dot-1')
    os.makedirs(folder)
    for name, x in (('job', {**job, 'id': 'dot-1'}), ('results', r)):
        with open(os.path.join(folder, name + '.json'), 'w', encoding='utf-8') as f:
            json.dump(x, f)
    source = dm.load('job:dot-1')
    assert source['gap'] == 2.0 and source['full']
    assert 'up to 5.0 eV' in source['quality']
    w, d = dm.spectrum(source, 3e6, lambda q: np.ones_like(q))
    assert w[np.argmax(d)] == pytest.approx(2.0, abs=0.03) and (d >= 0).all()
    ask = {'model': 'scalar', 'source': 'job:dot-1', 'exposure': 1.0, 'events': 3.0, 'params': {}}
    shares = [
        dm.run({**ask, 'mass': m})['computed_share'] for m in (1.2e6, 1e8)
    ]  # 1.2 MeV carries 4.1 eV at most
    assert shares[0] == pytest.approx(1, abs=1e-6) and 0 < shares[1] < 1
    light = dm.absorption(source, np.array([1.0, 2.0, 12.0]), 'absorb_vector')
    assert light[0] == 0 and light[1] > 0 and light[2] > 0
    assert bulk('Si', a=5.431).get_volume() == pytest.approx(SI.get_volume())
