"""Atoms in motion: the learned forces against the model they learn from, the analysis against motions whose answer is known, and a whole run."""

import json
import math
import os
import sys
import time
from types import SimpleNamespace

import numpy as np
import phonopy
import pytest
from ase import Atoms
from ase.build import bulk, molecule
from ase.calculators.emt import EMT
from phonopy.structure.atoms import PhonopyAtoms

from studio import advisor, analysis, dynamics, result_sections, workflow
from studio import structures as S
from studio.engines import gpaw, gpaw_dynamics, learned


# ---------------------------------------------------------------- learned forces
def shaken(at, size, seed):
    at = at.copy()
    at.rattle(size, seed=seed)
    at.calc = EMT()
    return at


@pytest.fixture(scope='module')
def model():
    """Learned from five arrangements of a copper-gold crystal with 32 atoms."""
    at = bulk('Cu', cubic=True, a=3.8).repeat(2)
    at.numbers[::4] = 79
    m = learned.Model(['Cu', 'Au'])
    for seed in range(5):
        x = shaken(at, 0.08, seed)
        m.learn(x, x.get_potential_energy(), x.get_forces())
    return at, m


def test_learned_forces_are_the_slope_of_the_learned_energy(model):
    at, m = model
    x = shaken(at, 0.1, 77)
    F, h = m.predict(m.look(x))[1], 1e-4
    for i, v in ((0, 0), (5, 1), (17, 2)):
        E = []
        for sign in (1, -1):
            y = x.copy()
            y.positions[i, v] += sign * h
            E.append(m.predict(m.look(y))[0])
        assert F[i, v] == pytest.approx(-(E[0] - E[1]) / (2 * h), abs=1e-6)
    assert np.abs(F.sum(axis=0)).max() < 1e-10


def test_learned_stress_is_the_slope_against_strain(model):
    at, m = model
    x = shaken(at, 0.1, 78)
    stress = m.predict(m.look(x))[2]
    e = np.array([[1, 0.4, 0], [0.4, -0.5, 0.2], [0, 0.2, 0.3]]) * 1e-5
    E = []
    for sign in (1, -1):
        y = x.copy()
        y.set_cell(x.cell[:] @ (np.eye(3) + sign * e), scale_atoms=True)
        E.append(m.predict(m.look(y))[0])
    assert (stress * e).sum() * x.get_volume() == pytest.approx((E[0] - E[1]) / 2, rel=1e-4)


def test_learned_forces_know_no_direction_and_no_order(model):
    at, m = model
    x = shaken(at, 0.1, 79)
    E, F, _ = m.predict(m.look(x))
    turned = x.copy()
    turned.rotate(37, (1, 2, 3), rotate_cell=True)
    R = np.linalg.solve(x.cell[:], turned.cell[:])
    E2, F2, _ = m.predict(m.look(turned))
    assert pytest.approx(E, abs=1e-8) == E2 and np.allclose(F2, F @ R, atol=1e-8)
    order = np.random.default_rng(0).permutation(len(x))
    E3, F3, _ = m.predict(m.look(x[order]))
    assert pytest.approx(E, abs=1e-8) == E3 and np.allclose(F3, F[order], atol=1e-8)


def test_learned_forces_get_better_and_survive_saving(model, tmp_path):
    at, m = model
    x = shaken(at, 0.08, 80)
    F, right = m.predict(m.look(x))[1], x.get_forces()
    assert np.sqrt(np.mean((F - right) ** 2)) < 0.15 * np.sqrt(np.mean(right**2))
    m.save(tmp_path / 'm.npz')
    again = learned.Model.load(tmp_path / 'm.npz')
    assert np.allclose(again.predict(again.look(x))[1], F, atol=2e-3)
    assert again.novelty(again.look(x)).max() == pytest.approx(m.novelty(m.look(x)).max(), abs=1e-3)


def test_an_unknown_arrangement_is_recognised(model):
    at, m = model
    seen, strange = shaken(at, 0.08, 0), shaken(at, 0.5, 1)
    assert m.novelty(m.look(seen)).max() < 1e-4 < 0.05 < m.novelty(m.look(strange)).max()


# ---------------------------------------------------------------- the analysis
def written(folder, x, v, at, dt=4.0, first=0):
    np.savez(folder / 'trajectory.npz', x=x, v=v, cell=at.cell[:], numbers=at.numbers, dt=dt, first=first)
    return dynamics.Run(str(folder))


def test_spread_against_the_direct_sum():
    x = np.cumsum(np.random.default_rng(1).normal(size=(300, 4, 3)), axis=0)
    y = dynamics.spread(x)
    for t in (0, 1, 40, 150):
        d = x[t:] - x[: len(x) - t]
        assert y[t] == pytest.approx((d**2).sum(axis=2).mean(), rel=1e-9, abs=1e-9)


def test_diffusion_of_a_random_walk(tmp_path):
    rng, at = np.random.default_rng(2), bulk('Al', cubic=True).repeat(3)
    D, dt = 0.3, 0.004  # A^2/ps, ps
    x = at.positions + np.cumsum(rng.normal(0, np.sqrt(2 * D * dt), (4000, len(at), 3)), axis=0)
    run = written(tmp_path, x, np.zeros_like(x), at)
    found, error = dynamics.diffusion(run, np.arange(len(at)))
    assert found == pytest.approx(D, abs=max(4 * error, 0.05)) and error < 0.05


def test_swing_and_frequency_of_an_oscillator(tmp_path):
    at = bulk('Si', cubic=True)
    t, meV, size = np.arange(2500) * 0.004, 25.0, 0.1
    rng = np.random.default_rng(3)
    phase = rng.uniform(0, 2 * np.pi, (len(at), 3))
    w = 2 * np.pi * meV / dynamics.THZ
    x = at.positions + size * np.cos(w * t[:, None, None] + phase)
    v = -w * size * np.sin(w * t[:, None, None] + phase)
    run = written(tmp_path, x, v, at)
    q = dynamics.vibrations(run)
    assert q['w'][np.argmax(q['total'])] == pytest.approx(meV, abs=0.3)
    assert np.trapezoid(q['total'], q['w']) == pytest.approx(3, rel=0.01)
    # the drift of the whole crystal is taken out, which leaves (1 - 1/N) of the motion on average
    assert dynamics.swing(run, np.arange(len(at))) == pytest.approx(size**2 / 2, rel=0.25)


@pytest.mark.parametrize(
    'at, distance, count',
    [
        (bulk('Al').repeat(5), 4.05 / 2**0.5, 12),  # a skewed cell
        (bulk('Si', cubic=True).repeat(2), 5.43 * 3**0.5 / 4, 4),
    ],
)
def test_neighbours_of_a_crystal(tmp_path, at, distance, count):
    x = at.positions + np.random.default_rng(4).normal(0, 0.05, (60, len(at), 3))
    ((d, n),) = dynamics.distances(written(tmp_path, x, x * 0, at))['near'].values()
    assert d == pytest.approx(distance, abs=0.06) and n == pytest.approx(count, abs=0.05)


# ---------------------------------------------------------------- a whole run, with a quick model in the place of DFT
def moved(at, folder, monkeypatch, **options):
    """Runs the job script with EMT for the forces -> results as the page gets them."""
    monkeypatch.setitem(sys.modules, 'learned_forces', learned)
    monkeypatch.chdir(folder)
    params = {'kpts': [4, 4, 4], 'options': options}
    structure, results = S.to_dict(at), {}

    def attach(x, **kw):
        x.calc = EMT()
        return x.calc

    space = {
        'np': np,
        'Atoms': Atoms,
        'os': os,
        'time': time,
        'json': json,
        'atoms': at.copy(),
        'KPTS': (2, 2, 2),
        'attach': attach,
        'world': SimpleNamespace(rank=0),
        'is_metal': lambda c: True,
        'save': lambda **k: results.update(k),
        'progress': lambda *a: None,
    }
    text = gpaw_dynamics.dynamics(params, structure, options, None, None)
    exec('\n'.join([*gpaw_dynamics.IMPORTS, 'from learned_forces import Model, OnTheFly', text]), space)
    job = {
        'goal': 'dynamics',
        'structure': structure,
        'params': {**params, 'functional': 'PBE'},
        'engine': 'gpaw',
    }
    r = json.loads(json.dumps({**results, 'finished': True}))
    extra = {}
    L, checks = dynamics.sections(job, r, str(folder), extra), []
    dynamics.trust(job, r, extra, lambda *a: checks.append(a))
    return r, extra['dynamics'], L[0], {c[1]: c for c in checks}


def test_a_hot_crystal(tmp_path, monkeypatch):
    at = bulk('Cu', cubic=True)
    r, x, section, checks = moved(
        at, tmp_path, monkeypatch, temperature=400, picoseconds=1.5, supercell=[2, 2, 2]
    )
    m = r['md']
    assert m['calls'] < 0.06 * m['done'] and len(m['confirmed']) == gpaw_dynamics.CONFIRM
    assert all(c[0] in ('ok', 'info') for c in checks.values() if c[1] != 'Size of the cell'), checks
    items = {i['label']: i for i in section['items']}
    assert items['State']['value'] == 'Solid' and items['Temperature']['value'] == pytest.approx(
        400, rel=0.06
    )
    # measured B factor of copper at 293 K: 0.55 A^2, growing a little faster than the temperature
    assert 0.05 < items['Swing of Cu']['value'] < 0.13
    assert x['near'][0][2] == pytest.approx(12, abs=0.1)
    film = dynamics.film(str(tmp_path))
    assert len(film['off']) == len(film['ps']) and len(film['off'][0]) == len(film['view']['atoms'])
    T = {}
    dynamics.tables(r, lambda *v: ','.join(map(str, v)), T, {'dynamics': x})
    assert len(T) == 4 and all('\n' in t for t in T.values())
    assert workflow.dynamics.headline(r).startswith(f'{items["Temperature"]["value"]:.0f} K for 1.5 ps')
    # its vibrations from the learned forces, against the forces they were learned from
    ph = phonopy.load(tmp_path / 'phonopy.yaml', log_level=0)
    learned_ = np.array([ph.get_frequencies(q) for q in ([0.5, 0.5, 0], [0.5, 0, 0], [0.25, 0.25, 0.5])])
    F = []
    ph.generate_displacements(distance=0.01)
    for c in ph.supercells_with_displacements:
        a = Atoms(c.symbols, cell=c.cell, scaled_positions=c.scaled_positions, pbc=True, calculator=EMT())
        F.append(a.get_forces())
    ph.forces = np.array(F)
    ph.produce_force_constants()
    right = np.array([ph.get_frequencies(q) for q in ([0.5, 0.5, 0], [0.5, 0, 0], [0.25, 0.25, 0.5])])
    assert np.allclose(learned_, right, atol=0.05 * right.max())
    swing = items['Swing of Cu with zero-point motion']['value']
    assert swing == pytest.approx(items['Swing of Cu']['value'], rel=0.35)
    p = advisor.advise(at, 'dynamics')['params']
    job = {
        'name': 'hot copper',
        'goal': 'dynamics',
        'structure': S.to_dict(at),
        'params': p,
        'engine': 'gpaw',
    }
    sections = {s['id']: s for s in result_sections.sections(job, r, str(tmp_path))['sections']}
    assert 'estimated' in sections['phonons']['title']


def test_swing_of_independent_atoms():
    """Every atom on its own spring: <u^2> = hbar / (2 m w) coth(hbar w / 2 k T)."""
    at = bulk('NaCl', 'rocksalt', a=5.6)
    ph = phonopy.Phonopy(
        PhonopyAtoms(
            symbols=at.get_chemical_symbols(), cell=at.cell[:], scaled_positions=at.get_scaled_positions()
        ),
        np.diag([2, 2, 2]),
        primitive_matrix='P',
    )
    n, k = len(ph.supercell), 5.0  # eV/A^2
    C = np.zeros((n, n, 3, 3))
    C[range(n), range(n)] = k * np.eye(3)
    ph.force_constants = C
    T = [0, 50, 300, 2000]
    out = analysis.swing(ph, T)
    for m, e in zip(ph.unitcell.masses, ('Na', 'Cl')):
        w = math.sqrt(k * 0.0041801592 / m)  # hbar w in eV
        right = [w / (2 * k) / math.tanh(w / (2 * 8.617333e-5 * max(t, 1e-3))) for t in T]
        assert out[e] == pytest.approx(right, rel=1e-4)
    assert out['Na'][-1] == pytest.approx(
        8.617333e-5 * 2000 / k, rel=5e-3
    )  # hot: k T / spring constant, and 0.3 % from quantum motion


def test_the_bath_keeps_the_temperature_of_a_small_cell(tmp_path, monkeypatch):
    """The crystal as a whole stands still, so 4 atoms have 9 motions, not 12. A bath that counts 12 heats them to 400 K instead of 300 K."""
    at = bulk('Cu', cubic=True)
    at.numbers[1] = (
        79  # two masses: holding the crystal must not disturb the motion of the atoms against each other
    )
    options = {'learn': False, 'supercell': [1, 1, 1], 'settle': 0.5}
    r, *_ = moved(at, tmp_path, monkeypatch, temperature=300, picoseconds=24, **options)
    s = np.array(r['md']['series'])
    assert s[s[:, 0] > 0.5, 1].mean() == pytest.approx(300, rel=0.08)
    r, *_ = moved(at, tmp_path, monkeypatch, temperature=300, picoseconds=2, ensemble='alone', **options)
    total, inner = np.array(r['md']['series'])[:, [3, 2]].T
    assert np.ptp(total) < 0.02 * np.ptp(inner)


def test_energy_without_a_bath(tmp_path, monkeypatch):
    at = bulk('Al', cubic=True)
    r, x, _, checks = moved(
        at, tmp_path, monkeypatch, ensemble='alone', learn=False, picoseconds=0.6, supercell=[2, 2, 2]
    )
    assert r['md']['calls'] == r['md']['done'] + 1
    assert checks['Energy is conserved'][0] == 'ok'
    total = np.array(x['series']['total'])
    assert np.ptp(total) < 0.05 * np.ptp(x['series']['E'])


def test_what_is_run():
    si, water = S.to_dict(bulk('Si')), S.to_dict(molecule('H2O', vacuum=6, pbc=True))
    layer = Atoms('C2', cell=[[2.46, 0, 0], [-1.23, 2.1304, 0], [0, 0, 15]], pbc=True)
    layer.set_scaled_positions([[1 / 3, 2 / 3, 0.5], [2 / 3, 1 / 3, 0.5]])
    assert gpaw_dynamics.repeat(si, {}) == [3, 3, 3] and gpaw_dynamics.step(si, {}) == 2
    assert gpaw_dynamics.repeat(water, {}) == [1, 1, 1] and gpaw_dynamics.step(water, {}) == 0.5
    n = gpaw_dynamics.repeat(S.to_dict(layer), {})
    assert n[2] == 1 and n[0] == n[1] == 5  # rows of atoms are 2.13 A apart
    big = gpaw_dynamics.repeat(S.to_dict(bulk('NaCl', 'rocksalt', a=5.6, cubic=True)), {})
    assert 8 * np.prod(big) <= gpaw_dynamics.MOST


def test_the_job(tmp_path):
    request = {
        'name': 'hot silicon',
        'goal': 'dynamics',
        'structure': S.to_dict(bulk('Si')),
        'params': {
            'functional': 'PBE',
            'engine': 'gpaw',
            'ecut': 400,
            'kpts': [6, 6, 6],
            'smearing': 0.01,
            'conv': 1e-6,
            'fmax': 0.05,
            'options': {'temperature': 600},
        },
    }
    job, *_ = workflow.prepare(request)
    files = gpaw.build(job)['files']
    compile(files['calc.py'], 'calc.py', 'exec')
    assert 'KPTS = (2, 2, 2)' in files['calc.py'] and 'TEMPERATURE = 600' in files['calc.py']
    with open(learned.__file__) as f:
        assert files['learned_forces.py'] == f.read()
    assert (
        result_sections.sections(job, {'md': {'series': []}}, str(tmp_path))['sections'] is not None
    )  # still warming up


def test_supercells_reach_far_enough_and_keep_the_symmetry():
    def suggested(at, goal='phonons', quality='standard'):
        o = advisor.advise(at, goal, quality)['params']['options']
        return o['supercell' if goal == 'phonons' else 'qgrid']

    assert [suggested(bulk('Si'), quality=q) for q in ('quick', 'standard', 'tight')] == [
        [n] * 3 for n in (2, 3, 4)
    ]
    assert suggested(bulk('Al')) == [4, 4, 4] and suggested(bulk('Si'), 'dfpt', 'tight') == [4, 4, 4]
    assert suggested(molecule('H2O', vacuum=6, pbc=True)) == [1, 1, 1]
    layer = bulk('Mg').copy()
    layer.set_cell(layer.cell * [[1], [1], [4]])
    n = suggested(layer)
    assert n[2] == 1 and n[0] == n[1] > 2
    # nine atoms: all that fits, equal along the two equal axes
    quartz = Atoms(
        'Si3O6',
        cell=[4.91, 4.91, 5.4, 90, 90, 120],
        pbc=True,
        scaled_positions=np.random.default_rng(1).random((9, 3)),
    )
    n = S.repeats(quartz.cell[:], 9, [], 13.0, 130)
    assert n[0] == n[1] and 60 < 9 * np.prod(n) <= 130
