"""The built-in engine as a calculator of ASE (planewave/atoms.py), and the job scripts in which it moves atoms (engines/builtin_moves.py). Small
cells of the silicon test file at a low cutoff: every script runs from its first to its last line."""

import os
import shutil
import subprocess
import sys

import numpy as np
import pytest
from ase import Atoms
from ase.build import bulk
from pseudo_files import SOURCE

from studio import structures as S
from studio.engines import builtin
from studio.engines.learned_search import even
from studio.planewave.atoms import Engine, found, maps, shared
from studio.planewave.calculation import Calculation

A = 5.43
LOW = {'pseudos': {'Si': SOURCE}, 'functional': 'PBE', 'cutoff': 120, 'smearing': 0.02, 'accuracy': 1e-7}


@pytest.fixture(autouse=True)
def folder(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    return tmp_path


def moved(*by):
    at = bulk('Si', a=A)
    at.positions[1] += by
    return at


def test_energy_forces_and_stress():
    """The same numbers as from the program itself, and forces and stress that are the slopes of the energy."""
    given = {**LOW, 'cutoff': 220, 'accuracy': 1e-9}
    at = moved(0.1, 0.03, -0.05)
    at.calc = Engine(kpts=(2, 2, 2), **given)
    F, E = at.get_forces(), at.get_potential_energy()
    atoms = [('Si', *x) for x in at.get_scaled_positions(wrap=False)]
    own = Calculation(at.cell[:], atoms, kpts=(2, 2, 2), **given)
    c, r = own.ground_state()
    assert own.results['energy_eV'] == pytest.approx(E, abs=1e-6)
    assert np.allclose(own.results['forces'], F, atol=1e-5)
    way, d = np.array([0.6, -0.8, 0.0]), 0.005
    energies = []
    for sign in (1, -1):
        at.positions[1] += sign * d * way
        energies.append(at.get_potential_energy())
        at.positions[1] -= sign * d * way
    assert (energies[1] - energies[0]) / (2 * d) == pytest.approx(F[1] @ way, abs=1e-3)
    assert np.allclose(at.get_stress(voigt=False), own.stress(c, r)[0], atol=2e-6)


def test_one_calculator_for_many_arrangements():
    """It answers for the arrangement that asks, starts from the ones before, and forgets nothing about a crystal it has left."""
    calc = Engine(kpts=(2, 2, 2), symmetry=False, **{**LOW, 'cutoff': 220})
    first, second = moved(0.05, 0, 0), moved(0, 0.12, 0.03)
    first.calc = second.calc = calc
    E = [first.get_potential_energy(), second.get_potential_energy(), first.get_potential_energy()]
    assert E[0] == pytest.approx(E[2], abs=1e-6) and E[1] > E[0] + 0.01
    assert len(calc.program.run.past) >= 3
    twin, known = calc.twin(), first.get_forces()
    third = first.copy()
    third.calc = twin
    third.positions[1] += [0, 0.04, 0]
    assert (
        third.get_potential_energy() > E[0] and len(calc.program.run.past) >= 4
    )  # twins learn from each other
    assert (
        first.get_potential_energy() == E[2] and first.get_forces() is not known
    )  # and keep their own numbers
    assert np.allclose(first.get_stress(), Engine.get_stress(calc, first))
    other = Atoms('Si', cell=bulk('Si', a=A).cell * 0.8, pbc=True)
    alone = other.copy()
    other.calc, alone.calc = calc, Engine(kpts=(2, 2, 2), **{**LOW, 'cutoff': 220})
    assert other.get_potential_energy() == pytest.approx(alone.get_potential_energy(), abs=1e-5)
    assert calc.metal and calc.get_number_of_electrons() == 4 and third.calc.get_number_of_electrons() == 8


@pytest.mark.parametrize('shift', [(0, 0, 0), (1, 1, 1)])
def test_the_whole_grid(shift):
    """Every momentum of the grid has a partner among those that were computed, with the same energies."""
    at = moved(0.1, 0.1, 0.1)
    calc = at.calc = Engine(kpts=(2, 2, 2), shift=shift, **LOW)
    at.get_potential_energy()
    grid, partner, some = calc.get_bz_k_points(), calc.get_bz_to_ibz_map(), calc.get_ibz_k_points()
    assert len(grid) == 8 > len(some) and np.bincount(partner) / 8 == pytest.approx(
        calc.get_k_point_weights()
    )
    assert np.allclose(np.sort(np.abs(grid), axis=0)[0], np.array(shift) / 4)
    at.calc = each = Engine(kpts=(2, 2, 2), shift=shift, symmetry=False, **LOW)
    at.get_potential_energy()
    for k, e in zip(each.get_ibz_k_points(), map(each.get_eigenvalues, range(8))):
        i = partner[np.abs(grid - k - np.rint(grid - k)).max(axis=1).argmin()]
        assert calc.get_eigenvalues(i)[:4] == pytest.approx(e[:4], abs=2e-3)
    held = sum(calc.get_occupation_numbers(i).sum() for i in range(len(some)))
    assert held == pytest.approx(8)


def test_charge():
    """The energy of a cell falls with every electron that is taken away by the level it came from (Janak's theorem)."""
    at, E, level = bulk('Al', a=4.05, cubic=True), [], []
    at.symbols[:] = 'Si'  # a metal at this distance
    for charge in (-0.1, 0, 0.1):
        at.calc = Engine(kpts=(2, 2, 2), charge=charge, **{**LOW, 'accuracy': 1e-9})
        E.append(at.get_potential_energy())
        level.append(at.calc.get_fermi_level())
        assert at.calc.metal and at.calc.get_number_of_electrons() == pytest.approx(16 - charge)
    assert (E[0] - E[2]) / 0.2 == pytest.approx(level[1], abs=2e-3)


def test_symmetry_that_pictures_share():
    """An atom that walks along an axis of the crystal keeps the turns around it, in every picture the same ones."""
    cube = bulk('Si', a=A, cubic=True)
    pictures = [cube.copy() for _ in range(3)]
    for n, at in enumerate(pictures):
        at.positions[0] += [0, 0, 0.2 * n]
    s = shared(pictures)
    assert (
        len(found(cube).rotations) == 192 and len(s.rotations) == 4
    )  # the turns by 180 degrees and the mirrors
    assert all(np.allclose(R @ [0, 0, 1], [0, 0, 1]) for R in s.rotations)
    m = maps(pictures[2], s)
    assert all(sorted(x) == list(range(8)) and x[0] == 0 for x in m)
    F = np.random.default_rng(1).normal(size=(8, 3))
    level = even(cube.cell[:], [R.T for R in s.rotations], m)
    assert np.allclose(level(F)[0, :2], 0) and np.allclose(level(level(F)), level(F))
    pictures[2].positions[3] += [0.01, 0.02, 0]
    assert len(shared(pictures).rotations) == 1
    screw = [s for s, t in zip(m, s.shifts) if np.abs(t).max() > 0.1]
    at = pictures[1]
    at.calc = Engine(kpts=(2, 2, 2), symmetry=s, **LOW)
    own = at.get_forces()
    assert np.allclose(level(own), own, atol=1e-6), screw


def job(goal, at, options, extra=None, **params):
    p = {'functional': 'PBE', 'engine': 'builtin', 'ecut': 120, 'kpts': [2, 2, 2], 'smearing': 0.02}
    p.update({'conv': 1e-6, 'fmax': 0.05, 'options': options, 'quality': 'quick', **params})
    return {
        'name': 'test',
        'goal': goal,
        'engine': 'builtin',
        'params': p,
        'structure': S.to_dict(at),
        'extra': extra or {},
    }


def run(j, folder):
    """Writes the files of a job, runs calc.py with two processors and returns what the results page gets."""
    b = builtin.build(j)
    for name, text in b['files'].items():
        (folder / name).write_text(text, encoding='utf-8')
    (folder / 'pseudo').mkdir()
    for path in b['meta']['pseudos'].values():
        shutil.copy(path, folder / 'pseudo')
    here = os.path.dirname(os.path.dirname(builtin.__file__))
    shutil.copytree(
        os.path.join(here, 'planewave'), folder / 'planewave', ignore=shutil.ignore_patterns('__pycache__')
    )
    done = subprocess.run(
        [sys.executable, 'calc.py', '2'], cwd=folder, capture_output=True, text=True, timeout=600
    )
    assert done.returncode == 0, done.stdout[-2000:] + done.stderr[-3000:]
    assert not [x for x in done.stderr.splitlines() if 'Warning' in x]
    return builtin.collect(str(folder), {**j, 'meta': b['meta']})


def test_heat(folder):
    """Energies at several sizes, vibrations at three of them, the metal's states near the Fermi level."""
    r = run(job('heat', bulk('Si', a=A), {'supercell': [2, 2, 2]}), folder)
    x = r['heat']
    assert (
        r['finished'] and r['phonons_ready'] and not r['metal'] and len(x['shaken']) == len(x['files']) == 3
    )
    assert (
        min(x['sizes']) < x['best'] < max(x['sizes'])
        and all(x['rested'])
        and x['states'] == [None] * len(x['sizes'])
    )
    assert all((folder / name).exists() for name in x['files'])


def test_heat_of_a_metal_with_a_shape_of_its_own(folder):
    """The shape follows at every size; the states near the Fermi level come from the whole grid."""
    at = Atoms('Si2', cell=[3.0, 3.0, 2.9, 90, 90, 120], scaled_positions=[[0, 0, 0], [0, 0, 0.5]], pbc=True)
    at.numbers[:] = 14
    r = run(job('heat', at, {'supercell': [1, 1, 2], 'max_steps': 6}, kpts=[2, 2, 2], smearing=0.2), folder)
    x = r['heat']
    assert r['finished'] and r['metal'] and all(s['states'][len(s['e']) // 2] > 0 for s in x['states'])


@pytest.mark.parametrize('learn', [True, False])
def test_motion(folder, learn):
    """A few steps of two silicon atoms: heat turns into energy of position, DFT has the last word about the learned forces."""
    o = {'supercell': [1, 1, 1], 'picoseconds': 0.02, 'settle': 0, 'learn': learn, 'step': 2}
    r = run(job('dynamics', bulk('Si', a=A), o), folder)
    x = r['md']
    assert r['finished'] and x['done'] == 10 and x['calls'] >= (11 if not learn else 5)
    assert np.ptp([row[2] for row in x['series']]) > 1e-3
    if learn:
        assert len(x['confirmed']) == 5 and (folder / 'learned_forces.npz').exists()


def test_barrier(folder):
    """Dense silicon, a metal, in which one of four atoms is missing: another one hops into its place. Both ways of searching find the same pass."""
    at = Atoms('Si3', cell=[3.8] * 3, scaled_positions=[[0, 0, 0], [0.5, 0.5, 0], [0.5, 0, 0.5]], pbc=True)
    extra = {'kind': 'vacancy', 'element': 'Si', 'equal': True, 'moves': {'2': [-1.9, 1.9, 0]}, 'charge': 0}
    height = []
    for learn, dense in ((True, 'metals'), (False, 'never')):
        o, here = {'learn': learn, 'pictures': 3, 'dense': dense}, folder / f'learn_{learn}'
        here.mkdir()
        r = run(job('barrier', at, o, extra, kpts=[3, 3, 3], smearing=0.2, fmax=0.1), here)
        x = r['barrier']
        assert r['finished'] and r['settled'] and len(x['E']) == 5 and x['climbed'] == 2
        assert abs(x['E'][-1]) < 0.004 and len(x['vibrations']['start']) == 3
        assert ('dense' in x) == learn
        height.append(x['E'][2])
    assert height[0] == pytest.approx(height[1], abs=0.004) and height[0] > 0.2


def test_conduct(folder):
    """The crystals with pushed and with shaken atoms, and what the second program needs of them."""
    pytest.importorskip('phono3py')
    b = builtin.build(job('conduct', bulk('Si', a=A), {'supercell': [2, 2, 2]}))
    assert [s['cmd'][:2] for s in b['steps']] == [['@builtin', 'calc.py'], ['@builtin', 'heat_flow.py']]
    r = run(job('conduct', bulk('Si', a=A), {'supercell': [2, 2, 2], 'snapshots': 2}), folder)
    x = np.load(folder / 'shaken.npz')
    assert r['conduct']['snapshots'] == 2 and x['forces'].shape == (2, 16, 3)
    assert np.allclose(x['forces'].sum(axis=1), 0) and (folder / 'phonopy.yaml').exists()
