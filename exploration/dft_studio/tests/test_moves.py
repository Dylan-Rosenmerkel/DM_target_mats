"""The built-in engine as a calculator of ASE (planewave/atoms.py), and the job scripts in which it moves atoms (engines/builtin_moves.py). Small
cells of the silicon test file at a low cutoff: every script runs from its first to its last line."""

import os
import re
import shutil
import subprocess
import sys

import numpy as np
import pseudo_files
import pytest
from ase import Atoms
from ase.build import bulk
from ase.calculators.calculator import Calculator
from ase.calculators.mixing import SumCalculator
from ase.constraints import FixAtoms
from pseudo_files import SOURCE

from studio import adsorption, builders, config
from studio import structures as S
from studio.engines import builtin
from studio.engines import gpaw_pieces as pieces
from studio.engines.downhill import Downhill
from studio.engines.learned_search import even
from studio.planewave.atoms import Engine, found, maps, shared
from studio.planewave.calculation import Calculation
from studio.planewave.crystal import HARTREE
from studio.planewave.scf import Momentum, lowest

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
    # Twins learn from each other
    assert third.get_potential_energy() > E[0] and len(calc.program.run.past) >= 4
    # And keep their own numbers
    assert first.get_potential_energy() == E[2] and first.get_forces() is not known
    assert np.allclose(first.get_stress(), Engine.get_stress(calc, first))
    other = Atoms('Si', cell=bulk('Si', a=A).cell * 0.8, pbc=True)
    alone = other.copy()
    other.calc, alone.calc = calc, Engine(kpts=(2, 2, 2), **{**LOW, 'cutoff': 220})
    assert other.get_potential_energy() == pytest.approx(alone.get_potential_energy(), abs=1e-5)
    assert calc.metal and calc.get_number_of_electrons() == 4 and third.calc.get_number_of_electrons() == 8


def goals(capsys):
    """How far each cycle of the engine was to converge, eV."""
    return [float(x) for x in re.findall(r'goal (\S+) eV', capsys.readouterr().out)]


@pytest.mark.parametrize('steps, rest', [(20, True), (1, False)])
def test_less_exact_on_the_way_to_rest(capsys, steps, rest):
    """Where the atoms only pass, the engine takes less time. Where they stop, at rest or because the steps are used up, everything is exact."""
    at = moved(0.1, 0.03, -0.05)
    at.calc = Engine(kpts=(2, 2, 2), **LOW)
    assert bool(Downhill(at, logfile=None).run(fmax=0.02, steps=steps)) == rest
    E, F = at.get_potential_energy(), at.get_forces()
    asked = goals(capsys)
    assert asked[-1] == LOW['accuracy'] and min(asked[:-1]) > 10 * LOW['accuracy']
    again = at.copy()
    again.calc = Engine(kpts=(2, 2, 2), **LOW)
    assert pytest.approx(again.get_potential_energy(), abs=1e-6) == E
    assert np.allclose(F, again.get_forces(), atol=1e-4) and (np.abs(F).max() < 0.02) == rest


def test_held_atoms_are_no_reason_to_go_on(capsys):
    at = moved(0.1, 0.03, -0.05)
    at.set_constraint(FixAtoms([0, 1]))
    at.calc = Engine(kpts=(2, 2, 2), **LOW)
    assert Downhill(at, logfile=None).run(fmax=0.02)
    loose, exact = goals(capsys)
    assert loose > exact == LOW['accuracy'] and np.abs(at.get_forces(apply_constraint=False)).max() > 0.5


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


@pytest.mark.parametrize('functional', ['PBE', 'HYB_GGA_XC_HSE06'])
def test_lowest_empty_states(functional):
    """A crystal with a gap is computed with its filled states alone. The empty ones come when somebody asks, whatever the program did since, and they
    are those of the band structure."""
    given = {**LOW, 'functional': functional, 'cutoff': 240}
    at, other = bulk('Si', a=A), moved(0.1, 0, 0)
    at.calc = calc = Engine(kpts=(2, 2, 2), **given)
    at.get_potential_energy()
    assert not calc.metal and len(calc.get_eigenvalues(0)) == 4 and calc.holds == 2
    other.calc = calc.twin()
    other.get_potential_energy()
    calc.find_empty(3)
    calc.find_empty(3)  # finds them there
    k = calc.get_ibz_k_points()
    for i in range(len(k)):
        f = calc.get_occupation_numbers(i, raw=True)
        assert len(f) >= 7 and np.allclose(f[:4], 1) and np.allclose(f[4:], 0)
    own = Calculation(at.cell[:], [('Si', *x) for x in at.get_scaled_positions()], kpts=(2, 2, 2), **given)
    own.bands(k, dos=False, masses=False)
    energies = np.array([calc.get_eigenvalues(i)[:7] for i in range(len(k))])
    assert np.allclose(energies, np.array(own.results['path'])[:, :7], atol=2e-3)


def uneven(height, up=0.0, d=0.0):
    """Three layers of silicon at unequal distances: one side holds more charge than the other."""
    z = np.array([-1.2, 0, 1.9 + d]) + height / 2 + up
    x = [[1 / 3, 2 / 3], [0, 0], [0, 0]]
    at = Atoms('Si3', cell=[3.84, 3.84, height, 90, 90, 120], pbc=True)
    at.set_scaled_positions([[*a, b / height] for a, b in zip(x, z)])
    return at


def test_dipole_layer():
    """It makes the potential flat on both sides of a slab, so that nothing depends on the empty space, and the forces are the slopes of the energy."""
    given = {**LOW, 'cutoff': 220, 'smearing': 0.2, 'accuracy': 1e-9, 'kpts': (2, 2, 1)}

    def solve(at, layer=0.0, **more):
        """Energy, forces, slopes of the potential on both sides (eV over 1.6 Angstrom), step from one side to the other."""
        at.calc = Engine(layer=layer, **given, **more)
        E, F = at.get_potential_energy(), at.get_forces()
        v, top = at.calc.get_electrostatic_potential().mean(axis=(0, 1)), at.cell[2, 2]
        v = np.interp([1.6, 3.2, top - 3.2, top - 1.6], np.arange(len(v)) * top / len(v), v)
        return E, F, [v[1] - v[0], v[3] - v[2]], (v[2] + v[3] - v[0] - v[1]) / 2

    E, F, slopes, step = solve(uneven(17.0))
    assert np.abs(slopes).max() < 0.01 and step > 0.9
    plain = solve(uneven(17.0), layer=None)
    assert max(plain[2]) < -0.1 and abs(plain[0] - E) > 2e-3
    wide = solve(uneven(22.0))
    assert wide[0] == pytest.approx(E, abs=2e-3) and wide[3] == pytest.approx(step, abs=0.01)
    energies = [solve(uneven(17.0, d=d))[0] for d in (-0.01, 0.01)]
    assert (energies[0] - energies[1]) / 0.02 == pytest.approx(F[2, 2], abs=5e-3)
    assert abs(F[:, 2].sum()) < 5e-3
    with pytest.raises(ValueError, match='upright'):
        solve(moved(0, 0, 0))
    with pytest.raises(ValueError, match='without a charge'):
        solve(uneven(17.0), charge=1)


BILAYER = [[1 / 3, 2 / 3, -1.2], [2 / 3, 1 / 3, 1.2]]
SANDWICH = [
    [1 / 3, 2 / 3, -2.0],
    [0, 0, 0],
    [1 / 3, 2 / 3, 2.0],
]  # the sides are images in a mirror, and there is no inversion centre


@pytest.mark.parametrize('atoms, centre', [(BILAYER, True), (SANDWICH, False)])
def test_a_slab_with_equal_sides_has_no_dipole(tmp_path, monkeypatch, atoms, centre):
    """Not even the little that comes from the tails of the electrons at the layer. With it searches for states got stuck: the potential was no longer
    exactly symmetric, and with an inversion centre two states are computed at a time, as the real and the imaginary part of one."""
    monkeypatch.chdir(tmp_path)
    height = 9.0  # so little empty space that the tails meet
    cell = [[3.84, 0, 0], [-1.92, 1.92 * 3**0.5, 0], [0, 0, height]]
    places = [('Si', x, y, (z + 3.1) / height) for x, y, z in atoms]
    given = {**LOW, 'smearing': 0.2, 'kpts': (2, 2, 1), 'layer': 3.1 / height + 0.501}
    c, r = Calculation(cell, places, **given).ground_state(with_forces=False)
    assert c.inversion == centre and r['parts']['layer'] == 0
    assert (np.abs(r['V'].imag).max() < 1e-12) == centre


def test_symmetry_that_pictures_share():
    """An atom that walks along an axis of the crystal keeps the turns around it, in every picture the same ones."""
    cube = bulk('Si', a=A, cubic=True)
    pictures = [cube.copy() for _ in range(3)]
    for n, at in enumerate(pictures):
        at.positions[0] += [0, 0, 0.2 * n]
    s = shared(pictures)
    # The turns by 180 degrees and the mirrors
    assert len(found(cube).rotations) == 192 and len(s.rotations) == 4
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


def test_motion_of_a_magnet(folder):
    """Two silicon atoms alone in a box, whose outermost electrons have parallel spins. Their number stays, and the energy with it."""
    at = Atoms('Si2', cell=[5.5, 5, 6.5], positions=[[1, 1, 1], [1, 1, 3.35]], pbc=True)
    o = {
        'supercell': [1, 1, 1],
        'picoseconds': 0.03,
        'settle': 0,
        'learn': False,
        'step': 2,
        'ensemble': 'alone',
    }
    r = run(job('dynamics', at, o, kpts=[1, 1, 1], spin=True, unpaired=2), folder)
    at.set_initial_magnetic_moments([1, 1])
    at.calc = Engine(kpts=(1, 1, 1), symmetry=False, unpaired=True, **LOW)
    _, _, of_place, total = np.array(r['md']['series']).T
    assert r['finished'] and at.get_potential_energy() == pytest.approx(r['energy_eV'], abs=1e-4)
    assert at.get_magnetic_moment() == pytest.approx(2, abs=1e-6)
    # another number of unpaired electrons on the way would show
    assert np.ptp(of_place) > 0.03 > 10 * np.ptp(total)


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


@pytest.mark.parametrize('even', [True, False])
def test_slab(folder, even):
    """A surface with its crystal to compare with, and on the way the places of the atoms."""
    crystal = Atoms('Si2', cell=[3.84, 3.84, 9.4, 90, 90, 120], pbc=True)
    crystal.set_scaled_positions([[1 / 3, 2 / 3, 0.1], [2 / 3, 1 / 3, 0.35]])
    at = uneven(15.0)
    if even:
        at = at[[1, 2]]
        at.positions[:, 2] = 7.5 - 1.1, 7.5 + 1.1
    extra = {
        'bulk_reference': S.to_dict(crystal),
        'kpts_bulk': [2, 2, 1],
        'period': 9.4,
        'info': {'even': even},
    }
    j = job('slab', at, {'relax': 'atoms' if even else None}, extra, kpts=[2, 2, 1], smearing=0.2, fmax=0.3)
    text = builtin.build(j)['files']['calc.py']
    assert ('layer=0.0' in text) != even and 'txt=' not in text
    r = run(j, folder)
    assert r['finished'] and r['bulk']['vbm_rel'] and len(r['profile']['z']) == len(r['profile']['v'])
    assert r['profile']['even'] == even


def test_faces(folder):
    """A surface costs energy against the same number of atoms inside the crystal."""
    o = {'most': 1, 'thickness': 4, 'vacuum': 6, 'relax': False}
    r = run(job('facets', bulk('Si', a=A), o, kpts=[2, 2, 2]), folder)
    (x,) = r['faces']
    assert r['finished'] and 'failed' not in x and x['energy'] > len(x['symbols']) / 2 * x['bulk_energy']


def test_adsorption(folder):
    """A silicon atom, which has two unpaired electrons, on a layer of silicon."""
    sheet = Atoms(
        'Si2',
        cell=[3.8, 3.8, 14, 90, 90, 120],
        scaled_positions=[[1 / 3, 2 / 3, 0.5], [2 / 3, 1 / 3, 0.53]],
        pbc=True,
    )
    s, extra, _ = adsorption.landing(sheet, {'guest': 'atom:Si', 'apart': 3, 'chosen': ['On top of Si']})
    j = job('adsorb', s, {'relax': False}, extra, kpts=[2, 2, 1], smearing=0.1, spin=True)
    x = run(j, folder)['adsorb']
    assert x['places'][0]['energy'] - x['clean']['energy'] - x['free']['energy'] < -0.5
    assert 'moment' in x['places'][0]


@pytest.mark.parametrize('params', [{}, {'soc': True}, {'spin': True}])
def test_microscope(folder, params, monkeypatch):
    if params.get('soc'):
        pseudo_files.write(folder / 'Si_coupled.upf', coupling=-0.02)
        monkeypatch.setattr(config, 'pseudo_dirs', lambda: [str(folder)])
    at = builders.surface(bulk('Si', a=A), (1, 1, 1), thickness=3, vacuum=9)[0]
    o = {'relax': False, 'voltages': '1.5', 'dense': 1}
    j = job('stm', at, o, kpts=[2, 2, 1], **params)
    j['structure']['moments'] = [1.0 if params.get('spin') else 0.0] * len(at)
    r = run(j, folder)
    assert r['finished'] and r['stm']['states'] > 0
    with np.load(folder / 'stm.npz') as x:
        current, heights = x['current'], x['heights']
    assert current.min() > 0 and (np.diff(heights) > 0).all()
    # a tip farther away takes less: by about a factor of ten for each angstrom
    falls = np.log10(current.mean(axis=(-1, -2)))[..., [0, -1]] @ [1, -1] / (heights[-1] - heights[0])
    assert (falls > 0.5).all() and (falls < 1.5).all()


def test_states_elsewhere():
    """Those that the tip of a microscope sees, on a grid of their own, against exact solutions; and the density that they add up to."""
    at = builders.surface(bulk('Si', a=A), (1, 1, 1), thickness=3, vacuum=5)[0]
    at.calc = Engine(kpts=(2, 2, 1), **{**LOW, 'cutoff': 240})
    at.get_potential_energy()
    states, (c, r) = at.calc.states((4, 4, 1), 3), at.calc.program.last
    for i, k in enumerate(states.k):
        p = Momentum(c, k)
        p.set(r['V'], r['W'], shells=r['U'])
        exact = lowest(p, states.e.shape[2])[0][:-1] * HARTREE
        assert np.allclose(states.e[i, 0, :-1], exact, atol=3e-3)
        m, x = states.waves(i, 0)
        assert np.allclose((abs(x) ** 2).sum(axis=(1, 2)), 1) and m.shape == (x.shape[2], 3)
    assert states.weight.sum() == pytest.approx(2)
    # the filled states on the grid of the ground state itself are its density
    states = at.calc.states((2, 2, 1), 1)
    z, seen = np.arange(40) / 40, 0
    for i, w in enumerate(states.weight):
        m, x = states.waves(i, 0)
        for one in x[:-1, 0]:  # averages over the plane: waves that are equal in the plane meet
            for g in np.unique(m[:, :2], axis=0):
                own = (m[:, :2] == g).all(axis=1)
                seen = seen + w * abs(one[own] @ np.exp(2j * np.pi * np.outer(m[own, 2], z))) ** 2
    n = at.calc.get_pseudo_density().mean(axis=(0, 1))
    there = np.interp(z, np.arange(len(n)) / len(n), n, period=1)
    assert np.allclose(seen / at.cell.volume, there, atol=0.02 * n.max())


def test_interface(folder):
    """Two pieces of silicon that differ by a little strain: the potential steps by next to nothing from one to the other."""
    one, two = bulk('Si', a=A, cubic=True), bulk('Si', a=A, cubic=True)
    at = one * (1, 1, 2)
    info = {'nA': 8, 'nameA': 'A', 'nameB': 'B', 'zA': [0, A], 'zB': [A, 2 * A], 'periodA': A, 'periodB': A}
    extra = {
        'refA': S.to_dict(one),
        'refB': S.to_dict(two),
        'info': info,
        'nameA': 'A',
        'nameB': 'B',
        'kA': [2, 2, 2],
        'kB': [2, 2, 2],
    }
    r = run(job('interface', at, {}, extra, kpts=[2, 2, 1]), folder)
    assert r['finished'] and r['bulk_a']['vbm_rel'] == pytest.approx(r['bulk_b']['vbm_rel'], abs=1e-3)


@pytest.mark.parametrize('spin', [False, True])
def test_defect(folder, spin):
    """A vacancy with and without an extra electron, and the crystal of the atom that went."""
    at, extra, k = builders.defect(
        bulk('Si', a=A, cubic=True), 'vacancy', {'index': 0, 'n': [1, 1, 1], 'charges': [0, -1]}
    )
    r = run(job('defect', at, {}, extra, kpts=[2, 2, 2], smearing=0.1, spin=spin), folder)
    assert r['finished'] and set(r['charges']) == {'0', '-1'} and len(r['host']) > 4


class Remembers(Calculator):
    """A program with two solutions. It goes from one arrangement to the next with the moments of the last answer, unless it is told to start anew."""

    implemented_properties = ('energy', 'forces', 'magmoms')

    def __init__(self, magnet, plain=0.0):
        super().__init__()
        self.energies, self.moment, self.started = {True: magnet, False: plain}, 0.0, []

    def create_new_calculation(self, atoms):
        self.moment = 1.0 if atoms.get_initial_magnetic_moments().max() > 0.5 else 0.0
        self.started.append(self.moment)
        self.reset()

    def calculate(self, atoms=None, properties=('energy',), system_changes=()):
        super().calculate(atoms, properties, system_changes)
        n = len(self.atoms)
        found = {'energy': self.energies[self.moment > 0.5], 'forces': np.zeros((n, 3))}
        self.results = {**found, 'magmoms': np.full(n, self.moment)}


class Constant(Calculator):
    """What a van der Waals term adds: no word about moments."""

    implemented_properties = ('energy', 'forces')

    def calculate(self, atoms=None, properties=('energy',), system_changes=()):
        super().calculate(atoms, properties, system_changes)
        self.results = {'energy': 5.0, 'forces': np.zeros((len(self.atoms), 3))}


@pytest.mark.parametrize('around', [False, True])
def test_moments_that_vanished_get_a_second_chance(around):
    """The part of every script that relaxes something, with a program whose answers are known."""
    there = {'np': np}
    exec(pieces.REVIVED, there)

    def attempt(magnet, start=1.0, moment=0.0):
        at, program = Atoms('H2', [(0, 0, 0), (0, 0, 1)]), Remembers(magnet)
        at.set_initial_magnetic_moments([start, start])
        program.moment = moment
        at.calc = SumCalculator([Constant(), program]) if around else program
        at.get_potential_energy()
        better = there['revived'](at)
        return better, program.started, round(at.get_potential_energy() - 5.0 * around, 9)

    assert attempt(-0.1) == (True, [1.0], -0.1)
    # with moments the energy would be higher: back to the state without
    assert attempt(0.2) == (False, [1.0, 0.0], 0.0)
    # nothing is done where moments are, or where nobody asked for any
    assert attempt(-0.1, moment=1.0) == (False, [], -0.1)
    assert attempt(-0.1, start=0.0) == (False, [], 0.0)
