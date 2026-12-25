"""Wannier models: the choices made before wannier90 runs. What it returns is checked by the real runs."""

import glob
import json
import math
import os
import shutil
import subprocess
import sys

import numpy as np
import pytest
from ase import Atoms
from ase.build import bulk, graphene

from studio import advisor, config, runner, workflow
from studio import structures as S
from studio.engines import wannier as W
from studio.files import data, read_json, write_json


def script(text, **names):
    """The functions a job script gets from the text."""
    space = dict(np=np, os=os, glob=glob, json=json, **names)
    exec(text, space)
    return space


# ---------------------------------------------------------------- where the atoms are
def test_atoms_move_next_to_the_origin():
    at = graphene(vacuum=7.5)
    at.pbc = True
    new = W.around_origin(at)
    x = new.get_scaled_positions(wrap=False)
    assert np.abs(x[:, 2]).max() < 1e-9 and np.abs(x).max() <= 0.5 + 1e-9
    d = at.get_all_distances(mic=True)
    assert np.allclose(d, new.get_all_distances(mic=True))
    # a layer cut by the border of its cell stays whole
    at = Atoms('MoS2', cell=[3, 3, 20], positions=[[0, 0, 0], [1.5, 1.5, 1.6], [1.5, 1.5, 18.4]], pbc=True)
    z = W.around_origin(at).get_scaled_positions(wrap=False)[:, 2] * 20
    assert sorted(z) == pytest.approx([-1.6, 0, 1.6])


def test_a_layer_relaxed_by_another_run_moves_there_too(work):
    """Orbitals of a run that waits for a relaxation: the relaxed layer sits in the middle of its cell, where their places would come out wrong."""
    at = graphene(vacuum=7.5)
    at.pbc = True
    q = {'structure': S.to_dict(at), 'cores': 1, 'expert': True}
    p = {
        g: dict(advisor.advise(at, g, 'quick', 0.0)['params'], engine='gpaw', functional='PBE')
        for g in ('relax', 'edges')
    }
    first = workflow.launch(dict(q, goal='relax', params=p['relax']), start=False)
    then = workflow.launch(dict(q, goal='edges', params=p['edges'], after=first, inherit=True), start=False)
    frame = {'cell': at.cell[:].tolist(), 'pos': at.get_scaled_positions().tolist()}
    write_json(os.path.join(runner.folder(first), 'results.json'), {'relax': {'frames': [frame]}})
    workflow.inherit(then, first)
    job = read_json(os.path.join(runner.folder(then), 'job.json'))
    assert job['structure_from'] == first
    assert max(abs(a[3]) for a in job['structure']['atoms']) < 1e-9


def test_two_points_where_one_cannot_tell_plus_from_minus():
    atoms = [['C', 0.0, 0.1, 0.0], ['C', 0.3, -0.2, 0.45]]
    assert W.mesh({'atoms': atoms}, [6, 6, 1]) == [6, 6, 2]
    assert W.mesh({'atoms': atoms[:1]}, [6, 6, 1]) == [6, 6, 1]


# ---------------------------------------------------------------- how many functions
def test_shells_are_dropped_from_the_deepest():
    shells = [(-50.0, 1), (-5.0, 1), (-2.0, 3), (-51.0, 1), (-9.0, 1), (-4.0, 3)]
    assert W.choose(shells, 10) == [0, 1, 2, 3, 4, 5]
    assert W.choose(shells, 8) == [1, 2, 4, 5]
    assert W.choose(shells, 5) is None  # does not come out even
    assert W.choose(shells, 12) is None  # more functions than there are orbitals


def test_free_bands_fill_a_sphere():
    """The waves of an empty cell below 20 eV, averaged over the zone, counted one by one."""
    cell = np.diag([4.0, 5.0, 6.0])
    G = np.array(list(np.ndindex(15, 15, 15))) - 7
    k = (np.array(list(np.ndindex(4, 4, 4))) + 0.5) / 4
    q = 2 * math.pi * (G[None] + k[:, None]) / np.diag(cell)
    count = (3.80998 * (q**2).sum(axis=2) < 20).sum() / len(k)
    assert W.free_bands({'cell': cell.tolist()}) == pytest.approx(count, abs=1.5)


def job(at, goal='wannier', kpts=(6, 6, 6), **options):
    return {'goal': goal, 'structure': S.to_dict(at), 'params': {'kpts': list(kpts), 'options': options}}


def test_an_edge_needs_empty_bands_and_orbitals_on_their_atoms():
    p = W.plan(job(bulk('Si'), 'edges'), 8, {'Si': 4})
    assert p['num_wann'] == 8 and p['num_bands'] > 8 and p['start'] == 'atoms' and p['keep']
    p = W.plan(job(bulk('Si')), 8, {'Si': 4})
    assert p['num_wann'] == p['num_bands'] == 4 and p['start'] == 'bands' and not p['keep']


# ---------------------------------------------------------------- the input file
def test_the_drawing_box_holds_a_whole_orbital(tmp_path):
    write = script(W.WINDOWS)['write_win']
    window = {'isolated': False, 'froz_max': 1.0}
    path = str(tmp_path / 'wannier.win')
    cell = np.diag([2.5, 9.0, 20.0])
    write(path, cell, ['C'], [[0, 0, 0]], [2, 1, 1], W.grid_points([2, 1, 1]), 4, 8, window, True)
    with open(path) as f:
        t = dict(x.split(' = ') for x in f.read().splitlines() if ' = ' in x)
    box = [int(v) for v in t['wannier_plot_supercell'].split()]
    for n, length in zip(box, np.diag(cell)):
        assert n % 2 == 1 and (n - 1) / 2 * length >= 4.0


# ---------------------------------------------------------------- which states take part
@pytest.fixture
def kept(tmp_path, monkeypatch):
    """Files of five states and two orbitals at two k-points. The share of the orbitals: 1, 0.9, then a free wave (0.001) below an orbital (0.7), and
    one more state, which goes because it is the highest."""
    monkeypatch.chdir(tmp_path)
    rng = np.random.default_rng(1)
    E = np.array([[-5.0, 1.0, 2.0, 3.0, 9.0], [-4.0, 0.5, 3.0, 4.0, 9.0]])
    share = np.array([[1.0, 0.9, 0.001, 0.7, 0.5], [1.0, 0.9, 0.7, 0.001, 0.5]])
    turn = rng.uniform(0, math.pi / 2, (2, 5))
    A = (
        np.sqrt(share)[:, None]
        * np.stack([np.cos(turn), np.sin(turn)], axis=1)
        * np.exp(1j * rng.uniform(0, 6, (2, 2, 5)))
    )
    M = {(0, 1): rng.normal(size=(5, 5, 2)), (1, 0): rng.normal(size=(5, 5, 2))}
    waves = rng.normal(size=(2, 5, 6)) + 0j
    with open('wannier.win', 'w') as f:
        f.write('num_wann  = 2\ndis_froz_max = 2.500000\nnum_bands = 5\n')
    with open('wannier.eig', 'w') as f:
        f.writelines(f'{n + 1} {k + 1} {E[k, n]}\n' for k in range(2) for n in range(5))
    with open('wannier.amn', 'w') as f:
        f.write('x\n5 2 2\n')
        f.writelines(
            f'{n + 1} {m + 1} {k + 1} {A[k, m, n].real} {A[k, m, n].imag}\n'
            for k in range(2)
            for m in range(2)
            for n in range(5)
        )
    with open('wannier.mmn', 'w') as f:
        f.write('x\n5 2 1\n')
        for (i, j), m in M.items():
            f.write(f'{i + 1} {j + 1} 0 0 0\n')
            f.writelines(f'{m[a, b, 0]:.12f} {m[a, b, 1]:.12f}\n' for b in range(5) for a in range(5))
    for k in range(2):
        with open(f'UNK{k + 1:05d}.1', 'wb') as f:
            for x in [np.array([1, 2, 3, k + 1, 5], np.int32), *waves[k]]:
                size = np.array([x.nbytes], np.int32).tobytes()
                f.write(size + x.tobytes() + size)
    return E, A, M, waves


def test_free_waves_are_left_out(kept):
    E, A, M, waves = kept
    settle = script(W.SETTLE)['settle']
    window = {'isolated': False, 'vbm': -4.0, 'cbm': 0.5, 'froz_max': 2.5}
    w = settle(window)
    assert w['froz_max'] == pytest.approx(1.95) and w['left_out'] == 0.4  # just below the free wave at 2 eV
    with open('wannier.win') as f:
        t = dict(x.split(' = ') for x in f.read().splitlines())
    top = float(t['dis_win_max'])
    assert float(t['dis_froz_max']) == pytest.approx(1.95) and top > 4.0
    order = [[0, 1, 3, 2, 4], [0, 1, 2, 3, 4]]
    e = np.loadtxt('wannier.eig')[:, 2].reshape(2, 5)
    assert (np.diff(e[:, :3]) > 0).all() and (e[:, 3:] > top).all()
    a = np.loadtxt('wannier.amn', skiprows=2)
    assert (a[:, :3] == [[n, m, k] for k in (1, 2) for m in (1, 2) for n in (1, 2, 3, 4, 5)]).all()
    a = (a[:, 3] + 1j * a[:, 4]).reshape(2, 2, 5)
    with open('wannier.mmn') as f:
        lines = f.read().splitlines()[2:]
    for k, o in enumerate(order):
        assert np.allclose(e[k, :3], E[k][o][:3])
        assert np.allclose(a[k], A[k][:, o])
        head, block = lines[26 * k], np.array([x.split() for x in lines[26 * k + 1 : 26 * k + 26]], float)
        assert head == f'{k + 1} {2 - k} 0 0 0'
        assert np.allclose(block.reshape(5, 5, 2).transpose(1, 0, 2), M[k, 1 - k][o][:, order[1 - k]])
        data = np.fromfile(f'UNK{k + 1:05d}.1', np.uint8)[28:].tobytes()
        new = np.array([np.frombuffer(data, complex, 6, 104 * n + 4) for n in range(5)])
        assert np.allclose(new, waves[k][o])


def test_an_end_chosen_by_hand_stays(kept):
    settle = script(W.SETTLE)['settle']
    window = {'isolated': False, 'vbm': -4.0, 'cbm': 0.5, 'froz_max': 2.5}
    w = settle(window, fixed=True)
    assert (
        w['froz_max'] == 2.5 and w['left_out'] == 0.3
    )  # only the wave above it can go, and the highest states
    assert settle({'isolated': True, 'vbm': 0.0}) == {'isolated': True, 'vbm': 0.0}


# ---------------------------------------------------------------- how many functions
def test_every_filled_shell_gets_its_orbitals():
    """At least one function per pair of electrons in the dataset, for every element, or filled bands would be missing in the model."""
    valence = data('valence')
    for e, n in valence.items():
        chem, orbitals = W.chemical(e)
        assert 0 <= chem <= 2 * orbitals, e
        assert (n - chem) % 2 == 0, e
        assert 2 * W.orbitals([e], valence) >= n, e
    assert W.orbitals(['Lu'], valence) == 17  # 5s, 5p and the filled 4f; then 5d and 6s


@pytest.mark.parametrize('spinors', [False, True])
def test_an_odd_number_of_electrons_is_refused(spinors):
    """With spin-orbit coupling a band holds one electron, but at k = 0 the bands still come in pairs: a metal in both cases."""
    at = bulk('Al')
    job = {'goal': 'wannier', 'structure': S.to_dict(at), 'params': {'kpts': [4, 4, 4], 'options': {}}}
    with pytest.raises(ValueError, match='odd number'):
        W.plan(job, 3, {'Al': 3}, spinors)
    p = dict(advisor.advise(at, 'wannier')['params'], engine='qe', soc=spinors)
    assert any('odd number' in x['text'] for x in advisor.validate(at, p, 'wannier') if x['level'] == 'error')


def test_the_stored_model_follows_the_hamiltonian_not_its_date(tmp_path):
    here = os.path.join(config.EXAMPLES, 'example-Si-wannier')
    folder = tmp_path / 'run'
    shutil.copytree(here, folder)
    job = read_json(folder / 'job.json')
    first = W.collect(str(folder), job['structure'])
    os.utime(folder / 'wannier_hr.dat')  # as after a checkout
    before = os.path.getmtime(folder / 'wannier.json')
    assert (
        W.collect(str(folder), job['structure']) == first
        and os.path.getmtime(folder / 'wannier.json') == before
    )
    text = (folder / 'wannier_hr.dat').read_text().splitlines()
    (folder / 'wannier_hr.dat').write_text(
        '\n'.join([*text[:-1], text[-1].replace(text[-1].split()[-2], '0.123456')])
    )
    os.utime(folder / 'wannier_hr.dat', (1, 1))
    assert W.collect(str(folder), job['structure'])['made'] != first['made']


# ---------------------------------------------------------------- the symmetry of the orbitals
def states(folder, E, share):
    """The files that settle() reads: energies E [k, state], and how much of every state the only orbital of each kind holds."""
    nk, nb = E.shape
    nw = share.shape[2]
    (folder / 'wannier.eig').write_text(
        ''.join(f'{n + 1} {k + 1} {E[k, n]:.12f}\n' for k in range(nk) for n in range(nb))
    )
    (folder / 'wannier.amn').write_text(
        f'title\n{nb} {nk} {nw}\n'
        + ''.join(
            f'{n + 1} {m + 1} {k + 1} {share[k, n, m] ** 0.5:.12f} 0.0\n'
            for k in range(nk)
            for m in range(nw)
            for n in range(nb)
        )
    )
    (folder / 'wannier.mmn').write_text(
        f'title\n{nb} {nk} 1\n'
        + ''.join(
            f'{k + 1} {k + 1} 0 0 1\n' + ''.join(f'{m == n:d}.0 0.0\n' for n in range(nb) for m in range(nb))
            for k in range(nk)
        )
    )
    (folder / 'wannier.win').write_text('dis_num_iter = 500\ndis_froz_max = 2.0\n')


def test_states_of_one_energy_stay_together(tmp_path, monkeypatch):
    """Of two states with one energy, any mixture is as good: what one of them holds of an orbital says nothing. Taking one and not the other, or
    ending the list in the middle of such a pair, costs the orbitals the symmetry of the crystal (silicon: 262 meV between equivalent momenta)."""
    monkeypatch.chdir(tmp_path)
    E = np.array([[-1.0, 1.0, 5.0, 5.0, 7.0, 9.0], [-1.0, 1.0, 5.0, 5.0, 9.0, 9.0]])
    share = np.zeros((2, 6, 2))
    share[:, 0, 0] = share[:, 1, 1] = 0.6
    share[0, 2:4, 0] = 0.03, 0.03
    share[1, 2:4, 0] = 0.005, 0.055  # the same pair, mixed otherwise
    share[:, 4:, 1] = 0.1
    states(tmp_path, E, share)
    space = {}
    exec('import glob, os\nimport numpy as np\n' + W.SETTLE, space)
    out = space['settle']({'isolated': False, 'vbm': -1.0, 'cbm': 1.0, 'froz_max': 2.0})
    after = np.loadtxt(tmp_path / 'wannier.eig')[:, 2].reshape(2, 6)
    kept = [sorted(e[e < 100].tolist()) for e in after]
    assert kept == [
        [-1, 1, 5, 5, 7],
        [-1, 1, 5, 5],
    ]  # the highest ones may have partners that were not computed
    assert out['left_out'] == pytest.approx(3 / 12)


def test_orbitals_that_lean_to_one_side_are_made_again(tmp_path):
    """symmetry.py: two orbitals on a square. In the first model one direction differs from the other; the stand-in for wannier90 writes a better one."""

    def model(x, y):
        rows = [(1, 0, 0, x), (-1, 0, 0, x), (0, 1, 0, y), (0, -1, 0, y), (0, 0, 0, 0.0)]
        return 'test\n1\n5\n1 1 1 1 1\n' + ''.join(f'{a} {b} {c} 1 1 {t} 0.0\n' for a, b, c, t in rows)

    square = {'cell': [[3, 0, 0], [0, 3, 0], [0, 0, 9]], 'atoms': [['Si', 0, 0, 0.0]], 'pbc': [True] * 3}
    text, step = W.symmetry({'name': 'test', 'structure': square}, [3, 3, 1])
    (tmp_path / 'wannier_centres.xyz').write_text('2\n\nX 0.1 0.0 0.0\nSi 0.0 0.0 0.0\n')
    assert step['cmd'] == ['@studio', 'symmetry.py', '@wannier90']
    (tmp_path / 'symmetry.py').write_text(text)
    program = tmp_path / 'program'  # what wannier90 would give after so many steps for (size, states)
    for given, tried, used in (
        ({(4, 500): 0.5}, 1, [4, 500]),
        ({(4, 500): 0.6, (4, 0): 0.5}, 2, [4, 0]),
        ({(4, 500): 0.6, (4, 0): 0.7, (0, 0): 0.5}, 3, [0, 0]),
        ({(4, 500): 0.7, (4, 0): 0.6, (0, 0): 0.8}, 3, [4, 0]),  # none is right: the best one
    ):
        (tmp_path / 'instead.py').write_text(
            f"""import re
text = open('wannier.win').read()
steps = tuple(int(re.search(rf'(?m)^{{x}} += (\\d+)$', text)[1]) for x in ('num_iter', 'dis_num_iter'))
open('wannier_hr.dat', 'w').write({ {k: model(x, 0.5) for k, x in given.items()}!r}[steps])
"""
        )
        program.write_text(f'#!/bin/sh\nexec "{sys.executable}" instead.py\n')  # the path may contain spaces
        program.chmod(0o755)
        (tmp_path / 'wannier.win').write_text('num_iter  = 4\ndis_num_iter = 500\ndis_froz_max = 9.0\n')
        (tmp_path / 'wannier_hr.dat').write_text(model(given[4, 500], 0.5))
        subprocess.run([sys.executable, 'symmetry.py', str(program)], cwd=tmp_path, check=True)
        out = json.loads((tmp_path / 'symmetry.json').read_text())
        assert len(out['tried_meV']) == tried and out['steps'] == used and out['meV'] == min(out['tried_meV'])
        assert (out['meV'] < 1e-6) == (0.5 in given.values())
        assert (tmp_path / 'wannier_hr.dat').read_text() == model(
            given[tuple(used)], 0.5
        )  # the files belong to it


def test_distances_run_from_atom_to_atom(tmp_path, monkeypatch):
    """Two p orbitals of one atom, a little to its left and to its right. In a crystal of two by two cells the neighbours on both sides are equally near,
    and both must count for every pair; measured between the middles of the orbitals only one would."""
    monkeypatch.chdir(tmp_path)
    square = {'cell': [[3, 0, 0], [0, 3, 0], [0, 0, 9]], 'atoms': [['Si', 0, 0, 0.0]], 'pbc': [True] * 3}
    R = [(0, 0, 0), (1, 0, 0), (1, 1, 0)]
    with open('wannier_hr.dat', 'w') as f:
        f.write('test\n2\n3\n1 1 1\n')
        f.writelines(f'{a} {b} {c} {m} {n} 0.1 0.0\n' for a, b, c in R for n in (1, 2) for m in (1, 2))
    with open('wannier_centres.xyz', 'w') as f:
        f.write('3\n\nX 0.2 0.0 0.0\nX -0.2 3.0 0.0\nSi 0.0 0.0 0.0\n')  # the second one in the next cell
    text = W.symmetry({'name': 'test', 'structure': square}, [2, 2, 1])[0]
    space = script(text[: text.index('def make(')])
    assert space['from_atoms']() is True
    s = W.TightBinding('.').shifts
    many = {(int(i), int(m), int(n)): int(k) for i, m, n, k in s[:, :4]}
    assert [many[1, m, m] for m in (0, 1)] == [2, 2] and [many[2, m, m] for m in (0, 1)] == [4, 4]
    assert [many[0, m, m] for m in (0, 1)] == [1, 1]
    ends = sorted(tuple(int(x) for x in np.array(R[1]) + row[4:]) for row in s if tuple(row[:3]) == (1, 0, 0))
    assert ends == [(-1, 0, 0), (1, 0, 0)]
    # an orbital in a bond has no atom of its own
    square['atoms'].append(['Si', 0.5, 0, 0])
    with open('wannier_centres.xyz', 'w') as f:
        f.write('4\n\nX 0.75 0.0 0.0\nX 0.0 0.0 0.0\nSi 0.0 0.0 0.0\nSi 1.5 0.0 0.0\n')
    text = W.symmetry({'name': 'test', 'structure': square}, [2, 2, 1])[0]
    assert script(text[: text.index('def make(')])['from_atoms']() is False


def test_a_missing_orbital_is_noticed(tmp_path, monkeypatch):
    """Graphene with 24 bands: at some momenta one antibonding orbital lies above all of them."""
    monkeypatch.chdir(tmp_path)
    E = np.array([[-1.0, 1.0, 5.0, 9.0]] * 2)
    share = np.zeros((2, 4, 2))
    share[:, 0, 0] = share[0, 1, 1] = 0.8
    share[1, 1, 1] = 0.01
    states(tmp_path, E, share)
    out = script(W.SETTLE)['settle']({'isolated': False, 'vbm': -1.0, 'cbm': 1.0, 'froz_max': 2.0})
    assert out['weakest'] == pytest.approx(0.1)
    layer = S.to_dict(graphene(vacuum=7.5))
    plan = W.plan({'goal': 'edges', 'structure': layer, 'params': {'kpts': [6, 6, 1]}}, 8, {'C': 4})
    assert plan['num_bands'] >= 32  # with 30 bands the smallest share is 0.0, with 32 it is 0.96
    assert W.reach(layer) == pytest.approx(60 / 1.42**2, abs=0.5)
    wide = {**layer, 'cell': [[2 * x for x in row] for row in layer['cell']]}
    assert W.reach(wide) == 20
