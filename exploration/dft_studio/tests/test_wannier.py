"""Wannier models: the choices made before wannier90 runs. What it returns is checked by the real runs."""

import glob
import json
import math
import os
import shutil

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
    """Files of four states and two orbitals at two k-points. The share of the orbitals: 1, 0.9, then a free wave (0.001) below an orbital (0.7)."""
    monkeypatch.chdir(tmp_path)
    rng = np.random.default_rng(1)
    E = np.array([[-5.0, 1.0, 2.0, 3.0], [-4.0, 0.5, 3.0, 4.0]])
    share = np.array([[1.0, 0.9, 0.001, 0.7], [1.0, 0.9, 0.7, 0.001]])
    turn = rng.uniform(0, math.pi / 2, (2, 4))
    A = (
        np.sqrt(share)[:, None]
        * np.stack([np.cos(turn), np.sin(turn)], axis=1)
        * np.exp(1j * rng.uniform(0, 6, (2, 2, 4)))
    )
    M = {(0, 1): rng.normal(size=(4, 4, 2)), (1, 0): rng.normal(size=(4, 4, 2))}
    waves = rng.normal(size=(2, 4, 6)) + 0j
    with open('wannier.win', 'w') as f:
        f.write('num_wann  = 2\ndis_froz_max = 2.500000\nnum_bands = 4\n')
    with open('wannier.eig', 'w') as f:
        f.writelines(f'{n + 1} {k + 1} {E[k, n]}\n' for k in range(2) for n in range(4))
    with open('wannier.amn', 'w') as f:
        f.write('x\n4 2 2\n')
        f.writelines(
            f'{n + 1} {m + 1} {k + 1} {A[k, m, n].real} {A[k, m, n].imag}\n'
            for k in range(2)
            for m in range(2)
            for n in range(4)
        )
    with open('wannier.mmn', 'w') as f:
        f.write('x\n4 2 1\n')
        for (i, j), m in M.items():
            f.write(f'{i + 1} {j + 1} 0 0 0\n')
            f.writelines(f'{m[a, b, 0]:.12f} {m[a, b, 1]:.12f}\n' for b in range(4) for a in range(4))
    for k in range(2):
        with open(f'UNK{k + 1:05d}.1', 'wb') as f:
            for x in [np.array([1, 2, 3, k + 1, 4], np.int32), *waves[k]]:
                size = np.array([x.nbytes], np.int32).tobytes()
                f.write(size + x.tobytes() + size)
    return E, A, M, waves


def test_free_waves_are_left_out(kept):
    E, A, M, waves = kept
    settle = script(W.SETTLE)['settle']
    window = {'isolated': False, 'vbm': -4.0, 'cbm': 0.5, 'froz_max': 2.5}
    w = settle(window)
    assert w['froz_max'] == pytest.approx(1.95) and w['left_out'] == 0.25  # just below the free wave at 2 eV
    with open('wannier.win') as f:
        t = dict(x.split(' = ') for x in f.read().splitlines())
    top = float(t['dis_win_max'])
    assert float(t['dis_froz_max']) == pytest.approx(1.95) and top > 4.0
    order = [[0, 1, 3, 2], [0, 1, 2, 3]]
    e = np.loadtxt('wannier.eig')[:, 2].reshape(2, 4)
    assert (np.diff(e) > 0).all() and (e[:, 3] > top).all()
    a = np.loadtxt('wannier.amn', skiprows=2)
    assert (a[:, :3] == [[n, m, k] for k in (1, 2) for m in (1, 2) for n in (1, 2, 3, 4)]).all()
    a = (a[:, 3] + 1j * a[:, 4]).reshape(2, 2, 4)
    with open('wannier.mmn') as f:
        lines = f.read().splitlines()[2:]
    for k, o in enumerate(order):
        assert np.allclose(e[k, :3], E[k][o][:3])
        assert np.allclose(a[k], A[k][:, o])
        head, block = lines[17 * k], np.array([x.split() for x in lines[17 * k + 1 : 17 * k + 17]], float)
        assert head == f'{k + 1} {2 - k} 0 0 0'
        assert np.allclose(block.reshape(4, 4, 2).transpose(1, 0, 2), M[k, 1 - k][o][:, order[1 - k]])
        data = np.fromfile(f'UNK{k + 1:05d}.1', np.uint8)[28:].tobytes()
        new = np.array([np.frombuffer(data, complex, 6, 104 * n + 4) for n in range(4)])
        assert np.allclose(new, waves[k][o])


def test_an_end_chosen_by_hand_stays(kept):
    settle = script(W.SETTLE)['settle']
    window = {'isolated': False, 'vbm': -4.0, 'cbm': 0.5, 'froz_max': 2.5}
    w = settle(window, fixed=True)
    assert w['froz_max'] == 2.5 and w['left_out'] == 0.125  # only the wave above it can go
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
