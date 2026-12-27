"""The built-in engine as Studio uses it: scripts, results in the common format, and the squeezed crystal. Silicon at a low cutoff."""

import ast
import json
import os
import re
import subprocess
import sys
import weakref

import numpy as np
import pseudo_files
import pytest
from ase import Atoms
from ase.build import bulk

from studio import (
    advisor,
    analysis,
    config,
    dm,
    estimates,
    report,
    response,
    result_sections,
    runner,
    squeeze,
    support,
    track,
)
from studio import methods as M
from studio import structures as S
from studio.engines import builtin, builtin_moves, supercells
from studio.files import one_line, read_json, read_text, write_json
from studio.planewave import calculation, functionals
from studio.planewave.calculation import Calculation
from studio.planewave.crystal import HARTREE
from studio.planewave.reduced import Reduced

HERE = os.path.dirname(os.path.abspath(__file__))
FOLDER = os.path.join(HERE, '..', '..', '..', 'dft', 'Si_epw', 'pseudo')
CELL = 5.43 / 2 * np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]], float)
LOW = {'functional': 'PBE', 'cutoff': 220, 'kpts': (3, 3, 3), 'smearing': 0.05, 'accuracy': 1e-8}


def silicon(at=(0.25, 0.25, 0.25), **more):
    files = {'Si': os.path.join(FOLDER, 'Si_ONCV_PBE-1.0.upf')}
    return Calculation(CELL, [('Si', 0, 0, 0), ('Si', *at)], files, **{**LOW, **more})


@pytest.fixture(scope='module')
def folder(tmp_path_factory):
    return tmp_path_factory.mktemp('builtin')


@pytest.fixture(scope='module')
def ran(folder):
    """The numbers of one run with bands, density of states, masses and the squeezed crystal."""
    here = os.getcwd()
    os.chdir(folder)
    try:
        run = silicon()
        path = np.linspace([0, 0, 0], [0, 0.5, 0.5], 11)
        run.bands(path, empty=6, spacing=0.12)
        run.film(np.eye(3), 0.04, path, empty=4, frames=5)
        with open('planewave.json') as f:
            return run, json.load(f)
    finally:
        os.chdir(here)


def test_the_edges_are_the_extremes_of_the_whole_zone(ran):
    run, q = ran
    c, r = run.crystal(), None
    r = run.solve(c)
    b = Reduced(c, r['V'], run.filled + 2)
    e = b.solve(np.random.default_rng(3).random((400, 3))) * HARTREE
    edges = q['edges']
    assert e[:, 3].max() <= edges['vbm'] + 1e-5 and e[:, 4].min() >= edges['cbm'] - 1e-5
    assert (e[:, 4] - e[:, 3]).min() >= edges['direct_gap'] - 1e-5
    assert np.allclose(edges['k_vbm'], 0, atol=1e-3)
    near = np.sort(np.abs(edges['k_cbm']))  # on the way from the centre to X
    assert near[0] == pytest.approx(0, abs=1e-3) and near[1] == pytest.approx(near[2], abs=1e-3)
    assert 0.40 < near[2] < 0.44


def test_the_density_of_states_holds_all_electrons(ran):
    q = ran[1]
    e, y = np.array(q['dos']['e']), np.array(q['dos']['total'])
    assert y[e < q['edges']['vbm'] + 0.01].sum() * (e[1] - e[0]) == pytest.approx(8, abs=0.01)
    assert y[(e > q['edges']['vbm'] + 0.02) & (e < q['edges']['cbm'] - 0.02)].max() == 0


def test_masses_of_silicon(ran):
    """0.95 along and 0.19 across the way to X: PBE, published many times."""
    m = analysis.masses(ran[1]['mass_stencil'])
    assert m['vbm']['degeneracy'] == 3
    a, b, c = m['cbm']['principal']
    assert a == pytest.approx(b, rel=0.03) and 0.18 < a < 0.21 and 0.90 < c < 1.0


def test_the_squeezed_crystal_agrees_with_full_calculations(ran):
    run, q = ran
    f = q['film']
    # 0.1 meV at a usual cutoff; here the plane waves at the edge of the sphere still matter
    assert f['test']['error_meV'] < 5
    assert f['gap'] == sorted(f['gap'])  # the gap of silicon grows with the lattice
    middle = f['s'].index(0)
    direct = np.array(q['path'])[:, :6] - q['edges']['vbm']
    assert np.allclose(direct, np.array(f['bands'][middle])[:, :6], atol=5e-3)


def test_atoms_move_back(folder, monkeypatch):
    monkeypatch.chdir(folder)
    run = silicon(at=(0.255, 0.25, 0.25), kpts=(2, 2, 2), accuracy=1e-6)
    run.relax(0.02)
    frames = run.results['frames']
    assert run.results['relaxed'] and frames[-1]['fmax'] < 0.02 and frames[-1]['e'] < frames[0]['e']
    a, b = np.array(frames[-1]['pos'])
    assert np.allclose(b - a, 0.25, atol=1e-3)


def test_the_first_cycle_of_a_metal_frees_its_memory(folder, monkeypatch):
    """The projectors of all its momenta: 440 MB for black phosphorus, which has no gap with PBE."""
    monkeypatch.chdir(folder)
    seen, own = [], calculation.ground_state

    def cycle(*given, **more):
        assert [x() for x in seen] == [None] * len(seen)
        r = own(*given, **more)
        seen.append(weakref.ref(r['points']))
        return r

    monkeypatch.setattr(calculation, 'ground_state', cycle)
    files = {'Si': pseudo_files.SOURCE}
    Calculation(2.53 * np.eye(3), [('Si', 0, 0, 0)], files, **LOW).ground_state(with_forces=False)
    assert len(seen) == 2


def test_metals_are_noticed_and_filled_to_the_right_level(folder, monkeypatch):
    """Silicon squeezed into the simple cubic structure has no gap. The level of the density of states holds all electrons."""
    monkeypatch.chdir(folder)
    files = {'Si': os.path.join(FOLDER, 'Si_ONCV_PBE-1.0.upf')}
    run = Calculation(
        2.53 * np.eye(3), [('Si', 0, 0, 0)], files, **{**LOW, 'kpts': (6, 6, 6), 'smearing': 0.2}
    )
    run.bands(np.zeros((1, 3)), spacing=0.15, empty=6)
    q = run.results
    assert run.metal and 'edges' not in q
    e, y = np.array(q['dos']['e']), np.array(q['dos']['total'])
    assert y[e < q['dos']['fermi']].sum() * (e[1] - e[0]) == pytest.approx(4, abs=0.05)
    assert abs(q['dos']['fermi'] - q['fermi']) < 0.5
    with pytest.raises(ValueError, match='needs a smearing'):
        Calculation(2.53 * np.eye(3), [('Si', 0, 0, 0)], files, **{**LOW, 'smearing': 0.0}).ground_state()


# ---------------------------------------------------------------- as a run of Studio
def job(goal='bands', **options):
    s = {'cell': CELL.tolist(), 'atoms': [['Si', 0, 0, 0], ['Si', 0.25, 0.25, 0.25]]}
    p = {
        'functional': 'PBE',
        'engine': 'builtin',
        'ecut': 220,
        'kpts': [3, 3, 3],
        'smearing': 0.05,
        'conv': 1e-7,
        'fmax': 0.05,
        'options': options,
    }
    return {
        'name': one_line('a "quoted" \\ name'),  # as workflow.build() hands it on
        'goal': goal,
        'engine': 'builtin',
        'params': p,
        'structure': s,
        'cores': 2,
    }


@pytest.fixture
def files(monkeypatch):
    monkeypatch.setattr(config, 'pseudo_dirs', lambda: [FOLDER])


@pytest.mark.parametrize('goal', [g for g in builtin.GOALS if g not in builtin_moves.GOALS])
def test_scripts(files, goal):
    """Every script is valid, names the file of each element and ends with what it computes. Those that move atoms through ASE are run from their first
    to their last line in test_moves.py."""
    b = builtin.build(job(goal, **({'film': 'shape'} if goal == 'bands' else {})))
    text = b['files']['calc.py']
    compile(text, 'calc.py', 'exec')
    assert "'Si': 'pseudo/Si_ONCV_PBE-1.0.upf'" in text and b['meta']['packages'] == ['planewave']
    want = {
        'relax': 'relax',
        'eos': 'equation_of_state',
        'converge': 'converge',
        'bands': 'film',
        'elastic': 'elastic',
        'phonons': 'displacements',
        'optics': 'optics',
        'transport': 'transport',
        'topology': 'topology',
        'berry': 'berry',
    }.get(goal, 'bands')
    assert re.findall(r'^run\.(\w+)', text, re.M)[-1] == want


def test_a_magnet_in_a_script(files):
    """The moments that the atoms start with, in a supercell those of every copy, and the number of unpaired electrons where it is given."""

    def script(goal, *also):
        j = job(goal)
        j['params'].update(spin=True, unpaired=2)
        j['structure'].update(moments=[1.5, -0.5])
        tree = ast.parse(builtin.build(j, *also)['files']['calc.py'])
        calls = (x for x in ast.walk(tree) if isinstance(x, ast.Call))
        call = next(x for x in calls if getattr(x.func, 'id', '') == 'Calculation')
        return {k.arg: ast.literal_eval(k.value) for k in call.keywords if k.arg in ('moments', 'unpaired')}

    assert script('bands') == {'moments': [1.5, -0.5], 'unpaired': 2}
    big = script('phonons')
    half = len(big['moments']) // 2
    assert half > 1 and big == {'moments': [1.5] * half + [-0.5] * half, 'unpaired': 2 * half}


@pytest.mark.parametrize(
    'more, why',
    [
        ({'spin': True, 'soc': True}, 'not both together'),
        ({'functional': 'TB09'}, 'does not have'),
        ({'functional': 'libxc', 'xc': ['HYB_GGA_XC_LC_VV10']}, 'VV10'),
    ],
)
def test_what_it_cannot_do(files, more, why):
    j = job()
    j['params'].update(more)
    with pytest.raises(ValueError, match=why):
        builtin.build(j)


def test_exact_exchange_gets_a_grid_of_its_own():
    """Its time grows with the square of the number of momenta."""
    at = bulk('Si', a=5.43)
    a = advisor.advise(at, 'bands', 'standard', 1.17)
    p = {**a['params'], 'engine': 'builtin', 'soc': False}
    plain, exact = (advisor.suited(a, {**p, 'functional': f}) for f in ('PBE', 'HSE06'))
    assert plain['kpts'] == a['params']['kpts'] == [11, 11, 11] and exact['kpts'] == [6, 6, 6]
    assert advisor.suited(a, {**p, 'functional': 'HSE06'}, ['kpts'])['kpts'] == [11, 11, 11]
    assert advisor.suited(a, {**p, 'functional': 'HSE06', 'engine': 'gpaw'})['kpts'] == [11, 11, 11]
    chosen = {**p, 'functional': 'libxc', 'xc': ['HYB_GGA_XC_PBEH']}
    assert advisor.suited(a, chosen)['kpts'] == [6, 6, 6]
    # a metal needs its Fermi surface
    al = advisor.advise(bulk('Al', a=4.05), 'bands', 'standard', 0.0)
    assert al['own_grids']['exact'] is None
    # spectra are summed on a mesh that the engine makes itself: the ground state keeps its usual grid
    light = advisor.advise(at, 'optics', 'standard', 1.17)
    assert light['params']['kpts'] == [14, 14, 14]
    assert advisor.suited(light, {**p, 'functional': 'PBE'})['kpts'] == [11, 11, 11]

    def seconds(q):
        job = {'goal': 'bands', 'engine': 'builtin', 'structure': S.to_dict(at), 'params': q, 'extra': {}}
        return estimates.estimate(job, 4)['seconds']

    assert seconds(exact) > 5 * seconds(plain)
    assert seconds({**exact, 'kpts': [11, 11, 11]}) > 15 * seconds(exact)


def test_hybrids_of_libxc_run_here_only():
    p = {'functional': 'libxc', 'xc': ['HYB_GGA_XC_PBEH']}
    f = M.functional_of(p)
    assert f['hybrid'] and not support.refusal(f, 'builtin', 'bands', p)
    for engine in ('gpaw', 'qe', 'abinit'):
        assert 'exact exchange' in support.refusal(f, engine, 'bands', p)


def test_goals_it_does_not_have(files):
    assert 'gw' not in builtin.GOALS
    with pytest.raises(ValueError, match='goal gw'):
        builtin.build(job('gw'))


def test_a_run_from_start_to_page(files, tmp_path, monkeypatch):
    """The folder of a run holds the program itself, so that python3 calc.py works there without Studio."""
    monkeypatch.setattr(config, 'JOBS', str(tmp_path))
    j = job('bands', film='volume', film_reach=3, npoints=40)
    b = builtin.build(j)
    jid = runner.create(j, b, start=False)
    d = runner.folder(jid)
    j = read_json(os.path.join(d, 'job.json'))
    assert 'python3 calc.py $NP > calc.out' in read_text(os.path.join(d, 'run.sh'))
    command = runner._command(j['steps'][0], 2, 1, d)
    assert command == [sys.executable, 'calc.py', '2']
    env = {k: v for k, v in os.environ.items() if k != 'PYTHONPATH'}
    with open(os.path.join(d, 'calc.out'), 'w') as f:
        subprocess.run(command, cwd=d, env=env, stdout=f, check=True)
    cycles = track.scf(os.path.join(d, 'calc.out'), 'builtin')
    assert len(cycles) == 7 and all(c['done'] and c['target'] == pytest.approx(-8) for c in cycles)
    r = builtin.collect(d, j)
    assert (
        r['gap']['gap'] == pytest.approx(0.57, abs=0.1) and not r['gap']['direct'] and r['gap']['whole_zone']
    )
    assert len(r['bands']['e'][0]) == len(r['bands']['x']) == 40
    zero = np.abs(r['dos']['e']).argmin()
    assert r['dos']['total'][0][zero] < 0.3
    f = r['film']
    assert len(f['x']) == len(f['bands'][0]) and f['x'][-1] == r['bands']['x'][-1]
    page = result_sections.sections(j, r, d)
    by = {s['id']: s for s in page['sections']}
    found = {i['label']: i['value'] for i in by['film']['items']}
    assert found['Gap without strain'] == pytest.approx(r['gap']['gap'], abs=2e-3)
    assert 1.0 < found['Gap against ln(volume)'] < 3.0  # published for silicon: 1.7 eV or so
    assert -25 < found['Gap for each GPa of pressure'] < -10  # measured: -14 meV/GPa
    text = report.methods(j, r, page['extra'], d)
    assert 'part of DFT Studio, which' in text and 'bounds the error' in text and 'smearing' not in text
    assert estimates.estimate(j)['seconds'] > 0


def test_the_loss_function_at_every_momentum(files, tmp_path, monkeypatch):
    """From the options to the page, the methods paragraph and the rates of dark matter."""
    monkeypatch.setattr(config, 'JOBS', str(tmp_path))
    j = job('optics', momenta=True, reach=3, between=0.8, omegamax=50)
    b = builtin.build(j)
    assert "optics(directions='x', highest=50, broadening=0.1, reach=3, between=0.8)" in b['files']['calc.py']
    d = runner.folder(runner.create(j, b, start=False))
    # the spectrum of light on few momenta, to save time
    script = read_text(os.path.join(d, 'calc.py')).replace('reach=3', 'spacing=0.3, reach=3')
    with open(os.path.join(d, 'calc.py'), 'w', encoding='utf-8') as f:
        f.write(script)
    j = read_json(os.path.join(d, 'job.json'))
    with open(os.path.join(d, 'calc.out'), 'w') as f:
        subprocess.run([sys.executable, 'calc.py', '2'], cwd=d, stdout=f, check=True)
    r = runner.collected(d, j)
    assert response.tabled(r)['mesh'] == [3, 3, 3]
    page = result_sections.sections(j, r, d)
    by = {s['id']: s for s in page['sections']}
    assert {'optics-x', 'momentum', 'plasmon', 'dm'} <= set(by)
    shown = page['extra']['momentum']
    assert (
        np.shape(shown['W']) == (len(shown['q']), len(shown['w']))
        and shown['q'][0] == 0
        and shown['kernel'] == 'ALDA'
    )
    lines = page['extra']['plasmon']['lines']
    assert lines and all(len(x['map']['z']) == len(x['map']['q']) for x in lines)
    assert 'at finite momentum, up to' in report.methods(j, r, page['extra'], d)
    write_json(os.path.join(d, 'results.json'), r)
    source, light = dm.load(f'job:{os.path.basename(d)}'), r['optics']
    assert source['full'] and np.allclose(source['w0'], light['w'][::2], atol=1e-4)
    # what is absorbed as a whole meets the spectrum of light, with or without the table
    assert np.allclose(source['eps2'], light['directions']['x']['eps2'][::2], rtol=1e-3, atol=1e-6)
    assert (dm.absorption(source, np.array([4.0, 8.0]), 'unscreened') > 0).all()


def test_every_functional_of_the_catalogue(files):
    """What the script names is what the program knows, and the van der Waals term goes along."""
    names = [f['id'] for f in M.functionals() if f['builtin'] and f['id'] != 'libxc']
    assert len(names) >= 26 and 'TB09' not in names
    for name in names:
        j = job()
        j['params']['functional'] = name
        text = builtin.build(j)['files']['calc.py']
        kind = re.search(r"functional='([^']+)'", text)[1]
        assert functionals.functional(kind) is not None
        assert ('dispersion=' in text) == bool(M.functional(name).get('disp'))
        assert functionals.functional(kind).tau == M.kinetic(j['params'])


def test_libraries_next_to_gpaw(tmp_path, monkeypatch):
    """The program runs with Studio's Python. The libraries may lie in the environment of GPAW instead."""
    for name in ('bin/python', 'lib/libxc.so', 'lib/libvdwxc.dylib'):
        (tmp_path / name).parent.mkdir(exist_ok=True)
        (tmp_path / name).touch()
    monkeypatch.setattr(config, 'python_gpaw', lambda: str(tmp_path / 'bin' / 'python'))
    assert builtin.libraries() == {}  # found without help
    monkeypatch.setattr(builtin.library, 'path', lambda name: None)
    lib = tmp_path / 'lib'
    assert builtin.libraries() == {'LIBXC': str(lib / 'libxc.so'), 'LIBVDWXC': str(lib / 'libvdwxc.dylib')}


def test_a_run_with_spin_orbit_coupling(tmp_path, monkeypatch):
    """Bands with and without it from one run, and what it changes on the page."""
    pseudo_files.write(tmp_path / 'Si_coupled.upf', coupling=-0.02)
    monkeypatch.setattr(config, 'pseudo_dirs', lambda: [str(tmp_path)])
    monkeypatch.setattr(config, 'JOBS', str(tmp_path))
    j = job('bands', npoints=30, empty=4)
    j['params']['soc'] = True
    b = builtin.build(j)
    assert 'spin_orbit=True' in b['files']['calc.py'] and not b['missing']
    d = runner.folder(runner.create(j, b, start=False))
    j = read_json(os.path.join(d, 'job.json'))
    with open(os.path.join(d, 'calc.out'), 'w') as f:
        subprocess.run([sys.executable, 'calc.py', '2'], cwd=d, stdout=f, check=True)
    r = builtin.collect(d, j)
    with_, without = (np.array(r[x]['e'][0]) for x in ('bands_soc', 'bands'))
    assert r['bands_soc']['electrons_per_band'] == 1 and r['bands']['electrons_per_band'] == 2
    assert with_.shape == (len(without), 2 * without.shape[1])
    # Two spins, one energy: the crystal has a centre
    assert np.allclose(with_[:, ::2], with_[:, 1::2], atol=1e-3)
    change = r['gap']['gap'] - r['gap_scalar']['gap']
    assert change < -0.1 and r['gap']['gap'] > 0
    page = result_sections.sections(j, r, d)
    found = {i['label']: i['value'] for s in page['sections'] for i in s.get('items', ())}
    assert found['Change from spin-orbit coupling'] == pytest.approx(change, abs=2e-3)


def test_the_squeezed_crystal_with_a_kinetic_potential(folder, monkeypatch):
    monkeypatch.chdir(folder)
    run = silicon(functional='MGGA_X_R2SCAN+MGGA_C_R2SCAN', kpts=(2, 2, 2), cutoff=300)
    path = np.linspace([0, 0, 0], [0, 0.5, 0.5], 5)
    run.bands(path, empty=4, spacing=0.3, masses=False)
    run.film(np.eye(3), 0.02, path, empty=4, nodes=3, frames=3)
    f = run.results['film']
    assert f['test']['error_meV'] < 5 and f['gap'] == sorted(f['gap'])
    assert f['gap'][1] == pytest.approx(run.results['edges']['cbm'] - run.results['edges']['vbm'], abs=5e-3)


def test_relaxation_with_attraction_between_atoms(folder, monkeypatch):
    """The term for distant atoms is in the energy of every step."""
    pytest.importorskip('dftd3')
    monkeypatch.chdir(folder)
    runs = [silicon(kpts=(2, 2, 2), dispersion=d) for d in (None, ('d3bj', 'pbe'))]
    e = [run.solve(run.crystal())['energy'] * HARTREE for run in runs]
    assert e[1] - e[0] == pytest.approx(-0.6, abs=0.1)


def test_relaxation_through_a_shape_without_gap(folder, monkeypatch):
    """The gap closes and opens again on the way. The narrow smearing makes the levels at the edge flip; the cycle has to settle all the same."""
    monkeypatch.chdir(folder)
    run = silicon(at=(0.24079, 0.25921, 0.27025), cutoff=300, kpts=(2, 2, 2), smearing=0.01, accuracy=1e-7)
    said = []
    monkeypatch.setattr(run, 'say', said.append)
    run.relax(0.05, steps=20)
    assert run.results['relaxed'] and not run.results['metal']
    assert (
        any('need a smearing' in x for x in said)
        and 'an insulator' in [x for x in said if 'gap on the grid' in x][-1]
    )
    away = np.array(run.results['frames'][-1]['pos'])
    away = away[1] - away[0] - 0.25
    assert np.linalg.norm(away @ CELL) < 0.03  # Angstrom: back in the diamond structure


def test_only_the_first_change_on_each_side_counts():
    s = np.linspace(-0.04, 0.04, 161)
    assert squeeze.crossing(s, np.abs(s - 0.02) - 0.01) == pytest.approx([0.01])
    assert squeeze.crossing(s, 0.015 - np.abs(s)) == pytest.approx([0.015, -0.015])
    assert squeeze.crossing(s, 1 + s) == []


def test_the_memory_of_vibrations_is_that_of_the_large_cell(tmp_path, monkeypatch):
    """The estimate once gave the memory of the crystal itself, and the system stopped a run that needed more than the computer had."""
    monkeypatch.chdir(tmp_path)  # where the program writes
    at = Atoms('Si2', cell=CELL, scaled_positions=[[0, 0, 0], [0.25, 0.25, 0.25]], pbc=True)
    params = {
        'engine': 'builtin',
        'functional': 'PBE',
        'ecut': 1088,
        'kpts': [6, 6, 6],
        'smearing': 0.02,
        'conv': 1e-8,
    }

    def needs(repeats):
        job = {
            'goal': 'phonons',
            'params': {**params, 'options': {'supercell': repeats}},
            'structure': S.to_dict(at),
        }
        return estimates.largest_cell(job, at)[1], estimates.estimate(job, 1)['memory_GB']

    one, two, three = (needs([n] * 3) for n in (1, 2, 3))
    assert one[1] < 0.5 < two[1] < three[1]
    # The momenta that the program finds itself
    big, moves = supercells.displaced(S.to_dict(at), [2, 2, 2], 0.02)
    run = Calculation(big['cell'], big['atoms'], {'Si': pseudo_files.SOURCE}, 'PBE', 100, (3, 3, 3))
    counts = []
    for x in moves:
        cell = supercells.moved(big, x)
        counts.append(
            len(
                run.crystal(np.array(cell['cell']), np.array([a[1:4] for a in cell['atoms']])).kpoints(
                    (3, 3, 3)
                )[0]
            )
        )
    assert two[0] == max(counts) < 14
