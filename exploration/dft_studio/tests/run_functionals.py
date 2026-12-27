"""Runs every functional with every program and every question once, on small crystals, and records what happened.

    python tests/run_functionals.py [--goal scf,bands] [--engine gpaw] [--only PBEsol,TB09] [--jobs 3] [--missing]

Small settings: the purpose is to show that a combination works from the page to the result and that its number is in the right place, not to
give converged numbers. The gaps of silicon go to data/functional_tests.json, which the interface shows next to each functional, and the
other questions to data/goal_tests.json. tests/test_support.py compares both with what the interface offers.
"""

import argparse
import concurrent.futures
import os
import shutil
import subprocess
import sys
import tempfile
import time

from ase import Atoms
from ase.build import bulk, graphene, molecule, mx2

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from studio import (
    adsorption,
    barrier,
    builders,
    config,
    dots,
    headlines,
    ribbons,
    run_pages,
    runner,
    support,
    workflow,
)
from studio import methods as M
from studio import structures as S
from studio.files import data, read_json, write_json

GAPS = os.path.join(ROOT, 'data', 'functional_tests.json')
GOALS = os.path.join(ROOT, 'data', 'goal_tests.json')
SETTINGS = {'kpts': [2, 2, 2], 'smearing': 0.01, 'conv': 1e-6, 'fmax': 0.1, 'soc': False, 'spin': False}
# what differs from SETTINGS for a question
SPECIAL = {
    'scf': {'kpts': [3, 3, 3]},
    # on 2 x 2 x 2 points LDA finds a false resting place
    'relax': {'relax_cell': False, 'fmax': 0.05, 'kpts': [4, 4, 4]},
    'bands': {'options': {'npoints': 12, 'empty': 4}},
    'dos': {'kpts': [4, 4, 4]},
    'converge': {'options': {'ecuts': [250, 300], 'kgrids': [[1, 1, 1], [2, 2, 2]]}},
    'eos': {'options': {'npoints': 5}},
    'optics': {'kpts': [4, 4, 4], 'options': {'nbands': 16, 'omegamax': 30}},
    'tddft': {
        'options': {'kernels': ['RPA', 'ALDA'], 'nbands': 16, 'ecut_resp': 30, 'omegamax': 30, 'eta': 0.3}
    },
    'plasmon': {
        'kpts': [2, 2, 2],
        'options': {'lines': 1, 'omegamax': 30, 'ecut_resp': 30, 'empty_energy': 40},
    },
    'phonons': {'options': {'supercell': [1, 1, 1]}},
    'heat': {'options': {'supercell': [1, 1, 1]}},
    'conduct': {'options': {'supercell': [1, 1, 1], 'snapshots': 1, 'minutes': 1}},
    'dfpt': {'options': {'qgrid': [1, 1, 1]}},
    'tc': {'kpts': [8, 8, 8], 'smearing': 0.27, 'options': {'qgrid': [2, 2, 2], 'fermi_factor': 2}},
    'berry': {'options': {'wkpts': [2, 2, 2]}},
    'wannier': {'options': {'grid': [2, 2, 2], 'npoints': 12, 'orbitals': False}},
    'gw': {'options': {'points': 'edges', 'ecut_gw': 40, 'extrapolate': False, 'npoints': 12}},
    'migdal': {'options': {'gap_target': 1.17, 'w_max': 12}},
    'transport': {'kpts': [4, 4, 4]},
    'topology': {'options': {'route': 'both'}},
    'magnetic': {'kpts': [4, 4, 4], 'smearing': 0.1, 'spin': True, 'options': {'most': 2}},
    'stability': {'options': {'most': 1}},
    'facets': {'options': {'most': 1, 'thickness': 5, 'vacuum': 8}},
    'stm': {'options': {'voltages': '1', 'dense': 1}},
    'adsorb': {'options': {'relax': False}},
    'defect': {'kpts': [1, 1, 1]},
    'interface': {'kpts': [2, 2, 1]},
    'barrier': {'options': {'pictures': 1, 'swing': False}},
    'ribbon': {'options': {'edge_moments': True, 'npoints': 7}},
    'dots': {'options': {'max_steps': 2, 'npoints': 5}},
    'dynamics': {'options': {'supercell': [1, 1, 1], 'picoseconds': 0.06, 'settle': 0.02}},
}


def silicon():
    record = next(r for r in data('library') if r['id'] == 'cur-Si-diamond')
    return S.primitive(S.from_dict(record))


def subject(goal, functional):
    """(structure, more for the job) of a test: silicon where that is possible. A Hubbard U needs d electrons: copper chloride."""
    solid = functional.get('needs_U') or functional['id'] == 'M06-L'  # M06-L has no bottom around a molecule
    si = bulk('CuCl', 'zincblende', a=5.41) if functional.get('needs_U') else silicon()
    if goal == 'relax':
        si.positions[1] += [0.08, 0.03, 0]
    if goal == 'berry' and not functional.get(
        'needs_U'
    ):  # silicon has a centre of inversion, and with it no curvature
        return bulk('AlP', 'zincblende', a=5.46), {}
    if goal == 'magnetic':
        return bulk('Fe', a=2.866), {}
    if goal == 'stability':
        return bulk('NaCl', 'rocksalt', a=5.64), {}
    if goal == 'tc':
        if (functional.get('disp') or '').startswith('d3'):  # d3hess.x crashes with one atom
            a = 4.05 / 2**0.5
            two = [(0, 0, 0), (0.5, 0.5, 0.5)]
            return Atoms('Al2', scaled_positions=two, cell=[a, a, 4.05], pbc=True), {}
        return bulk('Al', 'fcc', a=4.05), {}
    # Ammonia turns inside out; in a solid an atom hops into a hole beside it
    if goal == 'barrier':
        if solid:
            hole = {'kind': 'vacancy', 'index': 0, 'n': [1, 1, 1]}
            metal = 'Cu' if functional.get('needs_U') else 'Al'
            at, extra, kpts, _ = barrier.hop(bulk(metal, cubic=True), hole)
        else:
            at, extra, kpts, _ = barrier.inside_out(molecule('NH3', vacuum=3, pbc=True))
        return at, {'extra': extra, 'kpts': [min(k, 2) for k in kpts]}
    if goal == 'ribbon':
        at = mx2('MoS2', a=3.18, vacuum=5) if functional.get('needs_U') else graphene(vacuum=5)
        at.pbc = True
        at, extra, kpts = ribbons.ribbon(at, (1, 0, 0), 2, vacuum=7, cap=not functional.get('needs_U'))
        return at, {'extra': extra, 'kpts': [min(k, 4) for k in kpts]}
    if goal == 'dots':
        if functional.get('needs_U'):  # four copper atoms and four of chlorine
            at, extra, kpts = dots.dot(bulk('CuCl', 'zincblende', a=5.42), width=7)
        else:  # benzene, side by side
            sheet = graphene(vacuum=5)
            sheet.pbc = True
            at, extra, kpts = dots.dot(sheet, width=5, film='square', vacuum=4)
        return at, {'extra': extra, 'kpts': [min(k, 2) for k in kpts]}
    if goal == 'stm':
        at = mx2('MoS2', a=3.18, vacuum=5) if functional.get('needs_U') else graphene(vacuum=5)
        at.pbc = True
        return at, {'kpts': [4, 4, 1]}
    if goal == 'adsorb':
        at = mx2('MoS2', a=3.18, vacuum=5) if functional.get('needs_U') else graphene(vacuum=5)
        at.pbc = True
        s, extra, _ = adsorption.landing(
            at,
            {
                'guest': 'atom:H',
                'apart': 2,
                'chosen': ['On top of S' if functional.get('needs_U') else 'On top of C'],
            },
        )
        return s, {'extra': extra, 'kpts': [2, 2, 1], 'spin': True}
    # the bare faces of copper chloride conduct, one with electrons and one with holes: levels right at the Fermi level
    wide = {'smearing': 0.1} if functional.get('needs_U') else {}
    if goal == 'facets':
        return si, wide
    if goal == 'slab':
        at, extra, kpts = builders.surface(si, (1, 1, 1), thickness=5, vacuum=8)
        return at, {'extra': extra, 'kpts': [min(k, 2) for k in kpts], **wide}
    if goal == 'interface':
        at, extra, _, _ = builders.junction(
            bulk('Si', 'diamond', a=5.43),
            bulk('Ge', 'diamond', a=5.6),
            (0, 0, 1),
            (0, 0, 1),
            'Si',
            'Ge',
            tA=4,
            tB=4,
        )
        return at, {'extra': extra}
    if goal == 'defect':
        at, extra, _ = builders.defect(si, 'substitute', {'index': 0, 'element': 'Ge', 'n': [1, 1, 1]})
        return at, {'extra': extra}
    return si, {}


def trial(functional, engine, goal, timeout):
    """One run through the same path as in the interface -> {ok, gap or result, seconds, error}."""
    f = M.functional(functional)
    at, more = subject(goal, f)
    ecut = 300 if engine == 'gpaw' else 400
    hubbard = (
        {e: 4.0 if e == 'Cu' else 2.0 for e in at.symbols if e in ('Cu', 'Fe', 'Mo')}
        if f.get('needs_U')
        else {}
    )
    params = {
        **SETTINGS,
        **SPECIAL.get(goal, {}),
        'functional': functional,
        'engine': engine,
        'ecut': ecut,
        'U': hubbard,
    }
    params |= {k: more.pop(k) for k in ('kpts', 'smearing', 'spin') if k in more}
    if goal == 'barrier':
        # nitrogen: at 300 eV the hill of ammonia comes out three times as high
        params['ecut'] = max(ecut, 500)
        if (
            'N' not in at.symbols
        ):  # the last check of a metal, with thousands of momenta, takes longer than all the rest
            params['options'] = {**params['options'], 'dense': 'never'}
    if goal == 'berry' and engine == 'builtin':
        params['soc'] = True
    if f.get('hybrid') and goal == 'relax':
        # Exact exchange over 64 points without symmetry takes the better part of an hour
        params['kpts'] = [2, 2, 2]
    if f.get('hybrid') and goal == 'dots':
        # The exchange of the film with 2x2x1 momenta needs seven minutes for each step of the relaxation
        params['kpts'] = [1, 1, 1]
    if hubbard and engine in ('qe', 'builtin'):
        params['ecut'] = 1290  # the d electrons of copper: at 900 eV the stress is off by 30 GPa
    name = f'{functional}-{goal}'
    request = {'name': name, 'goal': goal, 'structure': S.to_dict(at), 'params': params, 'cores': 1, **more}
    try:
        folder = runner.folder(runner.create(*workflow.prepare(dict(request, expert=True)), start=False))
        run = subprocess.Popen(
            [sys.executable, '-m', 'studio.runner', folder], cwd=ROOT, start_new_session=True
        )
        run.wait(timeout)
        state = read_json(os.path.join(folder, 'state.json'))
        result = run_pages.results(os.path.basename(folder))
        text = headlines.headline(folder, read_json(os.path.join(folder, 'job.json')))
    except subprocess.TimeoutExpired:
        runner.stop(os.path.basename(folder))  # with the program that it started
        run.wait()
        return {'ok': False, 'error': f'not finished after {timeout:.0f} s'}
    except Exception as e:  # noqa: BLE001 (one failure must not end the others)
        return {'ok': False, 'error': f'{type(e).__name__}: {e}'[:300]}
    gap = (result['results'].get('gap') or {}).get('gap')
    if state['status'] != 'done' or (goal == 'scf' and gap is None):
        error = state.get('error') or {'title': 'no gap in the results'}
        return {'ok': False, 'error': f'{error["title"]}: {error.get("raw", "")}'[:300]}
    if text is None:
        return {'ok': False, 'error': f'finished without a result. {state.get("collect_error", "")}'[:300]}
    seconds = round(state['finished'] - state['started'], 1)
    return {'ok': True, **({'gap': round(gap, 3)} if goal == 'scf' else {'result': text}), 'seconds': seconds}


def record(functional, engine, goal, result):
    """Adds one result to the tables, which are read again each time: several of these scripts may run at once."""
    path = GAPS if goal == 'scf' else GOALS
    whole = read_json(path, {})
    (whole if goal == 'scf' else whole.setdefault(goal, {})).setdefault(functional, {})[engine] = result
    write_json(path, whole)


def main():
    a = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    a.add_argument('--goal', default='scf', help='questions, or "all"')
    a.add_argument('--engine', default='gpaw,qe,builtin,abinit')
    a.add_argument('--only', default='', help='functionals')
    a.add_argument('--jobs', type=int, default=3)
    a.add_argument('--timeout', type=float, default=1500, help='seconds for one run')
    a.add_argument('--missing', action='store_true', help='leave out what has passed before')
    a.add_argument('--keep', action='store_true', help='keep the folders of the runs')
    a = a.parse_args()
    status = config.engines()
    jobs = config.JOBS = tempfile.mkdtemp(prefix='functional-tests-')  # keep the user's list of runs clean
    print('runs in', jobs, flush=True)
    wanted = set(filter(None, a.only.split(',')))
    gaps, goals = read_json(GAPS, {}), read_json(GOALS, {})

    def passed(goal, functional, engine):
        table = gaps if goal == 'scf' else goals.get(goal, {})
        return table.get(functional, {}).get(engine, {}).get('ok')

    todo = [
        (f['id'], e, g)
        for g in (M.GOALS if a.goal == 'all' else a.goal.split(','))
        for g in [g['id'] if isinstance(g, dict) else g]
        for e in a.engine.split(',')
        for f in M.FUNCTIONALS
        if e in support.possible(f, g)
        and status[e]['ok']
        and not (e == 'qe' and f['id'] in M.NEEDS_LIBXC and not config.qe_has_libxc(config.qe_bin()))
        and (not wanted or f['id'] in wanted)
        and not (a.missing and passed(g, f['id'], e))
    ]
    failed, start = [], time.time()
    with concurrent.futures.ThreadPoolExecutor(a.jobs) as pool:
        futures = {pool.submit(trial, f, e, g, a.timeout): (f, e, g) for f, e, g in todo}
        for n, future in enumerate(concurrent.futures.as_completed(futures), 1):
            f, e, g = futures[future]
            r = future.result()
            record(f, e, g, r)
            if not r['ok']:
                failed.append((f, e, g))
            print(f'{time.time() - start:6.0f} s {n:4d}/{len(todo)} {g:10s} {f:14s} {e:7s}', r, flush=True)
    if not a.keep:
        shutil.rmtree(jobs)
    print(len(todo) - len(failed), 'passed,', len(failed), 'failed', failed)


if __name__ == '__main__':
    main()
