"""Runs every functional with every engine once, on silicon, and records what happened.

    python tests/run_functionals.py [--engine gpaw] [--only PBEsol,TB09] [--jobs 3]

Small settings (3 x 3 x 3 k-points, 300 eV with GPAW, 400 eV otherwise): the purpose is to show that the
combination works and that its gap is in the right place, not to give converged numbers. The result goes to
data/functional_tests.json, which the interface shows next to each functional.
"""

import argparse
import concurrent.futures
import os
import shutil
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from studio import config, runner, workflow
from studio import methods as M
from studio import structures as S
from studio.files import data, read_json, write_json

TARGET = os.path.join(ROOT, 'data', 'functional_tests.json')
SETTINGS = {'kpts': [3, 3, 3], 'smearing': 0.01, 'conv': 1e-6, 'fmax': 0.05, 'soc': False, 'spin': False}


def silicon():
    record = next(r for r in data('library') if r['id'] == 'cur-Si-diamond')
    return S.to_dict(S.primitive(S.from_dict(record)))


def trial(functional, engine, structure, timeout=1500):
    """One run through the same path as in the interface -> {ok, gap, seconds, error}."""
    params = dict(SETTINGS, functional=functional, engine=engine, ecut=300 if engine == 'gpaw' else 400, U={})
    request = {'name': functional, 'goal': 'scf', 'structure': structure, 'params': params, 'cores': 1}
    try:
        job, build = workflow.prepare(dict(request, expert=True))
        folder = runner.folder(runner.create(job, build, start=False))
        subprocess.run(
            [sys.executable, '-m', 'studio.runner', folder], cwd=ROOT, timeout=timeout, check=False
        )
    except (ValueError, subprocess.TimeoutExpired) as e:
        return {'ok': False, 'error': str(e)[:300]}
    state = read_json(os.path.join(folder, 'state.json'))
    result = read_json(os.path.join(folder, 'results.json'), {})
    gap = (result.get('gap') or {}).get('gap')
    if state['status'] != 'done' or gap is None:
        error = state.get('error') or {'title': 'no gap in the results'}
        return {'ok': False, 'error': f'{error["title"]}: {error.get("raw", "")}'[:300]}
    return {'ok': True, 'gap': round(gap, 3), 'seconds': round(state['finished'] - state['started'], 1)}


def main():
    a = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    a.add_argument('--engine', default='gpaw,qe,abinit')
    a.add_argument('--only', default='')
    a.add_argument('--jobs', type=int, default=3)
    a = a.parse_args()
    structure = silicon()
    status = config.engines()
    jobs = config.JOBS = tempfile.mkdtemp(prefix='functional-tests-')  # keep the user's list of runs clean
    wanted = set(filter(None, a.only.split(',')))
    todo = [
        (f['id'], e)
        for e in a.engine.split(',')
        for f in M.FUNCTIONALS
        if f[e] and status[e]['ok'] and not f.get('needs_U') and (not wanted or f['id'] in wanted)
    ]
    out = read_json(TARGET, {})
    with concurrent.futures.ThreadPoolExecutor(a.jobs) as pool:
        futures = {pool.submit(trial, f, e, structure): (f, e) for f, e in todo}
        for future in concurrent.futures.as_completed(futures):
            f, e = futures[future]
            out.setdefault(f, {})[e] = r = future.result()
            print(f'{f:14s} {e:7s}', r, flush=True)
            write_json(TARGET, out)
    shutil.rmtree(jobs)
    failed = [k for k in todo if out[k[0]][k[1]]['ok'] is False]
    print(len(todo) - len(failed), 'passed,', len(failed), 'failed', failed)


if __name__ == '__main__':
    main()
