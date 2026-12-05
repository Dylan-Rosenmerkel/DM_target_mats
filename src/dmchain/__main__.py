"""dmchain CLI.  python -m dmchain run SPEC [--only s1,s2] [--force s1,...]    python -m dmchain status SPEC
MPI stages (response) are launched as `mpiexec -n <run.cores> gpaw python -m dmchain _stage <stage> SPEC`."""
try:                                   # machine settings: $DMT_MPIRUN etc. (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand, MPIRUN as DMT_MPIRUN
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..'))
    from dmtargets.paths import expand as dmt_expand, MPIRUN as DMT_MPIRUN
import argparse
import shlex
import json
import os, time
import shutil
import subprocess
import sys

from . import spec as S
from .stages import STAGES, DEPENDS, MPI_STAGES, OPTIONAL, RUN, resolve_gap_target

# stages that only (re)decide the response gap target: running them marks the downstream stages stale only if that target changes
SOFT = {'assess', 'gw'}


def _gap_or_none(spec):
    try:
        return resolve_gap_target(spec, S.workspace(spec))
    except Exception:                                        # noqa: BLE001  (no validation.json yet, assess pending, ...)
        return None


def _marker(ws, st):
    return os.path.join(ws, f'.done_{st}.json')


def status(spec):
    ws = S.workspace(spec); rows = []
    for st in STAGES:
        h = S.section_hash(spec, *DEPENDS[st]); m = _marker(ws, st)
        if os.path.exists(m):
            d = json.load(open(m)); rows.append((st, 'done' if d['hash'] == h else 'STALE (spec changed)', d.get('outputs')))
        else:
            rows.append((st, 'pending', None))
    return ws, rows


def run_stage_inproc(spec, st):
    ws = S.workspace(spec)
    outputs = RUN[st](spec, ws)
    try:
        from gpaw.mpi import world
        master = world.rank == 0
    except ImportError:
        master = True
    if master:
        json.dump({'stage': st, 'hash': S.section_hash(spec, *DEPENDS[st]), 'outputs': outputs}, open(_marker(ws, st), 'w'), indent=1)


def main():
    ap = argparse.ArgumentParser(prog='dmchain')
    ap.add_argument('cmd', choices=['run', 'status', '_stage']); ap.add_argument('arg1'); ap.add_argument('arg2', nargs='?')
    ap.add_argument('--only', default=''); ap.add_argument('--force', default='')
    a = ap.parse_args()
    if a.cmd == '_stage':                                   # internal: one stage in this (possibly MPI) process
        run_stage_inproc(S.load(a.arg2), a.arg1); return
    spec = S.load(a.arg1)
    if a.cmd == 'status':
        ws, rows = status(spec)
        print(f'workspace {ws}')
        for st, s, o in rows:
            print(f'  {st:11s} {s:22s} {o or ""}')
        return
    only = [s for s in a.only.split(',') if s] or STAGES
    force = set(s for s in a.force.split(',') if s)
    ws, rows = status(spec); state = {st: s for st, s, _ in rows}
    stale = False
    for st in STAGES:
        if st not in only:
            continue
        if st in OPTIONAL and not spec[st].get('enabled'):
            print(f'[dmchain] {st}: disabled in spec'); continue
        if state[st] == 'done' and st not in force and not stale:
            print(f'[dmchain] {st}: up to date'); continue
        gap0 = _gap_or_none(spec) if st in SOFT and not stale else None
        if st not in SOFT or stale:
            stale = True                                    # everything downstream of a rerun stage reruns too
        print(f'[dmchain] {st}: running', flush=True)
        if st in MPI_STAGES:
            n = str((spec['run'].get('stage_cores') or {}).get(st, spec['run']['cores']))   # e.g. {response: 2}: fewer ranks, less memory
            env = {**os.environ, 'PYTHONPATH': os.path.join(S.REPO, 'src') + os.pathsep + os.environ.get('PYTHONPATH', ''), 'OMP_NUM_THREADS': '1',
                   'DMT_Q_PER_PROCESS': str(spec['run'].get('q_per_process', 0))}   # not hashed (run.*)
            cmd = [*shlex.split(DMT_MPIRUN), '-n', n, 'gpaw', 'python', '-m', 'dmchain', '_stage', st, spec['_path']]
            attempt = 0                                     # exit 137 = OOM kill (memory grows over long BFGS runs): retry in a fresh
            while True:                                     # process; restartable stages (autorelax, response per q) resume from their files
                t0 = time.time()
                rc = subprocess.run(cmd, env=env).returncode
                if rc == 75:                                # response exits after run.q_per_process q (all saved): fresh process
                    continue
                if rc != 137:
                    break
                if time.time() - t0 > 1800:                 # ran >30 min before the kill: it made progress, so do not count it
                    attempt = 0
                attempt += 1
                if attempt > 7:
                    break
                print(f'[dmchain] {st}: killed (exit 137, out of memory), retry {attempt}/7 in a fresh process', flush=True)
            if rc:
                raise subprocess.CalledProcessError(rc, cmd)
        else:
            run_stage_inproc(spec, st)
        if st in SOFT and not stale:
            gap1 = _gap_or_none(spec)
            if gap1 != gap0:
                print(f'[dmchain] {st}: gap target {gap0} -> {gap1} eV: downstream stages rerun', flush=True)
                stale = True
    if spec['run'].get('repo_copy'):                        # small outputs into the repository (data/dmchain/<material>/<tag>/)
        dst = os.path.join(S.REPO, 'data', 'dmchain', spec['name'], spec['run']['tag']); os.makedirs(dst, exist_ok=True)
        for f in os.listdir(ws):
            # + ionization tables and the cached DOS (2026-11-17: a fresh container lost ~/work; without these the ionization stage,
            # and with it every limit, had to be recomputed from a new GPAW DOS run)
            if (f.endswith(('.json', '.mrp.h5')) or f.startswith(('.done_', 'ionization_table'))
                    or (f.startswith('dos_') and f.endswith('_x.npz'))):
                shutil.copy2(os.path.join(ws, f), dst)
        if os.path.isdir(os.path.join(ws, 'ccdarksens')):
            for f in ('scan_config_fragment.json', f"{spec['name']}.card.json"):
                p = os.path.join(ws, 'ccdarksens', f)
                if os.path.exists(p):
                    shutil.copy2(p, dst)
        print(f'[dmchain] small outputs copied to {os.path.relpath(dst, S.REPO)}')


if __name__ == '__main__':
    main()
