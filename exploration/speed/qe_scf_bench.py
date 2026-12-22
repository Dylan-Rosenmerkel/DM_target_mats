"""How fast can one Quantum ESPRESSO ground state be made on this machine, at an unchanged answer?

    python speed/qe_scf_bench.py heavy|large [--only TEXT] [--repeat 2] [--bin DIR] [--work DIR]

Two systems that stress different parts of the program:

heavy   SrSn2As2, 5 atoms, spin-orbit coupling, several k-points: the project's own workhorse (coarse grid and low cutoff,
        so that twelve variants fit in a quarter of an hour)
large   Si64, one k-point, no spin-orbit coupling: a defect or interface sized cell

Every variant changes one thing with respect to the baseline and must reproduce its total energy. Results go to
speed/results/qe_scf_<system>.json. Wall times are for the machine that ran it; only the ratios carry over, and only
roughly.
"""

import argparse
import json
import os
import pathlib
import re
import shutil
import subprocess
import time

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parents[1]
MASS = {'Sr': 87.62, 'Sn': 118.71, 'As': 74.922, 'Si': 28.085}
TOLERANCE = 2e-6  # Ry per atom: what the energy of a variant may differ from the baseline


def heavy():
    """SrSn2As2 in its measured structure (R-3m, COD 1008468)."""
    import spglib
    from ase import Atoms
    from ase.io import read

    at = read(REPO / 'dft/SrSn2As2/COD_1008468.cif')
    cell, p, n = spglib.standardize_cell(
        (at.cell[:], at.get_scaled_positions(), at.numbers), to_primitive=True, symprec=1e-2
    )
    return {
        'name': 'SrSn2As2, 5 atoms, PBE with spin-orbit coupling',
        'atoms': Atoms(numbers=n, scaled_positions=p, cell=cell, pbc=True),
        'pseudo_dir': REPO / 'dft/SrSn2As2/pseudo',
        'pseudo': {'Sr': 'Sr-sp_r.upf', 'Sn': 'Sn-d_r.upf', 'As': 'As-d_r.upf'},
        'system': "noncolin=.true., lspinorb=.true., occupations='smearing', smearing='mv', degauss=0.005",
        'ecut': 40,
        'k': 2,
        'coarse_k': 1,
    }


def large():
    """64 Si atoms, slightly displaced so that no symmetry is left (as around a defect)."""
    from ase.build import bulk

    at = bulk('Si', 'diamond', a=5.431, cubic=True).repeat(2)
    at.rattle(0.02, seed=1)
    return {
        'name': 'Si64, no symmetry, PBE',
        'atoms': at,
        'pseudo_dir': REPO / 'dft/Si_epw/pseudo',
        'pseudo': {'Si': 'Si_ONCV_PBE-1.0.upf'},
        'system': "occupations='fixed'",
        'ecut': 40,
        'k': 1,
        'coarse_k': None,
    }


SYSTEMS = {'heavy': heavy, 'large': large}
# name: (parallel settings, extra &electrons entries). np = processes, nk = k-point pools, omp = threads
VARIANTS = {
    'heavy': {
        'Baseline: 4 processes, no pools': ({}, ''),
        '2 k-point pools': ({'nk': 2}, ''),
        '4 k-point pools': ({'nk': 4}, ''),
        '2 processes with 2 threads': ({'np': 2, 'omp': 2}, ''),
        '4 threads, one process': ({'np': 1, 'omp': 4}, ''),
        '4 pools, mixing 0.3 instead of 0.7': ({'nk': 4}, 'mixing_beta=0.3'),
        '4 pools, local Thomas-Fermi mixing': ({'nk': 4}, "mixing_mode='local-TF'"),
        '4 pools, conjugate gradients': ({'nk': 4}, "diagonalization='cg'"),
        '4 pools, ParO solver': ({'nk': 4}, "diagonalization='paro'"),
        '4 pools, RMM-DIIS solver': ({'nk': 4}, "diagonalization='rmm-davidson'"),
        '4 pools, Davidson with a larger subspace': ({'nk': 4}, 'diago_david_ndim=4'),
    },
    'large': {
        'Baseline: 4 processes, no pools': ({}, ''),
        '2 processes with 2 threads': ({'np': 2, 'omp': 2}, ''),
        '4 threads, one process': ({'np': 1, 'omp': 4}, ''),
        'Mixing 0.3 instead of 0.7': ({}, 'mixing_beta=0.3'),
        'Conjugate gradients': ({}, "diagonalization='cg'"),
        'ParO solver': ({}, "diagonalization='paro'"),
        'RMM-DIIS solver': ({}, "diagonalization='rmm-davidson'"),
        'Davidson with a larger subspace': ({}, 'diago_david_ndim=4'),
        'Real-space projectors': ({}, 'real_space=.true.'),
        'Gamma-point tricks (real wave functions)': ({'gamma': True}, ''),
    },
}


def pw_input(s, k, electrons='', startpot='atomic', conv=1e-9, gamma=False):
    at = s['atoms']
    kinds = sorted(set(at.get_chemical_symbols()), key=at.get_chemical_symbols().index)
    lines = [
        '&control',
        f" calculation='scf', prefix='b', outdir='./tmp', pseudo_dir='{s['pseudo_dir']}', disk_io='low'",
        '/',
        '&system',
        f' ibrav=0, nat={len(at)}, ntyp={len(kinds)}, ecutwfc={s["ecut"]}, {s["system"]}',
        '/',
        '&electrons',
        f" conv_thr={conv:.0e}, electron_maxstep=100, startingpot='{startpot}'".replace('e-', 'd-'),
        *([' ' + electrons] if electrons else []),
        '/',
        'ATOMIC_SPECIES',
        *(f' {e} {MASS[e]} {s["pseudo"][e]}' for e in kinds),
        'CELL_PARAMETERS angstrom',
        *(' {:.10f} {:.10f} {:.10f}'.format(*v) for v in at.cell[:]),
        'ATOMIC_POSITIONS crystal',
        *(
            ' {} {:.10f} {:.10f} {:.10f}'.format(e, *p)
            for e, p in zip(at.get_chemical_symbols(), at.get_scaled_positions())
        ),
        *(['K_POINTS gamma'] if gamma else ['K_POINTS automatic', f' {k} {k} {k} 0 0 0']),
    ]
    return '\n'.join(lines) + '\n'


def run(work, tag, text, bin_dir, limit, np=4, nk=1, omp=1):
    """One pw.x run; wall time, energy, steps and QE's own memory estimate. It is stopped after `limit` seconds."""
    (work / f'{tag}.in').write_text(text)
    env = {**os.environ, 'OMP_NUM_THREADS': str(omp), 'OPENBLAS_NUM_THREADS': str(omp)}
    pw = str(pathlib.Path(bin_dir) / 'pw.x') if bin_dir else 'pw.x'
    cmd = ['mpirun', '--allow-run-as-root', '--bind-to', 'none', '-np', str(np), pw]
    cmd += ['-nk', str(nk), '-in', f'{tag}.in']
    t = time.time()
    with open(work / f'{tag}.out', 'w') as out:
        job = subprocess.Popen(cmd, stdout=out, stderr=subprocess.STDOUT, cwd=work, env=env)
        try:
            rc = job.wait(limit)
        except subprocess.TimeoutExpired:
            job.terminate()  # mpirun passes this on to its processes
            job.wait()
            return {'wall_s': float(limit), 'ok': False, 'note': f'stopped after {limit:g} s'}
    t = time.time() - t
    o = (work / f'{tag}.out').read_text(errors='replace')
    energy = re.findall(r'^!.*=\s*(\S+) Ry', o, re.M)
    steps = re.findall(r'convergence has been achieved in\s+(\d+)', o)
    memory = re.findall(r'Estimated total dynamical RAM >\s*(\S+ \S+)', o)
    if rc:
        crash = work / 'CRASH'  # Quantum ESPRESSO explains itself in this file
        error = re.findall(r'error # .*\n(.*)', crash.read_text(errors='replace')) if crash.exists() else []
        crash.unlink(missing_ok=True)
        note = error[-1].strip() if error else 'ended with an error'
        return {'wall_s': round(t, 1), 'ok': False, 'note': note}
    return {
        'wall_s': round(t, 1),
        'ok': rc == 0 and bool(energy) and bool(steps),
        'energy_Ry': float(energy[-1]) if energy else None,
        'steps': int(steps[-1]) if steps else None,
        'memory': memory[-1] if memory else None,
    }


def ladder(s, work, bin_dir, limit):
    """Converge the density on a coarse k-grid, then start the target grid from it."""
    # no pools here: with more pools than k-points Quantum ESPRESSO leaves processes idle
    first = run(work, 'coarse', pw_input(s, s['coarse_k'], conv=1e-7), bin_dir, limit)
    d = run(work, 'fine', pw_input(s, s['k'], startpot='file'), bin_dir, limit, nk=4)
    d['wall_s'] = round(d['wall_s'] + first['wall_s'], 1)
    d['coarse_s'] = first['wall_s']
    return d


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('system', choices=SYSTEMS)
    ap.add_argument(
        '--bin', default=os.environ.get('QE_BIN', ''), help='folder with pw.x (default: $QE_BIN or PATH)'
    )
    ap.add_argument(
        '--work', type=pathlib.Path, default=pathlib.Path(os.environ.get('TMPDIR', '/tmp')) / 'qe_bench'
    )
    ap.add_argument('--only', default='', help='run only variants whose name matches this regular expression')
    ap.add_argument('--repeat', type=int, default=2, help='rounds; the fastest time of each variant counts')
    ap.add_argument('--limit', type=float, default=400, help='stop a run after this many seconds')
    a = ap.parse_args()
    s = SYSTEMS[a.system]()
    work = a.work / a.system
    work.mkdir(parents=True, exist_ok=True)
    result = HERE / 'results' / f'qe_scf_{a.system}.json'
    result.parent.mkdir(exist_ok=True)
    data = json.loads(result.read_text()) if result.exists() and a.only else {}
    data.update(system=s['name'], ecut_Ry=s['ecut'], k=s['k'], cores=4, repeat=a.repeat)
    runs = data.setdefault('runs', {})
    jobs = {
        name: lambda par=par, el=el: run(
            work,
            'run',
            pw_input(s, s['k'], el, gamma=par.get('gamma', False)),
            a.bin,
            a.limit,
            **{k: v for k, v in par.items() if k in ('np', 'nk', 'omp')},
        )
        for name, (par, el) in VARIANTS[a.system].items()
    }
    if s['coarse_k']:
        jobs['4 pools, density from a coarse k-grid first'] = lambda: ladder(s, work, a.bin, a.limit)
    first = next(iter(jobs))
    chosen = [n for n in jobs if n == first or re.search(a.only, n)]
    for name in chosen:
        runs.pop(name, None)
    # In rounds, so that a slow spell of the machine hits every variant and not just one.
    for k in range(a.repeat):
        for name in chosen:
            old = runs.get(name)
            if old and not old['ok']:
                continue
            shutil.rmtree(work / 'tmp', ignore_errors=True)
            d = jobs[name]()
            times = (old or {}).get('all_s', []) + [d['wall_s']]
            if d['ok']:
                runs[name] = {**d, 'wall_s': min(times), 'all_s': times}
            else:
                runs[name] = d
            print(f'{k + 1}  {name:48s}', runs[name], flush=True)
            for r in runs.values():
                if r['ok'] and runs[first]['ok']:
                    r['dE_per_atom_Ry'] = abs(r['energy_Ry'] - runs[first]['energy_Ry']) / len(s['atoms'])
                    r['same_answer'] = r['dE_per_atom_Ry'] < TOLERANCE
                    r['speedup'] = round(runs[first]['wall_s'] / r['wall_s'], 2)
            result.write_text(json.dumps(data, indent=1) + '\n')


if __name__ == '__main__':
    main()
