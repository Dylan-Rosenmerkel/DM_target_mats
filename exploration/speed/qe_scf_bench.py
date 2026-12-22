"""How fast can one Quantum ESPRESSO ground state be made on this machine, at an unchanged answer?

    python speed/qe_scf_bench.py heavy|large [--only TEXT] [--repeat 2] [--bin DIR] [--work DIR]

Two systems that stress different parts of the program:

heavy   SrSn2As2, 5 atoms, spin-orbit coupling, many k-points: the project's own workhorse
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
        'ecut': 50,
        'k': 4,
        'coarse_k': 2,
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


def run(work, tag, text, bin_dir, np=4, nk=1, omp=1):
    """One pw.x run; wall time, energy, steps and QE's own memory estimate."""
    (work / f'{tag}.in').write_text(text)
    env = {**os.environ, 'OMP_NUM_THREADS': str(omp), 'OPENBLAS_NUM_THREADS': str(omp)}
    pw = str(pathlib.Path(bin_dir) / 'pw.x') if bin_dir else 'pw.x'
    cmd = ['mpirun', '--allow-run-as-root', '--bind-to', 'none', '-np', str(np), pw]
    cmd += ['-nk', str(nk), '-in', f'{tag}.in']
    t = time.time()
    with open(work / f'{tag}.out', 'w') as out:
        rc = subprocess.run(cmd, stdout=out, stderr=subprocess.STDOUT, cwd=work, env=env).returncode
    t = time.time() - t
    o = (work / f'{tag}.out').read_text(errors='replace')
    energy = re.findall(r'^!.*=\s*(\S+) Ry', o, re.M)
    steps = re.findall(r'convergence has been achieved in\s+(\d+)', o)
    memory = re.findall(r'Estimated total dynamical RAM >\s*(\S+ \S+)', o)
    return {
        'wall_s': round(t, 1),
        'ok': rc == 0 and bool(energy) and bool(steps),
        'energy_Ry': float(energy[-1]) if energy else None,
        'steps': int(steps[-1]) if steps else None,
        'memory': memory[-1] if memory else None,
    }


def best_of(repeat, work, job):
    """Fastest of a few identical runs (the others were disturbed by something); a failure ends the series."""
    best = None
    for _ in range(repeat):
        shutil.rmtree(work / 'tmp', ignore_errors=True)
        d = job()
        if not d['ok']:
            return d
        if best is None or d['wall_s'] < best['wall_s']:
            best = d
    return best


def ladder(s, work, bin_dir):
    """Converge the density on a coarse k-grid, then start the target grid from it."""
    first = run(work, 'coarse', pw_input(s, s['coarse_k'], conv=1e-7), bin_dir, nk=4)
    d = run(work, 'fine', pw_input(s, s['k'], startpot='file'), bin_dir, nk=4)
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
    ap.add_argument('--only', default='', help='run only variants whose name contains this text')
    ap.add_argument('--repeat', type=int, default=2)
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
            **{k: v for k, v in par.items() if k in ('np', 'nk', 'omp')},
        )
        for name, (par, el) in VARIANTS[a.system].items()
    }
    if s['coarse_k']:
        jobs['4 pools, density from a coarse k-grid first'] = lambda: ladder(s, work, a.bin)
    base = None
    for name, job in jobs.items():
        if a.only not in name:
            continue
        d = best_of(a.repeat, work, job)
        base = base or runs.get(next(iter(jobs))) or d
        if d['ok'] and base['ok']:
            d['dE_per_atom_Ry'] = abs(d['energy_Ry'] - base['energy_Ry']) / len(s['atoms'])
            d['same_answer'] = d['dE_per_atom_Ry'] < TOLERANCE
            d['speedup'] = round(base['wall_s'] / d['wall_s'], 2)
        runs[name] = d
        print(f'{name:48s}', d, flush=True)
        result.write_text(json.dumps(data, indent=1) + '\n')


if __name__ == '__main__':
    main()
