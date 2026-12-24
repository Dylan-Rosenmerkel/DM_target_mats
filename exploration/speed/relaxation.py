"""How many force calculations does a relaxation need, and does a better first guess of the stiffness help?

    python speed/relaxation.py            classical potentials, 8 to 512 atoms (about 10 minutes)
    python speed/relaxation.py --dft      one confirmation with GPAW (about 10 minutes on 4 cores)

In DFT nearly all the time of a relaxation is spent in the forces, so the number of force calls is the cost. Counting
them does not need DFT: classical potentials (EMT for copper, Tersoff for silicon) have realistic stiffness and cost
nothing. Each test removes one atom from a crystal and displaces the others by 0.05 A.

Methods:

BFGS         ASE default: starts from the same stiffness (70 eV/A^2) for every motion
stiff bonds  BFGS that starts from a stiffness guessed for every bond (dft_studio/studio/planewave/bonds.py); used by Studio
line search  BFGS with a line search
FIRE         damped dynamics, no memory of the curvature
preconditioned   L-BFGS that starts from a network of springs between neighbours (Packwood et al., J. Chem. Phys. 144,
             164109 (2016)): it knows that long waves are soft

Results: speed/results/relaxation.json
"""

import argparse
import json
import pathlib
import sys
import time
import warnings

import numpy as np
from ase.build import bulk
from ase.calculators.emt import EMT
from ase.calculators.tersoff import Tersoff, TersoffParameters
from ase.filters import FrechetCellFilter
from ase.optimize import BFGS, FIRE, BFGSLineSearch
from ase.optimize.precon import Exp, PreconLBFGS
from ase.spacegroup import crystal

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'dft_studio'))
from studio.engines.downhill import Downhill  # noqa: E402

FMAX = 0.02
METHODS = {
    'BFGS': lambda at: BFGS(at, logfile=None),
    'BFGS with line search': lambda at: BFGSLineSearch(at, logfile=None),
    'BFGS from stiff bonds': lambda at: Downhill(at, logfile=None),
    'FIRE': lambda at: FIRE(at, logfile=None),
    'Preconditioned L-BFGS': lambda at: PreconLBFGS(at, precon=Exp(A=3), use_armijo=True, logfile=None),
}


def silicon():
    """Tersoff potential for Si, parameters of Phys. Rev. B 39, 5566 (1989): 5.432 A and -4.63 eV per atom."""
    return Tersoff(
        {
            ('Si', 'Si', 'Si'): TersoffParameters(
                A=1830.8,
                B=471.18,
                lambda1=2.4799,
                lambda2=1.7322,
                lambda3=0.0,
                beta=1.1e-6,
                gamma=1.0,
                m=3.0,
                n=0.78734,
                c=1.0039e5,
                d=16.217,
                h=-0.59825,
                R=2.85,
                D=0.15,
            )
        }
    )


CASES = {
    'Cu': (lambda: bulk('Cu', cubic=True), EMT, (2, 3, 4, 5)),
    'Si': (lambda: bulk('Si', cubic=True), silicon, (1, 2, 3, 4)),
}


class Counter:
    """Passes everything on to a calculator and counts the arrangements of atoms it was asked about."""

    def __init__(self, calc):
        self.calc = calc
        self.seen = set()

    def __getattr__(self, name):
        inner = getattr(self.calc, name)
        if name not in ('get_forces', 'get_stress', 'get_potential_energy'):
            return inner

        def ask(atoms=None, *a, **k):
            self.seen.add((atoms.positions.tobytes(), atoms.cell.array.tobytes()))
            return inner(atoms, *a, **k)

        return ask


def damaged(at, seed=0):
    """A vacancy, and every other atom moved by 0.05 A in a random direction."""
    del at[0]
    d = np.random.default_rng(seed).normal(size=(len(at), 3))
    at.positions += 0.05 * d / np.linalg.norm(d, axis=1)[:, None]
    return at


def relax(at, calc, method, steps=400, cell=False):
    """Force calculations until the forces are small. An optimiser that gives up is a result too, not a crash."""
    c = at.calc = Counter(calc)
    t = time.time()
    note = {}
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        try:
            done = bool(METHODS[method](FrechetCellFilter(at) if cell else at).run(fmax=FMAX, steps=steps))
        except RuntimeError as e:
            done, note = False, {'gave_up': str(e)}
    return {
        'force_calls': len(c.seen),
        'converged': done,
        'energy_eV': float(at.get_potential_energy()),
        'fmax_eV_per_A': float(np.linalg.norm(at.get_forces(), axis=1).max()),
        'seconds': round(time.time() - t, 1),
        **note,
    }


def classical(only=''):
    rows = []
    for name, (build, calc, sizes) in CASES.items():
        for n in sizes:
            for method in [only] if only else METHODS:
                runs = [
                    relax(damaged(build().repeat(n), seed), calc(), method)
                    for seed in (range(3) if n < 4 else (0,))
                ]
                rows.append(
                    {
                        'crystal': name,
                        'atoms': len(build()) * n**3 - 1,
                        'method': method,
                        'force_calls': round(float(np.mean([r['force_calls'] for r in runs])), 1),
                        'converged': all(r['converged'] for r in runs),
                        'energy_eV': runs[0]['energy_eV'],
                    }
                )
                print(rows[-1], flush=True)
    return rows


def dft_cases():
    """Name, damaged crystal, k-grid, whether the cell relaxes too."""
    yield 'Silicon with a vacancy', damaged(bulk('Si', cubic=True).repeat((2, 2, 1))), (1, 1, 1), False
    at = bulk('GaAs', 'zincblende', a=5.653, cubic=True)
    at.positions += np.random.default_rng(1).normal(scale=0.04, size=(8, 3))
    at.set_cell(at.cell[:] @ np.diag([1.02, 0.99, 1.01]), scale_atoms=True)
    yield 'Strained GaAs, atoms and cell', at, (2, 2, 2), True
    at = crystal(
        ['Si', 'O'],
        [(0.47, 0, 1 / 3), (0.413, 0.266, 0.214)],
        spacegroup=152,
        cellpar=[4.91 * 1.02, 4.91 * 1.02, 5.40 * 0.98, 90, 90, 120],
    )
    yield 'Strained quartz, atoms and cell', at, (2, 2, 2), True


def dft(only=''):
    """GPAW with PBE: a check that the counts carry over to a calculator whose forces carry some noise."""
    from ase.parallel import parprint
    from gpaw.new.ase_interface import GPAW

    rows = []
    for method in ('BFGS', 'BFGS with line search', 'BFGS from stiff bonds', 'Preconditioned L-BFGS'):
        for name, at, k, cell in dft_cases():
            if (only and only != method) or (cell and method.startswith('Pre')):
                continue  # the preconditioned implementation keeps the cell fixed
            calc = GPAW(
                mode={'name': 'pw', 'ecut': 400 if cell else 250},
                xc='PBE',
                kpts=k,
                symmetry='off',
                convergence={'forces': 0.005},
                txt=None,
            )
            rows.append(
                {'case': name, 'atoms': len(at), 'method': method, **relax(at, calc, method, 80, cell)}
            )
            parprint(rows[-1], flush=True)
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--dft', action='store_true', help='the check with DFT (about 20 minutes on 4 cores)')
    ap.add_argument(
        '--only',
        default='',
        help='only the optimiser with this name; other results are kept',
    )
    a = ap.parse_args()
    path = HERE / 'results' / 'relaxation.json'
    path.parent.mkdir(exist_ok=True)
    data = json.loads(path.read_text()) if path.exists() else {'fmax_eV_per_A': FMAX}
    if a.dft:
        rows = dft(a.only)
        new = {(r['case'], r['method']) for r in rows}
        data['dft'] = [r for r in data.get('dft', []) if (r['case'], r['method']) not in new] + rows
    else:
        rows = classical(a.only)
        new = {r['method'] for r in rows}
        data['classical'] = [r for r in data.get('classical', []) if r['method'] not in new] + rows
    from ase.parallel import world

    if world.rank == 0:
        order = list(METHODS)
        for part in ('classical', 'dft'):  # the first step on the page is the first in this list
            data.get(part, []).sort(
                key=lambda r: (r.get('crystal', r.get('case')), r['atoms'], order.index(r['method']))
            )
        path.write_text(json.dumps(data, indent=1))


if __name__ == '__main__':
    main()
