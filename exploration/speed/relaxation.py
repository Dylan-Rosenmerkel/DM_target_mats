"""How many force calculations does a relaxation need, and does a better first guess of the stiffness help?

    python speed/relaxation.py            classical potentials, 8 to 512 atoms (about 10 minutes)
    python speed/relaxation.py --dft      nine crystals, layers and molecules with GPAW (about an hour on 4 cores)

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
from ase.build import bulk, graphene, molecule, mx2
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


def shaken(at, d=0.05, vacuum=None):
    """Every atom off its place by about d (A). `vacuum`: empty space on every side of what is not periodic."""
    at = at.copy()
    if vacuum:
        at.center(vacuum=vacuum, axis=[a for a in range(3) if not at.pbc[a]])
    at.pbc = True
    at.positions += np.random.default_rng(1).normal(scale=d, size=at.positions.shape)
    return at


def quartz(a=4.91, c=5.40):
    where = [(0.47, 0, 1 / 3), (0.413, 0.266, 0.214)]
    return crystal(['Si', 'O'], where, spacegroup=152, cellpar=[a, a, c, 90, 90, 120])


def dft_cases():
    """Name, damaged crystal, k-grid, cutoff (eV), whether the cell relaxes too. Then the stress must be right, and oxygen needs 900 eV for that: at 400 eV
    tens of GPa are missing, and quartz collapses."""
    yield 'Silicon with a vacancy', damaged(bulk('Si', cubic=True).repeat((2, 2, 1))), (1, 1, 1), 250, False
    at = shaken(bulk('GaAs', 'zincblende', a=5.653, cubic=True), 0.04)
    at.set_cell(at.cell[:] @ np.diag([1.02, 0.99, 1.01]), scale_atoms=True)
    yield 'Strained GaAs, atoms and cell', at, (2, 2, 2), 400, True
    yield (
        'Strained quartz, atoms and cell',
        shaken(quartz(4.91 * 1.02, 5.40 * 0.98), 0.02),
        (2, 2, 2),
        900,
        True,
    )
    yield 'Quartz', shaken(quartz()), (2, 2, 2), 400, False
    rutile = crystal(
        ['Ti', 'O'], [(0, 0, 0), (0.305, 0.305, 0)], spacegroup=136, cellpar=[4.59, 4.59, 2.96, 90, 90, 90]
    )
    yield 'Rutile', shaken(rutile.repeat((1, 1, 2))), (2, 2, 2), 400, False
    yield 'Graphene', shaken(graphene(size=(2, 2, 1)), vacuum=4), (3, 3, 1), 400, False
    layer = mx2('MoS2', size=(2, 2, 1))
    del layer[1]
    yield 'MoS2 layer without one S atom', shaken(layer, vacuum=5), (2, 2, 1), 400, False
    yield 'Benzene', shaken(molecule('C6H6'), vacuum=3.5), (1, 1, 1), 400, False
    yield 'Ethanol', shaken(molecule('CH3CH2OH'), vacuum=3.5), (1, 1, 1), 400, False


def dft(only='', cases=''):
    """GPAW with PBE: a check that the counts carry over to a calculator whose forces carry some noise. Gives one row after the other."""
    from gpaw.new.ase_interface import GPAW

    for name, at, k, ecut, cell in dft_cases():
        for method in ('BFGS from stiff bonds', 'BFGS with line search', 'BFGS'):
            if (only and only != method) or cases not in name:
                continue
            calc = GPAW(
                mode={'name': 'pw', 'ecut': ecut},
                xc='PBE',
                kpts={'size': k, 'gamma': True},
                symmetry='off',
                convergence={'density': 1e-5},
                txt=None,
            )
            yield {
                'case': name,
                'atoms': len(at),
                'method': method,
                **relax(at.copy(), calc, method, 80, cell),
            }


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--dft', action='store_true', help='the check with DFT (about an hour on 4 cores)')
    ap.add_argument(
        '--only',
        default='',
        help='only the optimiser with this name; other results are kept',
    )
    ap.add_argument('--case', default='', help='only the DFT cases with this in their name')
    a = ap.parse_args()
    if a.dft:
        for row in dft(a.only, a.case):
            keep('dft', [row])
    else:
        keep('classical', classical(a.only))


def keep(part, rows):
    """Put the rows into the file, in place of older ones of the same crystal and method."""
    from ase.parallel import world

    if world.rank:
        return
    path = HERE / 'results' / 'relaxation.json'
    path.parent.mkdir(exist_ok=True)
    data = json.loads(path.read_text()) if path.exists() else {'fmax_eV_per_A': FMAX}

    def key(r):
        return r.get('crystal', r.get('case')), r['atoms'], list(METHODS).index(r['method'])

    rows_now = {key(r): r for r in data.get(part, [])} | {key(r): r for r in rows}
    data[part] = [rows_now[k] for k in sorted(rows_now)]
    path.write_text(json.dumps(data, indent=1))
    for r in rows:
        print(r, flush=True)


if __name__ == '__main__':
    main()
