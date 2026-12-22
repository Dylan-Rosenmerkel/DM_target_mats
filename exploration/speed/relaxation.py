"""How many force calculations does a relaxation need, and does a better first guess of the stiffness help?

    python speed/relaxation.py            classical potentials, 8 to 512 atoms (about 10 minutes)
    python speed/relaxation.py --dft      one confirmation with GPAW (about 10 minutes on 4 cores)

In DFT nearly all the time of a relaxation is spent in the forces, so the number of force calls is the cost. Counting
them does not need DFT: classical potentials (EMT for copper, Tersoff for silicon) have realistic stiffness and cost
nothing. Each test removes one atom from a crystal and displaces the others by 0.05 A.

Methods:

BFGS         ASE default, used by Studio: starts from the same stiffness (70 eV/A^2) for every motion
line search  BFGS with a line search
FIRE         damped dynamics, no memory of the curvature
preconditioned   L-BFGS that starts from a network of springs between neighbours (Packwood et al., J. Chem. Phys. 144,
             164109 (2016)): it knows that long waves are soft

Results: speed/results/relaxation.json
"""

import argparse
import json
import pathlib
import time
import warnings

import numpy as np
from ase.build import bulk
from ase.calculators.emt import EMT
from ase.calculators.tersoff import Tersoff, TersoffParameters
from ase.optimize import BFGS, FIRE, BFGSLineSearch
from ase.optimize.precon import Exp, PreconLBFGS

HERE = pathlib.Path(__file__).resolve().parent
FMAX = 0.02
METHODS = {
    'BFGS': lambda at: BFGS(at, logfile=None),
    'BFGS with line search': lambda at: BFGSLineSearch(at, logfile=None),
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
    """Wraps a calculator and counts how often forces are really computed."""

    def __init__(self, calc):
        self.calls = 0
        inner = calc.calculate

        def calculate(*a, **k):
            self.calls += 1
            return inner(*a, **k)

        calc.calculate = calculate


def damaged(at, seed=0):
    """A vacancy, and every other atom moved by 0.05 A in a random direction."""
    del at[0]
    d = np.random.default_rng(seed).normal(size=(len(at), 3))
    at.positions += 0.05 * d / np.linalg.norm(d, axis=1)[:, None]
    return at


def relax(at, calc, method, steps=400):
    c = Counter(calc)
    at.calc = calc
    t = time.time()
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        done = bool(METHODS[method](at).run(fmax=FMAX, steps=steps))
    return {
        'force_calls': c.calls,
        'converged': done,
        'energy_eV': float(at.get_potential_energy()),
        'seconds': round(time.time() - t, 1),
    }


def classical():
    rows = []
    for name, (build, calc, sizes) in CASES.items():
        for n in sizes:
            for method in METHODS:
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


def dft():
    """31 Si atoms around a vacancy, GPAW with PBE, Gamma point only: a check that the counts carry over."""
    from gpaw.new.ase_interface import GPAW

    rows = []
    for method in ('BFGS', 'Preconditioned L-BFGS'):
        at = damaged(bulk('Si', cubic=True).repeat((2, 2, 1)))
        calc = GPAW(mode={'name': 'pw', 'ecut': 250}, xc='PBE', kpts=(1, 1, 2), symmetry='off', txt=None)
        rows.append({'atoms': len(at), 'method': method, **relax(at, calc, method, 80)})
        print(rows[-1], flush=True)
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--dft', action='store_true')
    a = ap.parse_args()
    path = HERE / 'results' / 'relaxation.json'
    path.parent.mkdir(exist_ok=True)
    data = json.loads(path.read_text()) if path.exists() else {'fmax_eV_per_A': FMAX}
    data['dft' if a.dft else 'classical'] = dft() if a.dft else classical()
    from ase.parallel import world

    if world.rank == 0:
        path.write_text(json.dumps(data, indent=1))


if __name__ == '__main__':
    main()
