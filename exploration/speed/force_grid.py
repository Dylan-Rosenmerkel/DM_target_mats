"""How dense must the k-point grid be for the forces on displaced atoms (vibrations, defects)?

    python speed/force_grid.py Si 2,3,4,5,6      one crystal, cubic cell of 8 atoms (Al: 4), grids n x n x n -> results/force_grid.json

The densest grid is the reference. Used by dft_studio/studio/advisor.py (`spacing_factor`).
"""

import json
import os
import sys

import numpy as np

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results', 'force_grid.json')
CRYSTALS = {'Si': ('diamond', 5.431), 'GaAs': ('zincblende', 5.653), 'Al': ('fcc', 4.05)}


def forces(name, n):
    """Forces (eV/A) with the first atom 0.02 A off its site; the small net force of the real-space grid is removed."""
    from ase.build import bulk
    from gpaw import PW, FermiDirac
    from gpaw.new.ase_interface import GPAW

    atoms = bulk(name, *CRYSTALS[name], cubic=True)
    atoms.positions[0, 0] += 0.02
    atoms.calc = GPAW(
        mode=PW(400),
        xc='PBE',
        kpts=(n, n, n),
        occupations=FermiDirac(0.05 if name == 'Al' else 0.01),
        convergence={'forces': 1e-4},
        txt=None,
    )
    f = atoms.get_forces()
    return f - f.mean(axis=0)


def main(name, grids):
    F = [forces(name, n) for n in grids]
    push = abs(F[-1][0, 0])
    rows = [
        {
            'n': n,
            'spacing_1_A': 2 * np.pi / CRYSTALS[name][1] / n,
            'max_error_meV_A': 1000 * float(np.abs(f - F[-1]).max()),
            'percent_of_restoring_force': 100 * float(np.abs(f - F[-1]).max() / push),
        }
        for n, f in zip(grids, F)
    ]
    for r in rows:
        print(name, *(f'{k} {v:.3g}' for k, v in r.items()))
    return rows


if __name__ == '__main__':
    crystal = sys.argv[1]
    rows = main(crystal, [int(x) for x in sys.argv[2].split(',')])
    data = {}
    if os.path.exists(OUT):
        with open(OUT) as f:
            data = json.load(f)
    data[crystal] = rows
    with open(OUT, 'w') as f:
        json.dump(data, f, indent=1)
