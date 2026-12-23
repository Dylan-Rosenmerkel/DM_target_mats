"""Test of data/scattering_factors.json, the X-ray form factors behind the powder patterns, against atoms computed from scratch.

The table has eight numbers per element, copied from print long ago; a misread digit is easy to miss. (Tin had one: 2.118 for 2.778.) Here every
atom is solved with GPAW's radial program (scalar-relativistic LDA) and its density is transformed. Both must agree within a few percent of the
number of electrons for all angles that a powder pattern reaches.

    python data/check_scattering_factors.py        half a minute; prints the worst elements"""

import json
import os
from multiprocessing import Pool

import numpy as np
from ase.data import atomic_numbers, chemical_symbols
from gpaw import ConvergenceError
from gpaw.atom.all_electron import AllElectron

HERE = os.path.dirname(os.path.abspath(__file__))
BOHR = 0.529177210903
S = np.linspace(0, 0.8, 17)  # sin(theta) / wavelength, 1/A


class Atom(AllElectron):
    """GPAW's radial atom with a choice of the starting guess: some heavy atoms only converge from a tighter or a looser one."""

    start = 2.0

    def initialize_wave_functions(self):
        for l, e, u in zip(self.l_j, self.e_j, self.u_j):
            u[:] = self.r ** (1 + l) * np.exp(-np.sqrt(self.start * -e) * self.r)
            u /= np.sqrt(np.dot(u**2, self.dr))


def solve(symbol):
    for start in (2.0, 4.0, 3.0, 2.5, 5.0, 6.0, 8.0):
        a = Atom(symbol, txt=None)
        a.start = start
        try:
            a.run()
            return a
        except (ConvergenceError, RuntimeError, TypeError, IndexError):  # all mean that it did not converge
            continue
    raise ValueError(f'{symbol}: the atom did not converge')


def computed(symbol):
    a = solve(symbol)
    rho = np.array(a.f_j) @ a.u_j**2
    return np.array([(rho * np.sinc(4 * s * a.r * BOHR) * a.dr).sum() for s in S])


def tabulated(symbol):
    """The same formula as tools.xrd()."""
    with open(os.path.join(HERE, 'scattering_factors.json')) as f:
        a, b = np.array(json.load(f)[symbol]).T
    return atomic_numbers[symbol] - 41.78214 * S**2 * (a * np.exp(-b * S[:, None] ** 2)).sum(1)


def difference(symbol):
    """Largest difference as a share of the electrons."""
    return float(np.abs(computed(symbol) - tabulated(symbol)).max() / atomic_numbers[symbol])


if __name__ == '__main__':
    with open(os.path.join(HERE, 'scattering_factors.json')) as f:
        L = sorted((e for e in json.load(f) if e in chemical_symbols[:95]), key=atomic_numbers.get)
    with Pool() as pool:
        worst = sorted(zip(pool.map(difference, L, chunksize=1), L), reverse=True)
    print(len(L), 'elements. Largest differences:', ', '.join(f'{e} {100 * d:.1f} %' for d, e in worst[:8]))
