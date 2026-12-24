"""Density of all electrons of the free atoms H to Lr -> data/atoms.json. For the charge of an atom in a crystal (charges.py), which needs the
inner electrons that a pseudopotential leaves out, only to find where one atom ends and the next begins.

Spherical atoms without spin, PBE, scalar relativistic, from the atomic solver of GPAW. Needs GPAW.

The file: 'r' (Angstrom) and for each element the electrons per Angstrom of radius, 4 pi r^2 n(r), whose integral is the atomic number."""

import io
import json
import os

import numpy as np
from ase.data import chemical_symbols
from ase.units import Bohr
from gpaw.atom.aeatom import AllElectronAtom
from gpaw.atom.configurations import configurations

HERE = os.path.dirname(os.path.abspath(__file__))
R = np.geomspace(0.01, 5, 90)


def shells(symbol):
    a = AllElectronAtom(symbol, xc='PBE', log=io.StringIO())
    a.run()
    n = a.n_sg.sum(axis=0)
    electrons = a.rgd.integrate(n)
    assert abs(electrons - a.Z) < 1e-3 * a.Z, (symbol, electrons)
    r = a.rgd.r_g
    return np.interp(R / Bohr, r, 4 * np.pi * r**2 * n) / Bohr


if __name__ == '__main__':
    out = {'r': [float(f'{x:.5g}') for x in R]}
    for e in chemical_symbols[1:104]:
        if e in configurations:
            try:
                out[e] = [float(f'{x:.4g}') for x in shells(e)]
            except (AssertionError, RuntimeError, ValueError) as problem:
                print(e, type(problem).__name__, problem)
    with open(os.path.join(HERE, 'atoms.json'), 'w') as f:
        json.dump(out, f, separators=(',', ':'))
    print(len(out) - 1, 'atoms')
