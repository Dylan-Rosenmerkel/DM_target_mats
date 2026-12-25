"""The attraction between atoms that a gradient functional misses, as a sum over pairs of atoms: D3 of Grimme and others (2010), with the damping of
Becke and Johnson (2011) or with zero damping. It comes from the package dftd3, which GPAW uses as well."""

import numpy as np

ELEMENTS = (  # those that D3 has numbers for
    'H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb '
    'Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu'
).split()
# Bohr: how far the sum over pairs and that over triples go, and how far neighbours count. The package stops the pairs at 60, which misses 0.2 meV
# per atom in silicon; with 95, as in Quantum ESPRESSO, both programs give the same number.
RANGE = 95.0, 40.0, 40.0


def attraction(kind, method, crystal, symbols):
    """(energy, forces [atom, direction]) in Hartree and bohr. kind: 'd3bj' or 'd3zero'. method: the functional that it corrects."""
    try:
        from dftd3 import interface
    except ImportError as e:
        raise RuntimeError(
            'The correction D3 needs the package dftd3 (pip install dftd3, or conda install -c conda-forge dftd3-python).'
        ) from e
    damping = {'d3bj': interface.RationalDampingParam, 'd3zero': interface.ZeroDampingParam}[kind]
    c, numbers = crystal, np.array([ELEMENTS.index(e) + 1 for e in symbols])
    model = interface.DispersionModel(numbers, c.places @ c.cell, c.cell, np.array([True] * 3))
    model.set_realspace_cutoff(*RANGE)
    r = model.get_dispersion(damping(method=method.lower()), grad=True)
    return float(r['energy']), -np.array(r['gradient'])
