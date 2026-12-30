"""What kind of crystal it is: a solid, layers, separate molecules or an open framework; where its cell is empty; which atoms may carry moments."""

import math

import numpy as np

from . import methods as M
from . import structures as S
from . import tools as T
from .planewave.bonds import NONMETAL

# The crystals of these fall into molecules or chains. The chains of tellurium share electrons with each other, so it counts as a solid
MOLECULAR = NONMETAL - {'Te', 'At', 'Rn'}
MAGNETIC = ('Cr', 'Mn', 'Fe', 'Co', 'Ni', 'Eu', 'Gd', 'Er')  # elements whose crystals often carry moments
POROUS_FILL = 1.25  # sum of van der Waals spheres / cell volume (overlaps counted twice): frameworks lie below, dense solids at 1.5 to 3


def character(at, slab=False):
    """'molecule' (alone in a box), 'molecular' (crystal of separate molecules or chains), 'layered', 'porous' or 'solid', plus the layer gap."""
    if slab or len(at) > 600:
        return 'solid', None
    fill = float(np.sum(4 / 3 * math.pi * T.vdw(at.get_chemical_symbols()) ** 3)) / at.get_volume()
    d = S.bonded_units(at)
    els = set(at.get_chemical_symbols())
    if d == [0] and fill < 0.35:
        return 'molecule', None
    if max(d) <= 1 and els <= MOLECULAR:
        return 'molecular', None
    g = S.layered(at) if len(at) > 1 else None
    if g and g < 8:
        return 'layered', g
    return ('porous' if fill < POROUS_FILL and len(at) > 12 else 'solid'), None


def flat_axes(at, goal):
    """The axes along which one k-point is enough: across the empty space of a slab, a single layer or a ribbon."""
    if goal in M.SLABS:
        return [2]
    empty = S.empty_axes(at)
    return empty if len(empty) < 3 else []


def hollow(at, goal, slab=False):
    """Whether part of the cell is empty: a molecule, a ribbon, a single layer, a slab. TB09 averages |grad n|/n over the whole cell, and the few
    electrons far from the atoms make that average, and with it the potential, jump from step to step (speed/README.md)."""
    return slab or goal in M.SLABS or bool(S.empty_axes(at))


def unpaired_electrons(at, kind, known=None):
    """Unpaired electrons of a molecule: the stored number, or 1 for an odd number of electrons. None for everything else."""
    if kind != 'molecule':
        return None
    return int(known or sum(at.numbers) % 2) or None


def partners(e, els):
    """The elements of a crystal that leave the d electrons of `e` on their atom, as in an insulator, and so call for a Hubbard U.
    Oxides, halides, nitrides and sulfides usually do. Manganese keeps its half-filled shell next to Se and Te as well (MnTe has a gap
    above 1 eV); the sulfides of cobalt are metals."""
    hold = {'O', 'F', 'Cl', 'Br', 'I', 'N', 'S'}
    if e == 'Mn':
        hold |= {'Se', 'Te'}
    elif e == 'Co':
        hold -= {'S'}
    return hold & set(els)
