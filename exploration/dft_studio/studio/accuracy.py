"""How accurate a calculation has to be: the three levels a person can choose from, and the cutoff and smearing that go with them.

Every number was measured; the comment next to it says on what."""

import os

import numpy as np

from . import methods as M
from .files import data

# dk: spacing of the k-points (1/A, including 2 pi); paw, nc: plane-wave cutoff (eV) for the PAW method and for norm-conserving pseudopotentials;
# conv: where the cycle stops (eV per electron); fmax: where a relaxation stops (eV/A)
QUALITY = {
    'quick': {
        'name': 'Quick look',
        'dk': 0.35,
        'paw': 350,
        'nc': 680,
        'conv': 1e-6,
        'fmax': 0.05,
        'note': 'Rough shapes, and a check that everything works. Not for numbers.',
    },
    'standard': {
        'name': 'Standard',
        'dk': 0.20,
        'paw': 500,
        'nc': 1088,
        'conv': 1e-8,
        'fmax': 0.02,
        'note': 'Good enough for most conclusions, once a convergence test agrees.',
    },
    'tight': {
        'name': 'Tight',
        'dk': 0.12,
        'paw': 700,
        'nc': 1224,
        'conv': 1e-10,
        'fmax': 0.005,
        'note': 'Publication settings: stress, small energy differences, narrow gaps.',
    },
}
PAW = ('gpaw', 'vasp')  # these need a lower cutoff than the norm-conserving pseudopotentials of the others
# at 350 eV the energy of these still falls by more than 1 eV per atom when the cutoff grows by a factor e
HARD = {'N', 'O', 'F'}
# Least cutoff (eV) with HARD elements. Gaps with PBE at 350, 450 and 800 eV: ZnO 0.38, 0.75, 0.79; BN 4.25, 4.59, 4.72; MgO 4.44, 4.70, 4.77
FIRM = 450
DOT_CUTOFF = 400  # enough for the levels of dots, whose empty space makes every further wave expensive
# The same where the place of single atoms decides. NH3 at 350, 450, 550, 700 eV: bond 1.055, 1.031, 1.023, 1.022 A; barrier to turn inside out
# 0.427, 0.282, 0.238, 0.226 eV
FIRM_FORCES = 550
FIRM_BARRIER = 600
# Cutoff (eV) for elastic constants with HARD elements. MgO, C11 and C12 in GPa: 266 and 62 at 450 eV, 273 and 90 at 675, 276 and 92 at 1000
STIFF = 700
RYDBERG = 13.605693
STRESS = ('relax', 'eos', 'elastic', 'heat')  # goals that depend on the forces on the cell
RESPONSE = ('optics', 'dfpt', 'tc')  # goals for which the lower cutoffs of soft elements have not been tried
SMOOTH = ('r2SCAN', 'r2SCAN+rVV10', 'TPSS')  # meta-GGAs for which they are enough
# element: [Ry for 0.1 eV per atom, Ry for 0.01 eV], of the PseudoDojo files (data/make_cutoffs.py)
NEEDS = data('cutoffs')
# Elements that need less than the usual cutoff: so many times the value for 0.01 eV per atom, and no less than so many Ry. 'standard' leaves these errors
# (against 140 Ry): lattice constants 0.0003 A, bulk moduli 0.1 GPa, gaps 0.2 meV, forces 0.1 meV/A in Si, Al, AlP, PbS and BaS
SOFT = {'quick': (1.2, 30), 'standard': (1.4, 40), 'tight': (1.8, 50)}
VALENCE = data('valence')  # element: electrons in its GPAW dataset; the others have none
# eV. Programs smear the levels of a metal in two ways: by the Fermi function, or by "cold" smearing, which hardly changes the energy. At the same number
# the Fermi function smooths 2.6 times as much (compare the second moments of the two bells: pi^2/3 for one, 1/2 for the other, whose core is a Gaussian).
# So the second gets the larger number: vibrations of Al, 27 atoms, 12 x 12 x 12: 0.1 eV cold gives an imaginary one, 0.25 eV those of GPAW
WARM, COLD, COLD_ONES = 0.1, 0.27, ('qe', 'builtin')
TC_WIDTH = COLD  # keeps the vibrations of a metal smooth on a coarse grid


def from_dojo(files):
    """Whether these pseudopotentials are of the PseudoDojo set, for which NEEDS was measured."""
    return all('_dojo_' in os.path.basename(x) for x in files)


def rough(functional):
    """Whether a functional (its id) changes quickly from point to point, or may do so. With SCAN the forces in silicon are off by 1.5 meV/Angstrom at 50 Ry
    and by 0.3 at 80, with PBE, r2SCAN and TPSS by 0.05 at 40."""
    return functional == 'libxc' or M.kinetic({'functional': functional}) and functional not in SMOOTH


def is_soft(elements, soc, goal, chosen=None):
    """Whether the cutoffs SOFT hold for the files that a run would take. chosen: {element: file} if the user has picked some."""
    from .engines import upf

    return goal not in RESPONSE and from_dojo(
        x['path'] for x in upf.choose_pseudos(elements, soc, chosen)[0].values()
    )


def cutoff_nc(elements, quality='standard', stress=False, soft=False):
    """(cutoff in eV for norm-conserving pseudopotentials, the element that decides or None when the usual value is enough).

    soft: go below the usual value where all elements need less, see SOFT.
    stress: the forces on the cell matter. They converge last. Cu misses 17 GPa where its energy is within 0.1 eV, 1.8 GPa at 0.01 eV and
    less than 0.1 GPa at 13 % more; hexagonal BN misses 0.04 GPa at 14 % more."""
    usual = QUALITY[quality]['nc']
    level = 0 if quality == 'quick' and not stress else 1
    top = max(elements, key=lambda e: NEEDS.get(e, [0, 0])[level])
    need = NEEDS.get(top, [0, 0])[level] * (1.12 if stress else 1) * RYDBERG
    if need > usual:
        return int(np.ceil(need / 10)) * 10, top
    if soft and all(e in NEEDS for e in elements):
        margin, least = SOFT[quality]
        need = max(least, margin * max(NEEDS[e][1] for e in elements) * (1.12 if stress else 1)) * RYDBERG
        return min(usual, int(np.ceil(need / 10)) * 10), None
    return usual, None
