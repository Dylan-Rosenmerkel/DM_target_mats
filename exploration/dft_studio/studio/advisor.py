"""Recommends settings for a structure and a goal, each with its reason, and warns about combinations that give wrong physics."""

import math
import os

import numpy as np
from ase.data import atomic_numbers

from . import conduct, config, facets, magnetism, stability, stm, support
from . import methods as M
from . import structures as S
from .files import data
from .symmetries import spglib

QUALITY = {  # k spacing (1/A, including 2 pi), plane-wave cutoff (eV) for PAW (GPAW) and norm-conserving (QE, ABINIT)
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
NARROW = 0.5  # eV
PAW = ('gpaw', 'vasp')  # these need a lower cutoff than the norm-conserving pseudopotentials of the others
HEAVY = ('Pb', 'Bi', 'Tl', 'Hg', 'Po')
HARD = {
    'N',
    'O',
    'F',
}  # at 350 eV their energy still falls by more than 1 eV per atom when the cutoff grows by a factor e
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
NEEDS = data(
    'cutoffs'
)  # element: [Ry for 0.1 eV per atom, Ry for 0.01 eV], of the PseudoDojo files (data/make_cutoffs.py)
# Elements that need less than the usual cutoff: so many times the value for 0.01 eV per atom, and no less than so many Ry. 'standard' leaves these errors
# (against 140 Ry): lattice constants 0.0003 A, bulk moduli 0.1 GPa, gaps 0.2 meV, forces 0.1 meV/A in Si, Al, AlP, PbS and BaS
SOFT = {'quick': (1.2, 30), 'standard': (1.4, 40), 'tight': (1.8, 50)}
VALENCE = data('valence')  # element: electrons in its GPAW dataset; the others have none


def from_dojo(files):
    """Whether these pseudopotentials are of the PseudoDojo set, for which NEEDS was measured."""
    return all('_dojo_' in os.path.basename(x) for x in files)


def rough(functional):
    """Whether a functional (its id) changes quickly from point to point, or may do so. With SCAN the forces in silicon are off by 1.5 meV/Angstrom at 50 Ry
    and by 0.3 at 80, with PBE, r2SCAN and TPSS by 0.05 at 40."""
    return functional == 'libxc' or M.kinetic({'functional': functional}) and functional not in SMOOTH


def is_soft(elements, soc, goal, chosen=None):
    """Whether the cutoffs SOFT hold for the files that a run would take. chosen: {element: file} if the user has picked some."""
    from .engines import qe

    return goal not in RESPONSE and from_dojo(
        x['path'] for x in qe.choose_pseudos(elements, soc, chosen)[0].values()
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


def reciprocal_lengths(cell):
    """Lengths of the three reciprocal vectors, 1/A with 2 pi."""
    return 2 * np.pi * np.linalg.norm(np.linalg.inv(np.asarray(cell)), axis=0)


def turns(at):
    """The rotations of a crystal, and what time reversal makes of them, as integer matrices for momenta in fractions of the reciprocal vectors."""
    d = spglib and spglib.get_symmetry((at.cell[:], at.get_scaled_positions(), at.numbers), symprec=1e-3)
    if d is None:
        return np.stack([np.eye(3, dtype=int), -np.eye(3, dtype=int)])
    R = np.rint(np.linalg.inv(d['rotations'])).astype(int).transpose(0, 2, 1)
    return np.unique(np.concatenate([R, -R]), axis=0)


def keeping(n, R):
    """Which of the rotations R turn the grid of n[0] x n[1] x n[2] momenta into itself."""
    n = np.asarray(n)
    return ((n[:, None] * R) % n == 0).all(axis=(1, 2))


def different(n, R):
    """How many momenta of a grid have to be computed: those that no rotation turns into each other."""
    n = np.asarray(n)
    grid = np.stack(np.meshgrid(*map(np.arange, n), indexing='ij'), -1).reshape(-1, 3)
    first = np.full(len(grid), len(grid))
    for r in R[keeping(n, R)]:
        x = np.rint((grid / n) @ r.T * n).astype(int) % n
        first = np.minimum(first, (x[:, 0] * n[1] + x[:, 1]) * n[2] + x[:, 2])
    return len(np.unique(first))


def tied(at, flat=None):
    """The axes that need the same number of k-points so that every rotation of the crystal turns the grid into itself. In a body-centred
    tetragonal crystal these are all three, although its reciprocal vectors differ in length."""
    R, empty = turns(at), [] if flat is None else np.atleast_1d(flat)
    for group in ([], [0, 1], [0, 2], [1, 2], [0, 1, 2]):
        n = [17 if i in group else x for i, x in enumerate((7, 11, 13))]
        if keeping([1 if i in empty else x for i, x in enumerate(n)], R).all():
            return group
    return []


def kgrid(cell, dk, flat=None):
    """Points per direction so that the spacing along each reciprocal vector is at most dk (1/A, with 2 pi). flat: axis with vacuum, or several.

    With the atoms instead of only the cell the grid also gets the symmetry of the crystal wherever that leaves no more momenta to compute."""
    b = reciprocal_lengths(getattr(cell, 'cell', cell)[:])
    n = [max(1, int(math.ceil(x / dk - 1e-6))) for x in b]
    flat = [] if flat is None else [int(i) for i in np.atleast_1d(flat)]
    for i in flat:
        n[i] = 1
    if hasattr(cell, 'cell') and len({x for i, x in enumerate(n) if i not in flat}) > 1:
        group = tied(cell, flat)
        same = [max(n[j] for j in group) if i in group and i not in flat else x for i, x in enumerate(n)]
        if same != n and different(same, R := turns(cell)) <= different(n, R):
            return same
    return n


def reference_grid(job, cell, flat=None):
    """k-points for the crystal that a surface, an interface or a ribbon is compared with: as close together as those of the run itself, so that both
    are equally accurate. cell: of that crystal; for surfaces and interfaces its first two vectors are those of the run."""
    k, b = job['params']['kpts'], reciprocal_lengths(job['structure']['cell'])
    along = [0] if job['goal'] == 'ribbon' else [0, 1]
    n = kgrid(cell, max(b[i] / k[i] for i in along), flat)
    return tuple(n) if job['goal'] == 'ribbon' else (int(k[0]), int(k[1]), n[2])


REACH = {'quick': 7.5, 'standard': 10.0, 'tight': 13.0}  # A: see structures.repeats()
MOVED = {
    'quick': 64,
    'standard': 135,
    'tight': 200,
}  # atoms in a cell with one displaced atom; 135: 3 x 3 x 3 cells of Bi2Te3


def flat_axes(at, goal):
    """The axes along which one k-point is enough: across the empty space of a slab, a single layer or a ribbon."""
    if goal in M.SLABS:
        return [2]
    empty = S.empty_axes(at)
    return empty if len(empty) < 3 else []


EMPTY_CELL = 'TB09 is made for crystals that fill their cell. With empty space most runs never settle: of the two single layers tried, MoS2 worked in cells up to 13 A high (gap 1.80 eV in all of them), BN in none. Use PBE or HSE06 if it stops.'


def hollow(at, goal, slab=False):
    """Whether part of the cell is empty: a molecule, a ribbon, a single layer, a slab. TB09 averages |grad n|/n over the whole cell, and the few
    electrons far from the atoms make that average, and with it the potential, jump from step to step (speed/README.md)."""
    return slab or goal in M.SLABS or bool(S.empty_axes(at))


def spacing_factor(kind, metal, goal):
    """How much wider than for a plain ground state of a semiconductor the k-point spacing may be, or how much narrower it must be.

    Forces on displaced atoms: 1.4 times the spacing keeps them within 0.1 % in Si and GaAs. In Al the error is 3 % already at the usual
    spacing of a metal, so metals get no such discount (speed/force_grid.py).
    """
    x = 0.7 if metal else 1.6 if kind in ('molecular', 'porous') else 1.0
    if goal in ('phonons', 'heat', 'conduct', 'defect', 'barrier', 'dynamics', 'facets') and not metal:
        x *= 1.4
    return x * DENSER.get(goal, 1)


# goals that sum over all momenta after the ground state: how much closer together these must be
DENSER = {'dos': 0.6, 'optics': 0.75, 'tddft': 0.75, 'plasmon': 0.75, 'ribbon': 0.75}
WIDE = 1.7  # how much wider the spacing may be for exact exchange in Studio's own engine
TC_SPACING = {'quick': 0.7, 'standard': 0.5, 'tight': 0.35}  # between the momenta of a coupling run, 1/A
# eV. Programs smear the levels of a metal in two ways: by the Fermi function, or by "cold" smearing, which hardly changes the energy. At the same number
# the Fermi function smooths 2.6 times as much (compare the second moments of the two bells: pi^2/3 for one, 1/2 for the other, whose core is a Gaussian).
# So the second gets the larger number: vibrations of Al, 27 atoms, 12 x 12 x 12: 0.1 eV cold gives an imaginary one, 0.25 eV those of GPAW
WARM, COLD, COLD_ONES = 0.1, 0.27, ('qe', 'builtin')
TC_WIDTH = COLD  # keeps the vibrations of a metal smooth on a coarse grid
EVEN = (
    'optics',
    'tddft',
    'plasmon',
    'topology',
)  # goals that need the momenta k = -k at the edge of the zone
MIGDAL_SPACING = {
    'quick': 0.7,
    'standard': 0.5,
    'tight': 0.35,
}  # every pair of k-points contributes, so few are enough
GW_SPACING = {'quick': 0.5, 'standard': 0.35, 'tight': 0.25}


def spacing(quality, kind, metal, goal):
    """Largest distance between k-points (1/A). GW with the interaction cut off at the edge of the k-point supercell needs few points: the
    gap of silicon moves by 10 meV or less from 0.5 to 0.2 per Angstrom. Parities only need a sound density."""
    if goal == 'gw':
        return GW_SPACING[quality]
    if goal == 'migdal':
        return MIGDAL_SPACING[quality]
    if goal == 'tc':
        return TC_SPACING[quality] / 2
    x = QUALITY[quality]['dk'] * spacing_factor(kind, metal, goal)
    return max(x, 0.25) if goal == 'topology' else x


MAGNETIC = ('Cr', 'Mn', 'Fe', 'Co', 'Ni', 'Eu', 'Gd', 'Er')  # elements whose crystals often carry moments
NONMETAL = {
    'H',
    'He',
    'C',
    'N',
    'O',
    'F',
    'Ne',
    'S',
    'P',
    'Cl',
    'Ar',
    'Se',
    'Br',
    'Kr',
    'I',
    'Xe',
    'B',
    'Si',
    'Ge',
    'As',
}


def character(at, slab=False):
    """'molecule' (alone in a box), 'molecular' (crystal of separate molecules or chains), 'layered', 'porous' or 'solid', plus the layer gap."""
    from . import tools as T

    if slab or len(at) > 600:
        return 'solid', None
    fill = float(np.sum(4 / 3 * math.pi * T.vdw(at.get_chemical_symbols()) ** 3)) / at.get_volume()
    d = S.bonded_units(at)
    els = set(at.get_chemical_symbols())
    if d == [0] and fill < 0.35:
        return 'molecule', None
    if max(d) <= 1 and els <= NONMETAL:
        return 'molecular', None
    g = S.layered(at) if len(at) > 1 else None
    if g and g < 8:
        return 'layered', g
    return ('porous' if fill < POROUS_FILL and len(at) > 12 else 'solid'), None


POROUS_FILL = 1.25  # sum of van der Waals spheres / cell volume (overlaps counted twice): frameworks lie below, dense solids at 1.5 to 3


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


def advise(at, goal='scf', quality='standard', gap=None, slab=False, computed=False, unpaired=None):
    """-> {params, cutoffs and widths (of the smearing): {engine: eV}, reasons: [{key, text}], functionals: {id: {fit, why}}, ...}. The reason
    'ecut' is for the programs with the PAW method, 'ecut_nc' for the others. firm: the cutoffs for the functionals `rough`."""
    els = sorted(set(at.get_chemical_symbols()))
    Z = max(atomic_numbers[e] for e in els)
    q = QUALITY[quality]
    metal = gap is not None and gap < 1e-3
    narrow = gap is not None and 1e-3 <= gap < NARROW
    kind, layer = character(at, slab or goal == 'ribbon')
    empty = hollow(at, goal, slab)
    vdw = {
        'layered': f'Layered crystal (empty gap of {layer} A between layers): PBE misses the attraction between the layers, so use a van der Waals functional.',
        'molecular': 'Separate molecules held together by weak forces. Plain PBE lets such crystals fall apart, so a van der Waals term is needed.',
        'porous': 'Open framework: large parts of the walls only touch through weak forces, so include a van der Waals term.',
    }.get(kind)
    mag = [e for e in els if e in MAGNETIC]
    if goal == 'magnetic':
        mag = [e for e in els if e in magnetism.MOMENT]
    given = at.get_initial_magnetic_moments().any()
    if goal == 'dots' and given:
        unpaired = round(abs(at.get_initial_magnetic_moments().sum()))
    unpaired = unpaired_electrons(at, kind, unpaired)
    holders = {e: partners(e, els) for e in mag if e in M.HUBBARD_U and not metal or e in M.LANTHANIDES}
    localized = [e for e, near in holders.items() if near or e in M.LANTHANIDES]
    held = set().union(*(holders[e] for e in localized))
    if goal == 'magnetic' and gap is None and not localized:
        metal = True  # most magnets without localised electrons are
    where = ', '.join(localized) + (f' with {"/".join(sorted(held))}' if held else '')
    R = []

    def say(k, t):
        return R.append({'key': k, 'text': t})

    # functional
    if goal in ('scf', 'bands', 'dos'):
        if localized:
            f = 'PBE+U'
            say(
                'functional',
                f'{where}: localised d or f electrons. Plain PBE often makes these metallic, so PBE+U is the usual first step.',
            )
        else:
            f = 'PBE'
            say(
                'functional',
                f'PBE for the first look and for band shapes. Then repeat the ground state with {"" if empty else "TB09 or "}HSE06 for the size of the gap.',
            )
    elif goal in ('relax', 'eos', 'phonons', 'heat', 'conduct', 'elastic', 'dynamics'):
        if vdw:
            f = 'vdW-DF-cx' if kind == 'layered' else 'PBE+D3'
            say('functional', vdw)
        elif kind == 'molecule':
            f = 'PBE'
            say('functional', 'A single molecule: PBE bond lengths are good to about 0.01 A.')
        else:
            f = 'PBEsol'
            say(
                'functional',
                "PBEsol gives the best lattice constants per unit of computer time in this project's tests (Si +0.14 %, GaAs +0.13 %), and good lattices give good vibrations and stiffness.",
            )
    elif goal == 'optics':
        f = 'PBE' if metal or empty else 'TB09'
        say(
            'functional',
            'PBE: a metal has no gap that needs correcting.'
            if metal
            else 'PBE. Its gap comes out too small. TB09, the usual choice for crystals, is not made for empty space around a molecule.'
            if kind == 'molecule'
            else 'PBE. Its gap comes out too small: give the true gap in the options and Studio shifts the empty bands to match it. TB09, the usual choice for crystals, often fails with empty space in the cell.'
            if empty
            else 'TB09 opens the gap to a realistic value, so the absorption starts at the right energy.',
        )
    elif goal == 'tddft':
        f = 'PBE'
        say(
            'functional',
            'PBE orbitals with the matching local kernel. The excitation energies of molecules then come out within a few tenths of an eV.'
            if kind == 'molecule'
            else 'PBE orbitals; give the true gap in the options and Studio shifts the empty bands to match it before the response is computed.',
        )
    elif goal == 'plasmon':
        f = 'PBE'
        say(
            'functional',
            'PBE. A plasmon depends on how many electrons take part, which every functional describes well. The size of the gap matters little, unless d electrons lie close below the plasmon, as in silver.',
        )
    elif goal == 'edges':
        f = 'PBE'
        say(
            'functional',
            'PBE. Whether states run along an edge follows from the bands of the whole crystal, and PBE has their order right in most materials. If its gap is wrong in sign, as in InSb or HgTe, repeat with HSE06 and judge the protection from that.',
        )
    elif goal == 'berry':
        f = 'PBE'
        say(
            'functional',
            'PBE. Which way electrons turn and where spins point follows from symmetry and the kind of orbitals, which PBE has right. The size grows as the gap gets smaller, and PBE gaps are too small: take curvatures as upper limits, or repeat with HSE06.',
        )
    elif goal == 'wannier':
        f = 'PBE'
        say('functional', 'The shape of the orbitals hardly depends on the functional, so PBE is enough.')
    elif goal == 'gw':
        f = 'PBE'
        say(
            'functional',
            'PBE as the starting point, the usual choice. GW then replaces its exchange-correlation potential, so the result no longer carries the PBE gap error, only a weaker dependence on the PBE orbitals.',
        )
    elif goal == 'migdal':
        f = 'PBE'
        say(
            'functional',
            'PBE orbitals. Its gap is too small, and the lowest energies count most here: the measured gap of the library, or one you give in the options, moves the empty bands up.',
        )
    elif goal == 'transport':
        # silicon has a small gap too, but its electrons and holes sit at different momenta, too far apart to repel each other
        small = not (metal or localized or empty) and (gap is None or gap < (0.9 if len(els) == 1 else 1.6))
        f = 'PBE+U' if localized else 'TB09' if small else 'PBE'
        say(
            'functional',
            f'{where}: localised d or f electrons, which plain PBE spreads out too far.'
            if localized
            else 'TB09 for semiconductors with a small gap. PBE closes such gaps, and bands on both sides of a small gap become too light. The masses of TB09 come out somewhat too heavy, by up to a third in GaAs.'
            if small
            else 'PBE: it describes the shape of the bands well when they do not depend on a small gap.',
        )
    elif goal == 'topology':
        f = 'PBE'
        say(
            'functional',
            'PBE first. It makes gaps too small and so finds too many topological insulators: when the result says that the margin is small, repeat with HSE06'
            + ('.' if empty else ', or TB09 for a crystal with a centre of inversion.'),
        )
    elif goal == 'magnetic':
        f = 'PBE+U' if localized else 'PBE'
        say(
            'functional',
            f'{where}: localised d or f electrons. PBE lets them hop too easily and so overestimates their coupling; PBE+U corrects this. The coupling falls roughly as 1/U, so compare two values of U before you trust the temperature.'
            if localized
            else 'PBE describes the moments of most magnetic metals well.',
        )
    elif goal == 'stability':
        f = 'PBE+D3' if vdw else 'PBE'
        say(
            'functional',
            'Atoms, layers or molecules held by weak forces: with the van der Waals term, for every crystal of the comparison.'
            if vdw
            else 'PBE: its errors are known best. It is off by about 0.1 eV per atom against the elements, and by a few hundredths between compounds. r2SCAN is the usual second opinion.',
        )
    elif goal == 'facets':
        f = 'PBE+D3' if vdw else 'PBEsol'
        say(
            'functional',
            'Weak forces hold the layers or molecules together, so the cost of parting them needs the van der Waals term.'
            if vdw
            else 'PBEsol was made for solids and their surfaces. PBE makes surfaces too cheap, by about a fifth in metals; the order of the faces, and with it the shape, changes little.',
        )
    elif goal == 'dfpt':
        f = 'PBE' if vdw else 'PBEsol'
        say(
            'functional',
            'Plain PBE: perturbation theory here has no van der Waals term. Keep the measured cell, or use the Phonons goal, which includes one.'
            if vdw
            else 'PBEsol gives the best lattice constants for its cost, and vibrations follow the lattice.',
        )
    elif goal == 'ribbon':
        f = 'PBE'
        say(
            'functional',
            'PBE, as in most published work on ribbons, so the numbers compare. Its gaps are too small, those of magnetic edges by a factor of about two: use HSE06 for the gap once the ribbon is relaxed.',
        )
    elif goal == 'dots':
        f = 'PBE'
        say(
            'functional',
            'PBE, as in most published work on dots. It gets the gap itself too small, by about as much in the dot as in the crystal, so how far the size opens the gap comes out much better. HSE06 gives better gaps and takes many times longer.',
        )
    elif goal == 'stm':
        f = 'PBE'
        say(
            'functional',
            'PBE. A picture depends on where the states sit, which all functionals agree on; the voltage at which the empty ones appear does not, because the gap is too small.',
        )
    elif goal == 'adsorb':
        f = 'PBE+D3'
        say(
            'functional',
            'PBE with a van der Waals term, without which molecules hardly stick at all. PBE alone holds atoms and small molecules on metals too firmly by a few tenths of an eV; RPBE or BEEF-vdW, which was made for this question, is the usual second opinion.',
        )
    elif goal in ('slab', 'interface'):
        f = 'PBE'
        say(
            'functional',
            'PBE is reliable for the electrostatic line-up. Correct the band edges afterwards with HSE06 on the bulk crystals, which is far cheaper than a hybrid slab.',
        )
    elif goal == 'defect':
        f = 'PBE'
        say(
            'functional',
            'PBE for the first map of the levels. Its gap is too small, so levels may sit too close to the band edges; confirm deep levels with HSE06.',
        )
    elif goal == 'barrier':
        f = 'PBE+D3' if vdw else 'PBE'
        say(
            'functional',
            'PBE'
            + (' with the attraction between layers or molecules (D3)' if vdw else '')
            + ' is the usual choice for hops in solids, good to about 0.1 eV. Reactions of molecules come out 0.2 to 0.3 eV too low: confirm those with a hybrid.',
        )
    elif goal == 'tc':
        f = 'PBE'
        say(
            'functional',
            'PBE, the usual choice for electron-phonon coupling. Relax the crystal with the same functional first: soft lattices give soft vibrations and too much coupling.',
        )
    else:
        f = 'PBE'
        say(
            'functional',
            'Converge cutoff and k-points with PBE. The same settings then carry over to the more expensive functionals (check meta-GGAs once more).',
        )
    absent = [e for e in els if e not in VALENCE]
    elsewhere = bool(absent) and M.answers(M.get(M.ENGINES, 'qe'), goal)
    if elsewhere and support.refusal(M.functional(f), 'qe', goal, {}):
        f = 'PBE'
        R.pop()
        say(
            'functional',
            f'PBE. The functional usually suggested here needs GPAW, which has no dataset for {" and ".join(absent)}.',
        )
    dk = spacing(quality, kind, metal, goal)
    if kind == 'molecule':
        say('kpts', 'One molecule in a box: a single k-point is exact, because nothing repeats.')
    elif metal:
        say('kpts', 'Metal or semimetal: the Fermi surface needs a denser k-point grid.')
    elif narrow:
        dk *= 0.8
        say(
            'kpts',
            f'Narrow gap ({gap:g} eV): bands curve sharply near the edges, so the grid is denser than usual.',
        )
    elif kind in ('molecular', 'porous'):
        say(
            'kpts', 'Molecules or a large framework: the bands are nearly flat, so fewer k-points are enough.'
        )
    else:
        say(
            'kpts',
            f'Spacing of at most {dk:.2g} per Angstrom between k-points, along every direction of the reciprocal cell.',
        )
    if goal == 'dos':
        say('kpts', 'Densities of states need more k-points than energies do.')
    flat = flat_axes(at, 'slab' if slab else goal)
    if flat and not slab:
        say(
            'kpts',
            f'{"A single layer" if len(flat) == 1 else "A ribbon"}: one k-point is enough across the empty space.',
        )
    k = [1, 1, 1] if kind == 'molecule' else kgrid(at.cell[:] if slab else at, dk, flat)
    if goal in EVEN and kind != 'molecule':
        k = [n + n % 2 if n > 1 else n for n in k]
    if goal == 'tc':
        momenta = kgrid(at, TC_SPACING[quality], flat)
        k = [2 * n if n > 1 else 1 for n in momenta] if kind != 'molecule' else k
        say('kpts', 'Twice the momentum grid: the k-points must contain every momentum of the vibrations.')
    if goal == 'magnetic':
        say(
            'kpts',
            'Every arrangement has its own cell; Studio gives each the same distance between k-points.',
        )
    if goal == 'stability':
        say(
            'kpts',
            'For the material. Every other crystal gets the same distance between k-points, metals a smaller one.',
        )
    if goal == 'facets':
        say(
            'kpts',
            'For the material. Every slab and its bulk cell get the same distance between k-points in the plane of the face.',
        )
    if goal == 'topology':
        say(
            'kpts',
            'Even numbers, so that the grid holds the eight momenta with k = -k, where the parities are read.',
        )
    e = q['paw']
    if goal == 'dots' and quality == 'standard':
        e = DOT_CUTOFF
        say(
            'ecut',
            f'{e} eV: levels settle earlier than total energies. In Si29H36 the gap is the same within 1 meV at 340 and at 500 eV, and those of PbS, InP, CdSe and AgCl change by less than 7 meV from 400 to 500 eV.',
        )
    hard = sorted(HARD & set(els))
    sharp = f'{" and ".join(hard)}: these atoms hold their electrons in sharp orbitals'
    if hard and e < FIRM and goal not in ('eos', 'heat', 'elastic', 'relax', 'stability', 'barrier'):
        e = FIRM
        say('ecut', f'{sharp}. With less, the gap can be wrong by half an eV.')
    if goal == 'barrier' and hard:
        e = max(e, FIRM_BARRIER)
        say(
            'ecut',
            f'{sharp}, and the height of a barrier depends on it: at 350 eV that of ammonia comes out twice as high.',
        )
    elif goal == 'elastic' and hard:
        e = max(e, STIFF)
        say(
            'ecut',
            f'{sharp}. At lower cutoffs the stress misses many GPa, and the constants with it.',
        )
    elif goal in ('eos', 'heat', 'elastic') or (goal == 'relax' and quality != 'quick'):
        e = max(e, 600 if quality != 'quick' else 450)
        say(
            'ecut',
            'Stress and volumes need a higher cutoff than energies do (otherwise the cell shrinks artificially).',
        )
    elif goal == 'relax' and hard:
        e = max(e, FIRM_FORCES if kind == 'molecule' else FIRM)
        say(
            'ecut',
            f'{sharp}, so {"bonds need" if kind == "molecule" else "the cell needs"} a higher cutoff than usual.',
        )
    if goal == 'stability' and hard:
        e = max(e, FIRM)
        say(
            'ecut',
            f'{" and ".join(hard)}: molecule and crystal hold these atoms differently, so their error does not cancel unless the cutoff is high enough.',
        )
    # a goal without moments gets none, unless the crystal is known to have them: then the page says that the two do not go together
    spin = bool(unpaired or given or mag and goal not in M.SPINLESS)
    soc = (
        Z >= 49
        and goal in ('scf', 'bands', 'dots', 'gw')
        and not spin
        or goal in ('topology', 'berry')
        or goal == 'transport'
        and Z > 30
        and not mag
    )
    if goal == 'topology':
        say('soc', 'Always included for this goal: it is what makes a topological insulator.')
    elif goal == 'berry':
        say(
            'soc',
            'On, because without it both spins share the same bands and there is nothing to see of them.',
        )
    elif goal == 'transport' and soc:
        h = [x for x in els if atomic_numbers[x] > 30]
        say(
            'soc',
            f'{", ".join(h)}: spin-orbit coupling splits the highest filled bands and changes the mass of the holes. It costs little here.',
        )
    elif Z >= 49:
        h = [x for x in els if atomic_numbers[x] >= 49]
        say(
            'soc',
            f'{", ".join(h)}: spin-orbit coupling shifts the band edges by roughly 0.1 eV or more.'
            + (
                ''
                if soc
                else ' Here it cannot be combined with magnetic moments. If these vanish in the run, switch magnetism off and the coupling on.'
                if spin and goal in ('scf', 'bands')
                else ' It is not included here unless you switch it on.'
            ),
        )
    engine = 'gpaw'
    if goal in ('dfpt', 'tc'):
        engine = 'qe'
        say(
            'engine',
            'Quantum ESPRESSO: its ph.x computes the response of the electrons to displaced atoms directly. It needs one pseudopotential file per element.',
        )
    elif goal == 'berry':
        engine = 'qe'
        say(
            'engine',
            'Quantum ESPRESSO, which puts the coupling of spin and orbit into the Wannier functions. GPAW gives the curvature too, without the spins.',
        )
    elif elsewhere:
        engine = 'qe'
        own = [e for e in absent if e not in NEEDS]
        say(
            'engine',
            f'Quantum ESPRESSO, because GPAW has no dataset for {" and ".join(absent)}.'
            + (
                f' The PseudoDojo set has none for {" and ".join(own)} either: put a pseudopotential file into a folder that is listed in Settings.'
                if own
                else ''
            ),
        )
    elif soc and [x for x in els if x in HEAVY]:
        say(
            'engine',
            'GPAW with the ZORA form of spin-orbit coupling. For an element this heavy, confirm the gap once with Quantum ESPRESSO, which treats it self-consistently.',
        )
    else:
        say('engine', 'GPAW: it comes with data for these elements, and it can answer every question here.')
    if unpaired:
        say(
            'spin',
            f'{unpaired} unpaired electron{"s" * (unpaired > 1)}: the two spin directions need their own orbitals. The number is kept during the run.',
        )
    elif goal == 'dots' and given:
        say(
            'spin',
            'Every dot has electrons that cannot pair up. They start parallel on all dots, and their number is free to change.',
        )
    elif mag and not spin:
        say(
            'spin',
            f'{", ".join(mag)} can carry a magnetic moment, which this goal leaves out. Run "Ground state" first: the numbers here only hold if the moments vanish there.',
        )
    elif mag:
        say(
            'spin',
            f'{", ".join(mag)} can carry a magnetic moment. '
            + (
                'Every arrangement starts from large moments, which then settle.'
                if goal == 'magnetic'
                else 'The run starts from the order of the moments in this structure.'
                if given
                else 'The run starts from a ferromagnetic guess; the goal "Magnetic order" compares it with other arrangements.'
            ),
        )
    w = (
        TC_WIDTH
        if goal == 'tc'
        else 0.2
        if metal and goal in ('optics', 'tddft', 'plasmon')
        else WARM
        if metal
        else 0.01
        if (gap or 0) > NARROW or kind in ('molecule', 'molecular')
        else 0.02
    )
    say(
        'smearing',
        M.SMEARING_HELP
        + (
            (
                f' Metal: {WARM:g} eV with the Fermi function, as in GPAW. Quantum ESPRESSO and the built-in engine use cold smearing, which changes the energy '
                f'less but also smooths less: they get {COLD:g} eV, which smooths about equally.'
                if w == WARM
                else f' Metal: {w:g} eV.'
            )
            + (
                ' The free electrons enter through an integral over the Fermi surface, which needs more of it.'
                if w == 0.2
                else ''
            )
            if metal
            else ' Kept small here so that it does not blur the gap.'
        ),
    )
    ratio = {}
    for r in M.functionals():
        fit, why = 'ok', r['short']
        no = support.refusals(r, goal)
        if not support.possible(r, goal):
            fit, why = (
                'no',
                next(iter(no.values()), 'No program that Studio knows has this functional for this goal.'),
            )
        elif r['id'] == f:
            fit, why = 'best', next(x['text'] for x in R if x['key'] == 'functional')
        elif r['id'] == 'TB09' and empty:
            fit, why = 'avoid', EMPTY_CELL
        elif r['id'] in ('HSE06', 'TB09', 'GLLB-SC') and goal == 'scf':
            fit, why = 'good', 'Good choice for the size of the gap.'
        elif r['id'] in ('HSE06', 'TB09') and goal == 'topology':
            fit, why = 'good', 'Realistic gaps: use it to confirm a class that PBE finds with a small margin.'
        elif r['id'] == 'HSE06' and goal == 'defect':
            fit, why = 'good', 'The standard for final defect levels. Expect 50 to 100 times the PBE time.'
        elif (
            (
                vdw
                and goal in ('relax', 'eos', 'phonons', 'heat', 'conduct', 'elastic')
                and (r.get('disp') or M.distant(r))
            )
            or r['id'] == 'r2SCAN'
            and goal in ('relax', 'eos', 'bands', 'scf', 'phonons', 'heat', 'conduct', 'elastic', 'stability')
        ):
            fit = 'good'
        elif r.get('needs_U') and not mag and not set(els) & set(M.HUBBARD_L):
            fit, why = 'no', 'No d- or f-element here that would need a Hubbard U.'
        elif r.get('hybrid') and metal:
            fit, why = 'avoid', 'Exact exchange is wrong for metals.'
        elif (
            vdw
            and goal in ('relax', 'eos', 'phonons', 'heat', 'conduct', 'elastic')
            and r['id'] in ('PBE', 'LDA', 'PBEsol')
        ):
            fit, why = (
                'avoid',
                'No van der Waals attraction: the distance between layers or molecules will be wrong, or right by accident.',
            )
        ratio[r['id']] = {'fit': fit, 'why': why, **({'engines': no} if no else {})}
    nc, top = cutoff_nc(els, quality, goal in STRESS and kind != 'molecule', is_soft(els, soc, goal))
    if top:
        say(
            'ecut_nc',
            f'{top} needs {nc} eV with these pseudopotentials'
            + (', because the stress on the cell converges last.' if goal in STRESS else '.'),
        )
    elif nc < q['nc']:
        say('ecut_nc', f'{" and ".join(els)}: soft pseudopotentials, for which {nc} eV is enough.')
    programs = ('gpaw', 'vasp', 'qe', 'builtin', 'abinit')
    cutoffs = {x: e if x in PAW else nc for x in programs}
    firm = {x: e if x in PAW else max(nc, q['nc']) for x in programs}
    widths = {x: COLD if w == WARM and x in COLD_ONES else w for x in programs}
    p = {
        'functional': f,
        'engine': engine,
        'quality': quality,
        'ecut': cutoffs[engine],
        'kpts': k,
        'smearing': widths[engine],
        'conv': q['conv'],
        'fmax': q['fmax'],
        'soc': bool(soc),
        'spin': spin,
        **({'unpaired': unpaired} if unpaired else {}),
        'U': {x: M.HUBBARD_START[x] for x in localized} if f == 'PBE+U' else {},
        'relax_cell': bool(computed) and kind != 'molecule' if goal == 'relax' else False,
    }
    if goal == 'tc':
        p['options'] = {'qgrid': [max(1, n // 2) for n in k]}
    if goal == 'migdal' and gap:
        p['options'] = {'gap_target': gap}
    if goal in ('phonons', 'heat', 'conduct', 'dfpt'):
        # perturbation theory computes every momentum in the small cell, so only displaced atoms have to mind their number
        most = math.inf if goal == 'dfpt' else MOVED[quality]
        once = [0, 1, 2] if kind == 'molecule' else flat
        n = S.repeats(at.cell[:], len(at), once, REACH[quality], most)
        p['options'] = {'qgrid' if goal == 'dfpt' else 'supercell': n}
    return {
        'params': p,
        'cutoffs': cutoffs,
        'widths': widths,
        'own_grids': own_grids(at, k, dk, flat, metal, goal),
        'firm': firm,
        'rough': ['libxc', *(r['id'] for r in M.functionals() if rough(r['id']))],
        'reasons': R,
        'functionals': ratio,
        'grid': {  # what the page needs to make the k-point grid coarser or finer
            'lengths': reciprocal_lengths(at.cell[:]).tolist(),
            'flat': flat,
            'tied': [] if kind == 'molecule' or slab else tied(at, flat),
            'even': goal in EVEN,
            'one': kind == 'molecule',
        },
        'layer_gap': layer,
        'character': kind,
        'quality': {k_: {'name': v['name'], 'note': v['note']} for k_, v in QUALITY.items()},
    }


def own_grids(at, k, dk, flat, metal, goal):
    """The grids for Studio's own engine where they differ from the usual grid k with the spacing dk: {'plain': None or {kpts, text}, 'exact': the same
    for functionals with exact exchange}.

    The grid is for the ground state only, because spectra are summed on a finer mesh that the engine makes itself.

    With exact exchange the time grows with the square of the number of momenta there. The gap of silicon is 13 meV larger with 4 x 4 x 4 of them than with 6 x 6 x 6 in
    HSE06, and 53 meV in PBE0. If the difference falls like 1/n^2, the grid for "standard", 6 x 6 x 6, is right to about 10 and 40 meV."""
    dk /= DENSER.get(goal, 1)

    def grid(spacing, text):
        n = [min(a, b) for a, b in zip(k, kgrid(at, spacing, flat))]
        return {'kpts': n, 'text': text} if n != k else None

    plain = 'For the ground state, which needs no more. The spectrum is then summed on a much finer mesh of its own.'
    exact = 'Coarser than usual: with exact exchange the time grows with the square of the number of k-points, and the gap of silicon is already right to about 0.01 eV with HSE06 and 0.04 eV with PBE0.'
    return {'plain': grid(dk, plain), 'exact': None if metal else grid(WIDE * dk, exact)}


def suited(advice, p, fixed=()):
    """The parameters p with what goes with their program and functional: the cutoff, the smearing, and the grid of Studio's own engine.
    fixed: names of the parameters that stay as they are."""
    p = dict(p)
    if 'ecut' not in fixed:
        p['ecut'] = advice['firm' if p['functional'] in advice['rough'] else 'cutoffs'][p['engine']]
    if 'smearing' not in fixed:
        p['smearing'] = advice['widths'][p['engine']]
    if 'kpts' not in fixed and p['engine'] == 'builtin':
        own = advice['own_grids']['exact' if M.functional_of(p).get('hybrid') else 'plain']
        if own:
            p['kpts'] = own['kpts']
    return p


def physics(gap_eV):
    """Dark-matter numbers that follow from the gap alone. Halo: v_E 232 + v_esc 544 km/s, as in src/dmtargets/constants.py."""
    if not gap_eV or gap_eV <= 0:
        return None
    v = (232.0 + 544.0) / 299792.458
    return {
        'gap_eV': gap_eV,
        'm_min_scatter_keV': 2 * gap_eV / v**2 / 1e3,
        'm_min_absorb_eV': gap_eV,
        'T_floor_K': gap_eV / (125 * 8.617333e-5),
        'below_si': gap_eV < 1.17,
    }


def validate(at, p, goal):
    """Problems with a chosen parameter set: [{level: error|warn, text}]. Errors block launching."""
    out = []

    def E(t):
        return out.append({'level': 'error', 'text': t})

    def W(t):
        return out.append({'level': 'warn', 'text': t})

    try:
        f, en = M.functional_of(p), M.get(M.ENGINES, p['engine'])
    except KeyError as e:
        E(f'unknown functional or engine {e}')
        return out
    if not M.knows(en, f):
        E(f'{f["name"]} is not available with {en["name"]} in Studio.')
    if not M.answers(en, goal):
        E(f'{en["name"]} does not support this goal in Studio.')
    size = (p.get('options') or {}).get('supercell') or [2, 2, 2]
    if goal in ('phonons', 'heat', 'conduct') and len(at) * math.prod(int(n) for n in size) == 1:
        E('A supercell of one atom moves as a whole, so it shows no forces. Choose 2 × 2 × 2 or more.')
    absent = sorted(set(at.get_chemical_symbols()) - set(VALENCE))
    if en['id'] == 'gpaw' and absent:
        others = [e['name'] for e in M.ENGINES if e['id'] not in ('gpaw', 'builtin') and M.answers(e, goal)]
        E(
            f'GPAW has no dataset for {" and ".join(absent)}. '
            + (
                f'Use {", ".join(others[:-1])}{" or " * (len(others) > 1)}{others[-1]}.'
                if others
                else 'No other program does this in Studio.'
            )
        )
    if f['id'] == 'libxc':
        try:
            M.custom_check(p.get('xc'))
        except ValueError as e:
            E(f'{e}'[:1].upper() + f'{e}'[1:] + '.')
            return out  # nothing below can be judged without a functional
    why = support.refusal(f, en['id'], goal, p)
    adv = advise(at, goal, slab=goal in M.SLABS)['functionals'].get(f['id'], {'fit': 'ok', 'why': ''})
    if why or adv['fit'] == 'no':
        E(f'{f["name"]}: {why or adv["why"]}')
    elif adv['fit'] == 'avoid':
        W(f'{f["name"]}: {adv["why"]}')
    if (
        en['id'] == 'qe'
        and (f['id'] in M.NEEDS_LIBXC or f['qe'] == 'libxc')
        and config.qe_bin()
        and not config.qe_has_libxc(config.qe_bin())
    ):
        E(
            f'{f["name"]} needs a Quantum ESPRESSO built with libxc; the one found here has none. Use GPAW, or point Settings to another build.'
        )
    if p.get('soc') and M.kinetic(p) and en['id'] == 'qe':
        E(
            'Quantum ESPRESSO cannot combine spin-orbit coupling with a meta-GGA. Use GPAW or the built-in engine, or switch spin-orbit off.'
        )
    if p.get('soc') and M.distant(f) and en['id'] == 'qe':
        names = {'gpaw': 'GPAW', 'builtin': 'the built-in engine'}
        can = ' and '.join(names[e['id']] for e in M.ENGINES if e['id'] in names and M.knows(e, f))
        E(
            f'Quantum ESPRESSO cannot combine spin-orbit coupling with {f["name"]}. '
            + (f'{can[0].upper()}{can[1:]} can. ' if can else '')
            + 'PBE+D3 also describes layers and works with it in every program that has it.'
        )
    if M.kinetic(p) and en['id'] in ('qe', 'builtin'):
        W(
            f'Pseudopotentials are made with PBE. With {f["name"]} they are less exact: gaps of Si, GaAs, MgO and LiF came out up to 0.25 eV away from those of GPAW. Use GPAW for final numbers.'
        )
    elif f.get('hybrid') and en['id'] in ('qe', 'builtin'):
        W(
            'Pseudopotentials are made with PBE. With HSE06 the gaps of Si, C and MgO came out within 0.07 eV of those of GPAW, but that of GaAs 0.18 eV smaller.'
        )
    o = p.get('options') or {}
    kernels = o.get('kernels') or []
    if f.get('hybrid') and en['id'] == 'qe' and o.get('nq'):
        if any(k % q for k, q in zip(p['kpts'], o['nq'])):
            E('The momenta of the exact exchange must fit into the k-points: use a grid that divides them.')
        elif list(o['nq']) != list(p['kpts']):
            W(
                'The exact exchange is sampled at fewer momenta than there are k-points. Gaps come out up to 1 eV and more too large. Leave out the option "nq" to use all.'
            )
    kind = character(at, goal in (*M.SLABS, 'ribbon'))[0]
    if goal == 'tddft':
        if (
            en['id'] == 'gpaw'
            and any(k in ('LR', 'Bootstrap', 'BSE') for k in kernels)
            and kind != 'molecule'
            and not (o.get('scissor') or o.get('gap_target'))
        ):
            W(
                'The kernels with electron-hole attraction need a corrected gap. Give the true gap in the options; without it the spectrum comes out too low.'
            )
        if kind == 'molecule' and any(k in ('LR', 'Bootstrap', 'BSE') for k in kernels):
            W(
                'For a single molecule only RPA and ALDA are computed; the other kernels are made for crystals.'
            )
        if 'BSE' in kernels and len(at) > 12:
            W(
                f'The Bethe-Salpeter equation grows with the sixth power of the size: {len(at)} atoms may need days and tens of GB.'
            )
        if p.get('spin'):
            E('Spin polarisation is not supported for this goal.')
        if en['id'] == 'qe' and kind == 'molecule':
            E('For a single molecule use GPAW: it removes the interaction between the periodic copies.')
    if goal == 'dfpt':
        if p.get('spin'):
            E('Spin polarisation is not supported for this goal in Studio.')
        if o.get('fields', True) and any(
            int(v) * n > 60 for v, n in zip(o.get('qgrid') or [1], p.get('kpts') or [1])
        ):
            W('Momentum grid times k-point grid is very dense: the run may take days.')
    if goal == 'tc':
        if p.get('spin'):
            E(
                'Superconductivity is set up for non-magnetic metals only. Switch spin polarisation off if there is no magnetic order.'
            )
        if kind == 'molecule':
            E('A single molecule has no Fermi surface.')
        from .engines import qe_coupling

        _, fine, momenta = qe_coupling.plan(p)
        if max(momenta) < 2:
            E(
                'With the momentum zero alone the sound waves have no energy anywhere and the coupling is not defined. Use at least 2 × 2 × 2 momenta for the vibrations.'
            )
        if any(n % q for n, q in zip(fine, momenta)):
            E(
                'The dense k-point grid must contain every momentum of the vibrations: use a k-point grid that is a multiple of the momentum grid.'
            )
        n = len(S.primitive(at)) if len(at) < 400 else len(at)
        if n > 12:
            W(
                f'{n} atoms per cell have {3 * n} vibrations at every momentum, so this is a long run. The input files can be downloaded for a cluster.'
            )
        if len(at) > n:
            W(
                f'This cell is not the smallest one: {len(at)} atoms instead of {n}. The time grows with about the fourth power.'
            )
    moments = at.get_initial_magnetic_moments()
    if p.get('spin') and en['id'] == 'qe' and moments.min() < 0 < moments.max():
        E('Moments that point both ways are set up for GPAW, VASP and ABINIT here, not for Quantum ESPRESSO.')
    if goal == 'magnetic':
        n = len(magnetism.orders(at, int(o.get('most') or 4), int(o.get('atoms') or 16)))
        if not magnetism.elements(at):
            E('None of these elements carries a magnetic moment in crystals, so there is no order to find.')
        elif (many := len(magnetism.carriers(S.primitive(at)))) > magnetism.MOST:
            E(
                f'{many} atoms of the cell can carry a moment. Studio goes through every arrangement of up to {magnetism.MOST}.'
            )
        elif n < 2:
            E('Only one arrangement fits into the largest cell allowed: raise that limit in the options.')
        if kind == 'molecule':
            E('Made for crystals and layers. For a single molecule compare spin states with "Ground state".')
    if goal == 'stability':
        try:
            L, _ = stability.phases(S.to_dict(at), p)
        except ValueError as err:
            E(str(err))
        else:
            if len(L) < 2:
                E('Studio knows no other form of this element, so there is nothing to compare with.')
        if p.get('soc'):
            W('Spin-orbit coupling is left out of these energies.')
    if goal == 'heat':
        if kind == 'molecule' or len(S.empty_axes(at)) > 1:
            E('Made for crystals and single layers: nothing else has a size that heat could change.')
        elif S.empty_axes(at) and len(at) > 1:
            W(
                'A single layer: only its lengths in the plane follow the temperature. Waves across the layer make it shrink when it is warmed, and they need a large supercell.'
            )
    empty = S.empty_axes(at)
    if goal == 'relax' and p.get('relax_cell') and kind == 'molecule':
        E('The box around a molecule is empty space: it has no size of its own. Relax the atoms only.')
    elif (
        goal == 'relax'
        and p.get('relax_cell')
        and empty
        and en['id'] not in ('gpaw', 'builtin')
        and S.layer_height(at) is None
    ):
        E(
            f'{en["name"]} can hold the empty space only for a layer that lies flat, with the empty space along z. Use GPAW, or relax the atoms only.'
        )
    if goal in ('elastic', 'eos') and (kind == 'molecule' or len(empty) > 1):
        E('Made for crystals and single layers: the cell of anything else is empty space.')
    elif goal == 'elastic' and empty and S.layer_height(at) is None:
        E('Made for layers that lie flat: turn the structure so that the empty space is along z.')
    if goal == 'conduct':
        if S.empty_axes(at):
            E(
                'Made for crystals that repeat in all three directions. In a single layer or a chain collisions stop heat so rarely that the answer depends on its size.'
            )
        elif conduct.silent(at, size):
            E(
                'In this supercell every atom is its own mirror image, and symmetry hides all collisions of the vibrations. Repeat the cell at least three times along one direction.'
            )
        if en['id'] == 'gpaw' and not config.engines()['gpaw'].get('phono3py', True):
            E(
                'Needs the package phono3py next to GPAW. Install it with: conda install -c conda-forge phono3py, or pip install phono3py. Then start Studio again.'
            )
    if goal == 'facets':
        flat = S.empty_axes(at)
        if kind == 'molecule' or len(flat) == 3:
            E('A molecule has no faces.')
        elif flat:
            E(
                'A single layer has edges instead of faces: use "Ribbon of a layer". For its faces take the crystal made of many layers.'
            )
        else:
            try:
                facets.plan(S.to_dict(at), p)
            except ValueError as err:
                E(str(err))
    if goal == 'stm':
        if kind == 'molecule':
            E('A molecule needs something to lie on. Put it on a surface or a layer first.')
        else:
            try:
                stm.plan(S.to_dict(at), p)
            except ValueError as err:
                E(str(err))
    if goal in ('gw', 'topology', 'migdal'):
        what = 'GW' if goal == 'gw' else 'This goal'
        if p.get('spin'):
            E(
                f'{what} is set up for non-magnetic crystals only. Switch spin polarisation off if the material has no magnetic order.'
            )
        if sum(at.numbers) % 2:
            E(
                f'An odd number of electrons per cell: without magnetism this is a metal, and {what[0].lower() + what[1:] if goal != "gw" else what} needs a gap.'
            )
        if kind == 'molecule':
            E(
                'Made for crystals and layers. For one molecule use "Excitations", or compare total energies with one electron more or less.'
            )
    if goal == 'transport':
        if kind == 'molecule':
            E('A single molecule carries no current. This goal needs a crystal, a chain or a layer.')
        if len(at) > 30:
            W(
                f'{len(at)} atoms: every point of the fine mesh needs the bands of the whole cell, so this may take many hours.'
            )
    if goal == 'gw':
        if S.vacuum_axis(at) is not None:
            W(
                'A single layer: its periodic images screen each other, so the gap comes out too small and changes slowly with the empty space.'
            )
        if len(at) > 12:
            W(f'The time for GW grows with the fourth power of the size: {len(at)} atoms may need days.')
    if goal == 'topology' and kind != 'molecule':
        route, centre = o.get('route'), S.inversion_centre(at) is not None
        if (
            centre
            and route != 'flow'
            and any(int(n) % 2 for i, n in enumerate(p.get('kpts') or []) if i != S.vacuum_axis(at))
        ):
            E(
                'Use even numbers of k-points: only then does the grid hold all momenta with k = -k, where the parities are read.'
            )
    if goal in M.WANNIER:
        if p.get('spin'):
            E('Wannier functions of magnetic crystals are not set up in Studio.')
        if p.get('soc') and en['id'] != 'qe':
            E('Wannier functions with spin-orbit coupling need Quantum ESPRESSO here.')
        if sum(at.numbers) % 2:
            E(
                'An odd number of electrons per cell: without magnetism this is a metal. Wannier functions are set up here for materials with the same number of filled bands at every momentum.'
            )
        if not config.wannier90():
            W(
                'wannier90.x was not found on this computer. Install it (conda install -c conda-forge wannier90) or download the inputs and run them elsewhere.'
            )
    if p.get('soc') and goal not in M.SPIN_ORBIT.get(en['id'], ()) and en['id'] in M.SPIN_ORBIT:
        other = goal in M.SPIN_ORBIT['qe']
        W(
            f'{en["name"]} ignores spin-orbit coupling for this goal here.'
            + (' Quantum ESPRESSO can include it.' if other else '')
        )
    if p.get('soc') and en['id'] == 'abinit':
        E(
            'Spin-orbit coupling is not set up for ABINIT in Studio. Use GPAW, Quantum ESPRESSO or the built-in engine.'
        )
    if p.get('soc') and p.get('spin'):
        E('Spin-orbit coupling together with magnetism is not supported in Studio yet. Run them separately.')
    may = sorted(set(at.get_chemical_symbols()) & set(MAGNETIC))
    if goal in M.SPINLESS and may and not p.get('spin'):
        W(
            f'{" and ".join(may)} can carry a magnetic moment, which this goal leaves out. Run "Ground state" first: the numbers here only hold if the moments vanish there.'
        )
    rare = sorted(set(at.get_chemical_symbols()) & M.LANTHANIDES)
    if en['id'] == 'gpaw' and f['id'] == 'GLLB-SC' and rare:
        E(f'GPAW has no GLLB-SC dataset for {", ".join(rare)}. Use TB09 or HSE06 for the gap.')
    if f.get('needs_U') and not p.get('U'):
        E('PBE+U needs at least one element with a U value.')
    for e in p.get('U') or {}:
        if e not in M.HUBBARD_L:
            E(f'No Hubbard channel is set up for {e}.')
    k = p.get('kpts') or []
    if len(k) != 3 or any(int(x) < 1 or int(x) > 60 for x in k):
        E('The k-point grid needs three whole numbers between 1 and 60.')
    if goal == 'ribbon' and len(k) == 3 and (int(k[1]) != 1 or int(k[2]) != 1):
        W(
            'A ribbon needs only one k-point across it and one across the empty space (the second and third number).'
        )
    if (
        p['engine'] == 'gpaw'
        and p.get('spin')
        and 'M06' in f'{f.get("gpaw")} {p.get("xc")}'
        and hollow(at, goal)
    ):
        E(
            'M06-L with two spin directions does not settle around empty space: at some points it lets electrons gain energy without limit. Use r²SCAN.'
        )
    if goal == 'dots' and 'orbitals' in (o.get('levels'), o.get('relax_in')):
        from .engines import gpaw_dots

        if gpaw_dots.needs_waves(p):
            E(
                f'{f["name"]} needs plane waves here: choose them, or "Suggested", for the relaxation and the levels.'
            )
    if goal in M.SLABS and len(k) == 3 and int(k[2]) != 1:
        W('A slab needs only one k-point along the vacuum direction (the third number).')
    if not 100 <= float(p.get('ecut', 0)) <= 3000:
        E('The cutoff must be between 100 and 3000 eV.')
    elif en['id'] in ('qe', 'builtin', 'abinit'):
        els = sorted(set(at.get_chemical_symbols()))
        soft = not rough(p['functional']) and is_soft(els, bool(p.get('soc')), goal, p.get('pseudos'))
        low, top = cutoff_nc(els, 'quick', soft=soft)
        if p['ecut'] < 0.8 * low:
            W(
                f'A cutoff of {p["ecut"]:g} eV ({p["ecut"] / RYDBERG:.0f} Ry) is too low: with these pseudopotentials even a quick look at '
                f'{top or " and ".join(els)} needs {low} eV.'
            )
    if not 0 < float(p.get('smearing', 0)) <= 1:
        E('The smearing width must be between 0 and 1 eV.')
    if goal == 'dynamics':
        from .engines import gpaw_dynamics

        big = len(at) * int(np.prod(gpaw_dynamics.settings(p, S.to_dict(at))['repeat']))
        if big > 200:
            W(f'{big} atoms after repeating the cell: every call of DFT takes long. Repeat it less often.')
    if len(at) > 150:
        W(f'{len(at)} atoms: expect days on a workstation. Consider a cluster: "Export", then "Whole run".')
    prim = S.primitive(at)
    if len(prim) < len(at) and goal not in (*M.SLABS, 'interface', 'defect', 'barrier', 'ribbon', 'dots'):
        W(
            f'This cell is {len(at) // len(prim)} times larger than the primitive cell. The primitive cell gives the same physics much faster.'
        )
    md = S.min_distance(at)
    if md and md['ratio'] < 0.55:
        E(f'{md["pair"][0]} and {md["pair"][1]} are only {md["d"]:.2f} A apart. Fix the structure first.')
    return out
