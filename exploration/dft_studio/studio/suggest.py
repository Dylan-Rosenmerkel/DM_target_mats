"""Suggests the settings for a crystal and a question, each with its reason.

`advise` asks one function after the other: which functional, how many k-points, which cutoff, coupling of spin and orbit, program, magnetic moments, and
smearing. Each reads the facts about the crystal from a `Case` and tells its reason with `Case.say`."""

import math

from ase.data import atomic_numbers

from . import magnetism, support
from . import methods as M
from . import structures as S
from .accuracy import (
    COLD,
    COLD_ONES,
    DOT_CUTOFF,
    FIRM,
    FIRM_BARRIER,
    FIRM_FORCES,
    HARD,
    NEEDS,
    PAW,
    QUALITY,
    STIFF,
    STRESS,
    TC_WIDTH,
    VALENCE,
    WARM,
    cutoff_nc,
    is_soft,
    rough,
)
from .grids import EVEN, TC_SPACING, kgrid, own_grids, reciprocal_lengths, spacing, tied
from .kinds import MAGNETIC, character, flat_axes, hollow, partners, unpaired_electrons

NARROW = 0.5  # eV
HEAVY = ('Pb', 'Bi', 'Tl', 'Hg', 'Po')
REACH = {'quick': 7.5, 'standard': 10.0, 'tight': 13.0}  # A: see structures.repeats()
# atoms in a cell with one displaced atom; 135: 3 x 3 x 3 cells of Bi2Te3
MOVED = {'quick': 64, 'standard': 135, 'tight': 200}
EMPTY_CELL = 'TB09 is made for crystals that fill their cell. With empty space most runs never settle: of the two single layers tried, MoS2 worked in cells up to 13 A high (gap 1.80 eV in all of them), BN in none. Use PBE or HSE06 if it stops.'
LATTICE = (
    'relax',
    'eos',
    'phonons',
    'heat',
    'conduct',
    'elastic',
    'dynamics',
)  # questions about where atoms rest and how they move
PULLED = tuple(g for g in LATTICE if g != 'dynamics')  # those that a missing attraction between layers spoils
WEAK = {
    'layered': 'Layered crystal (empty gap of {layer} A between layers): PBE misses the attraction between the layers, so use a van der Waals functional.',
    'molecular': 'Separate molecules held together by weak forces. Plain PBE lets such crystals fall apart, so a van der Waals term is needed.',
    'porous': 'Open framework: large parts of the walls only touch through weak forces, so include a van der Waals term.',
}


class Case:
    """One crystal and one question: the facts that decide the settings, and the reasons told so far."""

    def __init__(self, at, goal, quality, gap, slab, computed, unpaired):
        self.at, self.goal, self.quality = at, goal, quality
        self.gap, self.slab, self.computed = gap, slab, computed
        self.reasons = []
        self.els = sorted(set(at.get_chemical_symbols()))
        self.hard = sorted(HARD & set(self.els))
        self.kind, self.layer = character(at, slab or goal == 'ribbon')
        self.empty = hollow(at, goal, slab)
        self.flat = flat_axes(at, 'slab' if slab else goal)
        self.vdw = self.kind in WEAK and WEAK[self.kind].format(layer=self.layer)
        self.metal = gap is not None and gap < 1e-3
        self.narrow = gap is not None and 1e-3 <= gap < NARROW
        self.absent = [e for e in self.els if e not in VALENCE]  # GPAW has no data for them
        self.elsewhere = bool(self.absent) and M.answers(M.get(M.ENGINES, 'qe'), goal)
        self._look_for_moments(unpaired)

    def _look_for_moments(self, unpaired):
        """Elements that may be magnetic, electrons that stay on their atom, and electrons without a partner."""
        at, goal, els = self.at, self.goal, self.els
        known = magnetism.MOMENT if goal == 'magnetic' else MAGNETIC
        self.magnets = [e for e in els if e in known]
        self.given = at.get_initial_magnetic_moments().any()
        if goal == 'dots' and self.given:
            unpaired = round(abs(at.get_initial_magnetic_moments().sum()))
        self.unpaired = unpaired_electrons(at, self.kind, unpaired)
        holders = {
            e: partners(e, els)
            for e in self.magnets
            if e in M.HUBBARD_U and not self.metal or e in M.LANTHANIDES
        }
        self.localized = [e for e, near in holders.items() if near or e in M.LANTHANIDES]
        held = set().union(*(holders[e] for e in self.localized))
        self.where = ', '.join(self.localized) + (f' with {"/".join(sorted(held))}' if held else '')
        if goal == 'magnetic' and self.gap is None and not self.localized:
            self.metal = True  # most magnets without localised electrons are

    def heavier(self, Z):
        return [e for e in self.els if atomic_numbers[e] >= Z]

    def say(self, key, text):
        self.reasons.append({'key': key, 'text': text})


# ---------------------------------------------------------------- the functional: one choice for every question, or a function that looks at the crystal


def _first_look(c):
    if c.localized:
        return (
            'PBE+U',
            f'{c.where}: localised d or f electrons. Plain PBE often makes these metallic, so PBE+U is the usual first step.',
        )
    better = 'HSE06' if c.empty else 'TB09 or HSE06'
    return (
        'PBE',
        f'PBE for the first look and for band shapes. Then repeat the ground state with {better} for the size of the gap.',
    )


def _lattice(c):
    if c.vdw:
        return 'vdW-DF-cx' if c.kind == 'layered' else 'PBE+D3', c.vdw
    if c.kind == 'molecule':
        return 'PBE', 'A single molecule: PBE bond lengths are good to about 0.01 A.'
    return (
        'PBEsol',
        "PBEsol gives the best lattice constants per unit of computer time in this project's tests (Si +0.14 %, GaAs +0.13 %), and good lattices give good vibrations and stiffness.",
    )


def _optics(c):
    if c.metal:
        return 'PBE', 'PBE: a metal has no gap that needs correcting.'
    if c.kind == 'molecule' and c.empty:
        return (
            'PBE',
            'PBE. Its gap comes out too small. TB09, the usual choice for crystals, is not made for empty space around a molecule.',
        )
    if c.empty:
        return (
            'PBE',
            'PBE. Its gap comes out too small: give the true gap in the options and Studio shifts the empty bands to match it. TB09, the usual choice for crystals, often fails with empty space in the cell.',
        )
    return (
        'TB09',
        'TB09 opens the gap to a realistic value, so the absorption starts at the right energy.',
    )


def _excited(c):
    return (
        'PBE',
        'PBE orbitals with the matching local kernel. The excitation energies of molecules then come out within a few tenths of an eV.'
        if c.kind == 'molecule'
        else 'PBE orbitals; give the true gap in the options and Studio shifts the empty bands to match it before the response is computed.',
    )


def _transport(c):
    if c.localized:
        return 'PBE+U', f'{c.where}: localised d or f electrons, which plain PBE spreads out too far.'
    # silicon has a small gap too, but its electrons and holes sit at different momenta, too far apart to repel each other
    if not (c.metal or c.empty) and (c.gap is None or c.gap < (0.9 if len(c.els) == 1 else 1.6)):
        return (
            'TB09',
            'TB09 for semiconductors with a small gap. PBE closes such gaps, and bands on both sides of a small gap become too light. The masses of TB09 come out somewhat too heavy, by up to a third in GaAs.',
        )
    return 'PBE', 'PBE: it describes the shape of the bands well when they do not depend on a small gap.'


def _topology(c):
    return (
        'PBE',
        'PBE first. It makes gaps too small and so finds too many topological insulators: when the result says that the margin is small, repeat with HSE06'
        + ('.' if c.empty else ', or TB09 for a crystal with a centre of inversion.'),
    )


def _magnetic(c):
    if c.localized:
        return (
            'PBE+U',
            f'{c.where}: localised d or f electrons. PBE lets them hop too easily and so overestimates their coupling; PBE+U corrects this. The coupling falls roughly as 1/U, so compare two values of U before you trust the temperature.',
        )
    return 'PBE', 'PBE describes the moments of most magnetic metals well.'


def _stability(c):
    if c.vdw:
        return (
            'PBE+D3',
            'Atoms, layers or molecules held by weak forces: with the van der Waals term, for every crystal of the comparison.',
        )
    return (
        'PBE',
        'PBE: its errors are known best. It is off by about 0.1 eV per atom against the elements, and by a few hundredths between compounds. r2SCAN is the usual second opinion.',
    )


def _facets(c):
    if c.vdw:
        return (
            'PBE+D3',
            'Weak forces hold the layers or molecules together, so the cost of parting them needs the van der Waals term.',
        )
    return (
        'PBEsol',
        'PBEsol was made for solids and their surfaces. PBE makes surfaces too cheap, by about a fifth in metals; the order of the faces, and with it the shape, changes little.',
    )


def _response(c):
    if c.vdw:
        return (
            'PBE',
            'Plain PBE: perturbation theory here has no van der Waals term. Keep the measured cell, or use the Phonons goal, which includes one.',
        )
    return (
        'PBEsol',
        'PBEsol gives the best lattice constants for its cost, and vibrations follow the lattice.',
    )


def _barrier(c):
    return (
        'PBE+D3' if c.vdw else 'PBE',
        'PBE'
        + (' with the attraction between layers or molecules (D3)' if c.vdw else '')
        + ' is the usual choice for hops in solids, good to about 0.1 eV. Reactions of molecules come out 0.2 to 0.3 eV too low: confirm those with a hybrid.',
    )


_LINE_UP = (
    'PBE',
    'PBE is reliable for the electrostatic line-up. Correct the band edges afterwards with HSE06 on the bulk crystals, which is far cheaper than a hybrid slab.',
)
FUNCTIONAL = {
    **dict.fromkeys(('scf', 'bands', 'dos'), _first_look),
    **dict.fromkeys(LATTICE, _lattice),
    **dict.fromkeys(('slab', 'interface'), _LINE_UP),
    'optics': _optics,
    'tddft': _excited,
    'transport': _transport,
    'topology': _topology,
    'magnetic': _magnetic,
    'stability': _stability,
    'facets': _facets,
    'dfpt': _response,
    'barrier': _barrier,
    'plasmon': (
        'PBE',
        'PBE. A plasmon depends on how many electrons take part, which every functional describes well. The size of the gap matters little, unless d electrons lie close below the plasmon, as in silver.',
    ),
    'edges': (
        'PBE',
        'PBE. Whether states run along an edge follows from the bands of the whole crystal, and PBE has their order right in most materials. If its gap is wrong in sign, as in InSb or HgTe, repeat with HSE06 and judge the protection from that.',
    ),
    'berry': (
        'PBE',
        'PBE. Which way electrons turn and where spins point follows from symmetry and the kind of orbitals, which PBE has right. The size grows as the gap gets smaller, and PBE gaps are too small: take curvatures as upper limits, or repeat with HSE06.',
    ),
    'wannier': (
        'PBE',
        'The shape of the orbitals hardly depends on the functional, so PBE is enough.',
    ),
    'gw': (
        'PBE',
        'PBE as the starting point, the usual choice. GW then replaces its exchange-correlation potential, so the result no longer carries the PBE gap error, only a weaker dependence on the PBE orbitals.',
    ),
    'migdal': (
        'PBE',
        'PBE orbitals. Its gap is too small, and the lowest energies count most here: the measured gap of the library, or one you give in the options, moves the empty bands up.',
    ),
    'ribbon': (
        'PBE',
        'PBE, as in most published work on ribbons, so the numbers compare. Its gaps are too small, those of magnetic edges by a factor of about two: use HSE06 for the gap once the ribbon is relaxed.',
    ),
    'dots': (
        'PBE',
        'PBE, as in most published work on dots. It gets the gap itself too small, by about as much in the dot as in the crystal, so how far the size opens the gap comes out much better. HSE06 gives better gaps and takes many times longer.',
    ),
    'stm': (
        'PBE',
        'PBE. A picture depends on where the states sit, which all functionals agree on; the voltage at which the empty ones appear does not, because the gap is too small.',
    ),
    'adsorb': (
        'PBE+D3',
        'PBE with a van der Waals term, without which molecules hardly stick at all. PBE alone holds atoms and small molecules on metals too firmly by a few tenths of an eV; RPBE or BEEF-vdW, which was made for this question, is the usual second opinion.',
    ),
    'defect': (
        'PBE',
        'PBE for the first map of the levels. Its gap is too small, so levels may sit too close to the band edges; confirm deep levels with HSE06.',
    ),
    'tc': (
        'PBE',
        'PBE, the usual choice for electron-phonon coupling. Relax the crystal with the same functional first: soft lattices give soft vibrations and too much coupling.',
    ),
    'converge': (
        'PBE',
        'Converge cutoff and k-points with PBE. The same settings then carry over to the more expensive functionals (check meta-GGAs once more).',
    ),
}


def _functional(c):
    choice = FUNCTIONAL.get(c.goal, FUNCTIONAL['converge'])
    name, why = choice(c) if callable(choice) else choice
    if c.elsewhere and support.refusal(M.functional(name), 'qe', c.goal, {}):
        name = 'PBE'
        why = f'PBE. The functional usually suggested here needs GPAW, which has no dataset for {" and ".join(c.absent)}.'
    c.say('functional', why)
    return name


def _fit(c, f, chosen):
    """How well a functional of the catalogue suits: ('best', 'good', 'ok', 'avoid' or 'no', why). chosen: the name of the suggested one."""
    name, goal = f['id'], c.goal
    if not support.possible(f, goal):
        refusals = iter(support.refusals(f, goal).values())
        return 'no', next(refusals, 'No program that Studio knows has this functional for this goal.')
    if name == chosen:
        return 'best', next(x['text'] for x in c.reasons if x['key'] == 'functional')
    if name == 'TB09' and c.empty:
        return 'avoid', EMPTY_CELL
    if name in ('HSE06', 'TB09', 'GLLB-SC') and goal == 'scf':
        return 'good', 'Good choice for the size of the gap.'
    if name in ('HSE06', 'TB09') and goal == 'topology':
        return 'good', 'Realistic gaps: use it to confirm a class that PBE finds with a small margin.'
    if name == 'HSE06' and goal == 'defect':
        return 'good', 'The standard for final defect levels. Expect 50 to 100 times the PBE time.'
    if c.vdw and goal in PULLED and (f.get('disp') or M.distant(f)):
        return 'good', f['short']
    if name == 'r2SCAN' and goal in (*PULLED, 'bands', 'scf', 'stability'):
        return 'good', f['short']
    if f.get('needs_U') and not c.magnets and not set(c.els) & set(M.HUBBARD_L):
        return 'no', 'No d- or f-element here that would need a Hubbard U.'
    if f.get('hybrid') and c.metal:
        return 'avoid', 'Exact exchange is wrong for metals.'
    if c.vdw and goal in PULLED and name in ('PBE', 'LDA', 'PBEsol'):
        return (
            'avoid',
            'No van der Waals attraction: the distance between layers or molecules will be wrong, or right by accident.',
        )
    return 'ok', f['short']


# ---------------------------------------------------------------- the numerical settings

# what else there is to know about the k-points of some questions
ABOUT_GRID = {
    'magnetic': 'Every arrangement has its own cell; Studio gives each the same distance between k-points.',
    'stability': 'For the material. Every other crystal gets the same distance between k-points, metals a smaller one.',
    'facets': 'For the material. Every slab and its bulk cell get the same distance between k-points in the plane of the face.',
    'topology': 'Even numbers, so that the grid holds the eight momenta with k = -k, where the parities are read.',
}


def _spacing(c):
    """The largest distance between k-points, 1/A."""
    dk = spacing(c.quality, c.kind, c.metal, c.goal)
    if c.kind == 'molecule':
        why = 'One molecule in a box: a single k-point is exact, because nothing repeats.'
    elif c.metal:
        why = 'Metal or semimetal: the Fermi surface needs a denser k-point grid.'
    elif c.narrow:
        dk *= 0.8
        why = f'Narrow gap ({c.gap:g} eV): bands curve sharply near the edges, so the grid is denser than usual.'
    elif c.kind in ('molecular', 'porous'):
        why = 'Molecules or a large framework: the bands are nearly flat, so fewer k-points are enough.'
    else:
        why = f'Spacing of at most {dk:.2g} per Angstrom between k-points, along every direction of the reciprocal cell.'
    c.say('kpts', why)
    return dk


def _grid(c, dk):
    alone = c.kind == 'molecule'
    if c.goal == 'dos':
        c.say('kpts', 'Densities of states need more k-points than energies do.')
    if c.flat and not c.slab:
        what = 'A single layer' if len(c.flat) == 1 else 'A ribbon'
        c.say('kpts', f'{what}: one k-point is enough across the empty space.')
    k = [1, 1, 1] if alone else kgrid(c.at.cell[:] if c.slab else c.at, dk, c.flat)
    if c.goal in EVEN and not alone:
        k = [n + n % 2 if n > 1 else n for n in k]
    if c.goal == 'tc':
        if not alone:
            k = [2 * n if n > 1 else 1 for n in kgrid(c.at, TC_SPACING[c.quality], c.flat)]
        c.say(
            'kpts',
            'Twice the momentum grid: the k-points must contain every momentum of the vibrations.',
        )
    if c.goal in ABOUT_GRID:
        c.say('kpts', ABOUT_GRID[c.goal])
    return k


def _cutoff(c):
    """The plane-wave cutoff for the programs with the PAW method, eV."""
    goal, hard, quick = c.goal, c.hard, c.quality == 'quick'
    e = QUALITY[c.quality]['paw']
    if goal == 'dots' and c.quality == 'standard':
        e = DOT_CUTOFF
        c.say(
            'ecut',
            f'{e} eV: levels settle earlier than total energies. In Si29H36 the gap is the same within 1 meV at 340 and at 500 eV, and those of PbS, InP, CdSe and AgCl change by less than 7 meV from 400 to 500 eV.',
        )
    names = ' and '.join(hard)
    sharp = f'{names}: these atoms hold their electrons in sharp orbitals'
    if hard and e < FIRM and goal not in ('eos', 'heat', 'elastic', 'relax', 'stability', 'barrier'):
        e = FIRM
        c.say('ecut', f'{sharp}. With less, the gap can be wrong by half an eV.')
    if goal == 'barrier' and hard:
        e = max(e, FIRM_BARRIER)
        c.say(
            'ecut',
            f'{sharp}, and the height of a barrier depends on it: at 350 eV that of ammonia comes out twice as high.',
        )
    elif goal == 'elastic' and hard:
        e = max(e, STIFF)
        c.say(
            'ecut',
            f'{sharp}. At lower cutoffs the stress misses many GPa, and the constants with it.',
        )
    elif goal in ('eos', 'heat', 'elastic') or (goal == 'relax' and not quick):
        e = max(e, 450 if quick else 600)
        c.say(
            'ecut',
            'Stress and volumes need a higher cutoff than energies do (otherwise the cell shrinks artificially).',
        )
    elif goal == 'relax' and hard:
        alone = c.kind == 'molecule'
        e = max(e, FIRM_FORCES if alone else FIRM)
        c.say(
            'ecut', f'{sharp}, so {"bonds need" if alone else "the cell needs"} a higher cutoff than usual.'
        )
    if goal == 'stability' and hard:
        e = max(e, FIRM)
        c.say(
            'ecut',
            f'{names}: molecule and crystal hold these atoms differently, so their error does not cancel unless the cutoff is high enough.',
        )
    return e


def _cutoff_nc(c, soc):
    """The cutoff for the programs with norm-conserving pseudopotentials, eV."""
    stress = c.goal in STRESS
    e, top = cutoff_nc(c.els, c.quality, stress and c.kind != 'molecule', is_soft(c.els, soc, c.goal))
    if top:
        c.say(
            'ecut_nc',
            f'{top} needs {e} eV with these pseudopotentials'
            + (', because the stress on the cell converges last.' if stress else '.'),
        )
    elif e < QUALITY[c.quality]['nc']:
        c.say('ecut_nc', f'{" and ".join(c.els)}: soft pseudopotentials, for which {e} eV is enough.')
    return e


def _width(c):
    """The smearing of the levels, eV, for a program that uses the Fermi function."""
    response = c.metal and c.goal in ('optics', 'tddft', 'plasmon')
    if c.goal == 'tc':
        w = TC_WIDTH
    elif c.metal:
        w = 0.2 if response else WARM
    else:
        w = 0.01 if (c.gap or 0) > NARROW or c.kind in ('molecule', 'molecular') else 0.02
    if not c.metal:
        more = ' Kept small here so that it does not blur the gap.'
    elif w == WARM:
        more = (
            f' Metal: {WARM:g} eV with the Fermi function, as in GPAW. Quantum ESPRESSO and the built-in engine use cold smearing, which changes the energy '
            f'less but also smooths less: they get {COLD:g} eV, which smooths about equally.'
        )
    else:
        more = f' Metal: {w:g} eV.'
    if response:
        more += (
            ' The free electrons enter through an integral over the Fermi surface, which needs more of it.'
        )
    c.say('smearing', M.SMEARING_HELP + more)
    return w


# ---------------------------------------------------------------- spin and program


def _coupling(c, spin):
    """Whether to couple spin and orbit."""
    goal, heavy = c.goal, c.heavier(49)
    if goal in ('topology', 'berry'):
        c.say(
            'soc',
            'Always included for this goal: it is what makes a topological insulator.'
            if goal == 'topology'
            else 'On, because without it both spins share the same bands and there is nothing to see of them.',
        )
        return True
    if goal == 'transport' and c.heavier(31) and not c.magnets:
        c.say(
            'soc',
            f'{", ".join(c.heavier(31))}: spin-orbit coupling splits the highest filled bands and changes the mass of the holes. It costs little here.',
        )
        return True
    soc = bool(heavy) and goal in ('scf', 'bands', 'dots', 'gw') and not spin
    if heavy:
        if soc:
            more = ''
        elif spin and goal in ('scf', 'bands'):
            more = ' Here it cannot be combined with magnetic moments. If these vanish in the run, switch magnetism off and the coupling on.'
        else:
            more = ' It is not included here unless you switch it on.'
        c.say(
            'soc',
            f'{", ".join(heavy)}: spin-orbit coupling shifts the band edges by roughly 0.1 eV or more.{more}',
        )
    return soc


def _program(c, soc):
    if c.goal in ('dfpt', 'tc'):
        name = 'qe'
        why = 'Quantum ESPRESSO: its ph.x computes the response of the electrons to displaced atoms directly. It needs one pseudopotential file per element.'
    elif c.goal == 'berry':
        name = 'qe'
        why = 'Quantum ESPRESSO, which puts the coupling of spin and orbit into the Wannier functions. GPAW gives the curvature too, without the spins.'
    elif c.elsewhere:
        name = 'qe'
        why = f'Quantum ESPRESSO, because GPAW has no dataset for {" and ".join(c.absent)}.'
        if own := [e for e in c.absent if e not in NEEDS]:
            why += f' The PseudoDojo set has none for {" and ".join(own)} either: put a pseudopotential file into a folder that is listed in Settings.'
    elif soc and set(c.els) & set(HEAVY):
        name = 'gpaw'
        why = 'GPAW with the ZORA form of spin-orbit coupling. For an element this heavy, confirm the gap once with Quantum ESPRESSO, which treats it self-consistently.'
    else:
        name = 'gpaw'
        why = 'GPAW: it comes with data for these elements, and it can answer every question here.'
    c.say('engine', why)
    return name


def _moments(c, spin):
    """What to know about the two directions of spin."""
    if c.unpaired:
        c.say(
            'spin',
            f'{c.unpaired} unpaired electron{"s" * (c.unpaired > 1)}: the two spin directions need their own orbitals. The number is kept during the run.',
        )
    elif c.goal == 'dots' and c.given:
        c.say(
            'spin',
            'Every dot has electrons that cannot pair up. They start parallel on all dots, and their number is free to change.',
        )
    elif c.magnets:
        if not spin:
            more = ', which this goal leaves out. Run "Ground state" first: the numbers here only hold if the moments vanish there.'
        elif c.goal == 'magnetic':
            more = '. Every arrangement starts from large moments, which then settle.'
        elif c.given:
            more = '. The run starts from the order of the moments in this structure.'
        else:
            more = '. The run starts from a ferromagnetic guess; the goal "Magnetic order" compares it with other arrangements.'
        c.say('spin', f'{", ".join(c.magnets)} can carry a magnetic moment{more}')


def _options(c, k):
    """Options of the question that depend on the crystal."""
    if c.goal == 'tc':
        return {'qgrid': [max(1, n // 2) for n in k]}
    if c.goal == 'migdal' and c.gap:
        return {'gap_target': c.gap}
    if c.goal in ('phonons', 'heat', 'conduct', 'dfpt'):
        # perturbation theory computes every momentum in the small cell, so only displaced atoms have to mind their number
        most = math.inf if c.goal == 'dfpt' else MOVED[c.quality]
        once = [0, 1, 2] if c.kind == 'molecule' else c.flat
        n = S.repeats(c.at.cell[:], len(c.at), once, REACH[c.quality], most)
        return {'qgrid' if c.goal == 'dfpt' else 'supercell': n}
    return None


def _catalogue(c, chosen):
    """{functional: {fit, why, engines: {program: why it cannot}}}"""
    out = {}
    for f in M.functionals():
        fit, why = _fit(c, f, chosen)
        no = support.refusals(f, c.goal)
        out[f['id']] = {'fit': fit, 'why': why, **({'engines': no} if no else {})}
    return out


def advise(at, goal='scf', quality='standard', gap=None, slab=False, computed=False, unpaired=None):
    """-> {params, cutoffs and widths (of the smearing): {engine: eV}, reasons: [{key, text}], functionals: {id: {fit, why}}, ...}. The reason
    'ecut' is for the programs with the PAW method, 'ecut_nc' for the others. firm: the cutoffs for the functionals `rough`."""
    c = Case(at, goal, quality, gap, slab, computed, unpaired)
    q = QUALITY[quality]
    functional = _functional(c)
    dk = _spacing(c)
    k = _grid(c, dk)
    paw = _cutoff(c)
    # a goal without moments gets none, unless the crystal is known to have them: then the page says that the two do not go together
    spin = bool(c.unpaired or c.given or c.magnets and goal not in M.SPINLESS)
    soc = _coupling(c, spin)
    engine = _program(c, soc)
    _moments(c, spin)
    width = _width(c)
    fits = _catalogue(c, functional)
    nc = _cutoff_nc(c, soc)

    programs = (*PAW, 'qe', 'builtin', 'abinit')
    cutoffs = {x: paw if x in PAW else nc for x in programs}
    widths = {x: COLD if width == WARM and x in COLD_ONES else width for x in programs}
    options = _options(c, k)
    alone = c.kind == 'molecule'
    return {
        'params': {
            'functional': functional,
            'engine': engine,
            'quality': quality,
            'ecut': cutoffs[engine],
            'kpts': k,
            'smearing': widths[engine],
            'conv': q['conv'],
            'fmax': q['fmax'],
            'soc': soc,
            'spin': spin,
            **({'unpaired': c.unpaired} if c.unpaired else {}),
            'U': {x: M.HUBBARD_START[x] for x in c.localized} if functional == 'PBE+U' else {},
            'relax_cell': goal == 'relax' and bool(computed) and not alone,
            **({'options': options} if options else {}),
        },
        'cutoffs': cutoffs,
        'widths': widths,
        'own_grids': own_grids(at, k, dk, c.flat, c.metal, goal),
        'firm': {x: paw if x in PAW else max(nc, q['nc']) for x in programs},
        'rough': ['libxc', *(f['id'] for f in M.functionals() if rough(f['id']))],
        'reasons': c.reasons,
        'functionals': fits,
        'grid': {  # what the page needs to make the k-point grid coarser or finer
            'lengths': reciprocal_lengths(at.cell[:]).tolist(),
            'flat': c.flat,
            'tied': [] if alone or slab else tied(at, c.flat),
            'even': goal in EVEN,
            'one': alone,
        },
        'layer_gap': c.layer,
        'character': c.kind,
        'quality': {name: {'name': v['name'], 'note': v['note']} for name, v in QUALITY.items()},
    }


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


def suitability(at, goal, functional, slab=False):
    """How well one functional (its id) suits a crystal and a question: ('best', 'good', 'ok', 'avoid' or 'no', why)."""
    c = Case(at, goal, 'standard', None, slab, False, None)
    f = next((x for x in M.functionals() if x['id'] == functional), None)
    return _fit(c, f, _functional(c)) if f else ('ok', '')
