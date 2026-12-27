"""What Studio knows about functionals, engines and goals: the text shown in the interface and the rules the advisor uses.

Accuracy numbers marked "this project" are read live from data/benchmarks (accuracy_table), not typed in here.
"""

import glob
import math
import os

import numpy as np
from ase.data import atomic_numbers

from . import REPO, ROOT, magnetism, own_calculations, own_functionals
from .files import data, read_json

_D = os.path.join(ROOT, 'data')
FUNCTIONALS = data('functionals')  # source: data/make_methods.py
_LIBXC = None
YUKAWA, NONLOCAL = 512 | 4096, 1024  # libxc.h: exact exchange with exp(-r)/r, VV10 correlation
CUSTOM = {
    'id': 'libxc',
    'name': 'Any libxc functional',
    'group': 'Expert: any libxc functional',
    'year': None,
    'cost': 1,
    'gpaw': 'libxc',
    'qe': 'libxc',
    'builtin': 'libxc',
    'abinit': None,
    'vasp': None,
    'short': 'Choose the exchange and the correlation part yourself from the libxc library.',
    'use': [
        'Reproducing a paper that used an unusual functional',
        'Testing how sensitive a result is to the functional',
    ],
    'avoid': ['Unless you know why you want it: most of these were designed for a special purpose'],
    'gap': 'depends',
    'lattice': 'depends',
    'ref': ['Lehtola et al., SoftwareX 7, 1 (2018)', '10.1016/j.softx.2017.11.002'],
}


# Results that were computed elsewhere may come from a functional or program that Studio does not know.
UNKNOWN = {
    'id': 'unknown',
    'name': 'Functional not recognised',
    'group': 'Imported results',
    'year': None,
    'cost': 1,
    'gpaw': None,
    'qe': None,
    'builtin': None,
    'abinit': None,
    'vasp': None,
    'short': 'The file does not name a functional that Studio knows.',
    'use': [],
    'avoid': [],
    'gap': 'unknown',
    'lattice': 'unknown',
    'ref': None,
}


def libxc():
    """Every functional of libxc with a usability verdict for the "any libxc" option: {id: row + usable, why, only, si_gap}.

    only: 'builtin' for those with exact exchange, which no other engine can take from the library. si_gap: gap of silicon (eV) from
    data/make_libxc_tests.py, which ran each of them once, in GPAW or in that engine. A test of running, not of accuracy.
    """
    global _LIBXC
    if _LIBXC is None:
        rows = {}
        tested = read_json(os.path.join(_D, 'libxc_tests.json'), {})
        for r in data('libxc')['functionals']:
            why = (
                ''
                if r['kind'] in ('X', 'C', 'XC')
                else 'a kinetic-energy functional, not exchange-correlation'
            )
            n, hybrid = r['id'], r['family'].startswith('HYB')
            if not why and hybrid and r['flags'] & YUKAWA:
                why = 'a hybrid whose exchange has a range that the engines do not have'
            elif not why and hybrid and r['flags'] & NONLOCAL:
                why = 'a hybrid with a nonlocal correlation, which the engines do not combine'
            elif not why and ('_1D_' in n or '_2D_' in n):
                why = 'made for one- or two-dimensional model systems'
            elif not why and r['lapl'] and n not in ('MGGA_X_TB09', 'MGGA_X_BJ06'):
                why = 'needs the Laplacian of the density, which the engines do not provide'
            elif not why and not hybrid and r['family'] not in ('LDA', 'GGA', 'MGGA'):
                why = 'not a semilocal functional'
            elif not why and not r['energy']:
                why = 'a potential with no energy, at which the engines stop (TB09 is in the main list)'
            elif not why and 'electron-proton' in r['name']:
                why = 'made for the attraction between electrons and quantum protons'
            t = tested.get(n, {})
            if not why and t and not t['ok']:
                why = 'a functional that did not run on silicon: ' + t['error']
            only = 'builtin' if hybrid else None
            rows[n] = dict(r, usable=not why, why=why, only=only, si_gap=t.get('gap'))
        _LIBXC = rows
    return _LIBXC


def custom_check(xc):
    """Validate a user's list of libxc names: one exchange-correlation functional, or one exchange plus one correlation. Returns the list."""
    L = libxc()
    xc = [x for x in (xc or []) if x]
    if not 1 <= len(xc) <= 2:
        raise ValueError('choose one combined functional (XC), or one exchange and one correlation')
    for x in xc:
        if x not in L:
            raise ValueError(f'{x} is not in libxc {data("libxc")["version"]}')
        if not L[x]['usable']:
            raise ValueError(f'{x} is {L[x]["why"]}')
    k = sorted(L[x]['kind'] for x in xc)
    if len(xc) == 2 and k != ['C', 'X'] or len(xc) == 1 and k == ['C']:
        raise ValueError('choose one combined functional (XC), or one exchange (X) and one correlation (C)')
    return sorted(xc, key=lambda x: '_C_' in x)


def goals():
    """The questions, followed by the calculations that the user added."""
    return GOALS + own_calculations.goals()[0]


def goal(i):
    if i.startswith('own_'):
        gone = {'id': i, 'name': 'Your calculation', 'what': '', 'group': 'own', 'own': True}
        return own_calculations.known(i) or gone
    return get(GOALS + OTHERS, i)


def answers(engine, goal_id):
    """Whether a program can be used for a question."""
    return goal_id in engine['goals'] or (goal_id.startswith('own_') and engine['id'] == 'gpaw')


def exact_exchange(xc):
    """The parts of a choice from libxc that contain exact exchange."""
    return [x for x in xc or () if x and libxc()[x]['only']]


def library_parts(p):
    """The libxc parts of a set of parameters if the functional consists of just those, else None."""
    if p['functional'] == 'libxc':
        return custom_check(p.get('xc'))
    f = functional_of(p)
    return own_functionals.library_parts(f['definition']) if f.get('own') else None


def kinetic(p):
    """Whether the functional depends on the kinetic energy of the electrons at each point: a meta-GGA, or a sum or a choice from libxc with one."""
    f = functional_of(p)
    names = (f.get('gpaw') or '', f.get('builtin') or '', *(library_parts(p) or ()))
    return f.get('group') == 'Meta-GGA' or f['id'] == 'TB09' or any('MGGA_' in x for x in names)


def distant(f):
    """Whether a functional contains the attraction between distant electrons as a double integral over the density, as the family vdW-DF and rVV10 do."""
    return any(x in (f.get('builtin') or '') for x in ('VDW_DF', 'RVV10')) or (
        f.get('qe') or ''
    ).lower().startswith(('vdw-df', 'rvv10', 'beef-vdw'))


def knows(engine, functional):
    """Whether a program has a functional."""
    return functional['id'] in engine['functionals'] or bool(
        functional.get('own') and functional[engine['id']]
    )


def qe_libxc(xc):
    """Quantum ESPRESSO spelling of a libxc combination: six slots LDA x, LDA c, GGA x, GGA c, meta x, meta c; L marks a libxc number."""
    s = ['000I'] * 6
    L = libxc()
    for x in custom_check(xc):
        r = L[x]
        s[2 * ('LDA', 'GGA', 'MGGA').index(r['family']) + (r['kind'] == 'C')] = (
            f'{r["n"]:03d}L'  # an XC functional goes in the exchange slot
        )
    return 'XC-' + '-'.join(s)


def functionals():
    """The catalogue, followed by the functionals that the user made."""
    return FUNCTIONALS + own_functionals.rows()


def functional(i):
    return {'libxc': CUSTOM, 'unknown': UNKNOWN}.get(i) or get(
        functionals() if i.startswith('own-') else FUNCTIONALS, i
    )


def functional_of(p):
    """The functional of a set of parameters. A choice from libxc carries the names of its parts and the cost of its family. A functional of
    the user comes from the run itself, which keeps the definition it was started with."""
    if p.get('own'):
        return own_functionals.row(p['own'])
    f = functional(p['functional'])
    if f is not CUSTOM or not p.get('xc'):
        return f
    f = dict(f, name=' + '.join(p['xc']), cost=1)
    if any('MGGA_' in x for x in p['xc']):
        f['cost'] = functional('r2SCAN')['cost']
    if any(x.startswith('HYB_') for x in p['xc']):
        f.update(cost=functional('PBE0')['cost'], hybrid=True, gpaw=None, qe=None)
    return f


# elements for which GPAW has PBE and LDA datasets only
LANTHANIDES = {*['La', 'Ce', 'Pr', 'Nd', 'Pm', 'Sm', 'Eu', 'Gd', 'Tb', 'Dy', 'Ho', 'Er', 'Tm', 'Yb', 'Lu']}

ENGINES = [
    {
        'id': 'gpaw',
        'name': 'GPAW',
        'runs': True,
        'site': 'https://gpaw.readthedocs.io',
        'license': 'Free (GPL)',
        'short': 'Python-based, PAW datasets for almost every element included.',
        'best': [
            'Easiest start: no pseudopotential hunting',
            'Dielectric function and loss function for dark-matter rates (the project chain uses it)',
            'TB09, hybrids, GW and spin-orbit from one tool',
            'Scripts you can read and change',
        ],
        'weak': [
            "Spin-orbit coupling is added after the SCF. In its ZORA form, which Studio uses, this agrees with fully relativistic Quantum ESPRESSO to about 0.05 eV, also for Pb. GPAW's default form is wrong by up to 0.5 eV for Pb",
            'No fully self-consistent spin-orbit with meta-GGAs',
        ],
        'goals': [
            'scf',
            'relax',
            'bands',
            'dos',
            'converge',
            'eos',
            'optics',
            'phonons',
            'heat',
            'conduct',
            'elastic',
            'slab',
            'interface',
            'defect',
            'tddft',
            'plasmon',
            'wannier',
            'edges',
            'berry',
            'ribbon',
            'dots',
            'gw',
            'topology',
            'magnetic',
            'stability',
            'facets',
            'stm',
            'adsorb',
            'migdal',
            'transport',
            'barrier',
            'dynamics',
        ],
    },
    {
        'id': 'qe',
        'name': 'Quantum ESPRESSO',
        'runs': True,
        'site': 'https://www.quantum-espresso.org',
        'license': 'Free (GPL)',
        'short': 'The standard open plane-wave code. Fast, parallel, needs pseudopotential files.',
        'best': [
            'Self-consistent spin-orbit coupling: use it for Pb, Bi, Tl, Hg',
            'Large cells and many cores (k-point pools)',
            'Phonons and electron-phonon coupling with ph.x and EPW',
            'Van der Waals corrections (D3)',
        ],
        'weak': [
            'You must supply one pseudopotential file per element',
            'Meta-GGAs run without symmetry and without spin-orbit coupling: with symmetry, version 7.6 gets their energies wrong by 0.1 to 0.2 eV per atom, so Studio switches it off, which takes several times longer',
            'Error messages are terse (Studio translates the common ones)',
        ],
        'goals': [
            'scf',
            'relax',
            'bands',
            'dos',
            'converge',
            'eos',
            'phonons',
            'elastic',
            'facets',
            'slab',
            'stm',
            'adsorb',
            'interface',
            'dfpt',
            'tddft',
            'wannier',
            'edges',
            'berry',
            'tc',
        ],
    },
    {
        'id': 'builtin',
        'name': 'Built-in engine',
        'runs': True,
        'site': None,
        'license': 'Part of DFT Studio',
        'short': "Studio's own plane-wave program for crystals and molecules. Nothing to install; needs pseudopotential files.",
        'best': [
            'Bands, gap, density of states and masses from one short run: it solves the crystal exactly at about ten momenta and finds all others from those',
            'The gap is searched in the whole zone, not only along the usual lines',
            'Bands of a crystal that is squeezed and stretched, to look at with a slider',
            'Spin-orbit coupling from the start, and bands with and without it from one run',
            'Relaxes atoms and cell, and gives elastic constants, vibrations, thermal expansion and heat conduction',
            'Barriers of hopping atoms and atoms in motion: every step starts from what the earlier ones have taught it',
            'Surfaces, interfaces and defects, crystal shapes, atoms on surfaces and microscope pictures, also with spin-orbit coupling and hybrid functionals',
            'Masses, conductivity and Seebeck coefficient, the only way here to get them from a hybrid functional',
            'The topological class, also from a hybrid functional, on a grid of any size',
            'Optical properties and the loss function on a very fine mesh of momenta, in a minute for small crystals',
            'The loss function at every momentum, for scattering rates of dark matter with direction: one to a few minutes for two atoms',
            'Hybrid functionals such as HSE06, and a Hubbard U, for all of these, also with spin-orbit coupling',
            'Same energies as Quantum ESPRESSO with the same files: within 0.002 meV per atom for eleven test crystals',
        ],
        'weak': [
            'Magnetic moments for the ground state and everything that moves atoms, but not for light, transport or topology, nor together with spin-orbit coupling',
            'Works on one computer only. From about 50 atoms on it is not faster than the other programs',
        ],
        'goals': [
            'scf',
            'relax',
            'bands',
            'dos',
            'converge',
            'eos',
            'elastic',
            'phonons',
            'optics',
            'transport',
            'topology',
            'berry',
            'heat',
            'conduct',
            'barrier',
            'dynamics',
            'slab',
            'interface',
            'defect',
            'facets',
            'adsorb',
            'stm',
        ],
        'spinless': ['optics', 'transport', 'topology', 'berry'],  # goals without magnetic moments
    },
    {
        'id': 'abinit',
        'name': 'ABINIT',
        'runs': True,
        'site': 'https://www.abinit.org',
        'license': 'Free (GPL)',
        'short': 'Plane-wave code with strong response-function and many-body features.',
        'best': [
            'An independent check of a Quantum ESPRESSO result with the same norm-conserving files',
            'Response functions and GW beyond Studio, starting from the same input',
        ],
        'weak': ['Studio supports it for basic goals only', 'Needs norm-conserving files (UPF 2 or psp8)'],
        'goals': ['scf', 'relax', 'bands'],
    },
    {
        'id': 'vasp',
        'name': 'VASP',
        'runs': False,
        'site': 'https://www.vasp.at',
        'license': 'Commercial licence',
        'short': 'Widely used on clusters. Studio writes the inputs and reads the results; you run them where you have a licence.',
        'best': ['Clusters where it is already installed', 'Hybrid functionals and large cells'],
        'weak': [
            'Not run or tracked from Studio. You add the POTCAR yourself',
            'These inputs have not been run by us',
        ],
        'goals': ['scf', 'relax', 'bands', 'dos', 'slab', 'interface'],
    },
]
for _e in ENGINES:
    _e['functionals'] = [r['id'] for r in FUNCTIONALS if r[_e['id']]] + (
        ['libxc'] if CUSTOM[_e['id']] else []
    )

GOALS = [
    {
        'id': 'scf',
        'group': 'start',
        'name': 'Ground state and gap',
        'icon': 'atom',
        'q': 'How much energy does it have, and is there a gap?',
        'what': 'Solves for the electron density once. Gives the total energy, forces, and the gap on the k-point grid. Start here.',
    },
    {
        'id': 'relax',
        'group': 'start',
        'name': 'Relax the structure',
        'icon': 'relax',
        'q': 'Where do the atoms want to sit?',
        'what': 'Moves the atoms (and optionally the cell) until the forces vanish. Do this when the structure is computed, strained or guessed. With a measured structure, relax positions only or not at all.',
        'needs_energy': True,
    },
    {
        'id': 'bands',
        'group': 'start',
        'name': 'Band structure',
        'icon': 'bands',
        'q': 'What do the energy bands look like?',
        'what': 'Energies along lines between high-symmetry points. Shows whether the gap is direct, the band masses and where the edges are.',
    },
    {
        'id': 'dos',
        'group': 'electrons',
        'name': 'Density of states',
        'icon': 'dos',
        'q': 'How many states are there at each energy?',
        'what': 'Counts states per energy interval on a dense k-point grid. Shows semicore levels and how fast states open up at the band edges. For a metal it also draws the Fermi surface in 3D.',
    },
    {
        'id': 'converge',
        'group': 'start',
        'name': 'Convergence test',
        'icon': 'converge',
        'q': 'Are my cutoff and k-points good enough?',
        'what': 'Repeats the calculation with better settings until the answer stops moving. Do this once for every new material before trusting anything else.',
        'needs_energy': True,
    },
    {
        'id': 'eos',
        'group': 'atoms',
        'name': 'Equation of state',
        'icon': 'eos',
        'q': 'What are its lattice constant and stiffness?',
        'what': 'Energy against volume, fitted with a Birch-Murnaghan curve. Gives the equilibrium lattice constant and the bulk modulus.',
        'needs_energy': True,
    },
    {
        'id': 'optics',
        'group': 'electrons',
        'name': 'Optical properties',
        'icon': 'optics',
        'q': 'How does it absorb, bend and reflect light?',
        'what': 'The response to light (RPA): dielectric function, absorption, refractive index, reflectivity and energy-loss function. Dark-matter absorption and scattering rates are built from the same quantity. With the built-in engine also for particles that hand over momentum.',
    },
    {
        'id': 'phonons',
        'group': 'atoms',
        'name': 'Phonons',
        'icon': 'phonons',
        'q': 'How do the atoms vibrate? Is the structure stable?',
        'what': 'Displaces atoms in a supercell and reads the forces. Gives the vibration bands, heat capacity and sound speeds. Imaginary modes mean the structure wants to distort. Feeds the single-phonon dark-matter rates.',
        'needs_energy': True,
    },
    {
        'id': 'dynamics',
        'group': 'atoms',
        'name': 'Atoms in motion',
        'icon': 'dynamics',
        'q': 'What do the atoms do when it is hot: swing, wander or melt?',
        'what': 'Molecular dynamics: every atom follows its forces in a crystal at the temperature you choose. Gives a film, how far the atoms swing, diffusion, distances between neighbours, and the vibrations. The run learns the forces while it goes, so only a small part of the steps needs DFT, and DFT checks the result at the end.',
        'needs_energy': True,
    },
    {
        'id': 'heat',
        'group': 'atoms',
        'name': 'Heat and expansion',
        'icon': 'heat',
        'q': 'What happens when it gets warm?',
        'what': 'Computes the vibrations at several sizes of the crystal and lets it take the size with the lowest free energy at every temperature. Gives the lattice constants at room temperature, the thermal expansion, the heat capacity, the softening of the crystal, and which vibrations are responsible.',
        'needs_energy': True,
    },
    {
        'id': 'conduct',
        'group': 'atoms',
        'name': 'Heat conduction',
        'icon': 'conduct',
        'q': 'How well does it conduct heat?',
        'what': 'Computes the vibrations, and how they collide with each other. Gives the heat that they carry at every temperature and in every direction, how much of it is left in a thin film or in small grains, how long each vibration lives, and the widths of the lines that light and neutrons see.',
        'needs_energy': True,
    },
    {
        'id': 'elastic',
        'group': 'atoms',
        'name': 'Elastic constants',
        'icon': 'elastic',
        'q': 'How stiff is it, and in which directions?',
        'what': 'Strains the cell in six ways and reads the stress. Gives the stiffness tensor, bulk and shear modulus, sound speeds and the Debye temperature.',
        'needs_energy': True,
    },
    {
        'id': 'slab',
        'group': 'built',
        'name': 'Surface: band edges against vacuum',
        'icon': 'slab',
        'q': 'How deep are the band edges below vacuum?',
        'what': 'A slab with empty space on both sides gives the work function, or the ionisation potential and electron affinity. Use it to line up two materials quickly.',
    },
    {
        'id': 'stm',
        'group': 'built',
        'name': 'Microscope picture (STM)',
        'icon': 'stm',
        'q': 'What does a tunnelling microscope see?',
        'what': 'Computes the current between a sharp tip and a surface or a single layer. Gives the picture at every voltage, flat or as a landscape in 3D, and the spectrum dI/dV of any spot you click. Surfaces are cut in the Interfaces page.',
    },
    {
        'id': 'adsorb',
        'group': 'built',
        'name': 'Atom or molecule on a surface',
        'icon': 'adsorb',
        'q': 'Where does it land, and does it stick?',
        'what': 'Puts an atom or a molecule on every kind of place that a surface or a single layer offers and lets it settle. Gives the place it likes best, how firmly it holds, whether the surface can split a gas, and what the guest does to the work function. Made in the Interfaces page.',
        'needs_energy': True,
    },
    {
        'id': 'ribbon',
        'group': 'built',
        'name': 'Ribbon of a layer',
        'icon': 'ribbon',
        'q': 'What does an edge cost, and is it magnetic?',
        'what': 'Cuts a strip out of a single layer, puts hydrogen on the open bonds and lets the atoms move. Gives the energy of the edges, their magnetic order, the gap, and bands that show which states run along an edge. Made in the Interfaces page.',
        'needs_energy': True,
    },
    {
        'id': 'dots',
        'group': 'built',
        'name': 'Quantum dot or film of dots',
        'icon': 'dots',
        'q': 'How far does the size open the gap, and do dots in a film share electrons?',
        'what': 'Cuts a dot a few nanometres wide out of a crystal, closes its surface with hydrogen or halogens and lets the atoms move. Gives the levels against the bands of the crystal, the states that sit on the surface, the light a single dot absorbs, and the bands of a film, whose width says how strongly neighbours are coupled. Made in the Interfaces page.',
        'needs_energy': True,
    },
    {
        'id': 'interface',
        'group': 'built',
        'name': 'Interface: band offset',
        'icon': 'interface',
        'q': 'Do charges roll across the junction or get stuck?',
        'what': 'Stacks two materials in one periodic cell and lines up their bands through the electrostatic potential (Van de Walle and Martin). Made in the Interfaces page.',
    },
    {
        'id': 'defect',
        'group': 'built',
        'name': 'Defect or dopant',
        'icon': 'defect',
        'q': 'Does it donate or accept electrons, and how deep is its level?',
        'what': 'Puts one impurity, vacancy or extra atom into a supercell, in several charge states. Gives the donor and acceptor levels and the formation energy. Made in the Defects page.',
        'needs_energy': True,
    },
    {
        'id': 'barrier',
        'group': 'built',
        'name': 'Barrier of a hop',
        'icon': 'barrier',
        'q': 'How high is the hill between two places of an atom, and how often does it get over?',
        'what': 'Leads a chain of pictures from one resting place of an atom to the next and finds the lowest pass (climbing nudged elastic band). Gives the barrier, the hops per second at any temperature, and the diffusion coefficient. Made in the Hops page.',
        'needs_energy': True,
    },
    {
        'id': 'dfpt',
        'group': 'atoms',
        'name': 'Vibrations and electric response (DFPT)',
        'icon': 'dfpt',
        'q': 'How do the atoms and the electrons answer a small push or an electric field?',
        'what': 'Density-functional perturbation theory computes the response directly, with no supercell. Gives phonons including the splitting of polar crystals, Born charges, the infrared spectrum, and the electronic and static dielectric constants.',
        'needs_energy': True,
    },
    {
        'id': 'tc',
        'group': 'order',
        'name': 'Superconductivity',
        'icon': 'tc',
        'q': 'Does it superconduct, and below which temperature?',
        'what': 'Computes how strongly each vibration couples to the electrons at the Fermi level. Gives the Eliashberg function, the coupling strength, the critical temperature, the superconducting gap and the phonons. For metals whose electrons pair through vibrations; magnetic or electronic pairing is outside this theory.',
        'needs_energy': True,
    },
    {
        'id': 'tddft',
        'group': 'electrons',
        'name': 'Optical excitations (TDDFT, BSE)',
        'icon': 'tddft',
        'q': 'Which energies can it absorb once electrons and holes feel each other?',
        'what': 'Time-dependent DFT adds the interaction between excited electrons that the simple dielectric function leaves out. For crystals: spectra with several kernels, and the excitons (electron-hole pairs that hold on to each other) one by one: energy, binding, bright or dark, size. For organic molecules: excitation energies and strengths. Optionally the full loss function at every momentum, for scattering rates with direction.',
    },
    {
        'id': 'plasmon',
        'group': 'electrons',
        'name': 'Plasmons',
        'icon': 'plasmon',
        'q': 'How do its electrons swing together?',
        'what': 'A plasmon is a wave of all outer electrons at once. This finds its energy and how long it lives, follows it to larger momenta until it breaks up, and tells it apart from ordinary absorption. Also gives the plasmons of a surface and of a small sphere, and says whether dark matter of the halo can excite it. For crystals, metals and single layers.',
    },
    {
        'id': 'wannier',
        'group': 'orbitals',
        'name': 'Wannier functions',
        'icon': 'wannier',
        'q': 'Which bonds and orbitals are the bands made of?',
        'what': 'Turns the spread-out Bloch states into orbitals that sit on one atom or bond each. Gives the orbitals in 3D, their centres and sizes, very fine band structures at almost no cost, and a tight-binding model to download.',
    },
    {
        'id': 'edges',
        'group': 'orbitals',
        'name': 'Edges and surfaces',
        'icon': 'edges',
        'q': 'Which states live where the crystal ends?',
        'what': 'Cuts the crystal along any plane, or a single layer along any line, and shows the states that live only there: their bands, how deep they reach, how much current an edge or a ribbon carries, and whether they are protected as in a topological insulator. One run serves every cut.',
    },
    {
        'id': 'berry',
        'group': 'orbitals',
        'name': 'Curvature, spin and Hall effects',
        'icon': 'berry',
        'q': 'Which way do its electrons turn, and where do their spins point?',
        'what': 'In some crystals an electric field pushes electrons sideways without any magnet. The Berry curvature of the bands says how strongly and which way. Shows it on the bands in 3D, with the spin of every state as an arrow, how far the two spins are split, which valley absorbs light that turns left or right, and the spin Hall conductivity.',
    },
    {
        'id': 'gw',
        'group': 'electrons',
        'name': 'Quasiparticle gap (GW)',
        'icon': 'gw',
        'q': 'How much energy does it take to add or remove an electron?',
        'what': 'GW replaces the averaged exchange-correlation potential by the screened interaction of each electron with all the others. Gives the gap that photoemission measures, without a fitted parameter, and the corrected band structure. Much more expensive than a band structure.',
    },
    {
        'id': 'topology',
        'group': 'orbitals',
        'name': 'Topological class',
        'icon': 'topology',
        'q': 'Is it a topological insulator?',
        'what': 'Computes the Z2 invariants of a non-magnetic insulator with spin-orbit coupling, from the parities of the filled states or from the flow of the Wannier centres. Also says how far the material is from changing class.',
    },
    {
        'id': 'magnetic',
        'group': 'order',
        'name': 'Magnetic order',
        'icon': 'magnetic',
        'q': 'Which way do its magnetic moments point, and up to which temperature?',
        'what': 'Compares the ferromagnet with the most likely antiferromagnets, each in its own cell. Gives the order of lowest energy, the moments, the strength of the coupling between neighbours, an ordering temperature, the energies of the spin waves (magnons) and the axis the moments prefer.',
        'needs_energy': True,
    },
    {
        'id': 'stability',
        'group': 'atoms',
        'name': 'Stability',
        'icon': 'stability',
        'q': 'Is it stable, or would it fall apart into something else?',
        'what': 'Computes the material, its elements in their standard forms, and every other compound of the same elements that Studio knows. Gives the formation energy, the cheapest way to break the material apart, and what that costs or releases.',
        'needs_energy': True,
    },
    {
        'id': 'facets',
        'group': 'atoms',
        'name': 'Faces and shape of the crystal',
        'icon': 'facets',
        'q': 'Which faces does the crystal show?',
        'what': 'Cuts the crystal along its most important planes and computes what each surface costs. Gives the energy of every face, the shape a small crystal takes to keep that cost low, the plane along which it splits, and how strongly each face holds its electrons.',
        'needs_energy': True,
    },
    {
        'id': 'transport',
        'group': 'electrons',
        'name': 'Conductivity and mobility',
        'icon': 'transport',
        'q': 'How easily do charge and heat move through it?',
        'what': 'Follows the bands on a very fine mesh of momenta. Gives the masses of electrons and holes, the number of carriers at any temperature and doping, conductivity, mobility and Seebeck coefficient, and for metals the plasma energy. The time between two collisions is yours to choose or to estimate.',
    },
    {
        'id': 'migdal',
        'group': 'electrons',
        'name': 'Migdal effect',
        'icon': 'migdal',
        'q': 'Which electrons come loose when a nucleus is struck?',
        'what': 'A nucleus that is hit by a dark-matter particle or a neutron jerks its electric field through the electrons and shakes some of them across the gap, even when the recoil itself is far too small to see. Gives the chance of that for every element and every energy, and from it the event rate for dark matter that couples to nuclei.',
    },
]
# What a run can be besides an answer to one of the questions: it starts from a page of its own
OTHERS = [
    {
        'id': 'hamiltonian',
        'group': 'own',
        'name': 'Own Hamiltonian',
        'icon': 'wannier',
        'q': 'What do my own terms do to the bands?',
        'what': 'Orbitals and the energies between them, written by yourself or taken from a finished run and changed. Gives bands, gap, states per energy, topological numbers, edges and curvature.',
    }
]
NEEDS_LIBXC = ('SCAN', 'r2SCAN', 'TB09', 'libxc')  # functionals that pw.x only knows through that library
# Goals that take spin-orbit coupling into account. GPAW adds it to the finished ground state, so one run shows the bands with and without it;
# Quantum ESPRESSO and the built-in engine include it from the start, in the energy and the forces too.
SPIN_ORBIT = {
    'builtin': (
        'scf',
        'relax',
        'bands',
        'dos',
        'converge',
        'eos',
        'elastic',
        'phonons',
        'optics',
        'transport',
        'topology',
        'berry',
        'heat',
        'conduct',
        'barrier',
        'dynamics',
        'slab',
        'interface',
        'defect',
        'facets',
        'adsorb',
        'stm',
    ),
    'gpaw': ('scf', 'bands', 'dots', 'gw', 'topology', 'transport'),
    'qe': (
        'scf',
        'bands',
        'dos',
        'relax',
        'eos',
        'elastic',
        'phonons',
        'dfpt',
        'wannier',
        'edges',
        'berry',
        'tc',
        'slab',
        'facets',
        'stm',
        'adsorb',
        'interface',
    ),
}
SLABS = ('slab', 'stm', 'adsorb')  # goals whose cell has empty space along its third edge
WANNIER = ('wannier', 'edges', 'berry')  # goals that build Wannier functions
FOLLOWED = (*WANNIER, 'conduct')  # goals whose GPAW script is followed by other programs
# Goals set up without magnetic moments
SPINLESS = ('tddft', 'dfpt', 'tc', 'gw', 'topology', 'migdal', *WANNIER)
for _g in GOALS:
    # Nothing to choose: without moments, or with them always
    _g['spinless'] = _g['id'] in (*SPINLESS, 'plasmon', 'magnetic')
NEEDS_ENERGY = (
    'relax',
    'converge',
    'eos',
    'phonons',
    'heat',
    'conduct',
    'elastic',
    'defect',
    'slab',
    'facets',
    'interface',
    'dfpt',
    'tc',
    'magnetic',
    'stability',
    'barrier',
    'dynamics',
    'ribbon',
    'dots',
    'adsorb',
)

SMEARING_HELP = (
    'Fractional filling near the Fermi level. Needed for metals and helps narrow-gap materials converge.'
)
# eV; common literature choices, starting values only
HUBBARD_U = {
    'Ti': 3.0,
    'V': 3.25,
    'Cr': 3.7,
    'Mn': 3.9,
    'Fe': 5.3,
    'Co': 3.32,
    'Ni': 6.2,
    'Cu': 4.0,
    'Eu': 6.0,
    'Gd': 6.0,
    'Er': 6.0,
    'U': 4.0,
    'Ce': 4.5,
}
SHELLS = {  # (principal quantum number, angular momentum) of the open shell: every element with d or f electrons can have a U
    (3, 'd'): 'Sc Ti V Cr Mn Fe Co Ni Cu Zn',
    (4, 'd'): 'Y Zr Nb Mo Tc Ru Rh Pd Ag Cd',
    (5, 'd'): 'Hf Ta W Re Os Ir Pt Au Hg',
    (4, 'f'): 'La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu',
    (5, 'f'): 'Ac Th Pa U Np Pu Am',
}
HUBBARD_N = {e: n for (n, _), names in SHELLS.items() for e in names.split()}
HUBBARD_L = {e: l for (_, l), names in SHELLS.items() for e in names.split()}
# what the field starts with where HUBBARD_U has no value from the literature: 4 eV for the narrow 3d and f shells, 2 eV for the wide ones
HUBBARD_START = {
    e: HUBBARD_U.get(e, 4.0 if HUBBARD_N[e] == 3 or HUBBARD_L[e] == 'f' else 2.0) for e in HUBBARD_L
}


def default_U(elements):
    """{element: U in eV} to start with: the elements that usually need one, or else every element with d or f electrons."""
    usual = sorted(set(elements) & set(HUBBARD_U)) or sorted(set(elements) & set(HUBBARD_START))
    return {e: HUBBARD_START[e] for e in usual}


MAGMOM = {  # in metals and alloys
    'Cr': 3.0,
    'Mn': 4.0,
    'Fe': 2.5,
    'Co': 1.7,
    'Ni': 0.8,
    'Eu': 7.0,
    'Gd': 7.0,
    'V': 1.0,
    'Er': 3.0,
    'U': 2.0,
}


TAKERS = set('N O F P S Cl As Se Br Te I'.split())  # atoms that take electrons from a metal


def starting_moments(symbols, p):
    """Magnetic moment that the atoms of each element start with (Bohr magnetons), {} without spin.

    A molecule with a known number of unpaired electrons shares them among its atoms other than hydrogen; every program is told to
    keep their total. Everything else starts as a ferromagnet and is free to change. In compounds in which a metal gives electrons away, the d electrons
    that remain belong to one atom and its moment is large: there the start is the high spin of the ion. From a start that is too small the cycle can end
    in a state with a small moment or none. NiO (PBE, moments parallel, built-in engine) lost its moment from 0.8 and found 1.86 from 2, 0.18 eV lower."""
    if not p.get('spin'):
        return {}
    n, els = p.get('unpaired'), sorted(set(symbols))
    if n:
        heavy = [e for e in els if e != 'H'] or els
        share = n / sum(symbols.count(e) for e in heavy)
        return {e: round(share, 6) for e in heavy}
    if TAKERS & set(els):
        ions = {e: float(magnetism.MOMENT[e]) for e in els if e in magnetism.MOMENT}
        large = {e: m for e, m in ions.items() if m >= 2}
        if ions:
            return large or ions  # beside large moments Cu, Ce and Ir seldom have one of their own
    return {e: MAGMOM[e] for e in els if e in MAGMOM} or dict.fromkeys(els, 1.0)


def initial_moments(s, p):
    """The moment every atom of a structure starts with, None without spin: the structure's own, or starting_moments()."""
    if not p.get('spin'):
        return None
    symbols = [a[0] for a in s['atoms']]
    if any(s.get('moments') or []):
        return [float(m) for m in s['moments']]
    start = starting_moments(symbols, p)
    return [start.get(e, 0.0) for e in symbols]


def spare_bands(s, p):
    """Bands that a magnet needs besides those for half of its electrons: one spin direction holds more, by half of the total moment. With
    fewer the moment is held down: four iron atoms on 36 bands have 7.79 Bohr magnetons, on 42 they have 8.00."""
    return math.ceil(abs(sum(initial_moments(s, p) or [])) / 2)


def empty_bands(s, above):
    """Bands above the filled ones that hold every state up to `above` (eV) over the gap, for a cell of any size: those of free electrons whose filled
    part is 12 eV wide, and the empty d and f shells, which come on top. Bands bend, so there is a fifth to spare."""

    def free(energy):  # states below it, eV and Angstrom: k^3 / 6 pi^2 per spin and volume
        return abs(np.linalg.det(np.array(s['cell'], float))) * (0.262468 * energy) ** 1.5 / (6 * np.pi**2)

    shells = {'d': 0, 'f': 0}
    for atom in s['atoms']:
        z = atomic_numbers[atom[0]]
        shells['d'] += any(a <= z <= b for a, b in ((19, 28), (37, 46), (55, 78), (87, 110)))
        shells['f'] += 57 <= z <= 70 or 89 <= z <= 102
    return math.ceil(1.2 * (free(12 + above) - free(12)) + 5 * shells['d'] + 7 * shells['f']) + 3


def get(table, i):
    for r in table:
        if r['id'] == i:
            return r
    raise KeyError(i)


def accuracy_table():
    """Measured gap and this project's computed gaps (with spin-orbit), eV, from data/benchmarks. Missing files are skipped."""
    out = {}
    p = os.path.join(REPO, 'data', 'benchmarks', 'soc_correction.json')
    if os.path.exists(p):
        for m, d in read_json(p, {}).items():
            if not isinstance(d, dict) or 'eg_expt' not in d or d.get('compare') != 'signed':
                continue  # inverted-gap materials use another convention: not comparable in one column
            r = out[m] = {'expt': d['eg_expt']}
            for k, n in (('pbe', 'PBE'), ('r2scan', 'r2SCAN'), ('tb09', 'TB09')):
                if k in d:
                    r[n] = round(d[k]['corrected'], 3)
    for f in glob.glob(os.path.join(REPO, 'data', 'benchmarks', 'hse', 'hse_gpaw_*_k4.json')):
        d = read_json(f)
        if d['material'] in out:
            out[d['material']]['HSE06'] = round(d['gap_hse'], 3)
    return out
