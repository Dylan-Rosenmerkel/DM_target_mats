"""Looks for problems in a chosen set of parameters before anything is started.

`validate` asks about the program and the functional first, then what the question needs (`QUESTIONS`: one function or more for every goal), then the
numerical settings, and last the size of the cell. Every check reads the facts from a `Request` and tells what is wrong with `Request.error`, which
blocks the start, or `Request.warn`."""

import math

import numpy as np

from . import conduct, config, facets, magnetism, stability, stm, support
from . import methods as M
from . import structures as S
from .accuracy import RYDBERG, VALENCE, cutoff_nc, is_soft, rough
from .kinds import MAGNETIC, character, hollow
from .suggest import suitability

ATTRACTION = {'LR', 'Bootstrap', 'BSE'}  # kernels with the attraction between electron and hole


class Request:
    """A structure, the chosen parameters and the question, with what several checks need to know about them."""

    def __init__(self, at, p, goal, functional, program):
        self.at, self.p, self.goal, self.f, self.program = at, p, goal, functional, program
        self.found = []
        self.engine = program['id']
        self.options = p.get('options') or {}
        self.supercell = self.options.get('supercell') or [2, 2, 2]
        self.els = sorted(set(at.get_chemical_symbols()))
        self.kind = character(at, goal in (*M.SLABS, 'ribbon'))[0]
        self.empty = S.empty_axes(at)
        self.molecule = self.kind == 'molecule'

    def error(self, text):
        self.found.append({'level': 'error', 'text': text})

    def warn(self, text):
        self.found.append({'level': 'warn', 'text': text})

    def try_plan(self, plan):
        """Problems that show when the work is laid out."""
        try:
            return plan(S.to_dict(self.at), self.p)
        except ValueError as e:
            self.error(str(e))
            return None


# ---------------------------------------------------------------- program and functional


def _program(r):
    f, en, goal = r.f, r.program, r.goal
    if not M.knows(en, f):
        r.error(f'{f["name"]} is not available with {en["name"]} in Studio.')
    if not M.answers(en, goal):
        r.error(f'{en["name"]} does not support this goal in Studio.')
    absent = [e for e in r.els if e not in VALENCE]
    if r.engine == 'gpaw' and absent:
        others = [e['name'] for e in M.ENGINES if e['id'] not in ('gpaw', 'builtin') and M.answers(e, goal)]
        r.error(
            f'GPAW has no dataset for {" and ".join(absent)}. '
            + (
                f'Use {", ".join(others[:-1])}{" or " * (len(others) > 1)}{others[-1]}.'
                if others
                else 'No other program does this in Studio.'
            )
        )


def _own_mixture(r):
    """Whether a functional put together from libxc makes sense. Nothing else can be judged without a functional."""
    if r.f['id'] == 'libxc':
        try:
            M.custom_check(r.p.get('xc'))
        except ValueError as e:
            r.error(f'{e}'[:1].upper() + f'{e}'[1:] + '.')
            return False
    return True


def _functional(r):
    f, p = r.f, r.p
    refused = support.refusal(f, r.engine, r.goal, p)
    fit, why = suitability(r.at, r.goal, f['id'], slab=r.goal in M.SLABS)
    if refused or fit == 'no':
        r.error(f'{f["name"]}: {refused or why}')
    elif fit == 'avoid':
        r.warn(f'{f["name"]}: {why}')
    needs_libxc = f['id'] in M.NEEDS_LIBXC or f['qe'] == 'libxc'
    if r.engine == 'qe' and needs_libxc and config.qe_bin() and not config.qe_has_libxc(config.qe_bin()):
        r.error(
            f'{f["name"]} needs a Quantum ESPRESSO built with libxc; the one found here has none. Use GPAW, or point Settings to another build.'
        )
    if p.get('soc') and r.engine == 'qe':
        _coupling_in_qe(r)
    if r.engine in ('qe', 'builtin'):
        if M.kinetic(p):
            r.warn(
                f'Pseudopotentials are made with PBE. With {f["name"]} they are less exact: gaps of Si, GaAs, MgO and LiF came out up to 0.25 eV away from those of GPAW. Use GPAW for final numbers.'
            )
        elif f.get('hybrid'):
            r.warn(
                'Pseudopotentials are made with PBE. With HSE06 the gaps of Si, C and MgO came out within 0.07 eV of those of GPAW, but that of GaAs 0.18 eV smaller.'
            )
    momenta = r.options.get('nq')
    if f.get('hybrid') and r.engine == 'qe' and momenta:
        if any(k % q for k, q in zip(p['kpts'], momenta)):
            r.error(
                'The momenta of the exact exchange must fit into the k-points: use a grid that divides them.'
            )
        elif list(momenta) != list(p['kpts']):
            r.warn(
                'The exact exchange is sampled at fewer momenta than there are k-points. Gaps come out up to 1 eV and more too large. Leave out the option "nq" to use all.'
            )


def _coupling_in_qe(r):
    """Functionals that Quantum ESPRESSO cannot combine with spin-orbit coupling."""
    f = r.f
    if M.kinetic(r.p):
        r.error(
            'Quantum ESPRESSO cannot combine spin-orbit coupling with a meta-GGA. Use GPAW or the built-in engine, or switch spin-orbit off.'
        )
    if M.distant(f):
        names = {'gpaw': 'GPAW', 'builtin': 'the built-in engine'}
        can = ' and '.join(names[e['id']] for e in M.ENGINES if e['id'] in names and M.knows(e, f))
        r.error(
            f'Quantum ESPRESSO cannot combine spin-orbit coupling with {f["name"]}. '
            + (f'{can[0].upper()}{can[1:]} can. ' if can else '')
            + 'PBE+D3 also describes layers and works with it in every program that has it.'
        )


# ---------------------------------------------------------------- what single questions need


def _has_faces(r):
    if r.molecule or len(r.empty) == 3:
        r.error('A molecule has no faces.')
    elif r.empty:
        r.error(
            'A single layer has edges instead of faces: use "Ribbon of a layer". For its faces take the crystal made of many layers.'
        )
    else:
        r.try_plan(facets.plan)


def _excitations(r):
    kernels = set(r.options.get('kernels') or [])
    corrected = r.options.get('scissor') or r.options.get('gap_target')
    if r.engine == 'gpaw' and kernels & ATTRACTION and not r.molecule and not corrected:
        r.warn(
            'The kernels with electron-hole attraction need a corrected gap. Give the true gap in the options; without it the spectrum comes out too low.'
        )
    if r.molecule and kernels & ATTRACTION:
        r.warn(
            'For a single molecule only RPA and ALDA are computed; the other kernels are made for crystals.'
        )
    if 'BSE' in kernels and len(r.at) > 12:
        r.warn(
            f'The Bethe-Salpeter equation grows with the sixth power of the size: {len(r.at)} atoms may need days and tens of GB.'
        )
    if r.p.get('spin'):
        r.error('Spin polarisation is not supported for this goal.')
    if r.engine == 'qe' and r.molecule:
        r.error('For a single molecule use GPAW: it removes the interaction between the periodic copies.')


def _response(r):
    if r.p.get('spin'):
        r.error('Spin polarisation is not supported for this goal in Studio.')
    grids = zip(r.options.get('qgrid') or [1], r.p.get('kpts') or [1])
    if r.options.get('fields', True) and any(int(q) * k > 60 for q, k in grids):
        r.warn('Momentum grid times k-point grid is very dense: the run may take days.')


def _superconductor(r):
    from .engines import qe_coupling

    at = r.at
    if r.p.get('spin'):
        r.error(
            'Superconductivity is set up for non-magnetic metals only. Switch spin polarisation off if there is no magnetic order.'
        )
    if r.molecule:
        r.error('A single molecule has no Fermi surface.')
    _, fine, momenta = qe_coupling.plan(r.p)
    if max(momenta) < 2:
        r.error(
            'With the momentum zero alone the sound waves have no energy anywhere and the coupling is not defined. Use at least 2 × 2 × 2 momenta for the vibrations.'
        )
    if any(n % q for n, q in zip(fine, momenta)):
        r.error(
            'The dense k-point grid must contain every momentum of the vibrations: use a k-point grid that is a multiple of the momentum grid.'
        )
    n = len(S.primitive(at)) if len(at) < 400 else len(at)
    if n > 12:
        r.warn(
            f'{n} atoms per cell have {3 * n} vibrations at every momentum, so this is a long run. The input files can be downloaded for a cluster.'
        )
    if len(at) > n:
        r.warn(
            f'This cell is not the smallest one: {len(at)} atoms instead of {n}. The time grows with about the fourth power.'
        )


def _magnetic(r):
    at, o = r.at, r.options
    n = len(magnetism.orders(at, int(o.get('most') or 4), int(o.get('atoms') or 16)))
    if not magnetism.elements(at):
        r.error('None of these elements carries a magnetic moment in crystals, so there is no order to find.')
    elif (many := len(magnetism.carriers(S.primitive(at)))) > magnetism.MOST:
        r.error(
            f'{many} atoms of the cell can carry a moment. Studio goes through every arrangement of up to {magnetism.MOST}.'
        )
    elif n < 2:
        r.error('Only one arrangement fits into the largest cell allowed: raise that limit in the options.')
    if r.molecule:
        r.error(
            'Made for crystals and layers. For a single molecule compare spin states with "Ground state".'
        )


def _stability(r):
    plan = r.try_plan(stability.phases)
    if plan and len(plan[0]) < 2:
        r.error('Studio knows no other form of this element, so there is nothing to compare with.')
    if r.p.get('soc'):
        r.warn('Spin-orbit coupling is left out of these energies.')


def _vibrations(r):
    if len(r.at) * math.prod(int(n) for n in r.supercell) == 1:
        r.error('A supercell of one atom moves as a whole, so it shows no forces. Choose 2 × 2 × 2 or more.')


def _heat(r):
    if r.molecule or len(r.empty) > 1:
        r.error('Made for crystals and single layers: nothing else has a size that heat could change.')
    elif r.empty and len(r.at) > 1:
        r.warn(
            'A single layer: only its lengths in the plane follow the temperature. Waves across the layer make it shrink when it is warmed, and they need a large supercell.'
        )


def _heat_flow(r):
    if r.empty:
        r.error(
            'Made for crystals that repeat in all three directions. In a single layer or a chain collisions stop heat so rarely that the answer depends on its size.'
        )
    elif conduct.silent(r.at, r.supercell):
        r.error(
            'In this supercell every atom is its own mirror image, and symmetry hides all collisions of the vibrations. Repeat the cell at least three times along one direction.'
        )
    if r.engine == 'gpaw' and not config.engines()['gpaw'].get('phono3py', True):
        r.error(
            'Needs the package phono3py next to GPAW. Install it with: conda install -c conda-forge phono3py, or pip install phono3py. Then start Studio again.'
        )


def _relaxation(r):
    if not r.p.get('relax_cell'):
        return
    if r.molecule:
        r.error('The box around a molecule is empty space: it has no size of its own. Relax the atoms only.')
    elif r.empty and r.engine not in ('gpaw', 'builtin') and S.layer_height(r.at) is None:
        r.error(
            f'{r.program["name"]} can hold the empty space only for a layer that lies flat, with the empty space along z. Use GPAW, or relax the atoms only.'
        )


def _stiffness(r):
    if r.molecule or len(r.empty) > 1:
        r.error('Made for crystals and single layers: the cell of anything else is empty space.')
    elif r.goal == 'elastic' and r.empty and S.layer_height(r.at) is None:
        r.error('Made for layers that lie flat: turn the structure so that the empty space is along z.')


def _tunnelling(r):
    if r.molecule:
        r.error('A molecule needs something to lie on. Put it on a surface or a layer first.')
    else:
        r.try_plan(stm.plan)


def _needs_gap(r):
    """Questions that only make sense for crystals with a gap and without magnetic order."""
    what, there = ('GW', 'GW') if r.goal == 'gw' else ('This goal', 'this goal')
    if r.p.get('spin'):
        r.error(
            f'{what} is set up for non-magnetic crystals only. Switch spin polarisation off if the material has no magnetic order.'
        )
    if sum(r.at.numbers) % 2:
        r.error(
            f'An odd number of electrons per cell: without magnetism this is a metal, and {there} needs a gap.'
        )
    if r.molecule:
        r.error(
            'Made for crystals and layers. For one molecule use "Excitations", or compare total energies with one electron more or less.'
        )


def _quasiparticles(r):
    if S.vacuum_axis(r.at) is not None:
        r.warn(
            'A single layer: its periodic images screen each other, so the gap comes out too small and changes slowly with the empty space.'
        )
    if len(r.at) > 12:
        r.warn(f'The time for GW grows with the fourth power of the size: {len(r.at)} atoms may need days.')


def _parities(r):
    if r.engine == 'builtin':
        return  # finds these momenta itself
    if r.molecule or r.options.get('route') == 'flow' or S.inversion_centre(r.at) is None:
        return
    across = S.vacuum_axis(r.at)
    if any(int(n) % 2 for i, n in enumerate(r.p.get('kpts') or []) if i != across):
        r.error(
            'Use even numbers of k-points: only then does the grid hold all momenta with k = -k, where the parities are read.'
        )


def _transport(r):
    if r.molecule:
        r.error('A single molecule carries no current. This goal needs a crystal, a chain or a layer.')
    if len(r.at) > 30:
        r.warn(
            f'{len(r.at)} atoms: every point of the fine mesh needs the bands of the whole cell, so this may take many hours.'
        )


def _wannier(r):
    if r.engine == 'builtin':  # gives the curvature without them
        return
    if r.p.get('spin'):
        r.error('Wannier functions of magnetic crystals are not set up in Studio.')
    if r.p.get('soc') and r.engine != 'qe':
        r.error('Wannier functions with spin-orbit coupling need Quantum ESPRESSO here.')
    if sum(r.at.numbers) % 2:
        r.error(
            'An odd number of electrons per cell: without magnetism this is a metal. Wannier functions are set up here for materials with the same number of filled bands at every momentum.'
        )
    if not config.wannier90():
        r.warn(
            'wannier90.x was not found on this computer. Install it (conda install -c conda-forge wannier90) or download the inputs and run them elsewhere.'
        )


def _ribbon(r):
    k = _grid_of(r)
    if k and (k[1] != 1 or k[2] != 1):
        r.warn(
            'A ribbon needs only one k-point across it and one across the empty space (the second and third number).'
        )


def _slab(r):
    k = _grid_of(r)
    if k and k[2] != 1:
        r.warn('A slab needs only one k-point along the vacuum direction (the third number).')


def _dots(r):
    from .engines import gpaw_dots

    if 'orbitals' in (r.options.get('levels'), r.options.get('relax_in')) and gpaw_dots.needs_waves(r.p):
        r.error(
            f'{r.f["name"]} needs plane waves here: choose them, or "Suggested", for the relaxation and the levels.'
        )


def _motion(r):
    from .engines import gpaw_dynamics

    big = len(r.at) * int(np.prod(gpaw_dynamics.settings(r.p, S.to_dict(r.at))['repeat']))
    if big > 200:
        r.warn(f'{big} atoms after repeating the cell: every call of DFT takes long. Repeat it less often.')


QUESTIONS = {
    'tddft': [_excitations],
    'dfpt': [_response],
    'tc': [_superconductor],
    'magnetic': [_magnetic],
    'stability': [_stability],
    'phonons': [_vibrations],
    'heat': [_vibrations, _heat],
    'conduct': [_vibrations, _heat_flow],
    'relax': [_relaxation],
    'elastic': [_stiffness],
    'eos': [_stiffness],
    'facets': [_has_faces],
    'gw': [_needs_gap, _quasiparticles],
    'topology': [_needs_gap, _parities],
    'migdal': [_needs_gap],
    'transport': [_transport],
    **dict.fromkeys(M.WANNIER, [_wannier]),
    **dict.fromkeys(M.SLABS, [_slab]),
    'stm': [_tunnelling, _slab],
    'ribbon': [_ribbon],
    'dots': [_dots],
    'dynamics': [_motion],
}


# ---------------------------------------------------------------- settings that every question has


def _spin(r):
    p, en, f = r.p, r.program, r.f
    moments = r.at.get_initial_magnetic_moments()
    if p.get('spin') and r.engine == 'qe' and moments.min() < 0 < moments.max():
        r.error(
            'Moments that point both ways are set up for GPAW, VASP and ABINIT here, not for Quantum ESPRESSO.'
        )
    if p.get('spin') and r.goal in en.get('spinless', ()):
        r.error(
            f'{en["name"]} answers this question without magnetic moments only. Switch them off, or choose another program.'
        )
    if p.get('soc'):
        if r.goal not in M.SPIN_ORBIT.get(r.engine, ()) and r.engine in M.SPIN_ORBIT:
            other = ' Quantum ESPRESSO can include it.' if r.goal in M.SPIN_ORBIT['qe'] else ''
            r.warn(f'{en["name"]} ignores spin-orbit coupling for this goal here.{other}')
        if r.engine == 'abinit':
            r.error(
                'Spin-orbit coupling is not set up for ABINIT in Studio. Use GPAW, Quantum ESPRESSO or the built-in engine.'
            )
        if p.get('spin'):
            r.error(
                'Spin-orbit coupling together with magnetism is not supported in Studio yet. Run them separately.'
            )
    may = [e for e in r.els if e in MAGNETIC]
    if r.goal in M.SPINLESS and may and not p.get('spin'):
        r.warn(
            f'{" and ".join(may)} can carry a magnetic moment, which this goal leaves out. Run "Ground state" first: the numbers here only hold if the moments vanish there.'
        )
    # Its energy falls with the kinetic energy of the electrons where they are thin: dE/dtau reaches -2 at 0.1 electrons per bohr^3 and -50 at 1e-5,
    # and below -1/2 the mass of an electron is negative. GPAW gets around that without spin
    m06 = 'M06' in f'{f.get("gpaw")} {p.get("xc")}'
    # what holds for every slab stands in support.py already
    deep = r.engine == 'builtin' and r.goal not in M.SLABS or r.engine == 'gpaw' and p.get('spin')
    if m06 and deep and hollow(r.at, r.goal):
        who = ' with two spin directions' if r.engine == 'gpaw' else ''
        r.error(
            f'M06-L{who} does not settle around empty space: at some points it lets electrons gain energy without limit. Use r²SCAN.'
        )


def _localised(r):
    """Elements with d and f electrons: what GPAW has data for, and the Hubbard U."""
    rare = [e for e in r.els if e in M.LANTHANIDES]
    if r.engine == 'gpaw' and r.f['id'] == 'GLLB-SC' and rare:
        r.error(f'GPAW has no GLLB-SC dataset for {", ".join(rare)}. Use TB09 or HSE06 for the gap.')
    U = r.p.get('U') or {}
    if r.f.get('needs_U') and not U:
        r.error('PBE+U needs at least one element with a U value.')
    for e in U:
        if e not in M.HUBBARD_L:
            r.error(f'No Hubbard channel is set up for {e}.')


def _grid_of(r):
    """The numbers of k-points, or None where they make no sense."""
    k = r.p.get('kpts') or []
    return [int(n) for n in k] if len(k) == 3 and all(1 <= int(n) <= 60 for n in k) else None


def _numbers(r):
    p, els = r.p, r.els
    if not _grid_of(r):
        r.error('The k-point grid needs three whole numbers between 1 and 60.')
    if not 100 <= float(p.get('ecut', 0)) <= 3000:
        r.error('The cutoff must be between 100 and 3000 eV.')
    elif r.engine in ('qe', 'builtin', 'abinit'):
        soft = not rough(p['functional']) and is_soft(els, bool(p.get('soc')), r.goal, p.get('pseudos'))
        low, top = cutoff_nc(els, 'quick', soft=soft)
        if p['ecut'] < 0.8 * low:
            r.warn(
                f'A cutoff of {p["ecut"]:g} eV ({p["ecut"] / RYDBERG:.0f} Ry) is too low: with these pseudopotentials even a quick look at '
                f'{top or " and ".join(els)} needs {low} eV.'
            )
    if not 0 < float(p.get('smearing', 0)) <= 1:
        r.error('The smearing width must be between 0 and 1 eV.')


def _cell(r):
    at = r.at
    if len(at) > 150:
        r.warn(
            f'{len(at)} atoms: expect days on a workstation. Consider a cluster: "Export", then "Whole run".'
        )
    small = S.primitive(at)
    made = (*M.SLABS, 'interface', 'defect', 'barrier', 'ribbon', 'dots')  # their cells are large on purpose
    if len(small) < len(at) and r.goal not in made:
        r.warn(
            f'This cell is {len(at) // len(small)} times larger than the primitive cell. The primitive cell gives the same physics much faster.'
        )
    near = S.min_distance(at)
    if near and near['ratio'] < 0.55:
        a, b = near['pair']
        r.error(f'{a} and {b} are only {near["d"]:.2f} A apart. Fix the structure first.')


def validate(at, p, goal):
    """Problems with a chosen parameter set: [{level: error|warn, text}]. Errors block launching."""
    try:
        functional, program = M.functional_of(p), M.get(M.ENGINES, p['engine'])
    except KeyError as e:
        return [{'level': 'error', 'text': f'unknown functional or engine {e}'}]
    r = Request(at, p, goal, functional, program)
    _program(r)
    if _own_mixture(r):
        for check in (_functional, *QUESTIONS.get(goal, ()), _spin, _localised, _numbers, _cell):
            check(r)
    return r.found
