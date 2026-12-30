"""Job scripts of the built-in engine for the goals in which a script of Studio moves the atoms or compares several crystals: motion, barriers, heat
and the conduction of heat, surfaces, crystal shapes, adsorption, the microscope, interfaces and defects.

The scripts for GPAW ask for energies, forces and potentials through ASE, and planewave/atoms.py answers in the same way. So both programs run the same
text (gpaw_dynamics.py, gpaw_barrier.py, gpaw_heat.py, gpaw_conduct.py, gpaw_goals.py, gpaw_facets.py, gpaw_adsorb.py, gpaw_stm.py). What differs stands here: the lines at
the start, how the atoms get their calculator, and how the symmetry is found."""

import math
import re
from types import SimpleNamespace

from .. import methods as M
from . import (
    gpaw_adsorb,
    gpaw_barrier,
    gpaw_conduct,
    gpaw_dynamics,
    gpaw_facets,
    gpaw_goals,
    gpaw_heat,
    gpaw_stm,
    import_lines,
)
from . import gpaw_pieces as pieces

ELSEWHERE = {  # names that come from another module than in the scripts for GPAW
    'world': 'ase.parallel',
    **dict.fromkeys(('Engine', 'found', 'maps', 'shared'), 'planewave.atoms'),
    'NotConverged': 'planewave.calculation',
}
CELLS = {
    'slab': gpaw_goals.slab,
    'interface': gpaw_goals.interface,
    'defect': gpaw_goals.defect,
    'facets': gpaw_facets.facets,
    'adsorb': gpaw_adsorb.adsorb,
    'stm': lambda p, s, o, f, c: gpaw_stm.compose(p, s, o, TIP),
}
GOALS = ('barrier', 'dynamics', 'heat', 'conduct', *CELLS)
TIP = """
# ---- the states around the Fermi energy in the same potential, on a dense grid
progress(1, 3, 'States on a dense grid')
states = calc.states(DENSE, empty={empty})
gap = edges(states.e.swapaxes(0, 1), states.k, nel, states.fermi, calc.holds)
if gap['gap'] < 0.01:  # levels that touch: the basis for these states can part them by a few meV
    gap = {{'metal': True, 'gap': 0.0, 'fermi': states.fermi}}
levels = (gap['fermi'],) * 2 if gap['metal'] else (gap['vbm'], gap['cbm'])
save(gap=gap)

# ---- the states at the place of the tip (tunnel.py)
progress(2, 3, 'The states at the tip')
electric, density = (x.mean(axis=(0, 1)) for x in (calc.get_electrostatic_potential(), calc.get_pseudo_density()))
scope = scan(states, average(electric, density), levels, DENSE, voltages=VOLTAGES, heights=HEIGHTS, tip=TIP, ways=WAYS)
scope.save()
reach = float(states.e[..., -1].min())  # above this some momenta have no more bands
save(stm={{'levels': [float(x) for x in levels], 'reach': reach, 'states': int(scope.states)}})
"""
# electrostatic energy of the last change of the density, eV for each atom, where atoms walk. The largest error of a force was then 1.5 meV/Angstrom, in
# five arrangements each of Si, MgO, Al and water. Vibrations need smaller ones and take the accuracy that was asked for
ACCURACY = {'dynamics': 1e-7, 'barrier': 1e-7}

HEADER = '''"""{name}: {goal} with the built-in engine and {functional}. Written by DFT Studio.

python calc.py [cores]
The program is in the folder planewave next to this file. It needs Python with numpy, scipy, spglib and ASE{more}. Numbers go to results.json."""

import json
import os
import sys
import time

for name in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[name] = '1'  # the program shares out its work itself; must stand before the next lines
{imports}

# ---- settings
ECUT = {ecut:g}  # plane-wave cutoff, eV
KPTS = {kpts}  # momenta along each reciprocal vector
SMEARING = {smearing:g}  # eV; used only when there is no gap
PROGRAM = {{
    'cores': int(sys.argv[1]) if len(sys.argv) > 1 else 1,
    'cutoff': ECUT,
    'smearing': SMEARING,
    'accuracy': {accuracy:g},  # electrostatic energy of the last change of the density, eV
{settings}
}}

# ---- structure: cell vectors in Angstrom, positions as fractions of them
{atoms}'''

ATTACH = '''

ENGINES = {}  # the last one, and for what kind of question it was made


def attach(at, kpts=None, symmetry=True, charge=0, **more):
    """Give `at` the engine as its calculator, and return it. Arrangements of the same atoms with the same momenta share one program, which learns from
    each of them for the next.
    kpts: size, and gamma: whether zero is one of the momenta. symmetry: True, False or what planewave.atoms.shared() found. more: other settings."""
    kpts = kpts or {'size': KPTS, 'gamma': True}
    {half}
    settings = dict(PROGRAM, kpts=tuple(kpts['size']), shift=half, charge=charge, symmetry=symmetry, **more)
    kind = at.get_chemical_symbols(), tuple(kpts['size']), half, charge, id(symmetry), more
    if ENGINES.get('kind') != kind:
        if ENGINES:
            ENGINES['calc'].rest()                            # its memory is needed
        ENGINES.update(kind=kind, calc=Engine(**settings))
    at.calc = ENGINES['calc'].twin()
    return at.calc


def is_metal(calc):
    """Whether the last calculation found a metal. Metals need more momenta, and the results page checks that."""
    return calc.metal
'''

LEVELS = '''

def eigenvalues(calc):
    """Band energies e[spin, momentum, band] (eV) and the momenta (fractions of the reciprocal vectors)."""
    k = calc.get_ibz_k_points()
    return np.array([[calc.get_eigenvalues(i, s) for i in range(len(k))] for s in range(calc.get_number_of_spins())]), k


def fermi_level(calc):
    return calc.get_fermi_level()
'''

LEVELS_AND_EMPTY = '''

def eigenvalues(calc):
    """Band energies e[spin, momentum, band] (eV), some empty bands included, and the momenta (fractions of the reciprocal vectors)."""
    calc.find_empty(4)
    k = calc.get_ibz_k_points()
    return np.array([[calc.get_eigenvalues(i, s) for i in range(len(k))] for s in range(calc.get_number_of_spins())]), k


def fermi_level(calc):
    return calc.get_fermi_level()
'''

TIDY = '''

def tidy(at, calc):
    """Averages forces over the symmetries of the crystal, screw axes included, so that no step breaks them."""
    return level(at, found(at))


def level(at, symmetry):
    return even(at.cell[:], [R.T for R in symmetry.rotations], maps(at, symmetry))


'''
SHARED = """    common = False
else:                                                         # the symmetries that all pictures share
    common = shared(images)
"""
SHAPE = """    calc = attach(at)                                         # its stress includes what the finite cutoff would hide
    keep_symmetry(at)
    rested = bool(BFGS(FrechetCellFilter(at, constant_volume=True), logfile=f'relax_{x:.4f}.log').run(fmax=FMAX, steps=STEPS))"""

WORDS = {  # of GPAW, and of the built-in engine
    'barrier': {
        "attach(at, txt=f'picture_{n}.txt', charge=CHARGE, symmetry=common)": 'attach(at, charge=CHARGE, symmetry=common)',
        "even(atoms.cell[:], common['rotations'], common['atommaps'])": 'level(atoms, common)',
        "txt=f'{name}.txt', ": '',
        "txt='path.txt', ": '',
        "txt=f'swing_{name}.txt', ": '',
        "txt=f'dense_{name}.txt', ": '',
    },
    **dict.fromkeys(
        CELLS,
        {
            'def bulk_reference(at, kpts, txt)': 'def bulk_reference(at, kpts)',
            ", 'bulk.txt')": ')',
            ", 'bulk_a.txt')": ')',
            ", 'bulk_b.txt')": ')',
            "poissonsolver={'dipolelayer': 'xy'}": 'layer=0.0',
            "more['poissonsolver'] = {'dipolelayer': 'xy'}": "more['layer'] = 0.0",
            'KohnShamConvergenceError': 'NotConverged',
            'filling = FermiDirac(0.01, fixmagmom=bool(unpaired))': 'filling = dict(smearing=0.01, unpaired=bool(unpaired))',
            'occupations=filling, nbands=-4 - len(at), ': '**filling, ',
            '3 - calc.get_number_of_spins()': 'calc.holds',
            '3 - nspin': 'calc.holds',
        },
    ),
    'any': {"{'point_group': False}": 'False'},
}
LOG = re.compile(r", txt=(f?'[^']*'|txt)")  # GPAW writes a text file for each crystal
WIDTH = re.compile(r'occupations=FermiDirac\(([^)]*)\)')


def translated(text, goal):
    for old, new in {**WORDS.get(goal, {}), **WORDS['any']}.items():
        text = text.replace(old, new)
    return WIDTH.sub(r'smearing=\1', LOG.sub('', text)) if goal in CELLS else text


def elements(job):
    """Of all crystals that the run computes: a defect is compared with the crystals of the atoms that were added or removed."""
    extra = job.get('extra') or {}
    others = [extra.get('host'), *(x['structure'] for x in (extra.get('references') or {}).values())]
    return list(dict.fromkeys(a[0] for s in (job['structure'], *filter(None, others)) for a in s['atoms']))


def body(job, hybrid):
    """(the script after its header, grid of momenta) of a job."""
    g, p, s = job['goal'], job['params'], job['structure']
    o = p.get('options') or {}
    if g == 'dynamics':
        return gpaw_dynamics.dynamics(p, s, o, None, None), gpaw_dynamics.grid(p, gpaw_dynamics.repeat(s, o))
    if g == 'barrier':
        learned = pieces.QUESTIONS + TIDY + pieces.REVIVED.strip('\n')
        tools = learned if gpaw_barrier.learned(job) else pieces.DOWNHILL
        return gpaw_barrier.compose(p, s, o, job, tools, SHARED, gpaw_barrier.RISE_AGAIN), p['kpts']
    if g == 'heat':
        text = gpaw_heat.compose(p, s, o, pieces.SAME_SYMMETRY, SHAPE)
        return LEVELS + '\n\n' + text, p['kpts']
    if g in CELLS:
        text = CELLS[g](p, s, o, None, SimpleNamespace(job=job, hybrid=hybrid))
        return LEVELS_AND_EMPTY + pieces.EDGES + '\n\n' + text, p['kpts']
    return gpaw_conduct.conduct(p, s, o, None, None), p['kpts']


def script(job, goal, functional, program, hybrid):
    """calc.py. goal, functional: their usual names. program: the settings of the engine that belong to the crystal, as lines of a dictionary."""
    g, p, s = job['goal'], job['params'], job['structure']
    main, kpts = body(job, hybrid)
    half = (
        '(0, 0, 0)                                        # the exact exchange needs zero among the momenta'
        if hybrid
        else "tuple(int(n % 2 == 0 and not kpts['gamma']) for n in kpts['size'])        # half a step away from zero"
    )
    text = (
        pieces.KEEP + ATTACH.replace('{half}', f'half = {half}') + '\n\n' + translated(main, g).lstrip('\n')
    )
    last = "save(finished=True, wall_s=time.time() - T0)\nprogress(1, 1, 'Finished')\n"
    if g == 'conduct':  # heat_flow.py follows
        last = "progress(TOTAL - 1, TOTAL, 'Collisions of the vibrations')\n"
    atoms = len(s['atoms'])
    if g == 'dynamics':
        atoms *= math.prod(gpaw_dynamics.repeat(s, p.get('options') or {}))
    head = {
        'name': job['name'],
        'goal': goal,
        'functional': functional,
        'more': {'heat': ', and phonopy', 'conduct': ', phonopy and phono3py'}.get(g, ''),
        'ecut': float(p['ecut']),
        'kpts': tuple(int(k) for k in kpts),
        'smearing': float(p['smearing']),
        'accuracy': ACCURACY[g] * atoms if g in ACCURACY else 0.1 * float(p['conv']),
        'settings': program,
        'atoms': pieces.atoms_text('atoms', s, M.initial_moments(s, p)),
    }
    text = f'\n{text.strip(chr(10))}\n\n{last}'
    also = gpaw_conduct.ALSO if g == 'conduct' else ()
    imports = import_lines.lines(HEADER.format(imports='', **head) + text, ELSEWHERE, also)
    return HEADER.format(imports=imports, **head) + text


def second(job):
    """The files and the steps that follow calc.py."""
    if job['goal'] != 'conduct':
        return {}, []
    files, step = gpaw_conduct.second(job['params'], job['structure'], job['params'].get('options') or {})
    return files, [dict(step, cmd=['@builtin', *step['cmd'][1:]])]
