"""Job scripts of the built-in engine for the goals in which a script of Studio moves the atoms: motion, barriers, heat and the conduction of heat.

The scripts for GPAW ask for energies and forces through ASE, and planewave/atoms.py answers in the same way. So both programs run the same text
(gpaw_dynamics.py, gpaw_barrier.py, gpaw_heat.py, gpaw_conduct.py). What differs stands here: the lines at the start, how the atoms get their
calculator, and how the symmetry is found."""

import math
import re

from . import gpaw, gpaw_barrier, gpaw_conduct, gpaw_dynamics, gpaw_heat

GOALS = ('barrier', 'dynamics', 'heat', 'conduct')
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


def attach(at, kpts=None, symmetry=True, charge=0):
    """Give `at` the engine as its calculator, and return it. Arrangements of the same atoms with the same momenta share one program, which learns from
    each of them for the next.
    kpts: size, and gamma: whether zero is one of the momenta. symmetry: True, False or what planewave.atoms.shared() found."""
    kpts = kpts or {'size': KPTS, 'gamma': True}
    {half}
    settings = dict(PROGRAM, kpts=tuple(kpts['size']), shift=half, charge=charge, symmetry=symmetry)
    kind = at.get_chemical_symbols(), tuple(kpts['size']), half, charge, id(symmetry)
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
    return np.array([[calc.get_eigenvalues(i) for i in range(len(k))]]), k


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
    'any': {"{'point_group': False}": 'False'},
}


def translated(text, goal):
    for old, new in {**WORDS.get(goal, {}), **WORDS['any']}.items():
        text = text.replace(old, new)
    return text


def imports(lines, text):
    """Import lines in the usual order, each module once, with those names only that the text uses."""
    whole, names = {}, {}
    for line in lines:
        line, _, note = line.partition('  #')
        if line.startswith('import '):
            whole[line] = '  #' + note if note else ''
        else:
            module, _, some = line[5:].partition(' import ')
            names.setdefault(module, set()).update(x.strip() for x in some.split(','))
    out = [x + note for x, note in sorted(whole.items())]
    for module in sorted(
        names, key=lambda m: (not m.startswith(('ase', 'phonopy')), m)
    ):  # those in the folder come last
        if used := sorted(x for x in names[module] if re.search(rf'\b{x}[(.,):]', text)):
            out.append(f'from {module} import {", ".join(used)}')
    return '\n'.join(out)


def parts(job):
    """(import lines, the script after its header, grid of momenta) of a job."""
    g, p, s = job['goal'], job['params'], job['structure']
    o = p.get('options') or {}
    lines, kpts = ['import numpy as np', 'from ase import Atoms', 'from ase.parallel import world'], p['kpts']
    lines.append('from planewave.atoms import Engine')
    if g == 'dynamics':
        lines += [*gpaw_dynamics.IMPORTS, 'from learned_forces import Model, OnTheFly']
        return (
            lines,
            gpaw_dynamics.dynamics(p, s, o, None, None),
            gpaw_dynamics.grid(p, gpaw_dynamics.repeat(s, o)),
        )
    if g == 'barrier':
        lines += [*gpaw_barrier.imports(job), 'from learned_search import Search, even, largest']
        learned = gpaw_barrier.learned(job)
        lines.append('from planewave.atoms import ' + ('found, maps, shared' if learned else 'shared'))
        tools = gpaw.QUESTIONS + TIDY if learned else gpaw.DOWNHILL
        return lines, gpaw_barrier.compose(p, s, o, job, tools, SHARED, gpaw_barrier.RISE_AGAIN), kpts
    if g == 'heat':
        gpaw_heat.imports(lines, job)
        return lines, LEVELS + '\n\n' + gpaw_heat.compose(p, s, o, gpaw.SAME_SYMMETRY, SHAPE), kpts
    gpaw_conduct.imports(lines)
    return lines, gpaw_conduct.conduct(p, s, o, None, None), kpts


def script(job, goal, functional, program, hybrid):
    """calc.py. goal, functional: their usual names. program: the settings of the engine that belong to the crystal, as lines of a dictionary."""
    g, p, s = job['goal'], job['params'], job['structure']
    lines, body, kpts = parts(job)
    body = translated(body, g)
    half = (
        '(0, 0, 0)                                        # the exact exchange needs zero among the momenta'
        if hybrid
        else "tuple(int(n % 2 == 0 and not kpts['gamma']) for n in kpts['size'])        # half a step away from zero"
    )
    text = gpaw.KEEP + ATTACH.replace('{half}', f'half = {half}') + '\n\n' + body.lstrip('\n')
    last = "save(finished=True, wall_s=time.time() - T0)\nprogress(1, 1, 'Finished')\n"
    if g == 'conduct':  # heat_flow.py follows
        last = "progress(TOTAL - 1, TOTAL, 'Collisions of the vibrations')\n"
    if 'Downhill(' in body:
        lines.append('from downhill import Downhill')
    atoms = len(s['atoms'])
    if g == 'dynamics':
        atoms *= math.prod(gpaw_dynamics.repeat(s, p.get('options') or {}))
    structure = gpaw._atoms('atoms', s)
    head = HEADER.format(
        name=job['name'],
        goal=goal,
        functional=functional,
        more={'heat': ', and phonopy', 'conduct': ', phonopy and phono3py'}.get(g, ''),
        imports=imports(lines, structure + text),
        ecut=float(p['ecut']),
        kpts=tuple(int(k) for k in kpts),
        smearing=float(p['smearing']),
        accuracy=ACCURACY[g] * atoms if g in ACCURACY else 0.1 * float(p['conv']),
        settings=program,
        atoms=structure,
    )
    return head + '\n' + text.strip('\n') + '\n\n' + last


def second(job):
    """The files and the steps that follow calc.py."""
    if job['goal'] != 'conduct':
        return {}, []
    files, step = gpaw_conduct.second(job['params'], job['structure'], job['params'].get('options') or {})
    return files, [dict(step, cmd=['@builtin', *step['cmd'][1:]])]
