"""GPAW job script for the goal "How well does it conduct heat?": the vibrations, and the forces in crystals with all atoms shaken at once. heat_flow.py,
the second step of the job, finds from them how vibrations collide and how much heat they carry; conduct.py reads its answer.

conduct() returns the part of calc.py that follows the shared header (see gpaw.py)."""

import math
import os

from .. import conduct as C
from .. import config
from .. import structures as S

SET = """
# ---- which atoms move how far
SUPERCELL = {supercell}                                      # repeats of the cell for the vibrations: one atom at a time is pushed
SHAKEN = {shaken}                                         # repeats for the crystals with all atoms shaken at once
SNAPSHOTS = {snapshots}                                              # how many of those
DISTANCE, KICK = {distance:g}, {kick:g}                             # how far one atom is pushed, and every atom of a shaken crystal, Angstrom
ZERO = {zero}                                                  # {why}
"""

REST = """
atoms.set_constraint()
progress(0, 1, 'Atoms at rest')
calc = attach(atoms)
rested = downhill(atoms, {fmax:g}, {steps}, 'relax.log', at=(0, 1, 'Atoms at rest'))
"""

PUSHED = '''
def forces(cell, repeats, moved, zero=True):
    """Forces on the atoms of a large crystal, eV/Angstrom. zero: whether the k-points include the one at zero."""
    at = Atoms(cell.symbols, cell=cell.cell, positions=moved, magmoms=cell.magnetic_moments, pbc=True)
    size = tuple(max(1, int(np.ceil(k / n))) for k, n in zip(KPTS, repeats))   # the same k-point spacing in the larger cell
    calc = attach(at, kpts={'size': size, 'gamma': zero})
    f = at.get_forces()
    return f - f.mean(axis=0), is_metal(calc)                 # without the tiny net force left by the real-space grid


# ---- vibrations: push one atom at a time and read the forces on all others
moments = atoms.get_initial_magnetic_moments()
moments = moments if moments.any() else None                  # the larger cells inherit them, and phonopy uses only symmetries that keep them
cell = PhonopyAtoms(symbols=atoms.get_chemical_symbols(), cell=atoms.cell[:], scaled_positions=atoms.get_scaled_positions(), masses=atoms.get_masses(), magnetic_moments=moments)
ph = phonopy.Phonopy(cell, np.diag(SUPERCELL), primitive_matrix='P')
ph.generate_displacements(distance=DISTANCE)
cells = ph.supercells_with_displacements
TOTAL = len(cells) + SNAPSHOTS + 1                            # the last one is heat_flow.py
found = []
for i, c in enumerate(cells):
    progress(i, TOTAL, f'Vibrations: displacement {i + 1} of {len(cells)} ({len(c)} atoms)')
    f, metal = forces(c, SUPERCELL, c.positions)
    found.append(f)
ph.forces = np.array(found)
ph.produce_force_constants(calculate_full_force_constants=False)
ph.symmetrize_force_constants()
if world.rank == 0:
    ph.save('phonopy.yaml', settings={'force_constants': True})
conduct = {'displacements': len(cells), 'shaken': SHAKEN, 'snapshots': 0, 'rested': rested}
save(phonons_ready=True, supercell=SUPERCELL, metal=metal, conduct=conduct)

# ---- all atoms shaken at once, each by the same distance: forces that do not grow in proportion to it make vibrations collide
big, rng, pushes, found = get_supercell(cell, np.diag(SHAKEN)), np.random.default_rng(1), [], []
for n in range(SNAPSHOTS):
    progress(len(cells) + n, TOTAL, f'Shaken crystal {n + 1} of {SNAPSHOTS} ({len(big)} atoms)')
    push = rng.normal(size=(len(big), 3))
    push *= KICK / np.linalg.norm(push, axis=1)[:, None]
    pushes.append(push)
    found.append(forces(big, SHAKEN, big.positions + push, zero=ZERO)[0])
    if world.rank == 0:
        np.savez('shaken.npz', displacements=np.array(pushes), forces=np.array(found), positions=big.positions, supercell=SHAKEN)
    save(conduct=dict(conduct, snapshots=n + 1))
'''


def plan(p, s, o):
    """The settings of a run, with those that were left out filled in."""
    at = S.from_dict(s)
    supercell = [int(x) for x in o.get('supercell') or [2, 2, 2]]
    reach = float(o.get('reach') or C.reach(at))
    shaken = C.smallest(at, supercell, reach)
    size = [max(1, math.ceil(k / n)) for k, n in zip(p['kpts'], shaken, strict=True)]
    zero = S.zero_needed(at, shaken, size)
    return {
        'supercell': supercell,
        'shaken': shaken,
        'reach': reach,
        'snapshots': int(o.get('snapshots') or C.snapshots(at, shaken, reach)),
        'zero': zero,
        'points': S.distinct(size, zero),
        'inner': C.free(at),
        'atoms': [len(at) * math.prod(supercell), len(at) * math.prod(shaken)],
    }


def imports(lines):
    """Add to the import lines of calc.py those that conduct() needs."""
    at = lines.index('from ase import Atoms')
    lines[at:at] = [
        'import phono3py  # noqa: F401 (heat_flow.py needs it: better to miss it now than after hours)',
        'import phonopy',
    ]
    lines += [
        'from phonopy.structure.atoms import PhonopyAtoms',
        'from phonopy.structure.cells import get_supercell',
    ]


def conduct(p, s, o, f, c):
    from .gpaw import DOWNHILL

    x = plan(p, s, o)
    rest = (
        DOWNHILL.strip('\n')
        + '\n\n'
        + REST.format(fmax=min(float(p['fmax']), 0.01), steps=int(o.get('max_steps') or 40))
    )
    return (
        SET.format(
            distance=float(o.get('displacement') or 0.02),
            kick=float(o.get('kick') or C.KICK),
            zero=x['zero'],
            why='the k-points of a shaken crystal include zero momentum: without it they would favour some directions'
            if x['zero']
            else 'the k-points of a shaken crystal leave out zero momentum if their number is even: half the work, as no symmetry is left',
            **{k: x[k] for k in ('supercell', 'shaken', 'snapshots')},
        ).lstrip('\n')
        + '\n\n'
        + (rest if x['inner'] else '# symmetry holds every atom in place\nrested = True\n')
        + '\n'
        + PUSHED
    )


def second(p, s, o):
    """The files and the step that follow calc.py."""
    with open(os.path.join(os.path.dirname(__file__), 'heat_flow.py'), encoding='utf-8') as f:
        text = f.read()
    x = plan(p, s, o)
    step = {
        'name': 'collisions',
        'label': 'Collisions of the vibrations',
        'cmd': [config.PY, 'heat_flow.py', f'{x["reach"]:g}', f'{float(o.get("minutes") or C.MINUTES):g}'],
        'out': 'heat_flow.out',
        'kind': 'script',
        'threads': True,
    }
    return {'heat_flow.py': text}, step
