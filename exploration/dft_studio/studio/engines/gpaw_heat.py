"""GPAW job script for the goal "What does heat do to it?": the energy at several sizes, the vibrations at three or five of them. heat.py turns both
into expansion, heat capacity and free energy.

heat() returns the part of calc.py that follows the shared header (see gpaw.py)."""

from .. import heat as H
from .. import structures as S

SHAPE_IMPORTS = [
    'from ase.calculators.calculator import Calculator, all_changes',
    'from ase.calculators.mixing import SumCalculator',
    'from ase.constraints import FixSymmetry',
    'from ase.filters import FrechetCellFilter',
    'from ase.optimize import BFGS',
]
PHONON_IMPORTS = ['from phonopy.structure.atoms import PhonopyAtoms', 'from states import density']

SET = """
# ---- a size is a factor on the length of every edge that repeats
ALONG = {along}                                             # 1: the crystal repeats along this edge, 0: empty space
SIZES = {sizes}
SHAKEN = {shaken}                                 # sizes whose vibrations are computed, times the best size of the resting crystal
SUPERCELL = {supercell}
DISTANCE = {distance:g}                                           # how far one atom moves, Angstrom
FMAX, STEPS, TOTAL = {fmax:g}, {steps}, len(SIZES) + len(SHAKEN)
"""

ENERGIES = '''
start, settled = atoms.copy(), {{}}
heat = {{'along': ALONG, 'natoms': len(start), 'cell': start.cell[:].tolist(), 'symbols': start.get_chemical_symbols(), 'supercell': SUPERCELL, 'sizes': [], 'energies': [], 'cells': [], 'rested': [], 'states': []}}


def scaled(at, factor):
    """The same crystal with its repeating edges longer by this factor."""
    at = at.copy()
    at.set_cell(at.cell[:] * np.where(ALONG, factor, 1)[:, None], scale_atoms=True)
    return at


def settle(x, done, label):
    """The crystal at size x{what}. It starts from the nearest size that is known."""
    near = min(settled, key=lambda y: abs(y - x), default=1.0)
    at = scaled(settled.get(near, start), x / near)
    progress(done, TOTAL, label)
{settle}
    return at, calc, rested


def near_fermi(calc):
    """A metal: electrons that heat can move. States per eV and cell within 2 eV of the Fermi level, from the bands on the whole grid."""
    if not is_metal(calc):
        return None
    e, _ = eigenvalues(calc)
    grid = calc.get_bz_k_points()
    size = np.rint(1 / np.array([np.diff(np.unique(np.round(k % 1, 6)), append=1.0).min() for k in grid.T])).astype(int)
    whole = np.empty((*size, e.shape[0], e.shape[2]))
    whole[tuple((np.rint(grid * size).astype(int) % size).T)] = e.transpose(1, 0, 2)[calc.get_bz_to_ibz_map()]
    ef = np.broadcast_to(np.atleast_1d(fermi_level(calc)), len(e))
    bands = (whole - ef[:, None]).reshape(*size, -1)
    energies, states, _ = density(bands, {{}}, -2.0, 2.0, 0.04)
    return {{'e': energies.round(5).tolist(), 'states': (states * (3 - len(e))).round(5).tolist()}}


def measure(x):
    at, calc, rested = settle(x, min(len(settled), len(SIZES) - 1), f'Energy at {{x:.3f}} times the size')
    energy = float(at.get_potential_energy())
    at.calc = None
    at.set_constraint()
    settled[x] = at
    heat['sizes'].append(x)
    heat['energies'].append(energy)
    heat['cells'].append(at.cell.cellpar().tolist())
    heat['rested'].append(rested)
    heat['states'].append(near_fermi(calc))
    save(heat=heat, metal=is_metal(calc))


for x in SIZES:
    measure(x)
for _ in range(8):                                            # until the best size lies well inside, with room to grow when it gets hot
    best = heat['sizes'][int(np.argmin(heat['energies']))]
    low, high = min(settled), max(settled)
    if best - low > 0.0149 and high - best > 0.0299:
        break
    measure(round(low - 0.01, 6) if best - low <= 0.0149 else round(high + 0.01, 6))

# the curve of Birch and Murnaghan is a cubic polynomial in size^-2
curve = np.polynomial.Polynomial.fit(np.array(heat['sizes']) ** -2.0, np.array(heat['energies']) - min(heat['energies']), 3)
fine = np.linspace(min(settled), max(settled), 20001)
BEST = float(fine[np.argmin(curve(fine ** -2.0))])
heat['best'] = BEST
save(heat=heat)
'''

STILL = """    calc = attach(at)                                         # symmetry holds every atom and the shape in place
    rested = True"""
INNER = """    calc = attach(at)
    rested = downhill(at, FMAX, STEPS, f'relax_{x:.4f}.log', at=(done, TOTAL, label))"""
SHAPE = """    calc = attach(at)
    at.calc = SumCalculator([at.calc, BasisStress(MISSING, at.get_volume())])
    keep_symmetry(at)
    rested = bool(BFGS(FrechetCellFilter(at, constant_volume=True), logfile=f'relax_{x:.4f}.log').run(fmax=FMAX, steps=STEPS))"""

VIBRATIONS = '''

# ---- vibrations: move one atom at a time in a larger crystal and read the forces on all others
def forces(cell, moved, moments=None):
    """Forces on the atoms of a large crystal, eV/Angstrom."""
    at = Atoms(cell.symbols, cell=cell.cell, positions=moved, magmoms=moments, pbc=True)
    size = tuple(max(1, int(np.ceil(k / n))) for k, n in zip(KPTS, SUPERCELL))   # the same k-point spacing in the larger cell
    attach(at, kpts={'size': size, 'gamma': True})
    f = at.get_forces()
    return f - f.mean(axis=0)                                 # remove the tiny net force left by the real-space grid


heat['shaken'], heat['files'] = [], []
for i, factor in enumerate(SHAKEN):
    x = BEST * factor
    at, calc, rested = settle(x, len(SIZES) + i, f'The crystal at {x:.3f} times the size')
    moments = at.get_initial_magnetic_moments()
    moments = moments if moments.any() else None              # the larger cells inherit them, and phonopy uses only symmetries that keep them
    cell = PhonopyAtoms(symbols=at.get_chemical_symbols(), cell=at.cell[:], scaled_positions=at.get_scaled_positions(), masses=at.get_masses(), magnetic_moments=moments)
    ph = phonopy.Phonopy(cell, np.diag(SUPERCELL), primitive_matrix='P')
    ph.generate_displacements(distance=DISTANCE)
    cells = ph.supercells_with_displacements
    found = []
    for n, c in enumerate(cells):
        progress(len(SIZES) + i, TOTAL, f'Vibrations at {x:.3f} times the size: displacement {n + 1} of {len(cells)} ({len(c)} atoms)')
        found.append(forces(c, c.positions, c.magnetic_moments))
    ph.forces = np.array(found)
    ph.produce_force_constants(calculate_full_force_constants=False)
    ph.symmetrize_force_constants()
    name = 'phonopy.yaml' if i == 0 else f'phonopy_{i + 1}.yaml'
    if world.rank == 0:
        ph.save(name, settings={'force_constants': True})
    heat['shaken'].append(x)
    heat['files'].append(name)
    heat['displacements'] = len(cells)
    save(heat=heat, phonons_ready=True, supercell=SUPERCELL)
'''


def plan(p, s, o):
    """The settings of a run, with those that were left out filled in."""
    at = S.from_dict(s)
    inner, shape = H.free(at)
    along = H.along(at)
    return {
        'along': along,
        'inner': inner,
        'shape': shape and sum(along) == 3,
        'shaken': (H.SHAKEN if sum(along) == 3 else H.STRETCHED)[5 if int(o.get('volumes') or 3) > 3 else 3],
        'supercell': [int(x) for x in o.get('supercell') or [2, 2, 2]],
    }


def imports(lines, job):
    """Add to the import lines of calc.py those that the parts chosen by heat() need."""
    x = plan(job['params'], job['structure'], job['params'].get('options') or {})
    at = lines.index('from ase import Atoms') + 1
    lines[at:at] = SHAPE_IMPORTS if x['shape'] else []
    lines.insert(lines.index('from ase import Atoms'), 'import phonopy')
    lines += PHONON_IMPORTS


def heat(p, s, o, f, c):
    from .gpaw import CELL

    return compose(p, s, o, CELL, SHAPE)


def compose(p, s, o, cell, shape):
    """The script from its parts. cell, shape: what a relaxation of the shape needs, and the relaxation itself, which depend on the program."""
    from .gpaw import DOWNHILL

    x = plan(p, s, o)
    way = shape if x['shape'] else INNER if x['inner'] else STILL
    what = (
        ', with the best shape and the best places of the atoms'
        if x['shape']
        else ', with its atoms at rest'
        if x['inner']
        else ''
    )
    return (
        (DOWNHILL.strip('\n') + '\n\n' if way is INNER else '')
        + SET.format(
            sizes=list(H.SIZES),
            distance=float(o.get('displacement') or 0.02),
            fmax=min(float(p['fmax']), 0.01),
            steps=int(o.get('max_steps') or 40),
            **{k: x[k] for k in ('along', 'supercell')},
            shaken=list(x['shaken']),
        ).lstrip('\n')
        + (cell.strip('\n') + '\n\n' if x['shape'] else '')
        + ENERGIES.format(what=what, settle=way)
        + VIBRATIONS
    )
