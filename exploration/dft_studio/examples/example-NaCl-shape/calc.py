"""NaCl: faces and shape of the crystal: Faces and shape of the crystal with the built-in engine and PBE. Written by DFT Studio.

python calc.py [cores]
The program is in the folder planewave next to this file. It needs Python with numpy, scipy, spglib and ASE. Numbers go to results.json."""

import json
import os
import sys
import time

for name in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[name] = '1'  # the program shares out its work itself; must stand before the next lines
import numpy as np
from ase import Atoms
from ase.parallel import world
from downhill import Downhill
from planewave.atoms import Engine
from planewave.calculation import NotConverged

# ---- settings
ECUT = 1088  # plane-wave cutoff, eV
KPTS = (7, 7, 7)  # momenta along each reciprocal vector
SMEARING = 0.01  # eV; used only when there is no gap
PROGRAM = {
    'cores': int(sys.argv[1]) if len(sys.argv) > 1 else 1,
    'cutoff': ECUT,
    'smearing': SMEARING,
    'accuracy': 1e-09,  # electrostatic energy of the last change of the density, eV
    'pseudos': {
        'Na': 'pseudo/Na_dojo_SR.upf',
        'Cl': 'pseudo/Cl_dojo_SR.upf',
    },
    'functional': 'PBE',
}

# ---- structure: cell vectors in Angstrom, positions as fractions of them
atoms = Atoms(['Na'] + ['Cl'], pbc=True,
    cell=[[0.0, 2.82, 2.82],
         [2.82, 0.0, 2.82],
         [2.82, 2.82, 0.0]],
    scaled_positions=[[0.0, 0.0, 0.0],
         [0.5, 0.5, 0.5]])

T0 = time.time()
RESULTS = {}


def save(**kw):
    """Add entries to results.json (what the interface reads)."""
    RESULTS.update(kw)
    if world.rank == 0:
        with open('results.tmp', 'w') as f:
            json.dump(RESULTS, f)
        os.replace('results.tmp', 'results.json')


def progress(done, total, label):
    if world.rank == 0:
        with open('progress.tmp', 'w') as f:
            json.dump({'done': done, 'total': total, 'label': label, 'time': time.time()}, f)
        os.replace('progress.tmp', 'progress.json')
        print(f'[{time.time() - T0:7.0f} s] {done}/{total} {label}', flush=True)


ENGINES = {}  # the last one, and for what kind of question it was made


def attach(at, kpts=None, symmetry=True, charge=0, **more):
    """Give `at` the engine as its calculator, and return it. Arrangements of the same atoms with the same momenta share one program, which learns from
    each of them for the next.
    kpts: size, and gamma: whether zero is one of the momenta. symmetry: True, False or what planewave.atoms.shared() found. more: other settings."""
    kpts = kpts or {'size': KPTS, 'gamma': True}
    half = tuple(int(n % 2 == 0 and not kpts['gamma']) for n in kpts['size'])        # half a step away from zero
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


def eigenvalues(calc):
    """Band energies e[spin, momentum, band] (eV), some empty bands included, and the momenta (fractions of the reciprocal vectors)."""
    calc.find_empty(4)
    k = calc.get_ibz_k_points()
    return np.array([[calc.get_eigenvalues(i, s) for i in range(len(k))] for s in range(calc.get_number_of_spins())]), k


def fermi_level(calc):
    return calc.get_fermi_level()


def edges(e, k, nel, ef, per_band):
    """Band edges. per_band: electrons a band can hold (2, or 1 for one spin channel or with spin-orbit).
    Without spin polarisation bands are counted, so overlapping bands give a negative gap. With it, states below the Fermi level are."""
    ef = np.atleast_1d(ef)[:, None, None]
    if e.shape[0] == 1 and abs(nel / per_band - round(nel / per_band)) < 1e-3:
        n = int(round(nel / per_band))
        v, c = e[:, :, :n], e[:, :, n:]
    else:
        count = (e < ef).sum(axis=2)
        if (count != count[:, :1]).any():
            return {'metal': True, 'gap': 0.0, 'fermi': float(ef.max())}
        v = np.where(e < ef, e, -np.inf)
        c = np.where(e >= ef, e, np.inf)
    iv = np.unravel_index(np.argmax(v), v.shape)
    ic = np.unravel_index(np.argmin(c), c.shape)
    direct = float((c.min(axis=2).min(axis=0) - v.max(axis=2).max(axis=0)).min())
    return {'metal': bool(c[ic] - v[iv] < 1e-3), 'gap': float(c[ic] - v[iv]), 'direct_gap': direct, 'vbm': float(v[iv]), 'cbm': float(c[ic]), 'k_vbm': np.round(k[iv[1]], 5).tolist(),
            'k_cbm': np.round(k[ic[1]], 5).tolist(), 'direct': bool(np.allclose(k[iv[1]], k[ic[1]], atol=1e-4)), 'fermi': float(ef.max())}


def revived(at):
    """Every step starts from the electrons of the one before, so moments that vanish once stay away. Where all of them have, this starts once more from
    the moments that were given, as pw.x does. True if that lowers the energy: then the atoms have to go on."""
    parts, start = [at.calc], at.get_initial_magnetic_moments()
    if not start.any():
        return False
    for x in parts:                                           # the program may stand in a sum, with a van der Waals term or a part of the stress
        parts += getattr(getattr(x, 'mixer', None), 'calcs', [])
    calc = next(x for x in parts if hasattr(x, 'create_new_calculation'))
    if np.abs(calc.get_magnetic_moments()).max() > 0.05:
        return False
    before = at.get_potential_energy()
    for size in (1, 1e-3):                                    # the second start leads back, should the moments cost energy
        at.set_initial_magnetic_moments(size * start)
        calc.create_new_calculation(at)
        for x in parts:
            if x is not calc:
                x.results = {}
        change = at.get_potential_energy() - before
        if change < 0.001:
            break
    return change < -0.001


def downhill(target, fmax, steps, log, each=None, at=None):
    """Move the atoms, and the cell when target is a FrechetCellFilter, until the largest force is below fmax; True when that worked.
    The search starts from the stiffness of the bonds (bonds.py), which takes a third to a half of the usual steps.
    each: called after every step. at: (done, total, label) for the progress display when there is no such function."""

    def show():
        f = np.linalg.norm(target.get_forces(), axis=1).max()
        progress(*at[:2], f'{at[2]}, relaxation step {mover.nsteps}: largest force {f:.3f} eV/A')

    for turn in range(2):
        mover = Downhill(target, logfile=log)
        if each or at:
            mover.attach(each or show)
        done = bool(mover.run(fmax=fmax, steps=steps))
        if turn or not revived(getattr(target, 'atoms', target)):
            return done


# ---- for every face: the crystal cut parallel to it, and a slab made of whole cells of that crystal with empty space on both sides
bulk_1 = Atoms(['Na'] + ['Cl'], pbc=True,
    cell=[[3.988082245892, 0.0, 0.0],
         [0.0, 3.988082245892, 0.0],
         [1.994041122946, 1.994041122946, 2.82]],
    scaled_positions=[[0.0, 0.0, 0.0],
         [0.5, 0.5, 0.0]])
slab_1 = Atoms(['Cl'] + ['Na'] * 2 + ['Cl'] * 2 + ['Na'] * 2 + ['Cl'], pbc=True,
    cell=[[3.988082245892, 0.0, 0.0],
         [0.0, 3.988082245892, 0.0],
         [0.0, 0.0, 20.46]],
    scaled_positions=[[0.0, 0.0, 0.293255131965],
         [0.5, 0.5, 0.293255131965],
         [0.0, 0.0, 0.431085043988],
         [0.5, 0.5, 0.431085043988],
         [0.0, 0.0, 0.568914956012],
         [0.5, 0.5, 0.568914956012],
         [0.0, 0.0, 0.706744868035],
         [0.5, 0.5, 0.706744868035]])
bulk_2 = Atoms(['Na'] + ['Cl'] * 2 + ['Na'], pbc=True,
    cell=[[3.988082245892, 0.0, 0.0],
         [0.0, 5.64, 0.0],
         [0.0, 0.0, 3.988082245892]],
    scaled_positions=[[0.0, 0.0, 0.0],
         [0.0, 0.5, 0.0],
         [0.5, 0.0, 0.5],
         [0.5, 0.5, 0.5]])
slab_2 = Atoms(['Cl'] + ['Na'] * 2 + ['Cl'] * 2 + ['Na'] * 2 + ['Cl'] * 2 + ['Na'] * 2 + ['Cl'], pbc=True,
    cell=[[3.988082245892, 0.0, 0.0],
         [0.0, 5.64, 0.0],
         [0.0, 0.0, 21.97020561473]],
    scaled_positions=[[0.5, 0.0, 0.273097125499],
         [0.5, 0.5, 0.273097125499],
         [0.0, 0.0, 0.363858275299],
         [0.0, 0.5, 0.363858275299],
         [0.5, 0.0, 0.4546194251],
         [0.5, 0.5, 0.4546194251],
         [0.0, 0.0, 0.5453805749],
         [0.0, 0.5, 0.5453805749],
         [0.5, 0.0, 0.636141724701],
         [0.5, 0.5, 0.636141724701],
         [0.0, 0.0, 0.726902874501],
         [0.0, 0.5, 0.726902874501]])
bulk_3 = Atoms(['Na'] + ['Cl'] + ['Na'] + ['Cl'], pbc=True,
    cell=[[5.64, 0.0, 0.0],
         [2.82, 6.305711696549, 0.0],
         [2.82, -1.26114233931, 2.52228467862]],
    scaled_positions=[[0.0, 0.0, 0.0],
         [0.5, 0.0, 0.0],
         [0.0, 0.5, 0.5],
         [0.5, 0.5, 0.5]])
slab_3 = Atoms(['Na'] + ['Cl'] * 2 + ['Na'] + ['Cl'] + ['Na'] * 2 + ['Cl'] * 2 + ['Na'] + ['Cl'] + ['Na'] * 2 + ['Cl'] + ['Na'] + ['Cl'] * 2 + ['Na'] * 2 + ['Cl'], pbc=True,
    cell=[[5.64, 0.0, 0.0],
         [2.82, 6.305711696549, 0.0],
         [0.0, 0.0, 23.350281053789]],
    scaled_positions=[[0.3, 0.4, 0.256956221905],
         [0.8, 0.4, 0.256956221905],
         [0.1, 0.8, 0.310965950371],
         [0.6, 0.8, 0.310965950371],
         [0.4, 0.2, 0.364975678836],
         [0.9, 0.2, 0.364975678836],
         [0.2, 0.6, 0.418985407302],
         [0.7, 0.6, 0.418985407302],
         [0.0, 0.0, 0.472995135767],
         [0.5, 0.0, 0.472995135767],
         [0.3, 0.4, 0.527004864233],
         [0.8, 0.4, 0.527004864233],
         [0.1, 0.8, 0.581014592698],
         [0.6, 0.8, 0.581014592698],
         [0.4, 0.2, 0.635024321164],
         [0.9, 0.2, 0.635024321164],
         [0.2, 0.6, 0.689034049629],
         [0.7, 0.6, 0.689034049629],
         [0.0, 0.0, 0.743043778095],
         [0.5, 0.0, 0.743043778095]])
FACES = [                                                      # name, bulk, slab, their k-points, what else is known
    ('(100)', bulk_1, slab_1, (6, 6, 12), (6, 6, 1),
     {'hkl': [1, 0, 0], 'family': [[1, 0, 0], [0, 1, 0], [0, 0, 1], [0, 0, -1], [0, -1, 0], [-1, 0, 0]], 'area': 15.904799999999998, 'cells': 4, 'thickness': 8.459999999999999, 'even': True, 'polar': False, 'ends': ['ClNa', 'ClNa']}),
    ('(110)', bulk_2, slab_2, (6, 5, 6), (6, 5, 1),
     {'hkl': [1, 1, 0], 'family': [[1, 1, 0], [1, 0, 1], [1, 0, -1], [1, -1, 0], [0, 1, 1], [0, 1, -1], [0, -1, 1], [0, -1, -1], [-1, 1, 0], [-1, 0, 1], [-1, 0, -1], [-1, -1, 0]], 'area': 22.4927838668316, 'cells': 3, 'thickness': 9.97020561473032, 'even': True, 'polar': False, 'ends': ['ClNa', 'ClNa']}),
    ('(210)', bulk_3, slab_3, (5, 4, 10), (5, 4, 1),
     {'hkl': [2, 1, 0], 'family': [[2, 1, 0], [2, 0, 1], [2, 0, -1], [2, -1, 0], [1, 2, 0], [1, 0, 2], [1, 0, -2], [1, -2, 0], [0, 2, 1], [0, 2, -1], [0, 1, 2], [0, 1, -2], [0, -1, 2], [0, -1, -2], [0, -2, 1], [0, -2, -1], [-1, 2, 0], [-1, 0, 2], [-1, 0, -2], [-1, -2, 0], [-2, 1, 0], [-2, 0, 1], [-2, 0, -1], [-2, -1, 0]], 'area': 35.56421396853865, 'cells': 5, 'thickness': 11.350281053788931, 'even': True, 'polar': False, 'ends': ['ClNa', 'ClNa']}),
]


def outside(at, calc):
    """Energy (eV) of an electron at rest in the empty space below and above the slab."""
    v = calc.get_electrostatic_potential().mean(axis=(0, 1))
    height, low, high = at.cell[2, 2], at.positions[:, 2].min(), at.positions[:, 2].max()
    # past the middle of the empty space on each side the slab ends of the next cell begin, or the dipole layer sits
    return [float(v[int(z / height * len(v)) % len(v)]) for z in (low - 0.8 * low, high + 0.8 * (height - high))]


# ---- two self-consistent calculations for each face
found = []
for i, (name, bulk, slab, kbulk, kslab, facts) in enumerate(FACES):
    x = dict(facts, name=name)
    found.append(x)
    try:
        progress(2 * i, 2 * len(FACES), f'{name}: the crystal')
        attach(bulk, kpts={'size': kbulk, 'gamma': True})
        x['bulk_energy'] = float(bulk.get_potential_energy())
        label = f'{name}: slab of {len(slab)} atoms'
        progress(2 * i + 1, 2 * len(FACES), label)
        more = {}
        if not facts['even']:                                  # two different sides: a dipole layer in the empty space keeps them from feeling each other
            slab.pbc = (True, True, False)
            more['layer'] = 0.0
        calc = attach(slab, kpts={'size': kslab, 'gamma': True}, **more)
        energy = float(slab.get_potential_energy())
        x['unrelaxed'] = energy
        downhill(slab, 0.02, 60, f'relax_{i + 1}.log', at=(2 * i + 1, 2 * len(FACES), label))
        energy = float(slab.get_potential_energy())
        e, k = eigenvalues(calc)
        gap = edges(e, k, calc.get_number_of_electrons(), fermi_level(calc), calc.holds)
        level = gap['fermi'] if gap['metal'] else gap['vbm']
        x.update(energy=energy, gap=gap, takes=min(outside(slab, calc)) - level, sides=[v - level for v in outside(slab, calc)], fmax=float(np.linalg.norm(slab.get_forces(), axis=1).max()),
                 symbols=slab.get_chemical_symbols(), positions=slab.positions.tolist(), cell=slab.cell[:].tolist())
    except NotConverged:
        x['failed'] = 'The self-consistency loop did not converge.'
    save(faces=found)
if all('failed' in x for x in found):
    raise ValueError('none of the slabs reached self-consistency: try a larger smearing')

save(finished=True, wall_s=time.time() - T0)
progress(1, 1, 'Finished')
