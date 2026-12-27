"""Si: faces and shape of the crystal: Faces and shape of the crystal with the built-in engine and PBE. Written by DFT Studio.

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
ECUT = 410  # plane-wave cutoff, eV
KPTS = (5, 5, 5)  # momenta along each reciprocal vector
SMEARING = 0.01  # eV; used only when there is no gap
PROGRAM = {
    'cores': int(sys.argv[1]) if len(sys.argv) > 1 else 1,
    'cutoff': ECUT,
    'smearing': SMEARING,
    'accuracy': 1e-07,  # electrostatic energy of the last change of the density, eV
    'pseudos': {
        'Si': 'pseudo/Si_dojo_SR.upf',
    },
    'functional': 'PBE',
}

# ---- structure: cell vectors in Angstrom, positions as fractions of them
atoms = Atoms(['Si'] * 2, pbc=True,
    cell=[[0.0, 2.7155, 2.7155],
         [2.7155, 0.0, 2.7155],
         [2.7155, 2.7155, 0.0]],
    scaled_positions=[[0.0, 0.0, 0.0],
         [0.25, 0.25, 0.25]])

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


def downhill(target, fmax, steps, log, each=None, at=None):
    """Move the atoms, and the cell when target is a FrechetCellFilter, until the largest force is below fmax; True when that worked.
    The search starts from the stiffness of the bonds (bonds.py), which takes a third to a half of the usual steps.
    each: called after every step. at: (done, total, label) for the progress display when there is no such function."""

    def show():
        f = np.linalg.norm(target.get_forces(), axis=1).max()
        progress(*at[:2], f'{at[2]}, relaxation step {mover.nsteps}: largest force {f:.3f} eV/A')

    mover = Downhill(target, logfile=log)
    if each or at:
        mover.attach(each or show)
    return bool(mover.run(fmax=fmax, steps=steps))


# ---- for every face: the crystal cut parallel to it, and a slab made of whole cells of that crystal with empty space on both sides
bulk_1 = Atoms(['Si'] * 6, pbc=True,
    cell=[[3.840296928624, 0.0, 0.0],
         [-1.920148464312, 3.325794698264, 0.0],
         [0.0, 0.0, 9.406767935907]],
    scaled_positions=[[0.333333333333, 0.666666666667, 0.083333333333],
         [0.666666666667, 0.333333333333, 0.166666666667],
         [0.666666666667, 0.333333333333, 0.416666666667],
         [0.0, 0.0, 0.5],
         [0.0, 0.0, 0.75],
         [0.333333333333, 0.666666666667, 0.833333333333]])
slab_1 = Atoms(['Si'] * 12, pbc=True,
    cell=[[3.840296928624, 0.0, 0.0],
         [-1.920148464312, 3.325794698264, 0.0],
         [0.0, 0.0, 28.461843887836]],
    scaled_positions=[[0.666666666667, 0.333333333333, 0.210808548583],
         [0.0, 0.0, 0.238350591575],
         [0.0, 0.0, 0.320976720552],
         [0.333333333333, 0.666666666667, 0.348518763544],
         [0.333333333333, 0.666666666667, 0.43114489252],
         [0.666666666667, 0.333333333333, 0.458686935512],
         [0.666666666667, 0.333333333333, 0.541313064488],
         [0.0, 0.0, 0.56885510748],
         [0.0, 0.0, 0.651481236456],
         [0.333333333333, 0.666666666667, 0.679023279448],
         [0.333333333333, 0.666666666667, 0.761649408425],
         [0.666666666667, 0.333333333333, 0.789191451417]])
bulk_2 = Atoms(['Si'] * 4, pbc=True,
    cell=[[3.840296928624, 0.0, 0.0],
         [0.0, 3.840296928624, 0.0],
         [0.0, 0.0, 5.431]],
    scaled_positions=[[0.5, 0.5, 0.0],
         [0.5, 0.0, 0.25],
         [0.0, 0.0, 0.5],
         [0.0, 0.5, 0.75]])
slab_2 = Atoms(['Si'] * 8, pbc=True,
    cell=[[3.840296928624, 0.0, 0.0],
         [0.0, 3.840296928624, 0.0],
         [0.0, 0.0, 21.50425]],
    scaled_positions=[[0.5, 0.0, 0.27901461339],
         [0.0, 0.0, 0.342153295279],
         [0.0, 0.5, 0.405291977167],
         [0.5, 0.5, 0.468430659056],
         [0.5, 0.0, 0.531569340944],
         [0.0, 0.0, 0.594708022833],
         [0.0, 0.5, 0.657846704721],
         [0.5, 0.5, 0.72098538661]])
bulk_3 = Atoms(['Si'] * 4, pbc=True,
    cell=[[3.840296928624, 0.0, 0.0],
         [0.0, 5.431, 0.0],
         [0.0, 0.0, 3.840296928624]],
    scaled_positions=[[0.0, 0.5, 0.0],
         [0.5, 0.25, 0.0],
         [0.0, 0.75, 0.5],
         [0.5, 0.0, 0.5]])
slab_3 = Atoms(['Si'] * 12, pbc=True,
    cell=[[3.840296928624, 0.0, 0.0],
         [0.0, 5.431, 0.0],
         [0.0, 0.0, 21.60074232156]],
    scaled_positions=[[0.0, 0.75, 0.277768231789],
         [0.5, 0.0, 0.277768231789],
         [0.0, 0.5, 0.366660939074],
         [0.5, 0.25, 0.366660939074],
         [0.0, 0.75, 0.455553646358],
         [0.5, 0.0, 0.455553646358],
         [0.0, 0.5, 0.544446353642],
         [0.5, 0.25, 0.544446353642],
         [0.0, 0.75, 0.633339060926],
         [0.5, 0.0, 0.633339060926],
         [0.0, 0.5, 0.722231768211],
         [0.5, 0.25, 0.722231768211]])
bulk_4 = Atoms(['Si'] * 20, pbc=True,
    cell=[[5.431, 0.0, 0.0],
         [-2.7155, 6.072042592901, 0.0],
         [0.0, 0.0, 12.144085185801]],
    scaled_positions=[[0.5, 0.0, 0.0],
         [0.6, 0.7, 0.05],
         [0.2, 0.4, 0.1],
         [0.3, 0.1, 0.15],
         [0.9, 0.8, 0.2],
         [0.0, 0.5, 0.25],
         [0.6, 0.2, 0.3],
         [0.7, 0.9, 0.35],
         [0.3, 0.6, 0.4],
         [0.4, 0.3, 0.45],
         [0.0, 0.0, 0.5],
         [0.1, 0.7, 0.55],
         [0.7, 0.4, 0.6],
         [0.8, 0.1, 0.65],
         [0.4, 0.8, 0.7],
         [0.5, 0.5, 0.75],
         [0.1, 0.2, 0.8],
         [0.2, 0.9, 0.85],
         [0.8, 0.6, 0.9],
         [0.9, 0.3, 0.95]])
slab_4 = Atoms(['Si'] * 20, pbc=True,
    cell=[[5.431, 0.0, 0.0],
         [-2.7155, 6.072042592901, 0.0],
         [0.0, 0.0, 23.536880926511]],
    scaled_positions=[[0.6, 0.7, 0.254919078647],
         [0.2, 0.4, 0.280717070368],
         [0.3, 0.1, 0.306515062089],
         [0.9, 0.8, 0.332313053811],
         [0.0, 0.5, 0.358111045532],
         [0.6, 0.2, 0.383909037254],
         [0.7, 0.9, 0.409707028975],
         [0.3, 0.6, 0.435505020696],
         [0.4, 0.3, 0.461303012418],
         [0.0, 0.0, 0.487101004139],
         [0.1, 0.7, 0.512898995861],
         [0.7, 0.4, 0.538696987582],
         [0.8, 0.1, 0.564494979304],
         [0.4, 0.8, 0.590292971025],
         [0.5, 0.5, 0.616090962746],
         [0.1, 0.2, 0.641888954468],
         [0.2, 0.9, 0.667686946189],
         [0.8, 0.6, 0.693484937911],
         [0.9, 0.3, 0.719282929632],
         [0.5, 0.0, 0.745080921353]])
FACES = [                                                      # name, bulk, slab, their k-points, what else is known
    ('(111)', bulk_1, slab_1, (5, 5, 2), (5, 5, 1),
     {'hkl': [1, 1, 1], 'family': [[1, 1, 1], [1, 1, -1], [1, -1, 1], [1, -1, -1], [-1, 1, 1], [-1, 1, -1], [-1, -1, 1], [-1, -1, -1]], 'area': 12.77203916497714, 'cells': 2, 'thickness': 16.4618438878365, 'even': True, 'polar': False, 'ends': ['Si', 'Si']}),
    ('(100)', bulk_2, slab_2, (5, 5, 3), (5, 5, 1),
     {'hkl': [1, 0, 0], 'family': [[1, 0, 0], [0, 1, 0], [0, 0, 1], [0, 0, -1], [0, -1, 0], [-1, 0, 0]], 'area': 14.747880499999996, 'cells': 2, 'thickness': 9.50425, 'even': True, 'polar': False, 'ends': ['Si', 'Si']}),
    ('(110)', bulk_3, slab_3, (5, 3, 5), (5, 3, 1),
     {'hkl': [1, 1, 0], 'family': [[1, 1, 0], [1, 0, 1], [1, 0, -1], [1, -1, 0], [0, 1, 1], [0, 1, -1], [0, -1, 1], [0, -1, -1], [-1, 1, 0], [-1, 0, 1], [-1, 0, -1], [-1, -1, 0]], 'area': 20.856652619357703, 'cells': 3, 'thickness': 9.60074232156035, 'even': True, 'polar': False, 'ends': ['Si', 'Si']}),
    ('(210)', bulk_4, slab_4, (4, 3, 2), (4, 3, 1),
     {'hkl': [2, 1, 0], 'family': [[2, 1, 0], [2, 0, 1], [2, 0, -1], [2, -1, 0], [1, 2, 0], [1, 0, 2], [1, 0, -2], [1, -2, 0], [0, 2, 1], [0, 2, -1], [0, 1, 2], [0, 1, -2], [0, -1, 2], [0, -1, -2], [0, -2, 1], [0, -2, -1], [-1, 2, 0], [-1, 0, 2], [-1, 0, -2], [-1, -2, 0], [-2, 1, 0], [-2, 0, 1], [-2, 0, -1], [-2, -1, 0]], 'area': 32.97726332204357, 'cells': 1, 'thickness': 11.536880926511289, 'even': True, 'polar': False, 'ends': ['Si', 'Si']}),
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
        downhill(slab, 0.05, 60, f'relax_{i + 1}.log', at=(2 * i + 1, 2 * len(FACES), label))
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
