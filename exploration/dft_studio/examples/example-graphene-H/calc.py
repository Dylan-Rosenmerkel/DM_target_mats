"""C8H: atom or molecule on a surface: Atom or molecule on a surface with the built-in engine and PBE. Written by DFT Studio.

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
from ase.constraints import FixAtoms
from ase.parallel import world
from downhill import Downhill
from planewave.atoms import Engine
from planewave.calculation import NotConverged

# ---- settings
ECUT = 750  # plane-wave cutoff, eV
KPTS = (5, 5, 1)  # momenta along each reciprocal vector
SMEARING = 0.02  # eV; used only when there is no gap
PROGRAM = {
    'cores': int(sys.argv[1]) if len(sys.argv) > 1 else 1,
    'cutoff': ECUT,
    'smearing': SMEARING,
    'accuracy': 1e-07,  # electrostatic energy of the last change of the density, eV
    'pseudos': {
        'C': 'pseudo/C_dojo_SR.upf',
        'H': 'pseudo/H_dojo_SR.upf',
    },
    'functional': 'PBE',
}

# ---- structure: cell vectors in Angstrom, positions as fractions of them
atoms = Atoms(['C'] * 8 + ['H'], pbc=True,
    cell=[[4.922, 0.0, 0.0],
         [-2.461, 4.262577037428, 0.0],
         [0.0, 0.0, 15.1235]],
    scaled_positions=[[0.0, 0.0, 0.330611300294],
         [0.333333333334, 0.166666666667, 0.330611300294],
         [0.0, 0.5, 0.330611300294],
         [0.333333333334, 0.666666666666, 0.330611300294],
         [0.5, 0.0, 0.330611300294],
         [0.833333333334, 0.166666666667, 0.330611300294],
         [0.5, 0.5, 0.330611300294],
         [0.833333333334, 0.666666666666, 0.330611300294],
         [0.500000056455, 0.50000011291, 0.40489965947]])
atoms.set_initial_magnetic_moments([0, 0, 0, 0, 0, 0, 0, 0, 1])   # starting guess (Bohr magnetons)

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


# ---- the free guest, a pair of its atoms, the clean surface, and the places where the guest starts
free = Atoms(['H'], pbc=True,
    cell=[[10.0, 0.0, 0.0],
         [0.0, 10.3, 0.0],
         [0.0, 0.0, 10.6]],
    scaled_positions=[[0.5, 0.485436893204, 0.471698113208]])
free.set_initial_magnetic_moments([1])   # starting guess (Bohr magnetons)
pair = Atoms(['H'] * 2, pbc=True,
    cell=[[10.0, 0.0, 0.0],
         [0.0, 10.3, 0.0],
         [0.0, 0.0, 11.35]],
    scaled_positions=[[0.5, 0.485436893204, 0.440528634361],
         [0.5, 0.485436893204, 0.506607929515]])
clean = Atoms(['C'] * 8, pbc=True,
    cell=[[4.922, 0.0, 0.0],
         [-2.461, 4.262577037428, 0.0],
         [0.0, 0.0, 15.1235]],
    scaled_positions=[[0.0, 0.0, 0.330611300294],
         [0.333333333334, 0.166666666667, 0.330611300294],
         [0.0, 0.5, 0.330611300294],
         [0.333333333334, 0.666666666666, 0.330611300294],
         [0.5, 0.0, 0.330611300294],
         [0.833333333334, 0.166666666667, 0.330611300294],
         [0.5, 0.5, 0.330611300294],
         [0.833333333334, 0.666666666666, 0.330611300294]])
ALONE = [('free', free, 1), ('pair', pair, 0)]                    # with the number of unpaired electrons
MOMENTS = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
clean.pbc = (True, True, False)                               # nothing repeats upwards: a dipole layer in the empty space keeps the two sides apart
HELD = []
GUEST = Atoms(['H'], positions=np.zeros((1, 3)), magmoms=[1.0])
PLACES = [                                                     # name, where the atoms of the guest are (A)
    ('On top of C', [[1.2305, 2.1313, 6.1235]]),
]
STEPS = 4
BOX = dict(kpts={'size': (1, 1, 1), 'gamma': True})             # one k-point is all that an empty box needs
SURFACE = dict(layer=0.0)


def settle(at, label, step, **kw):
    """The energy (eV) of these atoms at rest, and the calculator."""
    progress(step, STEPS, label)
    calc = attach(at, **kw)
    energy = float(at.get_potential_energy())
    if len(at) > 1:
        downhill(at, 0.05, 80, f'relax_{step + 1}.log', at=(step, STEPS, label))
        energy = float(at.get_potential_energy())
    return energy, calc


def upwards(at, calc):
    """What it takes to bring an electron out through the upper side: from the Fermi level of a metal, else from the highest filled state."""
    e, k = eigenvalues(calc)
    gap = edges(e, k, calc.get_number_of_electrons(), fermi_level(calc), calc.holds)
    v = calc.get_electrostatic_potential().mean(axis=(0, 1))
    height, high = at.cell[2, 2], at.positions[:, 2].max()
    out = float(v[int((high + 0.8 * (height - high)) / height * len(v))])
    return dict(gap=gap, takes=out - (gap['fermi'] if gap['metal'] else gap['vbm']), fmax=float(np.linalg.norm(at.get_forces(), axis=1).max()),
                symbols=at.get_chemical_symbols(), positions=at.positions.tolist())


# ---- what everything is compared with
found = {'relaxed': True, 'places': []}
for step, (name, at, unpaired) in enumerate(ALONE):
    filling = dict(smearing=0.01, unpaired=bool(unpaired))      # a free guest keeps its number of unpaired electrons
    energy, _ = settle(at, 'The free guest' if name == 'free' else 'Two of its atoms as a gas', step, **filling, **BOX)
    found[name] = {'energy': energy}
clean.set_constraint(FixAtoms(HELD))
energy, calc = settle(clean, 'The clean surface', STEPS - len(PLACES) - 1, **SURFACE)
found['clean'] = dict(upwards(clean, calc), energy=energy)
save(adsorb=found)

# ---- the guest at every place. The surface starts from its own state of rest
for i, (name, places) in enumerate(PLACES):
    at = clean.copy()
    guest = GUEST.copy()
    guest.positions = places
    at.set_constraint()
    at.set_initial_magnetic_moments(MOMENTS)
    at += guest
    at.set_constraint(FixAtoms(HELD))
    x = {}
    found['places'].append(x)
    try:
        energy, calc = settle(at, name, STEPS - len(PLACES) + i, **SURFACE)
        x.update(upwards(at, calc), energy=energy)
        if calc.get_number_of_spins() == 2:
            x['moment'] = float(calc.get_magnetic_moment())
    except NotConverged:
        x['failed'] = 'The self-consistency loop did not converge.'
    save(adsorb=found)
done = [x for x in found['places'] if 'energy' in x]
if not done:
    raise ValueError('the electrons settled at none of the places: try a larger smearing')
best = min(done, key=lambda x: x['energy'])
save(energy_eV=best['energy'], gap=best['gap'], symbols=best['symbols'], positions=best['positions'], cell=clean.cell[:].tolist())

save(finished=True, wall_s=time.time() - T0)
progress(1, 1, 'Finished')
