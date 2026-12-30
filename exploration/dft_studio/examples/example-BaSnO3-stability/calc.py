"""BaSnO3: stability: Stability with GPAW and PBE. Written by DFT Studio.

Run it anywhere GPAW is installed:   mpirun -n 4 gpaw python calc.py
Text output goes to gpaw.txt (further calculations: gpaw_2.txt, ...), numbers to results.json.
"""

import json
import os
import time

import numpy as np
from ase import Atoms
from gpaw import GPAW, PW, FermiDirac
from gpaw import KohnShamConvergenceError
from gpaw.mpi import world
from downhill import Downhill

# ---- settings
XC = 'PBE'
ECUT = 450                    # plane-wave cutoff, eV
KPTS = (5, 5, 5)              # k-points along each reciprocal vector
SMEARING = 0.01               # Fermi-Dirac width, eV
CONVERGENCE = {'density': 1e-05}
EMPTY = 0.84                     # empty bands for each atom, besides four
EXTRA = {}

def DISPERSION(calc):
    return calc                                              # no van der Waals correction in this job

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


LOGS = []


def calculator(**kw):
    """A GPAW calculator with the settings above; keyword arguments override them. Each writes its own text file."""
    LOGS.append(f'gpaw_{len(LOGS) + 1}.txt' if LOGS else 'gpaw.txt')
    p = dict(mode=PW(ECUT), xc=XC, kpts={'size': KPTS, 'gamma': True}, occupations=FermiDirac(SMEARING), convergence=dict(CONVERGENCE), txt=LOGS[-1])
    p.update(EXTRA)
    p.update(kw)
    return GPAW(**p)


def attach(at, **kw):
    """Give `at` a calculator and return the plain GPAW object."""
    if 'nbands' not in EXTRA:                                # by itself GPAW stops at the orbitals bound in its atoms. In Ca, Sr, Ba and
        kw.setdefault('nbands', -4 - int(EMPTY * len(at)))   # solid noble gases all of those are filled: no metal, and no gap to see
    calc = calculator(**kw)
    at.calc = DISPERSION(calc)
    return calc


def eigenvalues(calc):
    """Band energies e[spin, k, band] (eV) and the k-points (fractions of the reciprocal vectors)."""
    k = calc.get_ibz_k_points()
    e = [[calc.get_eigenvalues(kpt=i, spin=s) for i in range(len(k))] for s in range(calc.get_number_of_spins())]
    n = min(len(x) for r in e for x in r)
    return np.array([[x[:n] for x in r] for r in e]), np.array(k)


def fermi_level(calc):
    """The Fermi level (eV); one for each spin direction when the total moment is fixed."""
    try:
        return calc.get_fermi_level()
    except ValueError:
        return calc.get_fermi_levels()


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


def is_metal(calc):
    """Whether a finished calculation found a metal. Metals need more k-points, and the results page checks that."""
    return edges(*eigenvalues(calc), calc.get_number_of_electrons(), fermi_level(calc), 3 - calc.get_number_of_spins())['metal']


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


# ---- the crystals: name, formula, role, structure, k-points, width of the filling (eV), what else is known
# Metals get a wider filling; the energies are extrapolated to zero width, so that they compare with those of insulators.
# finer: the k-points for a crystal that turns out to be a metal.
crystal_1 = Atoms(['Ba'] + ['Sn'] + ['O'] * 3, pbc=True,
    cell=[[4.116, 0.0, 0.0],
         [0.0, 4.116, 0.0],
         [0.0, 0.0, 4.116]],
    scaled_positions=[[0.0, 0.0, 0.0],
         [0.5, 0.5, 0.5],
         [0.5, 0.5, 0.0],
         [0.0, 0.5, 0.5],
         [0.5, 0.0, 0.5]])
crystal_2 = Atoms(['Ba'], pbc=True,
    cell=[[-2.51, 2.51, 2.51],
         [2.51, -2.51, 2.51],
         [2.51, 2.51, -2.51]],
    scaled_positions=[[0.0, 0.0, 0.0]])
crystal_3 = Atoms(['Sn'] * 2, pbc=True,
    cell=[[0.0, 3.2445, 3.2445],
         [3.2445, 0.0, 3.2445],
         [3.2445, 3.2445, 0.0]],
    scaled_positions=[[0.0, 0.0, 0.0],
         [0.25, 0.25, 0.25]])
crystal_4 = Atoms(['O'] * 2, pbc=True,
    cell=[[10.0, 0.0, 0.0],
         [0.0, 10.3, 0.0],
         [0.0, 0.0, 11.82]],
    scaled_positions=[[0.5, 0.485436893204, 0.423011844332],
         [0.5, 0.485436893204, 0.526226734349]])
crystal_4.set_initial_magnetic_moments([1, 1])   # starting guess (Bohr magnetons)
crystal_5 = Atoms(['Sn'] * 2 + ['O'] * 4, pbc=True,
    cell=[[4.737, 0.0, 0.0],
         [0.0, 4.737, 0.0],
         [0.0, 0.0, 3.186]],
    scaled_positions=[[0.0, 0.0, 0.0],
         [0.5, 0.5, 0.5],
         [0.3056, 0.3056, 0.0],
         [0.6944, 0.6944, 0.0],
         [0.1944, 0.8056, 0.5],
         [0.8056, 0.1944, 0.5]])
crystal_6 = Atoms(['Ba'] + ['O'], pbc=True,
    cell=[[0.0, 2.7695, 2.7695],
         [2.7695, 0.0, 2.7695],
         [2.7695, 2.7695, 0.0]],
    scaled_positions=[[0.0, 0.0, 0.0],
         [0.5, 0.5, 0.5]])
PHASES = [
    ('This material', 'BaSnO3', 'material', crystal_1, (5, 5, 5), 0.01, {}),
    ('Ba', 'Ba', 'element', crystal_2, (9, 9, 9), 0.1, {}),
    ('Sn', 'Sn', 'element', crystal_3, (8, 8, 8), 0.1, {}),
    ('O2 molecule', 'O', 'element', crystal_4, (1, 1, 1), 0.01, {'gas': True, 'unpaired': 2}),
    ('SnO2 (Rutile)', 'SnO2', 'competitor', crystal_5, (5, 5, 7), 0.01, {'id': 'cur-SnO2-rutile'}),
    ('BaO (Rock salt)', 'BaO', 'competitor', crystal_6, (7, 7, 7), 0.01, {'id': 'cur-BaO-rocksalt'}),
]
LEFT = []

# ---- one self-consistent calculation for each
found = []
for i, (name, formula, role, atoms, kpts, width, facts) in enumerate(PHASES):
    progress(i, len(PHASES), name)
    finer = facts.pop('finer', None)
    x = dict(facts, name=name, formula=formula, role=role, symbols=atoms.get_chemical_symbols(), volume=float(atoms.get_volume()))
    try:
        for kpts, width in [(kpts, width)] + [(finer, 0.1)] * bool(finer):
            filling = FermiDirac(width, fixmagmom=bool(facts.get('unpaired')))   # a molecule keeps its number of unpaired electrons
            calc = attach(atoms, kpts={'size': kpts, 'gamma': True}, occupations=filling, nbands=-4 - len(atoms))
            energy = float(atoms.get_potential_energy())
            x['kpts'] = list(kpts)
            if finer and not edges(*eigenvalues(calc), calc.get_number_of_electrons(), fermi_level(calc), 3 - calc.get_number_of_spins())['metal']:
                break
        if facts.get('gas'):                            # free molecules always find their own bond lengths
            downhill(atoms, 0.05, 40, f'relax_{i + 1}.log', at=(i, len(PHASES), name))
            energy = float(atoms.get_potential_energy())
    except KohnShamConvergenceError:
        x['failed'] = 'The self-consistency loop did not converge.'
    else:
        x.update(energy=energy, fmax=float(np.linalg.norm(atoms.get_forces(), axis=1).max()))
        if calc.get_number_of_spins() == 2:
            x['moment'] = float(calc.get_magnetic_moment())
        if role == 'material':
            e, k = eigenvalues(calc)
            save(energy_eV=energy, nelectrons=float(calc.get_number_of_electrons()), nk_ibz=len(k), forces=atoms.get_forces().tolist(),
                 gap=edges(e, k, calc.get_number_of_electrons(), fermi_level(calc), 3 - calc.get_number_of_spins()))
    if 'failed' in x and role != 'competitor':
        raise ValueError(f'{name} did not reach self-consistency, and nothing can be compared without it: try a larger smearing')
    found.append(x)
    save(stability={'phases': found, 'left': LEFT})

save(finished=True, wall_s=time.time() - T0)
progress(1, 1, 'Finished')
