"""MnF2: magnetic: magnetic order with GPAW and PBE+U. Written by DFT Studio.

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
from gpaw.spinorbit import soc_eigenstates

# ---- settings
XC = 'PBE'
ECUT = 350                    # plane-wave cutoff, eV
KPTS = (4, 4, 6)              # k-points along each reciprocal vector
SMEARING = 0.02               # Fermi-Dirac width, eV
CONVERGENCE = {'density': 1e-06}
EXTRA = {'setups': {'Mn': ':d,3.9'}}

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


# ---- the arrangements: name, crystal, starting moments (Bohr magnetons), k-points
# Each cell holds the ferromagnet too: only energies from the same cell are compared, so that the errors of cutoff and k-points cancel.
# The moments start large on purpose: the iteration can lower a moment, but it hardly ever creates one.
cell_1 = Atoms(['Mn'] * 2 + ['F'] * 4 + ['Mn'] * 2 + ['F'] * 4, pbc=True,
    cell=[[4.873, 0.0, 0.0],
         [0.0, 4.873, 0.0],
         [0.0, 0.0, 6.62]],
    scaled_positions=[[0.0, 0.0, 0.0],
         [0.5, 0.5, 0.25],
         [0.305, 0.305, 0.0],
         [0.695, 0.695, 0.0],
         [0.195, 0.805, 0.25],
         [0.805, 0.195, 0.25],
         [0.0, 0.0, 0.5],
         [0.5, 0.5, 0.75],
         [0.305, 0.305, 0.5],
         [0.695, 0.695, 0.5],
         [0.195, 0.805, 0.75],
         [0.805, 0.195, 0.75]])
cell_2 = Atoms(['Mn'] * 2 + ['F'] * 4, pbc=True,
    cell=[[4.873, 0.0, 0.0],
         [0.0, 4.873, 0.0],
         [0.0, 0.0, 3.31]],
    scaled_positions=[[0.0, 0.0, 0.0],
         [0.5, 0.5, 0.5],
         [0.305, 0.305, 0.0],
         [0.695, 0.695, 0.0],
         [0.195, 0.805, 0.5],
         [0.805, 0.195, 0.5]])
cell_3 = Atoms(['Mn'] * 2 + ['F'] * 4 + ['Mn'] * 2 + ['F'] * 4, pbc=True,
    cell=[[-4.873, 0.0, -3.31],
         [0.0, -4.873, 3.31],
         [-4.873, 0.0, 3.31]],
    scaled_positions=[[0.5, 0.0, 0.5],
         [0.75, 0.5, 0.75],
         [0.195, 0.695, 0.5],
         [0.805, 0.305, 0.5],
         [0.75, 0.195, 0.055],
         [0.75, 0.805, 0.445],
         [0.0, 0.0, 0.0],
         [0.25, 0.5, 0.25],
         [0.695, 0.695, 0.0],
         [0.305, 0.305, 0.0],
         [0.25, 0.195, 0.555],
         [0.25, 0.805, 0.945]])
CASES = [
    ('Ferromagnetic', cell_1, [5, 5, 0, 0, 0, 0, 5, 5, 0, 0, 0, 0], (4, 4, 3)),
    ('Antiferromagnetic [0 0 1] ↑↑↓↓', cell_1, [5, 5, 0, 0, 0, 0, -5, -5, 0, 0, 0, 0], (4, 4, 3)),
    ('Ferromagnetic', cell_2, [5, 5, 0, 0, 0, 0], (4, 4, 6)),
    ('Antiferromagnetic [1 0 0] ↑↓', cell_2, [5, -5, 0, 0, 0, 0], (4, 4, 6)),
    ('Ferromagnetic', cell_3, [5, 5, 0, 0, 0, 0, 5, 5, 0, 0, 0, 0], (5, 4, 5)),
    ('Antiferromagnetic [1 1 1] ↑↑↓↓', cell_3, [5, 5, 0, 0, 0, 0, -5, -5, 0, 0, 0, 0], (5, 4, 5)),
]

# ---- one self-consistent calculation for each
STEPS = len(CASES) + 1
runs, best, reference = [], None, {}
for i, (name, atoms, start, kpts) in enumerate(CASES):
    progress(i, STEPS, name)
    atoms = atoms.copy()
    atoms.set_initial_magnetic_moments(start)
    run = {'name': name, 'kpts': list(kpts), 'start': [float(m) for m in start], 'cell': atoms.cell[:].tolist(),
           'atoms': [[a.symbol, *a.scaled_position.tolist()] for a in atoms]}
    calc = attach(atoms, kpts={'size': kpts, 'gamma': True})
    try:
        run['energy'] = float(atoms.get_potential_energy())
    except KohnShamConvergenceError:                         # an arrangement can be so unfavourable that no solution is found
        run['failed'] = 'The self-consistency loop did not converge.'
    else:
        e, k = eigenvalues(calc)
        run.update(moments=[float(m) for m in calc.get_magnetic_moments()], total=float(calc.get_magnetic_moment()), nk_ibz=len(k),
                   gap=edges(e, k, calc.get_number_of_electrons(), calc.get_fermi_level(), 1))
        if min(start) >= 0:
            reference[str(run['cell'])] = run['energy']
        above = (run['energy'] - reference.get(str(run['cell']), run['energy'])) / len(atoms)
        if best is None or above < best[0] - 1e-7:
            best = (above, i, calc)
    runs.append(run)
    save(magnetic={'runs': runs})
if best is None:
    raise ValueError('none of the arrangements reached self-consistency: try another functional or a larger smearing')
ground = runs[best[1]]
save(energy_eV=ground['energy'], gap=ground['gap'], magnetic_moments=ground['moments'], total_moment=ground['total'])

# ---- which axis do the moments prefer? Band energy with spin-orbit coupling for each direction, at the density of the lowest arrangement
DIRECTIONS = [                                                # for each arrangement those that its symmetry does not make equal
    [('[0 0 1]', (0.000000, 0.000000, 1.000000)), ('[1 0 0]', (1.000000, 0.000000, 0.000000)), ('[1 1 0]', (0.707107, 0.707107, 0.000000))],
    [('[0 0 1]', (0.000000, 0.000000, 1.000000)), ('[1 0 0]', (1.000000, 0.000000, 0.000000)), ('[1 1 0]', (0.707107, 0.707107, 0.000000))],
    [('[0 0 1]', (0.000000, 0.000000, 1.000000)), ('[1 0 0]', (1.000000, 0.000000, 0.000000)), ('[1 1 0]', (0.707107, 0.707107, 0.000000))],
    [('[0 0 1]', (0.000000, 0.000000, 1.000000)), ('[1 0 0]', (1.000000, 0.000000, 0.000000)), ('[1 1 0]', (0.707107, 0.707107, 0.000000))],
    [('[0 0 1]', (0.000000, 0.000000, 1.000000)), ('[1 0 0]', (1.000000, 0.000000, 0.000000)), ('[1 1 0]', (0.707107, 0.707107, 0.000000))],
    [('[0 0 1]', (0.000000, 0.000000, 1.000000)), ('[1 0 0]', (1.000000, 0.000000, 0.000000)), ('[1 1 0]', (0.707107, 0.707107, 0.000000))],
]
calc = best[2]
axis = []
for name, (x, y, z) in DIRECTIONS[best[1]]:
    progress(len(CASES), STEPS, f'Moments along {name}')
    states = soc_eigenstates(calc, theta=float(np.degrees(np.arccos(np.clip(z, -1, 1)))), phi=float(np.degrees(np.arctan2(y, x))), zora=True)
    axis.append([name, [x, y, z], float(states.calculate_band_energy())])
    save(magnetic={'runs': runs, 'axis': axis})

save(finished=True, wall_s=time.time() - T0)
progress(1, 1, 'Finished')
