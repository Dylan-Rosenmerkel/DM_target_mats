"""Si: heat conduction: Heat conduction with GPAW and PBEsol. Written by DFT Studio.

Run it anywhere GPAW is installed:   mpirun -n 4 gpaw python calc.py
Text output goes to gpaw.txt (further calculations: gpaw_2.txt, ...), numbers to results.json.
"""

import json
import os
import time

import numpy as np
import phono3py  # noqa: F401 (heat_flow.py needs it: better to miss it now than after hours)
import phonopy
from ase import Atoms
from gpaw import GPAW, PW, FermiDirac
from gpaw.mpi import world
from phonopy.structure.atoms import PhonopyAtoms
from phonopy.structure.cells import get_supercell

# ---- settings
XC = 'GGA_X_PBE_SOL+GGA_C_PBE_SOL'  # the libxc spelling
ECUT = 350                    # plane-wave cutoff, eV
KPTS = (5, 5, 5)              # k-points along each reciprocal vector
SMEARING = 0.01               # Fermi-Dirac width, eV
CONVERGENCE = {'density': 3e-07}
EMPTY = 0.5                     # empty bands for each atom, besides four
EXTRA = {}

def DISPERSION(calc):
    return calc                                              # no van der Waals correction in this job

# GPAW ships PAW datasets made with LDA, PBE, revPBE, RPBE and GLLB-SC. This job uses the PBE datasets with the
# functional above: the core electrons stay frozen as PBE made them, the valence electrons feel the functional itself.
def use_datasets(name):
    import gpaw.xc.libvdwxc
    import gpaw.xc.vdw
    from gpaw.xc.functional import XCFunctional

    todo = [XCFunctional]
    while todo:
        cls = todo.pop()
        todo += cls.__subclasses__()
        if 'get_setup_name' in vars(cls):
            cls.get_setup_name = lambda self: name


use_datasets('PBE')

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


# ---- which atoms move how far
SUPERCELL = [4, 4, 4]                                      # repeats of the cell for the vibrations: one atom at a time is pushed
SHAKEN = [3, 3, 3]                                         # repeats for the crystals with all atoms shaken at once
SNAPSHOTS = 8                                              # how many of those
DISTANCE, KICK = 0.02, 0.03                             # how far one atom is pushed, and every atom of a shaken crystal, Angstrom
ZERO = True                                                  # the k-points of a shaken crystal include zero momentum: without it they would favour some directions


# symmetry holds every atom in place
rested = True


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

progress(TOTAL - 1, TOTAL, 'Collisions of the vibrations')
