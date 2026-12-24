"""Al: heat and expansion: Heat and expansion with GPAW and PBEsol. Written by DFT Studio.

Run it anywhere GPAW is installed:   mpirun -n 4 gpaw python calc.py
Text output goes to gpaw.txt (further calculations: gpaw_2.txt, ...), numbers to results.json.
"""

import json
import os
import time

import numpy as np
import phonopy
from ase import Atoms
from gpaw import GPAW, PW, FermiDirac
from gpaw.mpi import world
from phonopy.structure.atoms import PhonopyAtoms
from states import density

# ---- settings
XC = 'GGA_X_PBE_SOL+GGA_C_PBE_SOL'  # the libxc spelling
ECUT = 450                    # plane-wave cutoff, eV
KPTS = (11, 11, 11)              # k-points along each reciprocal vector
SMEARING = 0.1               # Fermi-Dirac width, eV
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
atoms = Atoms(['Al'], pbc=True,
    cell=[[0.0, 2.025, 2.025],
         [2.025, 0.0, 2.025],
         [2.025, 2.025, 0.0]],
    scaled_positions=[[0.0, 0.0, 0.0]])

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


# ---- a size is a factor on the length of every edge that repeats
ALONG = [1, 1, 1]                                             # 1: the crystal repeats along this edge, 0: empty space
SIZES = [1.0, 1.01, 1.02, 1.03, 0.99, 0.98, 0.97]
SHAKEN = [1.0, 0.99, 1.015]                                 # sizes whose vibrations are computed, times the best size of the resting crystal
SUPERCELL = [3, 3, 3]
DISTANCE = 0.02                                           # how far one atom moves, Angstrom
FMAX, STEPS, TOTAL = 0.01, 40, len(SIZES) + len(SHAKEN)

start, settled = atoms.copy(), {}
heat = {'along': ALONG, 'natoms': len(start), 'cell': start.cell[:].tolist(), 'symbols': start.get_chemical_symbols(), 'supercell': SUPERCELL, 'sizes': [], 'energies': [], 'cells': [], 'rested': [], 'states': []}


def scaled(at, factor):
    """The same crystal with its repeating edges longer by this factor."""
    at = at.copy()
    at.set_cell(at.cell[:] * np.where(ALONG, factor, 1)[:, None], scale_atoms=True)
    return at


def settle(x, done, label):
    """The crystal at size x. It starts from the nearest size that is known."""
    near = min(settled, key=lambda y: abs(y - x), default=1.0)
    at = scaled(settled.get(near, start), x / near)
    progress(done, TOTAL, label)
    calc = attach(at)                                         # symmetry holds every atom and the shape in place
    rested = True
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
    energies, states, _ = density(bands, {}, -2.0, 2.0, 0.04)
    return {'e': energies.round(5).tolist(), 'states': (states * (3 - len(e))).round(5).tolist()}


def measure(x):
    at, calc, rested = settle(x, min(len(settled), len(SIZES) - 1), f'Energy at {x:.3f} times the size')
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

save(finished=True, wall_s=time.time() - T0)
progress(1, 1, 'Finished')
