"""Si elastic constants: elastic constants with GPAW and PBEsol. Written by DFT Studio.

Run it anywhere GPAW is installed:   mpirun -n 4 gpaw python calc.py
Text output goes to gpaw.txt, numbers to results.json.
"""

import json
import os
import time

import numpy as np
from ase import Atoms
from gpaw import GPAW, PW, FermiDirac
from gpaw.mpi import world

# ---- settings
XC = 'GGA_X_PBE_SOL+GGA_C_PBE_SOL'  # the libxc spelling
ECUT = 450                    # plane-wave cutoff, eV
KPTS = (6, 6, 6)              # k-points along each reciprocal vector
SMEARING = 0.01               # Fermi-Dirac width, eV
CONVERGENCE = {'density': 1e-06, 'forces': 0.001}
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
    cell=[[-0.00000000, 2.72087403, 2.72087403],
         [2.72087403, -0.00000000, 2.72087403],
         [2.72087403, 2.72087403, -0.00000000]],
    scaled_positions=[[0.75000000, 0.75000000, 0.75000000],
         [0.50000000, 0.50000000, 0.50000000]])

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


def calculator(**kw):
    """A GPAW calculator with the settings above; keyword arguments override them."""
    p = dict(mode=PW(ECUT), xc=XC, kpts={'size': KPTS, 'gamma': True}, occupations=FermiDirac(SMEARING), convergence=dict(CONVERGENCE), txt='gpaw.txt')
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


def edges(e, k, nel, ef, per_band):
    """Band edges. per_band: electrons a band can hold (2, or 1 for one spin channel or with spin-orbit).
    Without spin polarisation bands are counted, so overlapping bands give a negative gap. With it, states below the Fermi level are."""
    if e.shape[0] == 1 and abs(nel / per_band - round(nel / per_band)) < 1e-3:
        n = int(round(nel / per_band))
        v, c = e[:, :, :n], e[:, :, n:]
    else:
        count = (e < ef).sum(axis=2)
        if (count != count[:, :1]).any():
            return {'metal': True, 'gap': 0.0, 'fermi': float(ef)}
        v = np.where(e < ef, e, -np.inf)
        c = np.where(e >= ef, e, np.inf)
    iv = np.unravel_index(np.argmax(v), v.shape)
    ic = np.unravel_index(np.argmin(c), c.shape)
    direct = float((c.min(axis=2).min(axis=0) - v.max(axis=2).max(axis=0)).min())
    return {'metal': bool(c[ic] - v[iv] < 1e-3), 'gap': float(c[ic] - v[iv]), 'direct_gap': direct, 'vbm': float(v[iv]), 'cbm': float(c[ic]), 'k_vbm': np.round(k[iv[1]], 5).tolist(),
            'k_cbm': np.round(k[ic[1]], 5).tolist(), 'direct': bool(np.allclose(k[iv[1]], k[ic[1]], atol=1e-4)), 'fermi': float(ef)}


# ---- strain the cell a little in each independent way and read the stress (stiffness = slope of stress against strain)
from ase.optimize import BFGS
DELTA = 0.006                    # strain amplitude
PATTERNS = [0, 3]            # Voigt numbers xx yy zz yz xz xy (cubic crystal: two are enough)
start = atoms.copy()
out = {'patterns': PATTERNS, 'delta': DELTA, 'stress': {}, 'cubic': True}
n = 0
for j in PATTERNS:
    for sign in (1, -1):
        progress(n, 2 * len(PATTERNS), f"Strain {'xx yy zz yz xz xy'.split()[j]} {sign * DELTA:+.3f}")
        e = np.zeros((3, 3))
        a, b = [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)][j]
        e[a, b] += sign * DELTA / 2
        e[b, a] += sign * DELTA / 2                           # xx: DELTA; shear: engineering strain DELTA
        atoms = start.copy()
        atoms.set_cell(start.cell[:] @ (np.eye(3) + e), scale_atoms=True)
        attach(atoms)
        BFGS(atoms, logfile=None).run(fmax=0.003, steps=20)       # let the atoms follow the strain
        out['stress'][f'{j}{"+" if sign > 0 else "-"}'] = (atoms.get_stress() * 160.21766).tolist()   # GPa, Voigt order
        n += 1
        save(elastic_raw=out)

save(finished=True, wall_s=time.time() - T0)
progress(1, 1, 'Finished')
