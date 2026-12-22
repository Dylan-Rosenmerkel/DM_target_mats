"""Si(111):H surface: surface: band edges against vacuum with GPAW and PBE. Written by DFT Studio.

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
XC = 'PBE'
ECUT = 350                    # plane-wave cutoff, eV
KPTS = (8, 8, 1)              # k-points along each reciprocal vector
SMEARING = 0.02               # Fermi-Dirac width, eV
CONVERGENCE = {'density': 1e-05}
EXTRA = {}

def DISPERSION(calc):
    return calc                                              # no van der Waals correction in this job

# ---- structure: cell vectors in Angstrom, positions as fractions of them
atoms = Atoms(['Si'] * 12 + ['H'] * 2, pbc=True,
    cell=[[3.84029693, -0.00000000, 0.00000000],
         [-1.92014846, 3.32579470, 0.00000000],
         [0.00000000, 0.00000000, 29.30184389]],
    scaled_positions=[[0.00000000, 0.00000000, 0.21909884],
         [0.66666667, 0.33333333, 0.24585133],
         [0.66666667, 0.33333333, 0.32610881],
         [0.33333333, 0.66666667, 0.35286130],
         [0.33333333, 0.66666667, 0.43311877],
         [0.00000000, 0.00000000, 0.45987126],
         [0.00000000, 0.00000000, 0.54012874],
         [0.66666667, 0.33333333, 0.56688123],
         [0.66666667, 0.33333333, 0.64713870],
         [0.33333333, 0.66666667, 0.67389119],
         [0.33333333, 0.66666667, 0.75414867],
         [0.00000000, 0.00000000, 0.78090116],
         [0.00000000, 0.00000000, 0.17063773],
         [0.00000000, 0.00000000, 0.82936227]])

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


def potential(at, calc):
    """Electrostatic energy of an electron averaged over the xy plane: heights z (Angstrom) and V(z) (eV)."""
    v = calc.get_electrostatic_potential().mean(axis=(0, 1))
    return np.arange(len(v)) * at.cell[2, 2] / len(v), v


def bulk_reference(at, txt):
    """Valence and conduction band edges of a bulk cell measured from its own average potential."""
    calc = attach(at, txt=txt)
    at.get_potential_energy()
    e, k = eigenvalues(calc)
    g = edges(e, k, calc.get_number_of_electrons(), calc.get_fermi_level(), 3 - calc.get_number_of_spins())
    v = float(calc.get_electrostatic_potential().mean())
    return dict(g, v_mean=v, vbm_rel=g.get('vbm', g['fermi']) - v, cbm_rel=g.get('cbm', g['fermi']) - v)


# ---- bulk crystal cut the same way: where its band edges are relative to its average potential
progress(0, 2, 'Bulk reference')
bulk = Atoms(['Si'] * 6, pbc=True,
    cell=[[3.84029693, -0.00000000, 0.00000000],
         [-1.92014846, 3.32579470, 0.00000000],
         [0.00000000, 0.00000000, 9.40676794]],
    scaled_positions=[[0.00000000, 0.00000000, 0.00000000],
         [0.00000000, -0.00000000, 0.25000000],
         [0.66666667, 0.33333333, 0.33333333],
         [0.66666667, 0.33333333, 0.58333333],
         [0.33333333, 0.66666667, 0.66666667],
         [0.33333333, 0.66666667, 0.91666667]])
ref = bulk_reference(bulk, 'bulk.txt')
save(bulk=ref)

# ---- the slab with empty space on both sides
progress(1, 2, 'Slab')
calc = attach(atoms)
energy = atoms.get_potential_energy()
e, k = eigenvalues(calc)
g = edges(e, k, calc.get_number_of_electrons(), calc.get_fermi_level(), 3 - calc.get_number_of_spins())
z, v = potential(atoms, calc)
save(energy_eV=float(energy), gap=g, profile={'z': z.tolist(), 'v': v.tolist(), 'atoms_z': atoms.positions[:, 2].tolist(), 'period': 9.406767935906572}, symbols=atoms.get_chemical_symbols(), positions=atoms.get_positions().tolist())

save(finished=True, wall_s=time.time() - T0)
progress(1, 1, 'Finished')
