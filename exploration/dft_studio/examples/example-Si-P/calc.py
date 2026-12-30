"""P in Si (test cell): defect or dopant with GPAW and PBE. Written by DFT Studio.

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
KPTS = (4, 4, 4)              # k-points along each reciprocal vector
SMEARING = 0.02               # Fermi-Dirac width, eV
CONVERGENCE = {'density': 1e-06, 'forces': 0.001}
EXTRA = {}

def DISPERSION(calc):
    return calc                                              # no van der Waals correction in this job

# ---- structure: cell vectors in Angstrom, positions as fractions of them
atoms = Atoms(['P'] + ['Si'] * 7, pbc=True,
    cell=[[5.43100000, 0.00000000, 0.00000000],
         [0.00000000, 5.43100000, 0.00000000],
         [0.00000000, 0.00000000, 5.43100000]],
    scaled_positions=[[0.25000000, 0.25000000, 0.25000000],
         [0.50000000, 0.00000000, 0.50000000],
         [0.25000000, 0.75000000, 0.75000000],
         [0.50000000, 0.50000000, 0.00000000],
         [0.75000000, 0.25000000, 0.75000000],
         [0.00000000, 0.00000000, 0.00000000],
         [0.75000000, 0.75000000, 0.25000000],
         [0.00000000, 0.50000000, 0.50000000]])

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


CHARGES = [0, 1]                             # charge states of the defect, units of +e
SITE = np.array([0.25, 0.25, 0.25])      # where the defect is (fractions of the cell)


def site_potentials(calc, at, width=0.45):
    """Electrostatic energy of an electron near each atom: Gaussian average of the potential (eV). Used to line up two calculations.
    (GPAW's own get_atomic_electrostatic_potentials samples a much smaller sphere and is noisier at ordinary cutoffs.)"""
    v = calc.get_electrostatic_potential()
    f = np.stack(np.meshgrid(*[np.arange(n) / n for n in v.shape], indexing='ij'), axis=-1)
    out = []
    for r in at.get_scaled_positions():
        d = f - r
        w = np.exp(-(((d - np.round(d)) @ at.cell[:]) ** 2).sum(axis=-1) / (2 * width ** 2))
        out.append((w * v).sum() / w.sum())
    return np.array(out)


# ---- the perfect crystal in the same supercell
progress(0, 5, 'Perfect crystal')
host = Atoms(['Si'] * 8, pbc=True,
    cell=[[5.43100000, 0.00000000, 0.00000000],
         [0.00000000, 5.43100000, 0.00000000],
         [0.00000000, 0.00000000, 5.43100000]],
    scaled_positions=[[0.25000000, 0.25000000, 0.25000000],
         [0.50000000, 0.00000000, 0.50000000],
         [0.25000000, 0.75000000, 0.75000000],
         [0.50000000, 0.50000000, 0.00000000],
         [0.75000000, 0.25000000, 0.75000000],
         [0.00000000, 0.00000000, 0.00000000],
         [0.75000000, 0.75000000, 0.25000000],
         [0.00000000, 0.50000000, 0.50000000]])
calc = attach(host, txt='host.txt')
e0 = host.get_potential_energy()
e, k = eigenvalues(calc)
nel = calc.get_number_of_electrons()
g = edges(e, k, nel, calc.get_fermi_level(), 3 - calc.get_number_of_spins())
v0 = site_potentials(calc, host)
save(host=dict(g, energy=float(e0)))

# ---- the defect in each charge state
# host atom that sits at the same place as each atom of the defect cell, and its distance from the defect
from ase.geometry import find_mic
start = atoms.get_positions()
d = np.array([np.linalg.norm(find_mic(host.positions - r, atoms.cell)[0], axis=1) for r in start])
twin = d.argmin(axis=1)
same = (d.min(axis=1) < 0.5) & (atoms.numbers == host.numbers[twin])
far = np.linalg.norm(find_mic(start - SITE @ atoms.cell[:], atoms.cell)[0], axis=1)
use = same & (far > 0.8 * far[same].max())                    # the outer shell: where the crystal should look undisturbed
charges = {}
for i, q in enumerate(CHARGES):
    progress(1 + i, 5, f'Defect with charge {q:+d}')
    calc = attach(atoms, charge=q, txt=f'defect_{q:+d}.txt')
    energy = atoms.get_potential_energy()
    v = site_potentials(calc, atoms)
    e, k = eigenvalues(calc)
    ef = float(calc.get_fermi_level())
    mean = e.mean(axis=1)                                     # level positions averaged over k
    near = [[float(x), float(o_)] for s_ in range(e.shape[0]) for x, o_ in zip(mean[s_], np.mean([calc.get_occupation_numbers(kpt=j, spin=s_, raw=True)[:e.shape[2]] for j in range(len(k))], axis=0)) if abs(x - ef) < 4]
    charges[str(q)] = {'energy': float(energy), 'dV': float((v[use] - v0[twin[use]]).mean()), 'dV_spread': float((v[use] - v0[twin[use]]).std()), 'fermi': ef, 'levels': near, 'fmax': float(np.linalg.norm(atoms.get_forces(), axis=1).max()),
                       'moment': float(calc.get_magnetic_moment()), 'positions': atoms.get_scaled_positions().tolist()}
    save(charges=charges, nshell=int(use.sum()))

# ---- elemental crystals: reference for the energy of the atoms that were added or removed
mu = {}
progress(3, 5, 'Reference crystal P')
ref = Atoms(['P'] * 4, pbc=True,
    cell=[[1.65700000, -5.23900000, 0.00000000],
         [1.65700000, 5.23900000, 0.00000000],
         [0.00000000, 0.00000000, 4.37600000]],
    scaled_positions=[[0.89660000, 0.10340000, 0.08060000],
         [0.60340000, 0.39660000, 0.58060000],
         [0.39660000, 0.60340000, 0.41940000],
         [0.10340000, 0.89660000, 0.91940000]])
attach(ref, txt='ref_P.txt', kpts={'size': (10, 10, 8), 'gamma': True}, occupations=FermiDirac(0.02))
mu['P'] = float(ref.get_potential_energy() / len(ref))
save(mu=mu)
progress(4, 5, 'Reference crystal Si')
ref = Atoms(['Si'] * 2, pbc=True,
    cell=[[0.00000000, 2.71550000, 2.71550000],
         [2.71550000, 0.00000000, 2.71550000],
         [2.71550000, 2.71550000, 0.00000000]],
    scaled_positions=[[0.75000000, 0.75000000, 0.75000000],
         [0.50000000, 0.50000000, 0.50000000]])
attach(ref, txt='ref_Si.txt', kpts={'size': (11, 11, 11), 'gamma': True}, occupations=FermiDirac(0.02))
mu['Si'] = float(ref.get_potential_energy() / len(ref))
save(mu=mu)

save(finished=True, wall_s=time.time() - T0)
progress(1, 1, 'Finished')
