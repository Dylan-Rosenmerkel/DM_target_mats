"""Si band structure: band structure with GPAW and PBE. Written by DFT Studio.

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
KPTS = (6, 6, 6)              # k-points along each reciprocal vector
SMEARING = 0.01               # Fermi-Dirac width, eV
CONVERGENCE = {'density': 1e-05}
EXTRA = {}

def DISPERSION(calc):
    return calc                                              # no van der Waals correction in this job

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


# ---- ground state
progress(0, 2, 'Self-consistent ground state')
calc = attach(atoms)
energy = atoms.get_potential_energy()
nel = calc.get_number_of_electrons()
nspin = calc.get_number_of_spins()
e, k = eigenvalues(calc)
gap = edges(e, k, nel, calc.get_fermi_level(), 3 - nspin)
save(energy_eV=float(energy), nelectrons=float(nel), gap=gap, nk_ibz=len(k), forces=atoms.get_forces().tolist())

# ---- bands along the standard path between high-symmetry points, with the density kept fixed
progress(1, 2, 'Bands along the path')
path = atoms.cell.bandpath(npoints=120)
x, ticks, labels = path.get_linear_kpoint_axis()
nshow = int(np.ceil(nel / 2)) + 12                       # bands to converge and plot
b = calc.fixed_density(kpts=path.kpts, symmetry='off', nbands=nshow + 6, convergence={'bands': nshow}, txt='bands.txt')
ep = np.array([[b.get_eigenvalues(kpt=i, spin=s)[:nshow] for i in range(len(path.kpts))] for s in range(nspin)])
gp = edges(ep, path.kpts, nel, calc.get_fermi_level(), 3 - nspin)
# the same k-point in both runs must give the same energies; otherwise the fixed density lost part of the potential (known for some meta-GGAs)
g0, g1 = np.where(np.abs(k).sum(1) < 1e-6)[0], np.where(np.abs(path.kpts).sum(1) < 1e-6)[0]
drift = float(np.abs(e[0, g0[0], :nshow - 6] - ep[0, g1[0], :nshow - 6][:e.shape[2]])[:int(nel / 2) + 1].max()) if len(g0) and len(g1) else None
save(bands={'x': x.tolist(), 'ticks': [[float(a), str(l)] for a, l in zip(ticks, labels)], 'e': ep.tolist(), 'kpts': path.kpts.tolist(), 'electrons_per_band': 3 - nspin}, gap_path=gp, path_vs_scf_eV=drift)

# ---- effective masses: energies on a small stencil around each band edge (curvature by finite differences)
if not gp['metal']:
    progress(1, 2, 'Effective masses')
    H = 0.015                                                 # step in k, 1/Angstrom
    X, Y, Z = np.eye(3)
    dirs = [X, Y, Z, X + Y, X + Z, Y + Z]
    offs = np.array([0 * X] + [s_ * d for d in dirs for s_ in (1, -1)]) * H
    frac = offs @ atoms.cell[:].T / (2 * np.pi)
    out = {'h': H, 'order': 'centre, then +/- x, y, z, xy, xz, yz'}
    for edge in ('vbm', 'cbm'):
        m = calc.fixed_density(kpts=np.array(gp['k_' + edge]) + frac, symmetry='off', nbands=nshow + 6, convergence={'bands': nshow}, txt='masses.txt')
        em = np.array([m.get_eigenvalues(kpt=i) for i in range(len(offs))])
        n = int(round(nel / 2))
        out[edge] = em[:, max(0, n - 6):n].tolist() if edge == 'vbm' else em[:, n:n + 4].tolist()
    save(mass_stencil=out)

save(finished=True, wall_s=time.time() - T0)
progress(1, 1, 'Finished')
