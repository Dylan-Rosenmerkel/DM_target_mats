"""Si ground state and gap (tb09): ground state and gap with GPAW and TB09 / mBJ. Written by DFT Studio.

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
XC = 'TB09'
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
progress(0, 1, 'Self-consistent ground state')
calc = attach(atoms)
energy = atoms.get_potential_energy()                          # this functional defines no energy; the number only tracks convergence
nel = calc.get_number_of_electrons()
nspin = calc.get_number_of_spins()
e, k = eigenvalues(calc)
gap = edges(e, k, nel, calc.get_fermi_level(), 3 - nspin)
save(energy_eV=float(energy), nelectrons=float(nel), gap=gap, nk_ibz=len(k))

def grid(a, name, info=''):
    """Store a periodic 3D array for the viewer: Fourier-resampled to at most 48 points per edge, 32-bit floats in base64."""
    import base64
    n = [min(m, max(12, int(round(48 * L / max(atoms.cell.lengths()))) // 2 * 2)) for m, L in zip(a.shape, atoms.cell.lengths())]
    f = np.fft.fftn(a) / a.size
    for ax, (m, q) in enumerate(zip(a.shape, n)):
        if q < m:
            f = np.take(f, np.r_[0:(q + 1) // 2, m - q // 2:m], axis=ax)
    b = np.fft.ifftn(f).real * f.size
    GRIDS[name] = {'shape': list(b.shape), 'min': float(b.min()), 'max': float(b.max()), 'data': base64.b64encode(b.astype('<f4').tobytes()).decode(), 'info': info}
    if world.rank == 0:
        with open('grids.json', 'w') as h:
            json.dump(GRIDS, h)


# ---- densities for the 3D viewer
GRIDS = {}
grid(calc.get_pseudo_density(), 'density', 'Valence electron density (smooth part), electrons per cubic Angstrom')
if nspin == 2:
    grid(calc.get_pseudo_density(spin=0) - calc.get_pseudo_density(spin=1), 'spin', 'Spin density, up minus down')
if not gap['metal'] and nspin == 1:
    n = int(round(nel / 2))
    for name, band in (('vbm', n - 1), ('cbm', n)):
        ik = int(np.argmax(e[0, :, n - 1]) if name == 'vbm' else np.argmin(e[0, :, n]))
        grid(np.abs(calc.get_pseudo_wave_function(band=band, kpt=ik)) ** 2, name, ('Highest filled' if name == 'vbm' else 'Lowest empty') + ' state, probability density at k = ' + str(k[ik].round(3).tolist()))

save(finished=True, wall_s=time.time() - T0)
progress(1, 1, 'Finished')
