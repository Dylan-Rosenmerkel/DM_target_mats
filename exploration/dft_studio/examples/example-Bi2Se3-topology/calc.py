"""Bi2Se3: topology: topological class with GPAW and PBE. Written by DFT Studio.

Run it anywhere GPAW is installed:   mpirun -n 4 gpaw python calc.py
Text output goes to gpaw.txt, numbers to results.json.
"""

import inspect
import json
import os
import time

import numpy as np
from ase import Atoms
from gpaw import GPAW, PW, FermiDirac
from gpaw.mpi import serial_comm, world
from gpaw.spinorbit import soc_eigenstates

# ---- settings
XC = 'PBE'
ECUT = 350                    # plane-wave cutoff, eV
KPTS = (6, 6, 6)              # k-points along each reciprocal vector
SMEARING = 0.02               # Fermi-Dirac width, eV
CONVERGENCE = {'density': 1e-05, 'bands': -6}
EXTRA = {'nbands': -100}

def DISPERSION(calc):
    return calc                                              # no van der Waals correction in this job

# ---- structure: cell vectors in Angstrom, positions as fractions of them
# The atoms are moved together so that the origin is a centre of inversion.
atoms = Atoms(['Bi'] * 2 + ['Se'] * 3, pbc=True,
    cell=[[2.0715, 1.195981082626, 9.545333333333],
         [-2.0715, 1.195981082626, 9.545333333333],
         [0.0, -2.391962165253, 9.545333333333]],
    scaled_positions=[[0.4, 0.4, 0.4],
         [0.6, 0.6, 0.6],
         [0.0, 0.0, 1.0],
         [0.211, 0.211, 0.211],
         [0.789, 0.789, 0.789]])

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


# ---- ground state
progress(0, 2, 'Self-consistent ground state')
calc = attach(atoms)
energy = atoms.get_potential_energy()
nel = calc.get_number_of_electrons()
nspin = calc.get_number_of_spins()
e, k = eigenvalues(calc)
gap = edges(e, k, nel, fermi_level(calc), 3 - nspin)
save(energy_eV=float(energy), nelectrons=float(nel), gap=gap, nk_ibz=len(k))

# ---- topology settings
LAYER = None                                 # direction with empty space of a single layer; None: a crystal
STEPS = 2
NUSE = int(np.ceil(nel / 2)) + 94                   # bands that take part in the spin-orbit coupling


def spin_orbit(calc, n):
    """Spin-orbit coupling between the lowest n bands, H[k, 2n, 2n] in eV on the full grid (second variation, ZORA form).

    The bands with coupling are the eigenvalues of diag(e, e) + H at every k-point. With H at hand, corrected energies or another
    strength of the coupling need no new calculation. (soc_eigenstates(eigenvalues=...) would do that too, but gives energies that are
    740 times too large in GPAW 26.11.)"""
    kw = {'zora': True} if 'zora' in inspect.signature(soc_eigenstates).parameters else {}
    states = soc_eigenstates(calc, n2=n, **kw)
    E, V = np.asarray(states.eigenvalues()), np.asarray(states.eigenvectors())      # V[k, state, band and spin]
    H = np.einsum('kma,km,kmb->kab', V, E, V.conj(), optimize=True)
    to_ibz = calc.wfs.kd.bz2ibz_k
    for K in range(len(H)):
        H[K] -= np.diag(np.repeat(calc.get_eigenvalues(kpt=to_ibz[K])[:n], 2))
    return H

# ---- with spin-orbit coupling: energies on the whole grid
nocc = int(round(nel))                                        # filled states once spin is counted
if nocc % 2:
    raise ValueError('an odd number of electrons per cell: this is a metal, and the invariants are not defined')
BZ = calc.get_bz_k_points()
H = spin_orbit(calc, NUSE)
eb = np.array([e[0, i, :NUSE] for i in calc.wfs.kd.bz2ibz_k])
E = np.linalg.eigvalsh(H + np.array([np.diag(np.repeat(x, 2)) for x in eb]))
apart = E[:, nocc] - E[:, nocc - 1]
out = {'layer': LAYER, 'direct_gap': float(apart.min()), 'k_direct_gap': BZ[int(np.argmin(apart))].tolist(),
       'gap': float(E[:, nocc].min() - E[:, nocc - 1].max())}
save(gap_scalar=gap, gap=edges(E[None], BZ, nel, calc.get_fermi_level(), 1))

# ---- route 1: parities at the momenta that are their own opposite, k = -k
def inversion(ik):
    """How inversion acts on the bands at k-point ik: P psi_n = sum_m psi_m D[m, n]. The smooth waves transform like the full ones."""
    u = [calc.get_pseudo_wave_function(band=n, kpt=ik, periodic=True) for n in range(NUSE)]
    D = np.empty((NUSE, NUSE), complex)
    if world.rank == 0:
        u = np.array(u)
        r = np.stack(np.meshgrid(*[np.arange(n) / n for n in u.shape[1:]], indexing='ij'), -1)
        back = np.ix_(*[-np.arange(n) % n for n in u.shape[1:]])                            # the grid point at -r
        phase = np.exp(-2j * np.pi * (r @ np.round(2 * k[ik])))
        mirrored = np.array([x[back] * phase for x in u]).reshape(NUSE, -1)
        D[:] = np.linalg.lstsq(u.reshape(NUSE, -1).T, mirrored.T, rcond=None)[0]
    world.broadcast(D, 0)
    return D


def levels(bands, coupling, D):
    """Energies of the states with spin, the parity of each, and how close the parities of the filled ones are to +1 or -1."""
    energy, c = np.linalg.eigh(np.diag(np.repeat(bands, 2)) + coupling)
    P = np.kron(D, np.eye(2))
    q = np.linalg.eigvals(c[:, :nocc].conj().T @ P @ c[:, :nocc])
    parity = np.zeros(len(energy))
    first = 0
    for n in range(1, len(energy) + 1):                       # states of equal energy are mixed: sort them out together
        if n == len(energy) or energy[n] - energy[n - 1] > 2e-3:
            Q = c[:, first:n].conj().T @ P @ c[:, first:n]
            parity[first:n] = np.linalg.eigvalsh((Q + Q.conj().T) / 2)
            first = n
    return energy, np.sign(parity), int(round((nocc - q.real.sum()) / 2)), float(np.abs(q).min())


progress(1, STEPS, 'Parities of the filled states')
own = [K for K, q in enumerate(BZ) if np.allclose(2 * q, np.round(2 * q), atol=1e-6) and (LAYER is None or abs(q[LAYER]) < 1e-6)]
if len(own) != (8 if LAYER is None else 4):
    raise ValueError('the k-point grid must have even numbers, so that it holds every momentum with k = -k')
kd = calc.wfs.kd
points, STRENGTH = {}, [0, 0.25, 0.5, 0.75, 1, 1.25, 1.5]
for ik in sorted({int(kd.bz2ibz_k[K]) for K in own}):
    D, coupling = inversion(ik), H[kd.ibz2bz_k[ik]]
    energy, parity, odd, pure = levels(e[0, ik, :NUSE], coupling, D)
    # the smallest shift that would exchange a filled and an empty pair of opposite parity, and so change the sign of this point
    flip = [energy[j] - energy[i] for i in range(max(0, nocc - 20), nocc, 2) for j in range(nocc, min(len(energy), nocc + 20), 2) if parity[i] != parity[j]]
    sweep = []
    for x in STRENGTH:
        a = levels(e[0, ik, :NUSE], x * coupling, D)
        sweep.append([float(a[0][nocc] - a[0][nocc - 1]), a[2]])
    near = range(max(0, nocc - 8), min(len(energy), nocc + 8), 2)
    points[ik] = {'odd': odd, 'sign': -1 if (odd // 2) % 2 else 1, 'pure': pure, 'gap': float(energy[nocc] - energy[nocc - 1]), 'flip': float(min(flip)) if flip else None,
                  'levels': [[float(energy[i] - energy[nocc - 1]), int(parity[i])] for i in near], 'sweep': sweep}
trim = [dict(points[int(kd.bz2ibz_k[K])], k=np.round(BZ[K] % 1, 6).tolist(), kind=int(kd.bz2ibz_k[K])) for K in own]


def product(signs):
    return int(np.prod(signs) < 0)


out.update(points=trim, strength=STRENGTH, nu=[product([t['sign'] for t in trim])], inversion=True)
if LAYER is None:
    out['nu'] += [product([t['sign'] for t in trim if abs(t['k'][i] - 0.5) < 1e-6]) for i in range(3)]
    out['z4'] = int(round(sum(nocc - 2 * t['odd'] for t in trim) / 4)) % 4
out['nu_strength'] = [product([-1 if (t['sweep'][i][1] // 2) % 2 else 1 for t in trim]) for i in range(len(STRENGTH))]
save(topology=out)

save(finished=True, wall_s=time.time() - T0)
progress(1, 1, 'Finished')
