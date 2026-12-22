"""example-Si-dos again: density of states with GPAW and PBE. Written by DFT Studio.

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
KPTS = (10, 10, 10)              # k-points along each reciprocal vector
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

# ---- density of states, total and by element and orbital
progress(1, 2, 'Projecting the states onto atoms')
WIDTH = 0.1                    # Gaussian broadening, eV
ref = gap['vbm'] if not gap['metal'] else calc.get_fermi_level()
E = np.linspace(e.min() - 1, ref + 10, 1500)
d = calc.dos(shift_fermi_level=False)                       # energies on the same scale as E


def inside(a, l):
    '''Charge with angular momentum l inside the PAW sphere of atom a, for every k-point, band and spin.

    Unlike the plain projections (raw_pdos), which refer to orbitals of the free atom and can add up to more than one electron
    per state, this is a share of the state: what is missing to 1 lies between the spheres.'''
    st, grid = calc.setups[a], calc.setups[a].data.rgd
    phi = [f for f, k_ in zip(st.data.phi_jg, st.l_j) if k_ == l]
    first = np.cumsum([0] + [2 * k_ + 1 for k_ in st.l_j])
    rows = [first[j] + m for j, k_ in enumerate(st.l_j) if k_ == l for m in range(2 * l + 1)]
    ball = grid.r_g < max(st.rcut_j)
    S = np.array([[grid.integrate(f * g * ball) / (4 * np.pi) for g in phi] for f in phi])
    kd, bd = calc.wfs.kd, calc.wfs.bd
    w = np.zeros((kd.nibzkpts, bd.nbands, kd.nspins))
    for q in calc.wfs.kpt_u:
        if a in q.projections:
            P = q.projections[a][:, rows]
            P = P.reshape(len(P), len(phi), 2 * l + 1)
            w[q.k, bd.get_slice(), q.s] = np.einsum('nim,ij,njm->n', P.conj(), S, P).real
    calc.world.sum(w)
    return w


parts = {}
for a, sym in enumerate(atoms.get_chemical_symbols()):
    for l in sorted(set(calc.setups[a].l_j)):
        w = inside(a, l)
        y = sum(d.calculate(E, d.eig_skn[s], w[:, :, s], width=WIDTH) for s in range(nspin)) * (2 / nspin)
        if np.max(np.abs(y)) > 1e-6:
            name = f"{sym} {'spdf'[l]}"
            parts[name] = parts.get(name, 0) + y
total = [d.raw_dos(E, spin=s if nspin == 2 else None, width=WIDTH) for s in range(nspin)]
# saved with the zero at the top of the filled bands (metals: at the Fermi level)
save(dos={'e': (E - ref).tolist(), 'total': [t.tolist() for t in total], 'parts': {k_: v.tolist() for k_, v in parts.items()}, 'how': 'spheres', 'ref': float(ref)})

save(finished=True, wall_s=time.time() - T0)
progress(1, 1, 'Finished')
