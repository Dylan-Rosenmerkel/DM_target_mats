"""Silicon: density of states: Density of states with GPAW and PBE. Written by DFT Studio.

Run it anywhere GPAW is installed:   mpirun -n 4 gpaw python calc.py
Text output goes to gpaw.txt (further calculations: gpaw_2.txt, ...), numbers to results.json.
"""

import json
import math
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
EMPTY = 0.5                     # empty bands for each atom, besides four
EXTRA = {'symmetry': {'symmorphic': False}}       # symmorphic: False also uses screw axes and glide planes: fewer k-points, and a grid that fits them

def DISPERSION(calc):
    return calc                                              # no van der Waals correction in this job

# ---- structure: cell vectors in Angstrom, positions as fractions of them
atoms = Atoms(['Si'] * 2, pbc=True,
    cell=[[0.0, 2.72087403, 2.72087403],
         [2.72087403, 0.0, 2.72087403],
         [2.72087403, 2.72087403, 0.0]],
    scaled_positions=[[0.75, 0.75, 0.75],
         [0.5, 0.5, 0.5]])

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

def near_fermi(e, k, ef, nel, per_band, near=0.4):
    """The bands around the Fermi level (eV, measured from it): what a picture of the Fermi surface needs. None if no band crosses it."""
    e = e - np.atleast_1d(ef)[:, None, None]
    low, high = e.min(axis=1), e.max(axis=1)
    if not ((low < 0) & (high > 0)).any():
        return None
    n = np.flatnonzero(((low < near) & (high > -near)).any(axis=0))
    return {'grid': KPTS, 'k': np.round(k, 6).tolist(), 'e': np.round(e[:, :, n[0]:n[-1] + 1], 5).tolist(), 'first': int(n[0]), 'electrons_per_band': per_band, 'electrons': float(nel)}


# ---- ground state
progress(0, 3, 'Self-consistent ground state')
calc = attach(atoms)
energy = atoms.get_potential_energy()
nel = calc.get_number_of_electrons()
nspin = calc.get_number_of_spins()
e, k = eigenvalues(calc)
gap = edges(e, k, nel, fermi_level(calc), 3 - nspin)
save(energy_eV=float(energy), nelectrons=float(nel), gap=gap, nk_ibz=len(k), forces=atoms.get_forces().tolist())
if gap['metal']:
    save(fermi=near_fermi(e, k, fermi_level(calc), nel, 3 - nspin))

# ---- the empty states in the same potential. The electron cycle above only looked after the filled ones
progress(1, 3, 'Empty states')
KPTS = (10, 10, 10)
most = nel + (abs(calc.get_magnetic_moment()) if nspin == 2 else 0)      # electrons if both spin directions held as many as the fuller one
nshow = int(np.ceil(most / 2)) + 10                                 # bands that reach the end of the curve
calc = calc.fixed_density(kpts={'size': KPTS, 'gamma': True}, nbands=nshow + 6, convergence={'bands': nshow}, update_fermi_level=True, txt='states.txt')
e, k = eigenvalues(calc)
gap = edges(e, k, nel, fermi_level(calc), 3 - nspin)
save(gap=gap, nk_ibz=len(k))

# ---- density of states, total and by element and orbital
progress(2, 3, 'Projecting the states onto atoms')
WIDTH = 0.05                    # Gaussian broadening, eV
ref = gap['vbm'] if not gap['metal'] else np.max(fermi_level(calc))
if not hasattr(calc, 'comm'):                               # TB09 and GLLB-SC run in the older code inside GPAW, which lacks this name
    calc.comm = calc.world
kd = calc.wfs.kd
e_skn = calc.dos(shift_fermi_level=False).eig_skn[:, :, :nshow]
# from the lowest band to where the first of the bands computed ends: above that, some states would be missing
E = np.linspace(e.min() - 1, min(ref + 10, e_skn[:, :, -1].min()), 1500)
FINE = [math.ceil(60 / n) if n > 1 else 1 for n in kd.N_c]  # the bands are drawn on a mesh that much finer than the k-points


def finer(y):
    '''One band on the finer mesh: smooth curves through the k-points (cubic, from four neighbours along each direction).'''
    y = y[kd.bz2ibz_k].reshape(kd.N_c)
    for axis, m in enumerate(FINE):
        if m > 1:
            t = (np.arange(m) + 0.5) / m
            c = np.array([-t + 2 * t**2 - t**3, 2 - 5 * t**2 + 3 * t**3, t + 4 * t**2 - 3 * t**3, t**3 - t**2]) / 2
            y = np.stack([np.roll(y, -j, axis) for j in (-1, 0, 1, 2)], axis=-1) @ c
            shape = list(y.shape[:3])
            shape[axis] *= m
            y = np.moveaxis(y, -1, axis + 1).reshape(shape)
    return y.ravel()


def density(s, weights):
    '''States per eV of spin s at the energies E, once for every entry of weights[name][k-point, band]; the name None counts each state once.'''
    step, points = E[1] - E[0], np.prod(np.multiply(kd.N_c, FINE))
    rim = math.ceil(6 * WIDTH / step)                       # bins beyond both ends, whose states reach into the curve
    bins = len(E) + 2 * rim
    out = {name: np.zeros(bins) for name in weights}
    for n in range(e_skn.shape[2]):
        x = (finer(e_skn[s][:, n]) - E[0]) / step + rim
        i = np.floor(x).astype(int)
        ok = (i >= 0) & (i < bins - 1)
        i, x = i[ok], (x - i)[ok]
        for name, w in weights.items():
            v = 1 if name is None else np.clip(finer(w[:, n]), 0, None)[ok]
            out[name] += np.bincount(i, v * (1 - x), bins) + np.bincount(i + 1, v * x, bins)
    bell = np.exp(-0.5 * (np.arange(-rim, rim + 1) * step / WIDTH) ** 2)
    bell /= bell.sum() * step * points
    return {name: np.convolve(y, bell, 'valid') for name, y in out.items()}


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


share = {}
for a, sym in enumerate(atoms.get_chemical_symbols()):
    for l in sorted(set(calc.setups[a].l_j)):
        name = f"{sym} {'spdf'[l]}"
        share[name] = share.get(name, 0) + inside(a, l)
found = [density(s, {None: None, **{name: w[:, :, s] for name, w in share.items()}}) for s in range(nspin)]
total = [2 / nspin * f[None] for f in found]
parts = {name: 2 / nspin * sum(f[name] for f in found) for name in share}
parts = {name: y for name, y in parts.items() if y.max() > 1e-6}
# saved with the zero at the top of the filled bands (metals: at the Fermi level)
save(dos={'e': (E - ref).tolist(), 'total': [t.tolist() for t in total], 'parts': {k_: v.tolist() for k_, v in parts.items()}, 'how': 'spheres', 'ref': float(ref)})

save(finished=True, wall_s=time.time() - T0)
progress(1, 1, 'Finished')
