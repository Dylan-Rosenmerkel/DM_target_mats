"""Silicon: dielectric and loss function: Optical properties with GPAW and TB09 / mBJ. Written by DFT Studio.

Run it anywhere GPAW is installed:   mpirun -n 4 gpaw python calc.py
Text output goes to gpaw.txt (further calculations: gpaw_2.txt, ...), numbers to results.json.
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
KPTS = (8, 8, 8)              # k-points along each reciprocal vector
SMEARING = 0.01               # Fermi-Dirac width, eV
CONVERGENCE = {'density': 1e-05, 'bands': -2}
EMPTY = 0.5                     # empty bands for each atom, besides four
EXTRA = {'mixer': {'backend': 'pulay', 'beta': 0.25, 'nmaxold': 3, 'weight': 1}, 'nbands': -20}

def DISPERSION(calc):
    return calc                                              # no van der Waals correction in this job

# ---- structure: cell vectors in Angstrom, positions as fractions of them
atoms = Atoms(['Si'] * 2, pbc=True,
    cell=[[0.0, 2.720874033324, 2.720874033324],
         [2.720874033324, 0.0, 2.720874033324],
         [2.720874033324, 2.720874033324, 0.0]],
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

def carried(calc, **kw):
    """The finished calculation `calc` of the older code inside GPAW as one of the newer code: the same potential, density and datasets.
    Its states are solved again in that potential. xc is only a label from here on: nothing computes a potential any more."""
    from gpaw.utilities import unpack_density, unpack_hermitian

    old, ham = calc, calc.hamiltonian
    whole = lambda x: np.array([ham.gd.collect(y, broadcast=True) for y in x])

    def matrices(parts, unpack):
        out = []
        for a, setup in enumerate(old.setups):
            x = np.zeros((nspin, setup.ni * (setup.ni + 1) // 2))
            if a in parts:
                x[:] = parts[a]
            parts.partition.comm.sum(x)
            out.append(np.array([unpack(y) for y in x]))
        return out

    V, n = whole(ham.vt_sG), whole(old.density.nt_sG)
    H, D = matrices(ham.dH_asp, unpack_hermitian), matrices(old.density.D_asp, unpack_density)
    name = ham.xc.get_setup_name()                            # the newer code has no functional called GLLBSC, only its datasets
    new = calculator(xc='PBE' if name == 'GLLBSC' else name, gpts=ham.gd.N_c, nbands=old.get_number_of_bands(), txt='carried.txt')
    new.create_new_calculation(atoms)
    dft = new.dft
    assert [s.ni for s in dft.setups] == [s.ni for s in old.setups], 'different datasets'
    for x, y in ((dft.potential.vt_sR, V), (dft.density.nt_sR, n)):
        x.scatter_from(y)
    for x, y in ((dft.potential.dH_asii, H), (dft.density.D_asii, D)):
        for a, z in x.items():
            z[:] = y[a]
    new = new.fixed_density(update_fermi_level=True, txt='carried.txt', **kw)
    if not kw:                                                # the same momenta: the energies must come out the same
        a, b = eigenvalues(old)[0], eigenvalues(new)[0]
        filled = int(np.ceil(nel / 2))
        miss = float(np.abs(a - b)[:, :, :filled].max())
        assert miss < 2e-3, f'the potential did not survive the move: energies differ by {miss:.4f} eV'
    return new


# ---- ground state
progress(0, 2, 'Self-consistent ground state')
calc = attach(atoms)
energy = atoms.get_potential_energy()                          # this functional defines no energy; the number only tracks convergence
nel = calc.get_number_of_electrons()
nspin = calc.get_number_of_spins()
calc = carried(calc)                                          # the same potential in the newer code of GPAW, for what follows
e, k = eigenvalues(calc)
gap = edges(e, k, nel, fermi_level(calc), 3 - nspin)
save(energy_eV=float(energy), nelectrons=float(nel), gap=gap, nk_ibz=len(k))

# ---- response to an electric field: random-phase approximation with local fields
from gpaw.response.df import DielectricFunction
progress(1, 2, 'Dielectric function')
SCISSOR = 0                      # eV added to every empty band (to correct the gap)
ETA = 0.1                          # broadening, eV
calc.write('gs.gpw', 'all')                                   # the response code reads the ground state from a file, one copy per process
df = DielectricFunction('gs.gpw', frequencies={'type': 'nonlinear', 'domega0': ETA / 2, 'omega2': 15.0, 'omegamax': 60}, eta=ETA, ecut=100,
                        eshift=SCISSOR, rate=ETA, txt='response.txt')     # rate: the free electrons of a metal fade like everything else
w = np.asarray(df.get_frequencies())
out = {'w': w.tolist(), 'eta': ETA, 'scissor': SCISSOR, 'directions': {}}
for axis in ['x']:
    nolf, eps = [np.asarray(v) for v in df.get_dielectric_function(q_c=[0, 0, 0], direction=axis)]
    out['directions'][axis] = {'eps1': eps.real.tolist(), 'eps2': eps.imag.tolist(), 'elf': (-1 / eps).imag.tolist(), 'eps0_nolf': float(nolf[0].real)}
save(optics=out)

save(finished=True, wall_s=time.time() - T0)
progress(1, 1, 'Finished')
