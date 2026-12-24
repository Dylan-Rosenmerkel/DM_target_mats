"""GaN: ground state and gap: Ground state and gap with GPAW and PBE. Written by DFT Studio.

Run it anywhere GPAW is installed:   mpirun -n 4 gpaw python calc.py
Text output goes to gpaw.txt (further calculations: gpaw_2.txt, ...), numbers to results.json.
"""

import json
import os
import time

import numpy as np
from ase import Atoms
from ase.units import Bohr
from gpaw import GPAW, PW, FermiDirac
from gpaw.mpi import world
from gpaw.densities import Densities
from gpaw.elf import elf_from_dft_calculation

# ---- settings
XC = 'PBE'
ECUT = 500                    # plane-wave cutoff, eV
KPTS = (12, 12, 7)              # k-points along each reciprocal vector
SMEARING = 0.01               # Fermi-Dirac width, eV
CONVERGENCE = {'density': 1e-06}
EMPTY = 0.9                     # empty bands for each atom, besides four
EXTRA = {'setups': {'Ga': '13'}, 'symmetry': {'symmorphic': False}}       # symmorphic: False also uses screw axes and glide planes: fewer k-points, and a grid that fits them

def DISPERSION(calc):
    return calc                                              # no van der Waals correction in this job

# ---- PAW datasets: the ones that come with GPAW freeze an outer shell of Ga, which makes lattices up to 1.6 % too large.
# These keep it, made with GPAW's own recipes for the number of electrons given here.
INNER = {'Ga': 13}


def inner_shells(folder='datasets'):
    import argparse
    import contextlib

    from gpaw import setup_paths
    from gpaw.atom import generator2
    from gpaw.mpi import broadcast_exception
    from gpaw.xc import XC as functional

    name, home = functional(XC).get_setup_name(), os.getcwd()
    with broadcast_exception(world):
        if world.rank == 0:
            os.makedirs(folder, exist_ok=True)
            os.chdir(folder)
            try:
                for element, electrons in INNER.items():
                    if os.path.exists(f'{element}.{electrons}.{name}'):
                        continue
                    parser = argparse.ArgumentParser()
                    generator2.CLICommand.add_arguments(parser)
                    words = [element, '-w', '-f', name, '-e', str(electrons), '-t', str(electrons)]
                    if '--scalar-relativistic' in parser.format_help():      # newer versions always are
                        words.append('--scalar-relativistic')
                    with open(f'{element}.txt', 'w') as log, contextlib.redirect_stdout(log):
                        generator2.main(parser.parse_args(words))
            finally:
                os.chdir(home)
    setup_paths.insert(0, os.path.abspath(folder))


inner_shells()

# ---- structure: cell vectors in Angstrom, positions as fractions of them
atoms = Atoms(['Ga'] * 2 + ['N'] * 2, pbc=True,
    cell=[[3.189, 0.0, 0.0],
         [-1.5945, 2.761755012669, 0.0],
         [0.0, 0.0, 5.185]],
    scaled_positions=[[0.333333333333, 0.666666666667, 0.0],
         [0.666666666667, 0.333333333333, 0.5],
         [0.333333333333, 0.666666666667, 0.376],
         [0.666666666667, 0.333333333333, 0.876]])

T0 = time.time()
RESULTS = {'datasets': INNER}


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


def near_gap(e, k, ef, nel, per_band, each=4):
    """The filled and empty bands next to the gap (eV, measured from the highest filled state): what the bands in 3D need. None if there are none."""
    if len(e) == 1:
        filled = [int(round(nel / per_band))] if abs(nel / per_band - round(nel / per_band)) < 1e-3 else [0]
    else:
        n = (e < np.atleast_1d(ef)[:, None, None]).sum(axis=2)
        filled = [int(x) for x in n[:, 0]] if (n == n[:, :1]).all() else [0]
    first, last = max(0, min(filled) - each), min(e.shape[2] - 2, max(filled) + each)       # the highest bands are the least converged
    if min(filled) < 1 or last <= max(filled):
        return None
    top = max(x[:, n - 1].max() for x, n in zip(e, filled))
    return {'grid': KPTS, 'k': np.round(k, 6).tolist(), 'e': np.round(e[:, :, first:last] - top, 5).tolist(), 'first': first, 'filled': filled, 'electrons_per_band': per_band}


# ---- ground state
progress(0, 1, 'Self-consistent ground state')
calc = attach(atoms)
energy = atoms.get_potential_energy()
nel = calc.get_number_of_electrons()
nspin = calc.get_number_of_spins()
e, k = eigenvalues(calc)
gap = edges(e, k, nel, fermi_level(calc), 3 - nspin)
save(energy_eV=float(energy), nelectrons=float(nel), gap=gap, nk_ibz=len(k), forces=atoms.get_forces().tolist())
bands = near_fermi(e, k, fermi_level(calc), nel, 3 - nspin)
save(**({"fermi": bands} if bands else {"zone": near_gap(e, k, fermi_level(calc), nel, 3 - nspin)}))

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


# ---- density.npz, for bonds and charges: what the interface makes its pictures and the charge of every atom from
def free_atom(setup):
    """The valence density of the free atom (Angstrom, 1/Angstrom^3), with the bump near the nucleus that calc.dft adds too."""
    data = setup.data
    r = data.rgd.r_g
    n = sum(f * phi**2 for f, phi in zip(data.f_j, data.phit_jg)) / (4 * np.pi) + data.nct_g / (4 * np.pi) ** 0.5
    bump = data.create_compensation_charge_functions(0)[0]
    missing = sum(data.f_j) - data.rgd.integrate(n)
    return r * Bohr, (n + missing * bump / data.rgd.integrate(bump)) / Bohr**3


def charges():
    grids, found = Densities.from_calculation(calc.dft), {}
    spacing = max(0.1, (atoms.get_volume() / 1.5e6) ** (1 / 3))
    x = grids.pseudo_densities(grid_spacing=spacing).gather()          # the smooth density plus a bump on every nucleus for the electrons it lacks
    if x is not None:
        found['n'] = x.data[: x.dims[0] % 3].sum(axis=0)
    try:
        x = elf_from_dft_calculation(calc.dft).gather()
        found['elf'] = x.data if x is not None else None
    except (AssertionError, NotImplementedError) as problem:           # no kinetic energy density for this kind of calculation
        print('No electron localisation function:', problem)
    if world.rank == 0:
        for setup in calc.dft.setups:
            found['r_' + setup.symbol], found['n_' + setup.symbol] = free_atom(setup)
        np.savez_compressed('density.npz', **{k: np.asarray(v, 'f4') for k, v in found.items()})


charges()

save(finished=True, wall_s=time.time() - T0)
progress(1, 1, 'Finished')
