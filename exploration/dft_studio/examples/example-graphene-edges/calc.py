"""C: Edges and surfaces with GPAW and PBE. Written by DFT Studio.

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
XC = 'PBE'
ECUT = 500                    # plane-wave cutoff, eV
KPTS = (18, 18, 1)              # k-points along each reciprocal vector
SMEARING = 0.1               # Fermi-Dirac width, eV
CONVERGENCE = {'density': 1e-06}
EMPTY = 0.5                     # empty bands for each atom, besides four
EXTRA = {}

def DISPERSION(calc):
    return calc                                              # no van der Waals correction in this job

# ---- structure: cell vectors in Angstrom, positions as fractions of them
atoms = Atoms(['C'] * 2, pbc=True,
    cell=[[2.461, 0.0, 0.0],
         [-1.2305, 2.131288518714, 0.0],
         [0.0, 0.0, 15.0]],
    scaled_positions=[[0.166666666666, -0.166666666666, 0.0],
         [-0.166666666666, 0.166666666666, 0.0]])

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


# ---- ground state
progress(0, 3, 'Self-consistent ground state')
calc = attach(atoms)
energy = atoms.get_potential_energy()
nel = calc.get_number_of_electrons()
nspin = calc.get_number_of_spins()
e, k = eigenvalues(calc)
gap = edges(e, k, nel, fermi_level(calc), 3 - nspin)
save(energy_eV=float(energy), nelectrons=float(nel), gap=gap, nk_ibz=len(k), forces=atoms.get_forces().tolist())

# ---- Wannier functions: what goes in
NUM_WANN, NUM_BANDS = 8, 32
FIRST, NOCC = 0, 4                      # lowest bands left out, filled bands
GRID = (12, 12, 1)                       # k-points for the Bloch states (no symmetry used)
FROZ_MAX = None                      # eV above the valence band top; None: chosen from the bands
ORBITALS = False
KEEP = True                      # leave the orbitals on their atoms instead of making them as small as possible

def windows(E, nocc, num_wann, num_bands, first, froz_max=None):
    """Energy windows from the band energies E[k, band] (eV). Bands below `first` are left out; `nocc` counts filled bands from the bottom.

    Returns a dictionary: the frozen window ends just below the lowest energy of the first band that does not fit, and at most 3 eV above the
    lowest empty state. Inside it the Wannier bands equal the DFT bands."""
    e = E[:, first:]
    n = nocc - first
    vbm, cbm = float(e[:, n - 1].max()), float(e[:, n].min())
    out = {'vbm': vbm, 'cbm': cbm, 'isolated': num_bands == num_wann, 'min_energy': float(e.min())}
    if not out['isolated']:
        out['froz_max'] = float(froz_max) + vbm if froz_max is not None else min(float(e[:, num_wann].min()) - 0.1, max(vbm, cbm) + 3.0)
        out['scdm_mu'], out['scdm_sigma'] = out['froz_max'], 2.0
    return out


def write_win(name, cell, symbols, positions, grid, kpoints, num_wann, num_bands, window, orbitals, spinors=False, projections='', keep=False):
    """The wannier90 input file. keep: the orbitals stay on their atoms and as symmetric as the crystal. Four steps of localisation smooth
    the bands between the k-points as well as many do (GaN: 8 meV off instead of 52); with more, the orbitals of GaAs start to lean to one side. The choice
    of the states can break the symmetry too, as in MoS2. symmetry.py tests both and starts again where needed."""
    t = [f'num_wann  = {num_wann}', f'num_bands = {num_bands}', f'num_iter  = {4 if keep else 1000}', 'conv_window = 5', 'conv_tol  = 1.0e-8', 'num_print_cycles = 50',
         'write_hr  = .true.', 'write_tb  = .true.', 'write_xyz = .true.', 'use_ws_distance = .true.']
    if not window['isolated']:
        t += ['dis_num_iter = 500', f"dis_froz_max = {window['froz_max']:.6f}"]
    if spinors:
        t += ['spinors = .true.']
    if orbitals:
        # an orbital is drawn 4 A to every side of its centre, which can lie anywhere in the middle one of these cells
        box = ' '.join(str(2 * int(np.ceil(4.0 / np.linalg.norm(a))) + 1) for a in cell)
        t += ['wannier_plot = .true.', 'wannier_plot_format = cube', f'wannier_plot_supercell = {box}', 'wannier_plot_radius = 4.0', f'wannier_plot_list = 1-{min(num_wann, 12)}']
    if projections:
        t += ['begin projections', projections, 'end projections']
    t += ['begin unit_cell_cart', 'ang'] + ['  '.join(f'{v:.10f}' for v in a) for a in cell] + ['end unit_cell_cart', 'begin atoms_frac']
    t += [f'{s}  ' + '  '.join(f'{v:.10f}' for v in p) for s, p in zip(symbols, positions)] + ['end atoms_frac', 'mp_grid = {} {} {}'.format(*grid), 'begin kpoints']
    t += ['  '.join(f'{v:.10f}' for v in k) for k in kpoints] + ['end kpoints']
    with open(name, 'w') as f:
        f.write('\n'.join(t) + '\n')

if abs(nel - 2 * NOCC) > 1e-6:
    raise ValueError(f'{nel:g} electrons in this calculation, but the input was made for {2 * NOCC}')

# ---- bands along the standard path, to compare the Wannier interpolation with
progress(1, 3, 'Bands along the path')
path = atoms.cell.bandpath(pbc=(True, True, False), npoints=100)
x, ticks, labels = path.get_linear_kpoint_axis()
SHOW = max(FIRST + NUM_BANDS, NOCC + 4)
b = calc.fixed_density(kpts=path.kpts, symmetry='off', nbands=SHOW + 6, convergence={'bands': SHOW}, txt='bands.txt')
ep = np.array([[b.get_eigenvalues(kpt=i)[:SHOW] for i in range(len(path.kpts))]])
save(gap_path=edges(ep, path.kpts, nel, fermi_level(calc), 2),
     bands={'x': x.tolist(), 'ticks': [[float(a), l] for a, l in zip(ticks, labels)], 'e': ep.tolist(), 'kpts': path.kpts.tolist(), 'electrons_per_band': 2})

# ---- Bloch states on the full k-point grid
progress(2, 3, 'Bloch states on the full grid')
points = [[i / GRID[0], j / GRID[1], k / GRID[2]] for i in range(GRID[0]) for j in range(GRID[1]) for k in range(GRID[2])]
g = calc.fixed_density(kpts=points, symmetry='off', nbands=SHOW + 6, convergence={'bands': SHOW}, txt='grid.txt')
E = np.array([g.get_eigenvalues(kpt=i)[:SHOW] for i in range(len(points))])
window = windows(E, NOCC, NUM_WANN, NUM_BANDS, FIRST, FROZ_MAX)
g.write('grid.gpw', 'all')
save(window=window)
if world.rank == 0:
    write_win('wannier.win', atoms.cell[:], atoms.get_chemical_symbols(), atoms.get_scaled_positions(), GRID, points, NUM_WANN, NUM_BANDS, window, ORBITALS, keep=KEEP)
    with open('wannier.eig', 'w') as f:
        for i in range(len(points)):
            for n in range(NUM_BANDS):
                f.write(f'{n + 1} {i + 1} {E[i, FIRST + n]:.12f}\n')

progress(3, 6, 'Neighbours of every k-point')
