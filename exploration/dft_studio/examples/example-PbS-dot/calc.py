"""PbS Pb16S16: Quantum dot or film of dots with GPAW and PBE. Written by DFT Studio.

Run it anywhere GPAW is installed:   mpirun -n 4 gpaw python calc.py
Text output goes to gpaw.txt (further calculations: gpaw_2.txt, ...), numbers to results.json.
"""

import inspect
import functools
import itertools
import json
import os
import time

import numpy as np
from ase import Atoms
from ase.data import covalent_radii
from gpaw import GPAW, PW, FermiDirac
from gpaw.mpi import world
from gpaw.spinorbit import soc_eigenstates
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation
from scipy.special import spherical_jn
from ase.units import Bohr
try:
    from gpaw.sphere.gaunt import gaunt
    from gpaw.sphere.spherical_harmonics import Y
except ImportError:
    from gpaw.gaunt import gaunt
    from gpaw.spherical_harmonics import Y
from downhill import Downhill

# ---- settings
XC = 'PBE'
ECUT = 400                    # plane-wave cutoff, eV
KPTS = (1, 1, 1)              # k-points along each reciprocal vector
SMEARING = 0.01               # Fermi-Dirac width, eV
CONVERGENCE = {'density': 1e-05}
EMPTY = 1                     # empty bands for each atom, besides four
EXTRA = {}

def DISPERSION(calc):
    return calc                                              # no van der Waals correction in this job

# ---- structure: cell vectors in Angstrom, positions as fractions of them
atoms = Atoms(['Pb'] + ['S'] + ['Pb'] + ['S'] + ['Pb'] + ['S'] + ['Pb'] + ['S'] + ['Pb'] * 3 + ['S'] * 3 + ['Pb'] * 3 + ['S'] * 3 + ['Pb'] * 3 + ['S'] * 3 + ['Pb'] * 3 + ['S'] * 3, pbc=True,
    cell=[[19.624, 0.0, 0.0],
         [0.0, 19.624, 0.0],
         [0.0, 0.0, 19.624]],
    scaled_positions=[[0.424378312271, 0.424378312271, 0.424378312271],
         [0.575621687729, 0.424378312271, 0.424378312271],
         [0.424378312271, 0.575621687729, 0.575621687729],
         [0.575621687729, 0.575621687729, 0.575621687729],
         [0.575621687729, 0.424378312271, 0.575621687729],
         [0.424378312271, 0.424378312271, 0.575621687729],
         [0.575621687729, 0.575621687729, 0.424378312271],
         [0.424378312271, 0.575621687729, 0.424378312271],
         [0.424378312271, 0.424378312271, 0.726865063188],
         [0.424378312271, 0.726865063188, 0.424378312271],
         [0.726865063188, 0.424378312271, 0.424378312271],
         [0.273134936812, 0.424378312271, 0.424378312271],
         [0.575621687729, 0.424378312271, 0.726865063188],
         [0.575621687729, 0.726865063188, 0.424378312271],
         [0.424378312271, 0.273134936812, 0.575621687729],
         [0.424378312271, 0.575621687729, 0.273134936812],
         [0.726865063188, 0.575621687729, 0.575621687729],
         [0.273134936812, 0.575621687729, 0.575621687729],
         [0.575621687729, 0.273134936812, 0.575621687729],
         [0.575621687729, 0.575621687729, 0.273134936812],
         [0.273134936812, 0.424378312271, 0.575621687729],
         [0.575621687729, 0.424378312271, 0.273134936812],
         [0.575621687729, 0.726865063188, 0.575621687729],
         [0.424378312271, 0.424378312271, 0.273134936812],
         [0.424378312271, 0.726865063188, 0.575621687729],
         [0.726865063188, 0.424378312271, 0.575621687729],
         [0.273134936812, 0.575621687729, 0.424378312271],
         [0.575621687729, 0.273134936812, 0.424378312271],
         [0.575621687729, 0.575621687729, 0.726865063188],
         [0.424378312271, 0.273134936812, 0.424378312271],
         [0.424378312271, 0.575621687729, 0.726865063188],
         [0.726865063188, 0.575621687729, 0.424378312271]])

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

def spin_orbit_states(calc):
    """GPAW's own object with the levels and how they are mixed."""
    kw = {'zora': True} if 'zora' in inspect.signature(soc_eigenstates).parameters else {}
    return soc_eigenstates(calc, **kw)


def spin_orbit(calc):
    """Bands with spin-orbit coupling, added after the self-consistent run (second variation). zora=True keeps the operator finite near heavy
    nuclei: without it GPAW's PbTe gap is wrong by 0.3 eV or more (exploration/physics/soc_zora.py). Older GPAW versions have no such option."""
    return np.asarray(spin_orbit_states(calc).eigenvalues())[None]


def downhill(target, fmax, steps, log, each=None, at=None):
    """Move the atoms, and the cell when target is a FrechetCellFilter, until the largest force is below fmax; True when that worked.
    The search starts from the stiffness of the bonds (bonds.py), which takes a third to a half of the usual steps.
    each: called after every step. at: (done, total, label) for the progress display when there is no such function."""

    def show():
        f = np.linalg.norm(target.get_forces(), axis=1).max()
        progress(*at[:2], f'{at[2]}, relaxation step {mover.nsteps}: largest force {f:.3f} eV/A')

    mover = Downhill(target, logfile=log)
    if each or at:
        mover.attach(each or show)
    return bool(mover.run(fmax=fmax, steps=steps))


# ---- the crystal that the dot was cut from, and the atoms of the dot: 0 inside, 1 at its surface, 2 those that close the surface
crystal = Atoms(['Pb'] + ['S'], pbc=True,
    cell=[[0.0, 2.968, 2.968],
         [2.968, 0.0, 2.968],
         [2.968, 2.968, 0.0]],
    scaled_positions=[[0.0, 0.0, 0.0],
         [0.5, 0.5, 0.5]])
CRYSTAL_KPTS = (8, 8, 8)
ZONES = np.array([0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1])
RELAX, LEVELS = 'orbitals', 'waves'
STEPS = 4
SETTLED = 1e-6                                                # limit for states in a fixed potential: energies are good to 0.001 meV


def describe(at, way, **kw):
    """Attach a calculator. way: 'orbitals', atomic orbitals, two for each valence shell and one to polarise it (fast), or 'waves', plane waves (accurate)."""
    if way == 'orbitals':
        kw.update(mode='lcao', basis='dzp', h=0.2)
    return attach(at, **kw)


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


def by_element(calc, at, atoms_there):
    """The mean of site_potentials() over these atoms, for each element."""
    v, names = site_potentials(calc, at), np.array(at.get_chemical_symbols())
    return {str(e): float(np.mean([v[a] for a in atoms_there if names[a] == e])) for e in sorted(set(names[atoms_there]))}
INSIDE = np.flatnonzero(ZONES == min(ZONES))

progress(0, STEPS, 'The crystal')
also = crystal.cell.bandpath(npoints=60).kpts           # the grid may miss the ends of the bands
calc = describe(crystal, LEVELS, kpts={'size': CRYSTAL_KPTS, 'gamma': True})
crystal.get_potential_energy()
count = calc.get_number_of_electrons()
show = int(np.ceil(count / 2 + abs(calc.get_magnetic_moment()) / 2)) + 4
line = calc.fixed_density(kpts=also, symmetry='off', nbands=show + 6, convergence={'bands': show, 'eigenstates': SETTLED}, txt='crystal_bands.txt')
(on_grid, k), spins = eigenvalues(calc), calc.get_number_of_spins()
k = np.concatenate([k, also])
e = [np.concatenate([on_grid[s, :, :show], [line.get_eigenvalues(kpt=i, spin=s)[:show] for i in range(len(also))]]) for s in range(spins)]
reference = {'gap': edges(np.array(e), k, count, fermi_level(calc), 3 - spins),
             'potential': by_element(calc, crystal, np.arange(len(crystal)))}
both = np.concatenate([spin_orbit(calc)[0][:, :2 * show], spin_orbit(line)[0][:, :2 * show]])[None]
reference['gap_soc'] = edges(both, np.concatenate([calc.get_bz_k_points(), also]), count, fermi_level(calc), 1)

# ---- the bands on spheres of momenta around both edges: what an electron or a hole pays for being locked up in a wider dot (dot_levels.py)
edge = reference.get('gap_soc') or reference['gap']
if not edge['metal']:
    share = np.array([0.032142857143, 0.038095238095, 0.032142857143, 0.038095238095, 0.047619047619, 0.038095238095, 0.032142857143, 0.038095238095, 0.032142857143, 0.038095238095, 0.047619047619, 0.038095238095, 0.047619047619, 0.047619047619, 0.038095238095, 0.047619047619, 0.038095238095, 0.032142857143, 0.038095238095, 0.032142857143, 0.038095238095, 0.047619047619, 0.038095238095, 0.032142857143, 0.038095238095, 0.032142857143])
    away = np.array([[-0.57735026919, -0.57735026919, -0.57735026919], [-0.707106781187, -0.707106781187, 0.0], [-0.57735026919, -0.57735026919, 0.57735026919], [-0.707106781187, 0.0, -0.707106781187], [-1.0, 0.0, 0.0], [-0.707106781187, 0.0, 0.707106781187], [-0.57735026919, 0.57735026919, -0.57735026919], [-0.707106781187, 0.707106781187, 0.0], [-0.57735026919, 0.57735026919, 0.57735026919], [0.0, -0.707106781187, -0.707106781187], [0.0, -1.0, 0.0], [0.0, -0.707106781187, 0.707106781187], [0.0, 0.0, -1.0], [0.0, 0.0, 1.0], [0.0, 0.707106781187, -0.707106781187], [0.0, 1.0, 0.0], [0.0, 0.707106781187, 0.707106781187], [0.57735026919, -0.57735026919, -0.57735026919], [0.707106781187, -0.707106781187, 0.0], [0.57735026919, -0.57735026919, 0.57735026919], [0.707106781187, 0.0, -0.707106781187], [1.0, 0.0, 0.0], [0.707106781187, 0.0, 0.707106781187], [0.57735026919, 0.57735026919, -0.57735026919], [0.707106781187, 0.707106781187, 0.0], [0.57735026919, 0.57735026919, 0.57735026919]]) @ np.linalg.inv(2 * np.pi * crystal.cell.reciprocal())
    radius = 0.537443 * np.array([0.1, 0.2, 0.35, 0.5, 0.65, 0.8, 1.0])                       # 1/Angstrom
    turns = np.array([[[-1, -1, -1], [0, 0, 1], [0, 1, 0]], [[-1, -1, -1], [0, 0, 1], [1, 0, 0]], [[-1, -1, -1], [0, 1, 0], [0, 0, 1]], [[-1, -1, -1], [0, 1, 0], [1, 0, 0]], [[-1, -1, -1], [1, 0, 0], [0, 0, 1]], [[-1, -1, -1], [1, 0, 0], [0, 1, 0]], [[-1, 0, 0], [0, -1, 0], [0, 0, -1]], [[-1, 0, 0], [0, -1, 0], [1, 1, 1]], [[-1, 0, 0], [0, 0, -1], [0, -1, 0]], [[-1, 0, 0], [0, 0, -1], [1, 1, 1]], [[-1, 0, 0], [1, 1, 1], [0, -1, 0]], [[-1, 0, 0], [1, 1, 1], [0, 0, -1]], [[0, -1, 0], [-1, 0, 0], [0, 0, -1]], [[0, -1, 0], [-1, 0, 0], [1, 1, 1]], [[0, -1, 0], [0, 0, -1], [-1, 0, 0]], [[0, -1, 0], [0, 0, -1], [1, 1, 1]], [[0, -1, 0], [1, 1, 1], [-1, 0, 0]], [[0, -1, 0], [1, 1, 1], [0, 0, -1]], [[0, 0, -1], [-1, 0, 0], [0, -1, 0]], [[0, 0, -1], [-1, 0, 0], [1, 1, 1]], [[0, 0, -1], [0, -1, 0], [-1, 0, 0]], [[0, 0, -1], [0, -1, 0], [1, 1, 1]], [[0, 0, -1], [1, 1, 1], [-1, 0, 0]], [[0, 0, -1], [1, 1, 1], [0, -1, 0]], [[0, 0, 1], [-1, -1, -1], [0, 1, 0]], [[0, 0, 1], [-1, -1, -1], [1, 0, 0]], [[0, 0, 1], [0, 1, 0], [-1, -1, -1]], [[0, 0, 1], [0, 1, 0], [1, 0, 0]], [[0, 0, 1], [1, 0, 0], [-1, -1, -1]], [[0, 0, 1], [1, 0, 0], [0, 1, 0]], [[0, 1, 0], [-1, -1, -1], [0, 0, 1]], [[0, 1, 0], [-1, -1, -1], [1, 0, 0]], [[0, 1, 0], [0, 0, 1], [-1, -1, -1]], [[0, 1, 0], [0, 0, 1], [1, 0, 0]], [[0, 1, 0], [1, 0, 0], [-1, -1, -1]], [[0, 1, 0], [1, 0, 0], [0, 0, 1]], [[1, 0, 0], [-1, -1, -1], [0, 0, 1]], [[1, 0, 0], [-1, -1, -1], [0, 1, 0]], [[1, 0, 0], [0, 0, 1], [-1, -1, -1]], [[1, 0, 0], [0, 0, 1], [0, 1, 0]], [[1, 0, 0], [0, 1, 0], [-1, -1, -1]], [[1, 0, 0], [0, 1, 0], [0, 0, 1]], [[1, 1, 1], [-1, 0, 0], [0, -1, 0]], [[1, 1, 1], [-1, 0, 0], [0, 0, -1]], [[1, 1, 1], [0, -1, 0], [-1, 0, 0]], [[1, 1, 1], [0, -1, 0], [0, 0, -1]], [[1, 1, 1], [0, 0, -1], [-1, 0, 0]], [[1, 1, 1], [0, 0, -1], [0, -1, 0]]])
    points, parts = [], []
    for centre in np.array([edge['k_vbm'], edge['k_cbm']]):
        moved = centre @ turns - centre
        own = turns[np.abs(moved - np.rint(moved)).max(axis=1) < 1e-4]
        # directions that a symmetry of the crystal turns into each other cost the same: one of them is computed for all
        same = (np.abs((away @ own)[:, :, None] - away).max(axis=3) < 1e-6).any(axis=0)
        first, which = np.unique(same.argmax(axis=1), return_inverse=True)
        parts.append(np.bincount(which, share))
        points += [centre] + [centre + q * d for q in radius for d in away[first]]
    ball = calc.fixed_density(kpts=points, symmetry='off', nbands=show + 6, convergence={'bands': show, 'eigenstates': SETTLED}, txt='crystal_spheres.txt')
    if 'gap_soc' in reference:
        states, holds = spin_orbit(ball)[0], 1
    else:
        states, holds = np.sort(np.concatenate(eigenvalues(ball)[0], axis=1), axis=1), 3 - spins
    n = round(count / holds)
    below, above = np.split(states, [1 + len(radius) * len(parts[0])])
    top, bottom = below[0, n - 1], above[0, n]
    holes, electrons = int((below[0, :n] > top - 0.005).sum()), int((above[0, n:] < bottom + 0.005).sum())
    # bands that meet at the edge share the cost: the mean of all of them, over all directions
    down = top - below[1:, n - holes:n].mean(axis=1).reshape(len(radius), -1) @ parts[0]
    up = above[1:, n:n + electrons].mean(axis=1).reshape(len(radius), -1) @ parts[1] - bottom
    reference['spheres'] = {'momentum': radius.tolist(), 'filled': down.tolist(), 'empty': up.tolist()}
save(dots={'crystal': reference})

progress(1, STEPS, 'Relaxing the dot')
describe(atoms, RELAX)
save(relaxed=downhill(atoms, 0.02, 60, 'relax.log', at=(1, STEPS, 'Dot')))

progress(2, STEPS, 'The levels of the dot')
calc = describe(atoms, LEVELS, nbands=-48, convergence=dict(CONVERGENCE, bands=-16, eigenstates=SETTLED))
energy = float(atoms.get_potential_energy())
nel, nspin = calc.get_number_of_electrons(), calc.get_number_of_spins()
e, k = eigenvalues(calc)
gap = edges(e, k, nel, fermi_level(calc), 3 - nspin)
save(energy_eV=energy, gap=gap, nelectrons=float(nel), nk_ibz=len(k), forces=atoms.get_forces().tolist(), symbols=atoms.get_chemical_symbols(),
     positions=atoms.get_positions().tolist())
if nspin == 2:
    save(magnetic_moments=[float(m) for m in calc.get_magnetic_moments()], total_moment=float(calc.get_magnetic_moment()))


def zero(k):
    """The number of zero momentum in this list, or of the momentum nearest to it."""
    return int(np.argmin(np.linalg.norm(np.asarray(k), axis=1)))


def owners(at, shape, size=600000):
    """The atom to which each point of the grid belongs: the nearest one, measured from the covalent radius."""
    reach, near = covalent_radii[at.numbers], []
    copies = [np.array(n) @ at.cell[:] for n in itertools.product((-1, 0, 1), repeat=3)]
    tree = cKDTree(np.concatenate([at.positions + c for c in copies]))
    for part in np.array_split(np.arange(np.prod(shape)), np.prod(shape) // size + 1):
        points = np.stack(np.unravel_index(part, shape), axis=1) / shape @ at.cell[:]
        d, a = tree.query(points, k=min(6, len(tree.data)))
        a %= len(at)
        near.append(a[np.arange(len(a)), np.argmin(d - reach[a], axis=1)])
    return np.concatenate(near)


def shares(calc, at, spin, kpt, bands):
    """How much of these states lies inside the dot, at its surface and on the atoms that close it."""
    zone, out = None, []
    rest = np.zeros((len(bands), 3))                          # what the smooth waves miss inside the spheres of the atoms
    wfs = calc.wfs
    for q in wfs.kpt_u:                                       # each process has some of the k-points and atoms
        if (q.s, q.k) == (spin, kpt):
            for a, P in q.projections.items():
                rest[:, ZONES[a]] += np.einsum('ni,ij,nj->n', P.conj(), wfs.setups[a].dO_ii, P).real[bands]
    world.sum(rest)
    for n, more in zip(bands, rest):
        rho = np.abs(calc.get_pseudo_wave_function(band=n, kpt=kpt, spin=spin, periodic=True)) ** 2
        if zone is None:
            zone = ZONES[owners(at, rho.shape)]
        w = np.bincount(zone, rho.ravel(), 3) * at.get_volume() / rho.size + more
        out.append(np.round(w / w.sum(), 4).tolist())
    return out


# ---- the states next to the gap, at zero momentum: energy, and the part of the dot they live in
filled = [int((e[s, zero(k)] < np.atleast_1d(fermi_level(calc))[min(s, np.size(fermi_level(calc)) - 1)]).sum()) for s in range(nspin)]
states = []
for s in range(nspin):
    first, last = max(0, filled[s] - 40), min(e.shape[2] - 16, filled[s] + 12)
    states.append({'first': first, 'filled': filled[s], 'e': e[s, zero(k), first:last].tolist(), 'zones': shares(calc, atoms, s, zero(k), list(range(first, last)))})
found = {'crystal': reference, 'levels': states, 'potential': by_element(calc, atoms, INSIDE)}
save(dots=found)

# ---- the same levels with spin-orbit coupling
mixed, every = spin_orbit_states(calc), calc.get_bz_k_points()  # at each momentum of the grid
split = np.asarray(mixed.eigenvalues())[None]
save(gap_soc=edges(split, every, nel, fermi_level(calc), 1))
n = round(nel)
low, high = max(0, n - 2 * 40), n + 2 * 12             # each of them holds one electron, not two
found['levels_soc'] = {'first': low, 'filled': n, 'e': split[0, zero(every), low:high].tolist()}
save(dots=found)


def missing(setup, q):
    """What the smooth waves miss in <a| exp(i q r) |b> around the nucleus of this kind of atom: [momentum, a, b]. q: vectors in 1/Bohr."""
    grid, l = setup.rgd, list(setup.l_j)
    begin, angles = np.cumsum([0] + [2 * x + 1 for x in l]), gaunt(max(l))
    length = np.linalg.norm(q, axis=1)
    size, which = np.unique(np.round(length, 10), return_inverse=True)
    unit = q / np.maximum(length, 1e-12)[:, None]
    waves = [spherical_jn(n, size[:, None] * grid.r_g) for n in range(2 * max(l) + 1)]
    out = np.zeros((len(q), begin[-1], begin[-1]), complex)
    for a, b in itertools.product(range(len(l)), repeat=2):
        extra = setup.data.phi_jg[a] * setup.data.phi_jg[b] - setup.data.phit_jg[a] * setup.data.phit_jg[b]
        for n in range(abs(l[a] - l[b]), l[a] + l[b] + 1, 2):
            radial = 1j ** n * grid.integrate(waves[n] * extra)[which]
            for m in range(n ** 2, (n + 1) ** 2):
                angle = angles[l[a] ** 2:(l[a] + 1) ** 2, l[b] ** 2:(l[b] + 1) ** 2, m]
                if angle.any():
                    out[:, begin[a]:begin[a + 1], begin[b]:begin[b + 1]] += (radial * Y(m, *unit.T))[:, None, None] * angle
    return out


def thinned(wave, shape):
    """A wave on fewer points: the same Fourier components, without those that are too fast for the thinner grid."""
    f = np.fft.fftn(wave)
    for axis, n in enumerate(shape):
        f = np.take(f, np.fft.fftfreq(n, 1 / n).astype(int), axis=axis)
    out = np.fft.ifftn(f) * (np.prod(shape) / wave.size)
    return out.real if np.isrealobj(wave) else out


class Steps:
    """<i| exp(i q r) - 1 |f> between states i and f at one momentum of the grid, with the full waves around the nuclei. The 1 adds nothing between two
    different states; taking it off removes what is left of their overlap on this grid. low, high: ranges of i and f. q: vectors up to `far`, in 1/Angstrom."""

    def __init__(self, calc, at, spin, kpt, low, high, far):
        cell, wfs, begin = at.cell[:], calc.wfs, min(low[0], high[0])
        bands = np.arange(begin, max(low[-1], high[-1]) + 1)
        self.low, self.high = (slice(x[0] - begin, x[-1] + 1 - begin) for x in (low, high))
        self.cell, shape, waves = cell, None, []
        for n in bands:
            wave = calc.get_pseudo_wave_function(band=int(n), kpt=kpt, spin=spin, periodic=True)
            if shape is None:
                # waves up to 7/Angstrom (0.3 % of the strength in O2, less elsewhere), and room for q, so that no product of two folds back onto it
                shape = [min(m, 2 * int(np.ceil((7 + far / 2) * np.linalg.norm(c) / (2 * np.pi))) + 2) for m, c in zip(wave.shape, cell)]
            thin = thinned(wave, shape).ravel()
            waves.append(thin.astype(np.float32 if np.isrealobj(thin) else np.complex64))
        self.waves, self.piece = np.array(waves), abs(np.linalg.det(cell)) / np.prod(shape)
        self.inner = [np.zeros((len(bands), s.ni), complex) for s in wfs.setups]
        for u in wfs.kpt_u:                                   # each process has some of the k-points and atoms
            if (u.s, u.k) == (spin, kpt):
                for a, P in u.projections.items():
                    self.inner[a][:] = P[bands]
        for P in self.inner:
            world.sum(P)
        x = at.get_scaled_positions(wrap=False)
        middle = x.mean(axis=0)                               # distances are counted from the middle of the dot, which may touch a face of the cell
        self.points = [(np.arange(n) / n - m + 0.5) % 1 - 0.5 for n, m in zip(shape, middle)]
        self.places = ((x - middle + 0.5) % 1 - 0.5) @ cell
        self.kinds = {}
        for a, s in enumerate(wfs.setups):
            self.kinds.setdefault(id(s), (s, []))[1].append(a)

    def matrix(self, q, fix):
        """<i| exp(i q r) |f>. fix: the parts around the nuclei, one matrix for each kind of atom with the numbers of these atoms."""
        x, y, z = (np.exp(1j * (q @ c) * p).astype(np.complex64) for c, p in zip(self.cell, self.points))
        turn = (x[:, None, None] * y[:, None] * z).ravel()
        out = (self.waves[self.low].conj() * turn) @ self.waves[self.high].T * self.piece
        for Q, atoms in fix:
            for a in atoms:
                out = out + np.exp(1j * q @ self.places[a]) * self.inner[a][self.low].conj() @ Q @ self.inner[a][self.high].T
        return out

    def __call__(self, q):
        """[i, f] for each of these momenta that belongs to this process, as (number, matrix)."""
        q = np.concatenate([np.zeros((1, 3)), q])
        fix = [(missing(s, q * Bohr), atoms) for s, atoms in self.kinds.values()]
        still = self.matrix(q[0], [(Q[0], atoms) for Q, atoms in fix])
        for j in range(world.rank, len(q) - 1, world.size):
            yield j, self.matrix(q[j + 1], [(Q[j + 1], atoms) for Q, atoms in fix]) - still


class Mixtures:
    """The same between levels with spin-orbit coupling. Each of them is a mixture of the levels without it: mix[level, 2 * band + spin]."""

    def __init__(self, calc, at, kpt, mix, low, high, far):
        some = mix[np.r_[low, high]]
        weight = (np.abs(some) ** 2).reshape(len(some), -1, 2).sum(axis=2).max(axis=0)
        bands = np.flatnonzero(weight > 1e-5)                 # with 1e-3 the strengths in a PbS dot are 0.8 % off
        bands = np.arange(bands[0], bands[-1] + 1)
        some = some.reshape(len(some), -1, 2)[:, bands].reshape(len(some), -1)
        size, turn = np.linalg.eigh(some @ some.conj().T)     # without the bands left out they are no longer quite orthogonal
        some = (turn / np.sqrt(size) @ turn.conj().T @ some).reshape(len(some), -1, 2)
        self.low, self.high = some[:len(low)].conj(), some[len(low):]
        self.spins = [Steps(calc, at, s, kpt, bands, bands, far) for s in range(calc.get_number_of_spins())]

    def __call__(self, q):
        for both in zip(*[steps(q) for steps in self.spins]):
            up, down = both[0][1], both[-1][1]
            yield both[0][0], self.low[:, :, 0] @ up @ self.high[:, :, 0].T + self.low[:, :, 1] @ down @ self.high[:, :, 1].T

# ---- between which levels: those with spin-orbit coupling. windows holds the ones kept for the page, ladders all of them
here, unsure, holds = zero(k), 2 * 16, 1
windows, ladders, tops = [found['levels_soc']], [split[0, zero(every)]], [n]
ways = [functools.partial(Mixtures, calc, atoms, here, mixed.eigenvectors()[zero(every)])]

# ---- which steps from a filled to an empty level light can drive: dipoles between the two (electron charge x Angstrom)
progress(3, STEPS, 'Light')
small, dipoles = 0.003, []                                    # 1/Angstrom: exp(i q r) = 1 + i q r
for x, way in zip(windows, ways):
    low, high = np.arange(x['first'], x['filled']), np.arange(x['filled'], x['first'] + len(x['e']))
    step, jump = way(low, high, small), np.zeros((3, len(low), len(high)), complex)
    for j, m in step(small * np.concatenate([np.eye(3), -np.eye(3)])):
        jump[j % 3] += (1 if j < 3 else -1) * m / (2j * small)
    world.sum(jump)
    dipoles.append({'square': np.round((np.abs(jump) ** 2).sum(axis=0), 6).tolist()})
found['dipoles' if windows is states else 'dipoles_soc'] = dipoles
save(dots=found)

# ---- the same steps at finite momentum: what a dark-matter particle or a fast electron can drive (dot_response.py)
progress(3, STEPS, 'Steps at finite momentum')
lengths, step_eV = np.array([0.05, 0.0578, 0.06682, 0.07725, 0.0893, 0.10324, 0.11935, 0.13797, 0.1595, 0.18439, 0.21317, 0.24643, 0.28488, 0.32934, 0.38073, 0.44014, 0.50882, 0.58822, 0.68001, 0.78613, 0.9088, 1.05061, 1.21455, 1.40408, 1.62318, 1.87647, 2.16928, 2.50779, 2.89912, 3.35151, 3.8745, 4.4791, 5.17804, 5.98605, 6.92014, 8.0]), 0.02                     # 1/Angstrom, eV
rays, share = np.array([[-0.57735026919, -0.57735026919, -0.57735026919], [-0.707106781187, -0.707106781187, 0.0], [-0.57735026919, -0.57735026919, 0.57735026919], [-0.707106781187, 0.0, -0.707106781187], [-1.0, 0.0, 0.0], [-0.707106781187, 0.0, 0.707106781187], [-0.57735026919, 0.57735026919, -0.57735026919], [-0.707106781187, 0.707106781187, 0.0], [-0.57735026919, 0.57735026919, 0.57735026919], [0.0, -0.707106781187, -0.707106781187], [0.0, -1.0, 0.0], [0.0, -0.707106781187, 0.707106781187], [0.0, 0.0, -1.0]]), np.array([0.064285714286, 0.07619047619, 0.064285714286, 0.07619047619, 0.095238095238, 0.07619047619, 0.064285714286, 0.07619047619, 0.064285714286, 0.07619047619, 0.095238095238, 0.07619047619, 0.095238095238])                # half a sphere: q and -q do the same
turned = Rotation.random(len(lengths), random_state=1).as_matrix()  # other directions for every length, so that their errors do not add up
vectors = np.concatenate([length * rays @ t for length, t in zip(lengths, turned)])
# steps to levels that were not computed begin at this energy
complete = min(float(levels[-unsure] - levels[top - 1]) for levels, top in zip(ladders, tops))
slices = int(np.ceil(complete / step_eV)) + 1
strength = np.zeros((len(lengths), slices + 1))
for levels, top, way in zip(ladders, tops, ways):
    low = np.flatnonzero(levels[:top] > levels[top] - complete)
    high = np.arange(top, len(levels) - unsure)
    energy_if = levels[high] - levels[low][:, None]
    wanted = energy_if < complete
    place = energy_if[wanted] / step_eV
    left = place.astype(int)                                     # each step is shared between the two nearest slices, so that its mean energy stays
    for j, m in way(low, high, lengths[-1])(vectors):
        weight = holds * share[j % len(rays)] / lengths[j // len(rays)] ** 2 * np.abs(m[wanted]) ** 2
        for where, part in ((left, 1 - place + left), (left + 1, place - left)):
            strength[j // len(rays)] += np.bincount(where, weight * part, slices + 1)
world.sum(strength)
smallest = min(float(levels[t]) for levels, t in zip(ladders, tops)) - max(float(levels[t - 1]) for levels, t in zip(ladders, tops))
first = max(0, int(smallest / step_eV) - 1)
found['momentum'] = {'q': lengths.tolist(), 'first': first, 'step': step_eV, 'complete': complete, 'soc': windows is not states,
                     'square': [[float(f'{v:.4g}') for v in row[first:]] for row in strength]}
save(dots=found)

progress(STEPS, STEPS, 'Done')

save(finished=True, wall_s=time.time() - T0)
progress(1, 1, 'Finished')
