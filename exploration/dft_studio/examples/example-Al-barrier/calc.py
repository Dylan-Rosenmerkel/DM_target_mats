"""Al: Al vacancy moves: Barrier of a hop with GPAW and PBE. Written by DFT Studio.

Run it anywhere GPAW is installed:   mpirun -n 4 gpaw python calc.py
Text output goes to gpaw.txt (further calculations: gpaw_2.txt, ...), numbers to results.json.
"""

import json
import os
import time

import numpy as np
from ase import Atoms
from ase.build import minimize_rotation_and_translation
from ase.calculators.singlepoint import SinglePointCalculator
from ase.mep import NEB
from ase.mep.neb import NEBOptimizer
from gpaw import GPAW, PW, FermiDirac
from gpaw.mpi import world
from gpaw.new.symmetry import create_symmetries_object

# ---- settings
XC = 'PBE'
ECUT = 350                    # plane-wave cutoff, eV
KPTS = (3, 3, 3)              # k-points along each reciprocal vector
SMEARING = 0.1               # Fermi-Dirac width, eV
CONVERGENCE = {'density': 1e-06, 'forces': 0.001}
EMPTY = 0.5                     # empty bands for each atom, besides four
EXTRA = {}

def DISPERSION(calc):
    return calc                                              # no van der Waals correction in this job

# ---- structure: cell vectors in Angstrom, positions as fractions of them
atoms = Atoms(['Al'] * 31, pbc=True,
    cell=[[8.1, 0.0, 0.0],
         [0.0, 8.1, 0.0],
         [0.0, 0.0, 8.1]],
    scaled_positions=[[0.0, 0.25, 0.25],
         [0.25, 0.0, 0.25],
         [0.25, 0.25, 0.0],
         [0.0, 0.0, 0.5],
         [0.0, 0.25, 0.75],
         [0.25, 0.0, 0.75],
         [0.25, 0.25, 0.5],
         [0.0, 0.5, 0.0],
         [0.0, 0.75, 0.25],
         [0.25, 0.5, 0.25],
         [0.25, 0.75, 0.0],
         [0.0, 0.5, 0.5],
         [0.0, 0.75, 0.75],
         [0.25, 0.5, 0.75],
         [0.25, 0.75, 0.5],
         [0.5, 0.0, 0.0],
         [0.5, 0.25, 0.25],
         [0.75, 0.0, 0.25],
         [0.75, 0.25, 0.0],
         [0.5, 0.0, 0.5],
         [0.5, 0.25, 0.75],
         [0.75, 0.0, 0.75],
         [0.75, 0.25, 0.5],
         [0.5, 0.5, 0.0],
         [0.5, 0.75, 0.25],
         [0.75, 0.5, 0.25],
         [0.75, 0.75, 0.0],
         [0.5, 0.5, 0.5],
         [0.5, 0.75, 0.75],
         [0.75, 0.5, 0.75],
         [0.75, 0.75, 0.5]])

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


def downhill(target, fmax, steps, log, each=None, at=None, search=True):
    """Move the atoms until the largest force is below fmax; True when that worked.
    BFGS with a line search needs fewer force calculations than plain BFGS (half as many for a vacancy in silicon). If a
    search gives up, plain BFGS carries on from there.
    each: called after every step. at: (done, total, label) for the progress display when there is no such function.
    search: False when the cell moves. The number of plane waves then changes in jumps and the energy with it, which misleads a
    line search; the forces and the stress stay smooth."""
    from ase.optimize import BFGS, BFGSLineSearch

    def show():
        f = np.linalg.norm(target.get_forces(), axis=1).max()
        progress(*at[:2], f'{at[2]}, relaxation step {mover.nsteps}: largest force {f:.3f} eV/A')

    for method in (BFGSLineSearch, BFGS) if search else (BFGS,):
        mover = method(target, logfile=log)
        if each or at:
            mover.attach(each or show)
        try:
            return bool(mover.run(fmax=fmax, steps=steps))
        except RuntimeError:                                  # 'LineSearch failed!'
            if method is BFGS:
                raise


MOVES = {26: [2.025, 2.025, -0.0]}          # atom: its way from the start to the end, Angstrom
CHARGE = 0
PICTURES = 5                                                  # between the two ends
ASIDE = False                                               # let the atom leave the straight line
FMAX = 0.05                                                   # eV/Angstrom
SPIN = False
MOLECULE = False                                              # turning or shifting all of it costs nothing
SHAKE = True
DENSE = (6, 6, 6)                                             # k-points for the last look at the heights
METALS_ONLY = True
SETTINGS = {'kind': 'vacancy', 'element': 'Al', 'equal': True, 'vectors': [[-2.025, -2.025, 0.0], [-2.025, 0.0, -2.025], [-2.025, 0.0, 2.025], [-2.025, 2.025, 0.0], [0.0, -2.025, -2.025], [0.0, -2.025, 2.025], [2.025, -2.025, 0.0], [0.0, 2.025, -2.025], [2.025, 0.0, -2.025], [0.0, 2.025, 2.025], [2.025, 0.0, 2.025], [2.025, 2.025, 0.0]], 'charge': 0, 'molecule': None}


# ---- both ends, each at rest
def still(at):
    """The same atoms with their energy and forces written down, so that GPAW's memory is free again."""
    at.calc = SinglePointCalculator(at, energy=at.get_potential_energy(), forces=at.get_forces())
    return at


final = atoms.copy()                                          # the same atoms in the same order
for i, step in MOVES.items():
    final.positions[i] += step
way = np.linalg.norm(final.positions - atoms.positions, axis=1).max()
for n, (at, name) in enumerate([(atoms, 'start'), (final, 'end')]):
    progress(5 * n, 100, f'Relaxing the {name}')
    calc = attach(at, txt=f'{name}.txt', charge=CHARGE)
    if not downhill(at, FMAX, 80, f'{name}.log', at=(5 * n, 100, f'Relaxing the {name}')):
        save(ends_moving=True)
    if n == 0:
        save(energy_eV=float(at.get_potential_energy()), metal=is_metal(calc))
    still(at)
if MOLECULE:                                                  # turned and shifted onto the start: that is no part of the way
    E, F = final.get_potential_energy(), final.get_forces()
    minimize_rotation_and_translation(atoms, final)
    final.calc = SinglePointCalculator(final, energy=E, forces=F)
moved = np.linalg.norm(final.positions - atoms.positions, axis=1)
assert moved.max() > 0.4 * way, 'Both ends relaxed into the same place: one of them is not a resting place for the atom.'

# ---- the chain between them. "idpp" spaces the pictures so that no two atoms come too close
images = [atoms] + [atoms.copy() for _ in range(PICTURES)] + [final]
NEB(images, method='improvedtangent').interpolate('idpp')
mover = int(np.argmax(moved))
if ASIDE:                                                     # a small step to the side: on a straight line between equal places the
    line = final.positions[mover] - atoms.positions[mover]    # sideways forces can cancel although the line is not the easiest way
    side = np.cross(line, [0.36, 0.48, 0.8])
    for n, at in enumerate(images[1:-1], 1):
        at.positions[mover] += 0.15 * side / np.linalg.norm(side) * np.sin(np.pi * n / (PICTURES + 1))
    common = {'point_group': False}
else:                                                         # the symmetries that all pictures share
    found = [create_symmetries_object(at, magmoms=at.get_initial_magnetic_moments() if SPIN else None) for at in images]
    sets = [{tuple(np.ravel(u)): m for u, m, t in zip(x.rotation_scc, x.atommap_sa, x.translation_sc)} for x in found]
    shared = [u for u in sets[0] if all(u in x and np.array_equal(x[u], sets[0][u]) for x in sets)]
    common = {'rotations': [np.reshape(u, (3, 3)).tolist() for u in shared], 'translations': np.zeros((len(shared), 3)).tolist(),
              'atommaps': [np.asarray(sets[0][u]).tolist() for u in shared]}
for n, at in enumerate(images[1:-1], 1):
    attach(at, txt=f'picture_{n}.txt', charge=CHARGE, symmetry=common)


class Chain(NEB):
    """ASE leaves the climbing picture out of the largest force. That is the one that decides the barrier, so here it counts."""

    def get_residual(self):
        worst = max(self.residuals, default=0.0)
        if self.climb:
            worst = max(worst, np.linalg.norm(self.images[self.imax].get_forces(), axis=1).max())
        return worst


def record(chain, climbed=None):
    """The chain as it is now: length along it (Angstrom), energies, and the slope of the energy along it."""
    X = np.array([at.positions for at in images])
    E = np.array([at.get_potential_energy() for at in images])
    s = np.concatenate([[0], np.cumsum(np.linalg.norm(np.diff(X, axis=0), axis=(1, 2)))])
    slope = np.zeros(len(images))
    for n in range(1, len(images) - 1):                       # the direction of the chain: mean of the unit steps before and after
        a, b = [x / np.linalg.norm(x) for x in (X[n] - X[n - 1], X[n + 1] - X[n])]
        slope[n] = -np.vdot(images[n].get_forces(), (a + b) / np.linalg.norm(a + b))
    save(barrier=dict(SETTINGS, s=s.tolist(), E=(E - E[0]).tolist(), slope=slope.tolist(), positions=X.round(5).tolist(), residual=float(chain.get_residual()),
                      climbed=climbed, symbols=atoms.get_chemical_symbols(), cell=atoms.cell[:].tolist(), movers=np.flatnonzero(moved > 0.5 * moved.max()).tolist()))
    return E - E[0]


settled = True
for climb, limit, steps, first, last in ((False, max(3 * FMAX, 0.15), 60, 10, 50), (True, max(FMAX, 0.03), 60, 50, 80 if SHAKE else 98)):
    chain = Chain(images, method='improvedtangent', climb=climb, k=0.1)
    mover_ = NEBOptimizer(chain, logfile='path.log')
    worst = []

    def show(chain=chain, limit=limit, first=first, last=last, climb=climb):
        now = chain.get_residual()
        worst.append(now)
        E = record(chain)
        done = 0 if now >= worst[0] else min(1, np.log(worst[0] / now) / np.log(max(worst[0] / limit, 1.001)))
        progress(round(first + (last - first) * done), 100, f"{'The highest picture climbs' if climb else 'The path settles'}: {E.max():.3f} eV above the start, largest force {now:.2f} eV/A")

    mover_.attach(show)
    ok = mover_.run(fmax=limit, steps=steps)
    settled = settled and bool(ok)
E = record(chain, int(1 + np.argmax([at.get_potential_energy() for at in images[1:-1]])))
top = RESULTS['barrier']['climbed']
save(settled=settled)


# ---- how the moving atom swings at the start and on the pass, everything else held still
def frequencies(at, first, name):
    """THz, lowest first; negative numbers stand for directions in which the energy falls."""
    H = np.zeros((3, 3))
    at = at.copy()
    attach(at, txt=f'swing_{name}.txt', charge=CHARGE, symmetry={'point_group': False})
    for i in range(3):
        for sign in (1, -1):
            progress(first + (2 * i + (sign < 0)) * 1.5, 100, f'Swinging of the atom {name}: {2 * i + (sign < 0) + 1} of 6')
            x = at.positions.copy()
            at.positions[mover, i] += sign * SWING
            H[i] -= sign * at.get_forces()[mover] / (2 * SWING)
            at.positions = x
    w2 = np.linalg.eigvalsh((H + H.T) / 2) / at.get_masses()[mover]                             # eV / (Angstrom^2 u)
    return (np.sign(w2) * np.sqrt(np.abs(w2)) * 15.633304).tolist()           # sqrt(eV / (Angstrom^2 u)) / 2 pi in THz


SWING = 0.03                                                  # Angstrom
vibrations = {'start': frequencies(images[0], 80, 'at the start'), 'pass': frequencies(images[top], 90, 'on the pass')}
save(barrier=dict(RESULTS['barrier'], vibrations=vibrations))


# ---- the heights once more on a denser grid. The way hardly depends on the k-points, but in a metal its height does
if DENSE != KPTS and (RESULTS['metal'] or not METALS_ONLY):
    E, dense = RESULTS['barrier']['E'], []
    ends = [('start', images[0]), ('pass', images[top])] + ([] if SETTINGS['equal'] else [('end', images[-1])])
    for n, (name, at) in enumerate(ends):
        progress(98 + 0.6 * n, 100, f'Energy at the {name} with {DENSE[0]} x {DENSE[1]} x {DENSE[2]} k-points')
        at = at.copy()
        attach(at, txt=f'dense_{name}.txt', charge=CHARGE, kpts={'size': DENSE, 'gamma': True})
        dense.append(at.get_potential_energy())
    save(barrier=dict(RESULTS['barrier'], dense={'kpts': list(DENSE), 'pass': float(dense[1] - dense[0] - E[top]),
                                                 'end': 0.0 if SETTINGS['equal'] else float(dense[2] - dense[0] - E[-1])}))

save(finished=True, wall_s=time.time() - T0)
progress(1, 1, 'Finished')
