"""C zigzag 8 rows: Ribbon of a layer with GPAW and LDA. Written by DFT Studio.

Run it anywhere GPAW is installed:   mpirun -n 4 gpaw python calc.py
Text output goes to gpaw.txt (further calculations: gpaw_2.txt, ...), numbers to results.json.
"""

import json
import os
import time

import numpy as np
from ase import Atoms
from gpaw import GPAW, PW, FermiDirac
from gpaw import KohnShamConvergenceError
from gpaw.mpi import world

# ---- settings
XC = 'LDA'
ECUT = 400                    # plane-wave cutoff, eV
KPTS = (18, 1, 1)              # k-points along each reciprocal vector
SMEARING = 0.02               # Fermi-Dirac width, eV
CONVERGENCE = {'density': 1e-05, 'energy': 1e-06, 'forces': 0.002}
EMPTY = 0.5                     # empty bands for each atom, besides four
EXTRA = {}

def DISPERSION(calc):
    return calc                                              # no van der Waals correction in this job

# ---- structure: cell vectors in Angstrom, positions as fractions of them
atoms = Atoms(['C'] * 16 + ['H'] * 2, pbc=True,
    cell=[[2.445, 0.0, 0.0],
         [0.0, 29.667835489855, 0.0],
         [0.0, 0.0, 12.0]],
    scaled_positions=[[0.666666666667, 0.262095652605, 0.5],
         [0.166666666667, 0.238305217865, 0.5],
         [0.166666666667, 0.333466956823, 0.5],
         [0.666666666667, 0.309676522084, 0.5],
         [0.666666666667, 0.404838261042, 0.5],
         [0.166666666667, 0.381047826302, 0.5],
         [0.166666666667, 0.47620956526, 0.5],
         [0.666666666667, 0.452419130521, 0.5],
         [0.666666666667, 0.547580869479, 0.5],
         [0.166666666667, 0.52379043474, 0.5],
         [0.166666666667, 0.618952173698, 0.5],
         [0.666666666667, 0.595161738958, 0.5],
         [0.666666666667, 0.690323477916, 0.5],
         [0.166666666667, 0.666533043177, 0.5],
         [0.166666666667, 0.761694782135, 0.5],
         [0.666666666667, 0.737904347395, 0.5],
         [0.166666666667, 0.202239223082, 0.5],
         [0.166666666667, 0.797760776918, 0.5]])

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


# ---- what the ribbon consists of: the endless layer it was cut from, and hydrogen gas
layer = Atoms(['C'] * 2, pbc=True,
    cell=[[2.445, 0.0, 0.0],
         [-1.2225, 2.117432112253, 0.0],
         [0.0, 0.0, 14.0]],
    scaled_positions=[[0.0, 0.0, 0.5],
         [0.666666666667, 0.333333333333, 0.5]])
LAYER_KPTS = (21, 21, 1)
gas = Atoms(['H'] * 2, pbc=True, cell=[8.0, 8.5, 9.0], positions=[[4.0, 4.25, 4.125], [4.0, 4.25, 4.875]])
ROWS = 8                                                     # each row of the ribbon holds one cell of the layer
LOW, HIGH = [1], [14]                     # atoms at the two edges
STEPS = 7

progress(0, STEPS, 'The endless layer')
calc = attach(layer, kpts={'size': LAYER_KPTS, 'gamma': True})
layer_energy = float(layer.get_potential_energy())
if np.linalg.norm(layer.get_forces(), axis=1).max() > 0.02:     # the inside of the ribbon will move the same way
    downhill(layer, 0.02, 40, 'layer.log', at=(0, STEPS, 'The endless layer'))
    layer_energy = float(layer.get_potential_energy())
path = layer.cell.bandpath(pbc=(True, True, False), npoints=40)                  # its gap: the grid may miss the corner of the zone where graphene closes
count = calc.get_number_of_electrons()
show = int(np.ceil(count / 2 + abs(calc.get_magnetic_moment()) / 2)) + 2
line = calc.fixed_density(kpts=path.kpts, symmetry='off', nbands=show + 4, convergence={'bands': show}, txt='layer_bands.txt')
e = np.array([[line.get_eigenvalues(kpt=i, spin=s)[:show] for i in range(len(path.kpts))] for s in range(calc.get_number_of_spins())])
reference = {'layer': layer_energy, 'gap': edges(e, path.kpts, count, fermi_level(calc), 3 - calc.get_number_of_spins())}
save(ribbon={'reference': reference})
progress(1, STEPS, 'Hydrogen gas')
attach(gas, kpts={'size': (1, 1, 1), 'gamma': True}, occupations=FermiDirac(0.01), nbands=4)
downhill(gas, 0.02, 30, 'gas.log', at=(1, STEPS, 'Hydrogen gas'))
reference['H2'] = float(gas.get_potential_energy())
save(ribbon={'reference': reference})

# ---- the ribbon itself. Every arrangement of the moments is calculated for the same places of the atoms
runs, best = [], None


def halves(calc, at):
    """The moment (Bohr magnetons) on either side of the middle of the ribbon. The spheres around the atoms hold only a part of it."""
    up, down = (calc.get_all_electron_density(spin=s, gridrefinement=2) for s in (0, 1))
    across = (up - down).sum(axis=(0, 2)) * at.get_volume() / up.size
    y, width = at.positions[:, 1], at.cell[1, 1]
    place = np.arange(len(across)) / len(across) * width - (y.min() + y.max()) / 2
    lower = (place + width / 2) % width < width / 2
    return [float(across[lower].sum()), float(across[~lower].sum())]


def order(name, start):
    """One self-consistent calculation of the ribbon that starts from these moments (None: electrons in pairs)."""
    global best
    at = atoms.copy()
    at.set_initial_magnetic_moments(start)                   # None takes away the moments that the relaxation started from
    calc = attach(at)
    run = {'order': name}
    try:
        run['energy'] = float(at.get_potential_energy())
    except KohnShamConvergenceError:                         # an arrangement can be so unfavourable that no solution is found
        run['failed'] = 'The self-consistency loop did not converge.'
        runs.append(run)
        return
    spins = calc.get_number_of_spins()
    e, k = eigenvalues(calc)
    run['gap'] = edges(e, k, calc.get_number_of_electrons(), fermi_level(calc), 3 - spins)
    if spins == 2:
        run.update(moments=[float(m) for m in calc.get_magnetic_moments()], total=float(calc.get_magnetic_moment()), halves=halves(calc, at))
    runs.append(run)
    if best is None or run['energy'] < best[0]['energy'] - 1e-6:
        best = run, calc, at
    save(ribbon={'reference': reference, 'runs': runs})


START = [0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0]
progress(2, STEPS, 'Relaxing the ribbon')
if START is not None:
    atoms.set_initial_magnetic_moments(START)
attach(atoms)
# without a line search: light atoms on stiff bonds, where it takes nearly twice as long
save(relaxed=downhill(atoms, 0.02, 60, 'relax.log', at=(2, STEPS, 'Ribbon'), search=False))
progress(3, STEPS, 'Moments of the two edges opposite')
order('opposite', START)
progress(4, STEPS, 'Moments of the two edges parallel')
order('parallel', [abs(m) for m in START])
progress(5, STEPS, 'Electrons in pairs')
order('none', None)
if best is None:
    raise ValueError('the electrons of the ribbon did not settle: try a larger smearing')
ground, calc, atoms = best
nel, nspin = calc.get_number_of_electrons(), calc.get_number_of_spins()
save(energy_eV=ground['energy'], gap=ground['gap'], nelectrons=float(nel), nk_ibz=len(calc.get_ibz_k_points()), forces=atoms.get_forces().tolist(),
     symbols=atoms.get_chemical_symbols(), positions=atoms.get_positions().tolist())
if nspin == 2:
    save(magnetic_moments=ground['moments'], total_moment=ground['total'])

# ---- bands along the ribbon, and how much of every state lies in the outer fifth on either side
progress(STEPS - 1, STEPS, 'Bands along the ribbon')
path = np.zeros((61, 3))
path[:, 0] = np.linspace(0, 0.5, len(path))
nocc = int(np.ceil(nel / 2 + abs(ground.get('total', 0)) / 2))
nshow = nocc + 10
bands = calc.fixed_density(kpts=path, symmetry='off', nbands=nshow + max(6, 2 * nshow // 5), convergence={'bands': nshow}, txt='bands.txt')
FIRST = max(0, int(nel / 2) - 30)                                   # deeper bands are left out
wfs = bands.wfs
near = np.zeros((nspin, len(path), wfs.bd.nbands, len(atoms)))   # the part of every state that the smooth waves miss, by atom
for q in wfs.kpt_u:                                           # each process has some of the k-points
    for a, P in q.projections.items():
        near[q.s, q.k, wfs.bd.get_slice(), a] = np.einsum('ni,ij,nj->n', P.conj(), wfs.setups[a].dO_ii, P).real
world.sum(near)
y = atoms.positions[:, 1]
own = [i for i, s in enumerate(atoms.get_chemical_symbols()) if s != 'H'] or list(range(len(atoms)))
bottom, top = y[own].min(), y[own].max()
rim = (top - bottom) / 5
e, low, high = [], [], []
for s in range(nspin):
    E, L, H = [], [], []
    for i in range(len(path)):
        E.append(bands.get_eigenvalues(kpt=i, spin=s)[FIRST:nshow].tolist())
        rows = []
        for n in range(FIRST, nshow):
            rho = np.abs(bands.get_pseudo_wave_function(band=n, kpt=i, spin=s, periodic=True)) ** 2
            across = rho.sum(axis=(0, 2)) * atoms.get_volume() / rho.size
            grid = np.arange(len(across)) * atoms.cell[1, 1] / len(across)
            rest = near[s, i, n]
            whole = across.sum() + rest.sum()
            rows.append([(across[grid < bottom + rim].sum() + rest[y < bottom + rim].sum()) / whole,
                         (across[grid > top - rim].sum() + rest[y > top - rim].sum()) / whole])
        L.append([round(float(v[0]), 3) for v in rows])
        H.append([round(float(v[1]), 3) for v in rows])
    e.append(E)
    low.append(L)
    high.append(H)
full = np.array([[bands.get_eigenvalues(kpt=i, spin=s)[:nshow] for i in range(len(path))] for s in range(nspin)])
gp = edges(full, path, nel, fermi_level(calc), 3 - nspin)
x = (2 * np.pi / atoms.cell[0, 0] * path[:, 0]).tolist()
save(gap_path=gp, ribbon={'reference': reference, 'runs': runs, 'lowest': ground['order'], 'rims': [LOW, HIGH],
     'bands': {'x': x, 'e': e, 'low': low, 'high': high, 'first': FIRST, 'fermi': float(calc.get_fermi_level())}})
progress(STEPS, STEPS, 'Done')

save(finished=True, wall_s=time.time() - T0)
progress(1, 1, 'Finished')
