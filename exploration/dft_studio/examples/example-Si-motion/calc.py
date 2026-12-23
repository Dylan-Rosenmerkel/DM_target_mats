"""Si: Atoms in motion with GPAW and PBEsol. Written by DFT Studio.

Run it anywhere GPAW is installed:   mpirun -n 4 gpaw python calc.py
Text output goes to gpaw.txt (further calculations: gpaw_2.txt, ...), numbers to results.json.
"""

import json
import os
import time

import numpy as np
from ase import Atoms
from ase import units
from ase.calculators.calculator import Calculator, all_changes
from ase.md.bussi import Bussi
from ase.md.velocitydistribution import Stationary
from ase.md.verlet import VelocityVerlet
from ase.parallel import broadcast
from gpaw import GPAW, PW, FermiDirac
from gpaw.mpi import world
from learned_forces import Model, OnTheFly

# ---- settings
XC = 'GGA_X_PBE_SOL+GGA_C_PBE_SOL'  # the libxc spelling
ECUT = 350                    # plane-wave cutoff, eV
KPTS = (2, 2, 2)              # k-points along each reciprocal vector
SMEARING = 0.01               # Fermi-Dirac width, eV
CONVERGENCE = {'density': 0.001, 'eigenstates': 1e-06, 'forces': 0.005}
EMPTY = 0.5                     # empty bands for each atom, besides four
EXTRA = {}

def DISPERSION(calc):
    return calc                                              # no van der Waals correction in this job

# GPAW ships PAW datasets made with LDA, PBE, revPBE, RPBE and GLLB-SC. This job uses the PBE datasets with the
# functional above: the core electrons stay frozen as PBE made them, the valence electrons feel the functional itself.
def use_datasets(name):
    import gpaw.xc.libvdwxc
    import gpaw.xc.vdw
    from gpaw.xc.functional import XCFunctional

    todo = [XCFunctional]
    while todo:
        cls = todo.pop()
        todo += cls.__subclasses__()
        if 'get_setup_name' in vars(cls):
            cls.get_setup_name = lambda self: name


use_datasets('PBE')

# ---- structure: cell vectors in Angstrom, positions as fractions of them
atoms = Atoms(['Si'] * 2, pbc=True,
    cell=[[0.0, 2.7155, 2.7155],
         [2.7155, 0.0, 2.7155],
         [2.7155, 2.7155, 0.0]],
    scaled_positions=[[0.0, 0.0, 0.0],
         [0.25, 0.25, 0.25]])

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


REPEAT = (3, 3, 3)
TEMPERATURE = 300                       # K
STEP = 2                                  # fs
SETTLE, PICOSECONDS = 0.5, 4                # the first part is left out of all averages
FRAME = 4                                 # fs between two stored pictures
THERMOSTAT = True                       # True: exchange heat with a bath (Bussi, Donadio, Parrinello 2007). False: the crystal is alone
LEARN = True                            # learn the forces on the way
TARGET = 0.1                              # acceptable error of the learned forces, as a part of their size
CONFIRM = 5
SEED = 1                                 # another number, another start

# ---- the cell in which the atoms move
small = atoms.copy()
atoms = atoms.repeat(REPEAT)
progress(0, 1000, f'First forces of {len(atoms)} atoms')
real = atoms.copy()                                            # the atoms that DFT sees
# no symmetry is left. An even grid that avoids zero momentum then needs half as many points, because k and -k are still equal
calc = attach(real, kpts={'size': KPTS, 'gamma': False}, symmetry={'point_group': False})
CALLS = [0]


def dft(at):
    """Energy and forces from DFT, starting from the electron density of the last question."""
    CALLS[0] += 1
    real.positions = at.positions
    F = real.get_forces()
    return float(real.get_potential_energy()), F - F.mean(axis=0), None


def same(*values):
    """All processes go on with the numbers of the first one."""
    return broadcast(values, 0)


STEPS, EQUILIBRATE = int(round(1000 * PICOSECONDS / STEP)), int(round(1000 * SETTLE / STEP))
random = np.random.default_rng(SEED)
if LEARN:
    model = Model(sorted(set(atoms.get_chemical_symbols())))
    atoms.calc = helper = OnTheFly(dft, model, target=TARGET, floor=0.2 * np.sqrt(TEMPERATURE / 300), share=same)
else:
    class Direct(OnTheFly):
        """DFT at every step."""

        def calculate(self, atoms=None, properties=('energy',), system_changes=all_changes):
            Calculator.calculate(self, atoms, properties, system_changes)
            self.steps += 1
            energy, forces, _ = dft(self.atoms)
            self.results = {'energy': energy, 'free_energy': energy, 'forces': forces}

    atoms.calc = helper = Direct(dft, None)

# At rest the atoms hold no energy of position. Half of the heat goes there, so they start twice as fast
atoms.set_momenta(random.normal(size=(len(atoms), 3)) * np.sqrt(2 * units.kB * TEMPERATURE * atoms.get_masses())[:, None])
Stationary(atoms)
if THERMOSTAT:
    motion = Bussi(atoms, STEP * units.fs, TEMPERATURE, taut=100 * units.fs, rng=random)
else:
    motion = VelocityVerlet(atoms, STEP * units.fs)
free = 3 * len(atoms) - 3                                      # the crystal as a whole stays where it is
E0, rows, path, speeds = atoms.get_potential_energy(), [], [], []
save(energy_eV=float(E0), metal=is_metal(calc))
KEEP = max(1, int(FRAME / STEP))                               # steps between two stored pictures
written = [time.time()]


def temperature():
    return 2 * atoms.get_kinetic_energy() / (free * units.kB)


def write(final=False):
    """trajectory.npz holds every stored picture, results.json a thinned curve."""
    if world.rank == 0:
        np.savez('trajectory.tmp.npz', x=np.array(path, 'f4'), v=np.array(speeds, 'f4'), cell=atoms.cell[:], numbers=atoms.numbers, dt=KEEP * STEP, first=EQUILIBRATE // KEEP)
        os.replace('trajectory.tmp.npz', 'trajectory.npz')
    thin = rows[::max(1, len(rows) // 800)]
    save(md=dict(md, series=np.round(thin, 5).tolist(), done=len(rows) - 1, calls=CALLS[0], log=[[int(a), *(float(f'{x:.4g}') for x in b)] for a, *b in helper.log],
                 references=[len(x) for x in model.x] if LEARN else None))


md = {'step_fs': STEP, 'steps': STEPS, 'settle': EQUILIBRATE, 'temperature': TEMPERATURE, 'thermostat': THERMOSTAT, 'learned': LEARN, 'target': TARGET, 'repeat': list(REPEAT),
      'atoms': len(atoms), 'frame_fs': KEEP * STEP}


def watch():
    n = len(rows)
    rows.append([n * STEP / 1000, temperature(), atoms.get_potential_energy() - E0, atoms.get_total_energy() - E0])
    if n % KEEP == 0:
        path.append(atoms.positions.copy())
        speeds.append(atoms.get_velocities() * units.fs * 1000)     # Angstrom per ps
    if n % 10 == 0 or not LEARN:
        asked = f', DFT asked {CALLS[0]} times' if LEARN else ''
        progress(round(950 * n / (STEPS + EQUILIBRATE)), 1000, f'{n * STEP / 1000:.2f} of {(STEPS + EQUILIBRATE) * STEP / 1000:.2f} ps, {temperature():.0f} K{asked}')
    if time.time() - written[0] > 20:
        written[0] = time.time()
        write()


motion.attach(watch)
motion.run(STEPS + EQUILIBRATE)
write()

# ---- DFT has the last word: arrangements spread over the run that the learned forces were never compared with
if LEARN:
    found, at = [], atoms.copy()
    for n, x in enumerate(np.linspace(EQUILIBRATE // KEEP + 1, len(path) - 1, CONFIRM).astype(int)):
        progress(950 + 10 * n, 1000, f'DFT checks arrangement {n + 1} of {CONFIRM}')
        at.positions = path[x] + 0.0
        energy, forces, _ = dft(at)
        guess = model.predict(model.look(at))
        found.append([x * KEEP * STEP / 1000, float((guess[0] - energy) / len(at)), float(np.sqrt(np.mean((guess[1] - forces) ** 2))), float(np.sqrt(np.mean(forces**2)))])
    md['confirmed'] = found                                   # [ps, energy error per atom (eV), error of the forces, their size (eV/A)]
    write()
    if world.rank == 0:
        model.save('learned_forces.npz')

# ---- the vibrations around the places at rest, with the learned forces: a second here, a run of its own with DFT. In the same large cell,
# because the forces were learned with its repeats
if world.rank == 0:
    try:
        import phonopy
        from phonopy.structure.atoms import PhonopyAtoms
    except ImportError:
        print('phonopy is not installed, so the vibrations are not computed from the learned forces')
    else:
        ph = phonopy.Phonopy(PhonopyAtoms(symbols=small.get_chemical_symbols(), cell=small.cell[:], scaled_positions=small.get_scaled_positions()),
                             np.diag(REPEAT), primitive_matrix='P')
        ph.generate_displacements(distance=0.02)
        found = []
        for sc in ph.supercells_with_displacements:
            F = model.predict(model.look(Atoms(sc.symbols, cell=sc.cell, scaled_positions=sc.scaled_positions, pbc=True)))[1]
            found.append(F - F.mean(axis=0))
        ph.forces = np.array(found)
        ph.produce_force_constants()
        ph.symmetrize_force_constants()
        ph.save('phonopy.yaml', settings={'force_constants': True})
        save(phonons_ready=True, phonons_from='learned', supercell=list(REPEAT))

save(finished=True, wall_s=time.time() - T0)
progress(1, 1, 'Finished')
