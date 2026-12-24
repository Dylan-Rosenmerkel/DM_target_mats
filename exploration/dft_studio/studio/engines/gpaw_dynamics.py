"""GPAW job script for the goal "Atoms in motion": molecular dynamics at a temperature.

The atoms follow Newton's equations with the forces of DFT. Most steps do not need DFT itself: the run learns the forces while it goes
(learned_forces.py, a copy of engines/learned.py) and calls DFT where the atoms do something new. At the end DFT is asked about arrangements that the
learned forces have never been compared with; that error goes into the results.

dynamics() returns the part of calc.py that follows the shared header (see gpaw.py)."""

import math

import numpy as np

from .. import structures as S

EDGE = 9.0  # A: shortest edge of the cell. The learned forces reach 5.5 A, and waves longer than the cell are missing from the motion
MOST = 120  # atoms in a cell that Studio proposes
CONFIRM = 5  # arrangements at the end

BODY = '''
# ---- the cell in which the atoms move
small = atoms.copy()
atoms = atoms.repeat(REPEAT)
progress(0, 1000, f'First forces of {len(atoms)} atoms')
real = atoms.copy()                                            # the atoms that DFT sees
calc = attach(real, kpts={'size': KPTS, 'gamma': ZERO}, symmetry={'point_group': False})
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

# At rest the atoms hold no energy of position. Half of the heat goes there, so they start with twice as much
atoms.set_momenta(random.normal(size=(len(atoms), 3)) * np.sqrt(2 * units.kB * TEMPERATURE * atoms.get_masses())[:, None])
Stationary(atoms)
atoms.set_constraint(FixCom())                                 # the crystal as a whole stays where it is, and the heat bath does not count that motion
if THERMOSTAT:
    motion = Bussi(atoms, STEP * units.fs, TEMPERATURE, taut=100 * units.fs, rng=random)
else:
    motion = VelocityVerlet(atoms, STEP * units.fs)
free = atoms.get_number_of_degrees_of_freedom()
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
'''

VIBRATIONS = """
# ---- the vibrations around the places at rest, with the learned forces: a second here, a run of its own with DFT. In the same large cell,
# because the forces were learned with its repeats
if world.rank == 0:
    try:
        import phonopy
        from phonopy.structure.atoms import PhonopyAtoms
    except ImportError:
        print('phonopy is not installed, so the vibrations are not computed from the learned forces')
    else:
        ph = phonopy.Phonopy(PhonopyAtoms(symbols=small.get_chemical_symbols(), cell=small.cell[:], scaled_positions=small.get_scaled_positions(), masses=small.get_masses()),
                             np.diag(REPEAT), primitive_matrix='P')
        ph.generate_displacements(distance=0.02)
        found = []
        for sc in ph.supercells_with_displacements:
            F = model.predict(model.look(Atoms(sc.symbols, cell=sc.cell, scaled_positions=sc.scaled_positions, pbc=True)))[1]
            found.append(F - F.mean(axis=0))
        ph.forces = np.array(found)
        ph.produce_force_constants(calculate_full_force_constants=False)
        ph.symmetrize_force_constants()
        ph.save('phonopy.yaml', settings={'force_constants': True})
        save(phonons_ready=True, phonons_from='learned', supercell=list(REPEAT))
"""

IMPORTS = [
    'from ase import units',
    'from ase.calculators.calculator import Calculator, all_changes',
    'from ase.constraints import FixCom',
    'from ase.md.bussi import Bussi',
    'from ase.md.velocitydistribution import Stationary',
    'from ase.md.verlet import VelocityVerlet',
    'from ase.parallel import broadcast',
]


def repeat(s, o):
    """How often the cell is repeated: as asked, or until every edge is EDGE long, within MOST atoms."""
    if o.get('supercell'):
        return [int(x) for x in o['supercell']]
    from .. import advisor

    at = S.from_dict(s)
    if advisor.character(at)[0] == 'molecule':
        return [1, 1, 1]
    flat = S.vacuum_axis(at)
    height = 1 / np.linalg.norm(np.linalg.inv(at.cell[:]), axis=0)
    return S.repeats(np.diag(height), len(at), [flat], EDGE, MOST)


def step(s, o):
    """Time step (fs) from the lightest atom: 2 fs for silicon, 0.5 fs for hydrogen."""
    from ase.data import atomic_masses, atomic_numbers

    if o.get('step'):
        return float(o['step'])
    light = min(atomic_masses[atomic_numbers[a[0]]] for a in s['atoms'])
    return max(0.5, min(2.0, round(2 * math.sqrt(light / 28), 1)))


def settings(p, s):
    """Everything the run is told, also for the time estimate: a dictionary."""
    o = p.get('options') or {}
    dt = step(s, o)
    from .. import advisor

    return {
        'repeat': repeat(s, o),
        'molecule': advisor.character(S.from_dict(s))[0] == 'molecule',
        'step': dt,
        'temperature': float(o.get('temperature') or 300),
        'picoseconds': float(o.get('picoseconds') or 2),
        'settle': float(0.5 if o.get('settle') in (None, '') else o['settle']),
        'thermostat': o.get('ensemble', 'bath') != 'alone',
        'learn': bool(o.get('learn', True)),
        'target': float(o.get('target') or 10) / 100,
        'frame': max(dt, min(4.0, 2 * dt)),
    }


def grid(p, n):
    """The same spacing of k-points in the larger cell."""
    return tuple(max(1, math.ceil(k / x - 1e-9)) for k, x in zip(p['kpts'], n))


def dynamics(p, s, o, f, c):
    x = settings(p, s)
    n = x['repeat']
    zero = S.zero_needed(S.from_dict(s), n, grid(p, n))
    return (
        f'REPEAT = {tuple(n)}\n'
        f'ZERO = {zero}                            # '
        + (
            'the k-points include zero momentum: without it they would favour some directions\n'
            if zero
            else 'an even number of k-points leaves out zero momentum: half the work, as no symmetry is left\n'
        )
        + f'TEMPERATURE = {x["temperature"]:g}                       # K\n'
        f'STEP = {x["step"]:g}                                  # fs\n'
        f'SETTLE, PICOSECONDS = {x["settle"]:g}, {x["picoseconds"]:g}                # the first part is left out of all averages\n'
        f'FRAME = {x["frame"]:g}                                 # fs between two stored pictures\n'
        f'THERMOSTAT = {x["thermostat"]}                       # True: exchange heat with a bath (Bussi, Donadio, Parrinello 2007). False: the crystal is alone\n'
        f'LEARN = {x["learn"]}                            # learn the forces on the way\n'
        f'TARGET = {x["target"]:g}                              # acceptable error of the learned forces, as a part of their size\n'
        f'CONFIRM = {CONFIRM}\n'
        f'SEED = {int(o.get("seed") or 1)}                                 # another number, another start\n'
        + BODY
        + (VIBRATIONS if x['learn'] and not x['molecule'] else '')
    )
