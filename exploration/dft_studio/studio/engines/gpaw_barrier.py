"""GPAW job script for the goal "Barrier of a hop": the lowest pass between two places of an atom.

Both ends are relaxed first. Then a chain of pictures of the crystal leads from one to the other (nudged elastic band, Henkelman and Jonsson 2000):
every picture slides down, but only at right angles to the chain. When the chain has nearly settled, its highest picture climbs up along it to the
top of the pass (Henkelman, Uberuaga and Jonsson 2000). At the end the moving atom is shaken at the start and on the pass, which gives the rate at
which it tries and shows whether the pass leads down on two sides only. In metals the energies of the start and the pass are computed once more on a
denser k-point grid, which changes the height of the pass but hardly the way.

The search either asks DFT for the forces at every step, or learns them on the way and asks only where something is new (learned_search.py). Both
stop when the forces of DFT on the pass are small.

barrier() returns the part of calc.py that follows the shared header (see gpaw.py)."""

START = """

# ---- both ends, each at rest
final = atoms.copy()                                          # the same atoms in the same order
for i, step in MOVES.items():
    final.positions[i] += step
way = np.linalg.norm(final.positions - atoms.positions, axis=1).max()
"""

ENDS = '''

def still(at):
    """The same atoms with their energy and forces written down, so that GPAW's memory is free again."""
    at.calc = SinglePointCalculator(at, energy=at.get_potential_energy(), forces=at.get_forces())
    return at


for n, (at, name) in enumerate([(atoms, 'start'), (final, 'end')]):
    progress(5 * n, 100, f'Relaxing the {name}')
    calc = attach(at, txt=f'{name}.txt', charge=CHARGE)
    if not downhill(at, FMAX, 80, f'{name}.log', at=(5 * n, 100, f'Relaxing the {name}')):
        save(ends_moving=True)
    if n == 0:
        save(energy_eV=float(at.get_potential_energy()), metal=is_metal(calc))
    still(at)
'''

LEARNED_ENDS = """
search = Search(None, sorted(set(atoms.get_chemical_symbols())), FMAX, first)
for n, (at, name) in enumerate([(atoms, 'start'), (final, 'end')]):
    progress(5 * n, 100, f'Relaxing the {name}')
    real = at.copy()
    calc = attach(real, txt=f'{name}.txt', charge=CHARGE)
    search.ask, search.report = from_dft(real), lambda text, n=n, name=name: progress(5 * n, 100, f'Relaxing the {name}: {text}')
    E, F, rests = search.rest(at, FMAX, tidy(real, calc))
    if not rests:
        save(ends_moving=True)
    if n == 0:
        save(energy_eV=E, metal=is_metal(calc))
    at.calc = SinglePointCalculator(at, energy=E, forces=F)
"""

BETWEEN = """if MOLECULE:                                                  # turned and shifted onto the start: that is no part of the way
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
"""
SHARED = """    common = {'point_group': False}
else:                                                         # the symmetries that all pictures share
    found = [create_symmetries_object(at, magmoms=at.get_initial_magnetic_moments()) for at in images]
    sets = [{tuple(np.ravel(u)): m for u, m, t in zip(x.rotation_scc, x.atommap_sa, x.translation_sc)} for x in found]
    shared = [u for u in sets[0] if all(u in x and np.array_equal(x[u], sets[0][u]) for x in sets)]
    common = {'rotations': [np.reshape(u, (3, 3)).tolist() for u in shared], 'translations': np.zeros((len(shared), 3)).tolist(),
              'atommaps': [np.asarray(sets[0][u]).tolist() for u in shared]}
"""
RECORD = '''

def record(residual, climbed=None, **more):
    """The chain as it is now: length along it (Angstrom), energies, and the slope of the energy along it."""
    X = np.array([at.positions for at in images])
    E = np.array([at.get_potential_energy() for at in images])
    s = np.concatenate([[0], np.cumsum(np.linalg.norm(np.diff(X, axis=0), axis=(1, 2)))])
    slope = np.zeros(len(images))
    for n in range(1, len(images) - 1):                       # the direction of the chain: mean of the unit steps before and after
        a, b = [x / np.linalg.norm(x) for x in (X[n] - X[n - 1], X[n + 1] - X[n])]
        slope[n] = -np.vdot(images[n].get_forces(), (a + b) / np.linalg.norm(a + b))
    save(barrier=dict(SETTINGS, s=s.tolist(), E=(E - E[0]).tolist(), slope=slope.tolist(), positions=X.round(5).tolist(), residual=float(residual),
                      climbed=climbed, symbols=atoms.get_chemical_symbols(), cell=atoms.cell[:].tolist(), movers=np.flatnonzero(moved > 0.5 * moved.max()).tolist(), **more))
    return E - E[0]
'''

WAY = '''
for n, at in enumerate(images[1:-1], 1):
    attach(at, txt=f'picture_{n}.txt', charge=CHARGE, symmetry=common)


class Chain(NEB):
    """ASE leaves the climbing picture out of the largest force. That is the one that decides the barrier, so here it counts."""

    def get_residual(self):
        worst = max(self.residuals, default=0.0)
        if self.climb:
            worst = max(worst, np.linalg.norm(self.images[self.imax].get_forces(), axis=1).max())
        return worst


for climb, limit, first, last in ((False, max(3 * FMAX, 0.15), 10, 50), (True, max(FMAX, 0.03), 50, 80 if SHAKE else 98)):
    chain = Chain(images, method='improvedtangent', climb=climb, k=0.1)
    mover_ = NEBOptimizer(chain, logfile='path.log')
    worst, kept = [], []

    def show(chain=chain, kept=kept, limit=limit, first=first, last=last, climb=climb):
        now = chain.get_residual()
        worst.append(now)
        kept[:] = [chain.get_positions()]
        E = record(now)
        done = 0 if now >= worst[0] else min(1, np.log(worst[0] / now) / np.log(max(worst[0] / limit, 1.001)))
        progress(round(first + (last - first) * done), 100, f"{'The highest picture climbs' if climb else 'The path settles'}: {E.max():.3f} eV above the start, largest force {now:.2f} eV/A")

    mover_.attach(show)
    mover_.run(fmax=limit, steps=STEPS)                       # it reports success also when the steps run out, and leaves its last trial behind
    if kept and chain.get_residual() > limit:
        chain.set_positions(kept[0])
        chain.get_forces()
    settled = bool(chain.get_residual() <= limit)             # all pictures count, so the second round decides
top = int(1 + np.argmax([at.get_potential_energy() for at in images[1:-1]]))
record(chain.get_residual(), top)
save(settled=settled)
'''

LEARNED_WAY = '''
real = images[1].copy()                                       # one crystal in the memory of GPAW, whatever the number of pictures
attach(real, txt='path.txt', charge=CHARGE, symmetry=common)
search.ask, before = from_dft(real), search.calls


def show(top, climbed=None):
    """Write the chain down: with the answer of DFT where there is one, with the model elsewhere."""
    asked = [0, len(images) - 1]
    for n, at in enumerate(images[1:-1], 1):
        E, F, exact = search.value(at)
        at.calc = SinglePointCalculator(at, energy=E, forces=F)
        if exact:
            asked.append(n)
    E = record(largest(images[top].get_forces()), climbed, learned={'calls': search.calls, 'asked': sorted(asked), 'errors': search.errors})
    search.height = E.max()


def tell(text):
    n = search.calls - before
    progress(round(10 + ((80 if SHAKE else 98) - 10) * n / (n + 8)), 100, f'DFT asked {search.calls} times: {text}')


search.report = tell
settled = search.way(images, max(FMAX, 0.03), even(atoms.cell[:], common['rotations'], common['atommaps']) if not ASIDE else None, each=show)
top = int(1 + np.argmax([at.get_potential_energy() for at in images[1:-1]]))
show(top, top)
save(settled=settled)
'''

SHAKE = '''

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
'''

LEARNED_SHAKE = '''

# ---- how the moving atom swings at the start and on the pass, everything else held still. DFT answers for one push at each place, the model does the rest
def frequencies(at, first, name):
    """THz, lowest first; negative numbers stand for directions in which the energy falls."""
    progress(first, 100, f'Swinging of the atom {name}')
    real = at.copy()
    attach(real, txt=f'swing_{name}.txt', charge=CHARGE, symmetry={'point_group': False})
    search.ask, search.report = from_dft(real), lambda text: None
    w2 = np.linalg.eigvalsh(search.springs(at, mover)) / at.get_masses()[mover]                # eV / (Angstrom^2 u)
    return (np.sign(w2) * np.sqrt(np.abs(w2)) * 15.633304).tolist()           # sqrt(eV / (Angstrom^2 u)) / 2 pi in THz


vibrations = {'start': frequencies(images[0], 80, 'at the start'), 'pass': frequencies(images[top], 90, 'on the pass')}
save(barrier=dict(RESULTS['barrier'], vibrations=vibrations))
'''

RISE = '''

# ---- the heights once more on a denser grid. The way hardly depends on the k-points, but in a metal its height does. The electron density of the first
# grid is kept: an error in it changes the energy only in second order, so new bands in the old potential are enough (Harris 1985, Foulkes and Haydock 1989)
def bands_part(calc, electrons):
    """What the bands, filled with this many electrons, contribute to the energy (eV, for zero width of the filling)."""
    e = eigenvalues(calc)[0]
    w = np.array(calc.get_k_point_weights())[:, None] * 2 / len(e)
    level = brentq(lambda mu: (w * expit((mu - e) / SMEARING)).sum() - electrons, e.min() - 60 * SMEARING, e.max() + 60 * SMEARING, xtol=1e-12)
    energy = (w * expit((level - e) / SMEARING) * e).sum()
    free = level * electrons - SMEARING * (w * np.logaddexp(0, (level - e) / SMEARING)).sum()
    return (energy + free) / 2


def rise(at, name, height):
    """How much the energy changes from the first grid to the denser one, eV, up to a number that is the same for all pictures."""
    at = at.copy()
    first_grid = attach(at, txt=f'coarse_{name}.txt', charge=CHARGE)
    at.get_potential_energy()
    electrons = sum(first_grid.get_occupation_numbers(kpt=k, spin=s).sum() for k in range(len(first_grid.get_k_point_weights())) for s in range(first_grid.get_number_of_spins()))
    denser = first_grid.fixed_density(kpts={'size': DENSE, 'gamma': True}, txt=f'dense_{name}.txt', convergence={'eigenstates': 4e-7})
    return bands_part(denser, electrons) - bands_part(first_grid, electrons)
'''

# a hybrid functional needs the orbitals of the same k-points, so nothing can be kept
RISE_AGAIN = '''

# ---- the heights once more on a denser grid. The way hardly depends on the k-points, but in a metal its height does
def rise(at, name, height):
    """How much the energy changes from the first grid to the denser one, eV, up to a number that is the same for all pictures."""
    at = at.copy()
    attach(at, txt=f'dense_{name}.txt', charge=CHARGE, kpts={'size': DENSE, 'gamma': True})
    return at.get_potential_energy() - height
'''

DENSER = """

if DENSE != KPTS and (RESULTS['metal'] or not METALS_ONLY):
    ends, change = [('start', 0), ('pass', top)] + ([] if SETTINGS['equal'] else [('end', -1)]), []
    for n, (name, which) in enumerate(ends):
        progress(98 + 0.6 * n, 100, f'Energy at the {name} with {DENSE[0]} x {DENSE[1]} x {DENSE[2]} k-points')
        change.append(rise(images[which], name, RESULTS['barrier']['E'][which]))
    save(barrier=dict(RESULTS['barrier'], dense={'kpts': list(DENSE), 'pass': float(change[1] - change[0]),
                                                 'end': 0.0 if SETTINGS['equal'] else float(change[2] - change[0])}))
"""

STEPS = """STEPS = 60                                                    # of the chain, before and after the highest picture climbs
"""


def defaults(job):
    """The options with their values: (pictures between the ends, step aside, swing, learn the forces)."""
    o, x = (job['params'].get('options') or {}), job.get('extra') or {}
    crystal = x.get('kind') in ('vacancy', 'interstitial')
    return (
        int(o.get('pictures') or 5),
        bool(o.get('aside', x.get('kind') != 'vacancy')),
        bool(o.get('swing', True)) and crystal,
        bool(o.get('learn', True)),
    )


def learned(job):
    """Whether the forces are learned on the way."""
    return defaults(job)[3]


def imports(job):
    learn = learned(job)
    return [
        'from ase.build import minimize_rotation_and_translation',
        'from ase.calculators.singlepoint import SinglePointCalculator',
        'from ase.mep import NEB',
        'from ase.parallel import broadcast' if learn else 'from ase.mep.neb import NEBOptimizer',
    ]


def dense_grid(job):
    """The k-points for the last look at the heights: as dense as metals need. A molecule has none."""
    from .. import advisor
    from .. import structures as S

    p = job['params']
    if (job.get('extra') or {}).get('molecule'):
        return list(p['kpts'])
    at = S.from_dict(job['structure'])
    grid = advisor.kgrid(at.cell[:], advisor.spacing('standard', 'solid', True, 'barrier'), S.vacuum_axis(at))
    return [max(a, b) for a, b in zip(grid, p['kpts'])]


def barrier(p, s, o, f, c):
    from .gpaw import DOWNHILL, QUESTIONS, TIDY

    return compose(
        p,
        s,
        o,
        c['job'],
        QUESTIONS + TIDY if learned(c['job']) else DOWNHILL,
        SHARED,
        RISE_AGAIN if c['hyb'] else RISE,
    )


def search(learn, swing, symmetry):
    """The part of the script that finds the ends and the way between them. learn: a model does most of the steps; swing: also the vibrations at the start
    and on the pass; symmetry: see compose()."""
    ends, way, shake = (LEARNED_ENDS, LEARNED_WAY, LEARNED_SHAKE) if learn else (ENDS, WAY, SHAKE)
    return START + ends + BETWEEN + symmetry + RECORD + way + (shake if swing else '')


def compose(p, s, o, job, tools, symmetry, rise):
    """The script from its parts. tools: how the forces are asked for; symmetry: what the pictures have in common; rise: the look at the heights on a
    denser grid. These three depend on the program."""
    x = job.get('extra') or {}
    if not x.get('moves'):
        raise ValueError('a barrier needs a start and an end (use the page for hops of atoms)')
    pictures, aside, swing, learn = defaults(job)
    keep = {k: x.get(k) for k in ('kind', 'element', 'equal', 'vectors', 'charge', 'molecule')}
    text = (
        tools
        + f"""

MOVES = {{{', '.join(f'{int(i)}: {[round(float(v), 6) for v in d]}' for i, d in x['moves'].items())}}}          # atom: its way from the start to the end, Angstrom
CHARGE = {int(x.get('charge') or 0)}
PICTURES = {pictures}                                                  # between the two ends
{'' if learn else STEPS}ASIDE = {aside}                                               # let the atom leave the straight line
FMAX = {float(p['fmax']):g}                                                   # eV/Angstrom
SPIN = {bool(p.get('spin'))}
MOLECULE = {bool(x.get('molecule'))}                                              # turning or shifting all of it costs nothing
SHAKE = {swing}
DENSE = {tuple(dense_grid(job))}                                             # k-points for the last look at the heights
METALS_ONLY = {o.get('dense') != 'always'}
SETTINGS = {keep!r}
"""
    )
    text += search(learn, swing, symmetry)
    if o.get('dense') == 'never':
        return text
    return text + rise + DENSER
