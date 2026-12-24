"""GPAW job script for the goal "Barrier of a hop": the lowest pass between two places of an atom.

Both ends are relaxed first. Then a chain of pictures of the crystal leads from one to the other (nudged elastic band, Henkelman and Jonsson 2000):
every picture slides down, but only at right angles to the chain. When the chain has nearly settled, its highest picture climbs up along it to the
top of the pass (Henkelman, Uberuaga and Jonsson 2000). At the end the moving atom is shaken at the start and on the pass, which gives the rate at
which it tries and shows whether the pass leads down on two sides only. In metals the energies of the start and the pass are computed once more on a
denser k-point grid, which changes the height of the pass but hardly the way.

barrier() returns the part of calc.py that follows the shared header (see gpaw.py)."""

BODY = '''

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


for climb, limit, first, last in ((False, max(3 * FMAX, 0.15), 10, 50), (True, max(FMAX, 0.03), 50, 80 if SHAKE else 98)):
    chain = Chain(images, method='improvedtangent', climb=climb, k=0.1)
    mover_ = NEBOptimizer(chain, logfile='path.log')
    worst, kept = [], []

    def show(chain=chain, kept=kept, limit=limit, first=first, last=last, climb=climb):
        now = chain.get_residual()
        worst.append(now)
        kept[:] = [chain.get_positions()]
        E = record(chain)
        done = 0 if now >= worst[0] else min(1, np.log(worst[0] / now) / np.log(max(worst[0] / limit, 1.001)))
        progress(round(first + (last - first) * done), 100, f"{'The highest picture climbs' if climb else 'The path settles'}: {E.max():.3f} eV above the start, largest force {now:.2f} eV/A")

    mover_.attach(show)
    mover_.run(fmax=limit, steps=STEPS)                       # it reports success also when the steps run out, and leaves its last trial behind
    if kept and chain.get_residual() > limit:
        chain.set_positions(kept[0])
        chain.get_forces()
    settled = bool(chain.get_residual() <= limit)             # all pictures count, so the second round decides
E = record(chain, int(1 + np.argmax([at.get_potential_energy() for at in images[1:-1]])))
top = RESULTS['barrier']['climbed']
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

DENSER = """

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
"""

IMPORTS = [
    'from ase.build import minimize_rotation_and_translation',
    'from ase.calculators.singlepoint import SinglePointCalculator',
    'from ase.mep import NEB',
    'from ase.mep.neb import NEBOptimizer',
]


def defaults(job):
    """The options with their values: (pictures between the ends, step aside, swing)."""
    o, x = (job['params'].get('options') or {}), job.get('extra') or {}
    crystal = x.get('kind') in ('vacancy', 'interstitial')
    return (
        int(o.get('pictures') or 5),
        bool(o.get('aside', x.get('kind') != 'vacancy')),
        bool(o.get('swing', True)) and crystal,
    )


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
    from .gpaw import DOWNHILL

    x = c['job'].get('extra') or {}
    if not x.get('moves'):
        raise ValueError('a barrier needs a start and an end (use the page for hops of atoms)')
    pictures, aside, swing = defaults(c['job'])
    keep = {k: x.get(k) for k in ('kind', 'element', 'equal', 'vectors', 'charge', 'molecule')}
    text = (
        DOWNHILL
        + f"""

MOVES = {{{', '.join(f'{int(i)}: {[round(float(v), 6) for v in d]}' for i, d in x['moves'].items())}}}          # atom: its way from the start to the end, Angstrom
CHARGE = {int(x.get('charge') or 0)}
PICTURES = {pictures}                                                  # between the two ends
STEPS = 60                                                    # of the chain, before and after the highest picture climbs
ASIDE = {aside}                                               # let the atom leave the straight line
FMAX = {float(p['fmax']):g}                                                   # eV/Angstrom
SPIN = {bool(p.get('spin'))}
MOLECULE = {bool(x.get('molecule'))}                                              # turning or shifting all of it costs nothing
SHAKE = {swing}
DENSE = {tuple(dense_grid(c['job']))}                                             # k-points for the last look at the heights
METALS_ONLY = {o.get('dense') != 'always'}
SETTINGS = {keep!r}
"""
        + BODY
    )
    return text + (SHAKE if swing else '') + (DENSER if o.get('dense') != 'never' else '')
