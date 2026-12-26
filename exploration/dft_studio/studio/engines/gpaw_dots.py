"""GPAW job script for a quantum dot or a film of dots: its atoms relax, then its levels are compared with the bands of the crystal it was cut from.
dots.py builds the dot, dot_levels.py turns the numbers into an answer.

dots() returns the part of calc.py that follows the shared header (see gpaw.py)."""

from .. import advisor, dot_levels
from .. import methods as M
from .. import structures as S

CASES = """
# ---- the crystal that the dot was cut from, and the atoms of the dot: 0 inside, 1 at its surface, 2 those that close the surface
{crystal}CRYSTAL_KPTS = {kpts}
ZONES = np.array({zones})
RELAX, LEVELS = {relax!r}, {levels!r}
STEPS = {steps}


def describe(at, way, **kw):
    \"\"\"Attach a calculator. way: 'orbitals', atomic orbitals, two for each valence shell and one to polarise it (fast), or 'waves', plane waves (accurate).\"\"\"
    if way == 'orbitals':
        kw.update(mode='lcao', basis='dzp', h=0.2)
    return attach(at, **kw)

{potentials}

def by_element(calc, at, atoms_there):
    \"\"\"The mean of site_potentials() over these atoms, for each element.\"\"\"
    v, names = site_potentials(calc, at), np.array(at.get_chemical_symbols())
    return {{str(e): float(np.mean([v[a] for a in atoms_there if names[a] == e])) for e in sorted(set(names[atoms_there]))}}
"""

CRYSTAL = """
progress(0, STEPS, 'The crystal')
calc = describe(crystal, LEVELS, kpts={{'size': CRYSTAL_KPTS, 'gamma': True}}{free})
crystal.get_potential_energy()
count = calc.get_number_of_electrons()
show = int(np.ceil(count / 2 + abs(calc.get_magnetic_moment()) / 2)) + 4
path = crystal.cell.bandpath({path}npoints=60)                # the grid may miss the ends of the bands
line = calc.fixed_density(kpts=path.kpts, symmetry='off', nbands=show + 6, convergence={{'bands': show}}, txt='crystal_bands.txt')
(on_grid, k), spins = eigenvalues(calc), calc.get_number_of_spins()
e = [np.concatenate([on_grid[s, :, :show], [line.get_eigenvalues(kpt=i, spin=s)[:show] for i in range(len(path.kpts))]]) for s in range(spins)]
reference = {{'gap': edges(np.array(e), np.concatenate([k, path.kpts]), count, fermi_level(calc), 3 - spins),
             'potential': by_element(calc, crystal, np.arange(len(crystal)))}}
{soc}save(dots={{'crystal': reference}})
"""
CRYSTAL_SOC = """both = np.concatenate([spin_orbit(calc)[0][:, :2 * show], spin_orbit(line)[0][:, :2 * show]])[None]
reference['gap_soc'] = edges(both, np.zeros((both.shape[1], 3)), count, fermi_level(calc), 1)
"""

MOVE = """
progress(1, STEPS, 'Relaxing the dot')
describe(atoms, RELAX)
save(relaxed=downhill(atoms, {fmax:g}, {most}, 'relax.log', at=(1, STEPS, 'Dot')))
"""

STATES = '''
progress(2, STEPS, 'The levels of the dot')
# empty levels far above the gap settle slowly: with this limit their energies are good to 0.001 meV
calc = describe(atoms, LEVELS, nbands=-{spare}, convergence=dict(CONVERGENCE, bands=-{unsure}, eigenstates=1e-6){share})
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
    first, last = max(0, filled[s] - {below}), min(e.shape[2] - {unsure}, filled[s] + {above})
    states.append({{'first': first, 'filled': filled[s], 'e': e[s, zero(k), first:last].tolist(), 'zones': shares(calc, atoms, s, zero(k), list(range(first, last)))}})
found = {{'crystal': reference, 'levels': states, 'potential': by_element(calc, atoms, INSIDE)}}
save(dots=found)
'''

SOC_LEVELS = """
# ---- the same levels with spin-orbit coupling
split, every = spin_orbit(calc), calc.get_bz_k_points()       # at each momentum of the grid
save(gap_soc=edges(split, every, nel, fermi_level(calc), 1))
n = round(nel)
found['levels_soc'] = {{'first': max(0, n - {below}), 'filled': n, 'e': split[0, zero(every), max(0, n - {below}):n + {above}].tolist()}}
save(dots=found)
"""

LIGHT = """
# ---- which steps from a filled to an empty level light can drive: dipoles between the two (electron charge x Angstrom)
progress(3, STEPS, 'Light')
low, high = min(x['first'] for x in states), max(x['first'] + len(x['e']) for x in states)
jump = dipole_matrix_elements_from_calc(calc, low, high)      # [spin, state, state, direction]
found['dipoles'] = [{'square': np.round((jump[s, x['first'] - low:x['filled'] - low, x['filled'] - low:x['first'] + len(x['e']) - low] ** 2).sum(axis=2), 6).tolist()}
                    for s, x in enumerate(states)]
save(dots=found)
"""

BANDS = """
# ---- bands of the film: they are as wide as neighbouring dots share electrons
progress(3, STEPS, 'Bands of the film')
path = atoms.cell.bandpath({path}npoints={points})
low, high = min(filled) - {below}, max(filled) + {above}
film = calc.fixed_density(kpts=path.kpts, symmetry='off', nbands=high + {unsure}, convergence={{'bands': high}}, txt='bands.txt')
rows = np.array([[film.get_eigenvalues(kpt=i, spin=s)[:high] for i in range(len(path.kpts))] for s in range(nspin)])
x, ticks, names = path.get_linear_kpoint_axis()
found['bands'] = {{'x': (2 * np.pi * x).tolist(), 'ticks': [[float(2 * np.pi * v), n] for v, n in zip(ticks, names)], 'first': max(0, low), 'filled': filled,
                  'e': rows[:, :, max(0, low):].tolist()}}
save(gap_path=edges(rows, path.kpts, nel, fermi_level(calc), 3 - nspin), dots=found)
"""


def plan(job):
    """What the options of a run mean for this dot: {'relax' and 'levels': 'orbitals' or 'waves' (relax: '' for atoms that stay), 'empty'}."""
    p, info = job.get('params') or {}, (job.get('extra') or {}).get('info') or {}
    o, atoms = p.get('options') or {}, len(job['structure']['atoms'])
    levels, relax = o.get('levels') or 'auto', o.get('relax_in') or 'auto'
    exact = bool(p.get('functional') and M.functional_of(p).get('hybrid'))
    if levels == 'auto':
        levels = 'waves' if exact else dot_levels.usual(atoms)
    if relax == 'auto':
        relax = 'waves' if exact else 'orbitals'
    return {
        'relax': relax if o.get('relax', True) else '',
        'levels': levels,
        'empty': int(o.get('empty') or min(40, max(12, info.get('inner', atoms) // 3))),
    }


def crystal_grid(crystal):
    return tuple(advisor.kgrid(crystal, 0.25, S.vacuum_axis(crystal)))


def imports(imp, job):
    imp.insert(1, 'import itertools')
    imp.insert(imp.index('from ase import Atoms') + 1, 'from ase.data import covalent_radii')
    imp.append('from scipy.spatial import cKDTree')
    if job['extra']['info']['film'] == 'single':
        imp.insert(
            imp.index('from scipy.spatial import cKDTree'),
            'from gpaw.utilities.dipole import dipole_matrix_elements_from_calc',
        )


def dots(p, s, o, f, c):
    from .gpaw import DOWNHILL, SITE_POTENTIALS, _atoms

    job = c['job']
    x = job.get('extra') or {}
    if not x.get('crystal'):
        raise ValueError('a dot needs the crystal it was cut from (use the builder of the Interfaces page)')
    info, way = x['info'], plan(job)
    single, soc = info['film'] == 'single', bool(p.get('soc'))
    crystal = S.from_dict(x['crystal'])
    # moments that only the dot has must not go into the crystal: it starts with some only where its elements are magnetic
    magnet = p.get('spin') and (
        crystal.get_initial_magnetic_moments().any() or set(M.MAGMOM) & set(crystal.symbols)
    )
    moments = M.initial_moments(x['crystal'], {**p, 'unpaired': 0}) if magnet else None
    names = {'below': 40, 'above': way['empty'], 'unsure': 4}
    text = (DOWNHILL.strip('\n') + '\n\n' if way['relax'] else '') + CASES.format(
        crystal=_atoms('crystal', x['crystal'], moments),
        kpts=crystal_grid(crystal),
        zones=info['zones'],
        relax=way['relax'],
        levels=way['levels'],
        steps=4,
        potentials=SITE_POTENTIALS,
    )
    # where a dot is so small that every atom is at its surface, all of it stands for the inside
    text += 'INSIDE = np.flatnonzero(ZONES == min(ZONES))\n'
    free = ', occupations=FermiDirac(SMEARING)' if p.get('unpaired') else ''
    text += CRYSTAL.format(free=free, path=S.path_arguments(crystal), soc=CRYSTAL_SOC if soc else '')
    if way['relax']:
        text += MOVE.format(fmax=float(p['fmax']), most=int(o.get('max_steps') or 60))
    # GPAW cannot get the dipoles from atomic orbitals when each process has one of the two spin directions
    share = ", parallel={'kpt': 1}" if single and p.get('spin') and way['levels'] == 'orbitals' else ''
    text += STATES.format(spare=way['empty'] + 4, share=share, **names)
    if soc:
        text += SOC_LEVELS.format(**names)
    if single:
        text += LIGHT
    else:
        text += BANDS.format(
            path=S.path_arguments(S.from_dict(s)), points=int(o.get('npoints') or 60), **names
        )
    return text + "\nprogress(STEPS, STEPS, 'Done')\n"
