"""GPAW job script for a ribbon cut out of a single layer: the price of its edges, the order of the moments on them, and its bands with the share
of every state at the two edges. ribbons.py builds the ribbon and turns the numbers into an answer.

ribbon() returns the part of calc.py that follows the shared header (see gpaw.py)."""

from .. import advisor, ribbons
from .. import methods as M
from .. import structures as S

CASES = """
# ---- what the ribbon consists of: the endless layer it was cut from, and hydrogen gas
{layer}LAYER_KPTS = {kpts}
{gas}ROWS = {rows}                                                     # each row of the ribbon holds one cell of the layer
LOW, HIGH = {low}, {high}                     # atoms at the two edges
STEPS = {steps}
"""

REFERENCES = """
progress(0, STEPS, 'The endless layer')
calc = attach(layer, kpts={{'size': LAYER_KPTS, 'gamma': True}})
layer_energy = float(layer.get_potential_energy()){relax_layer}
path = layer.cell.bandpath({path}npoints=40)                  # its gap: the grid may miss the corner of the zone where graphene closes
count = calc.get_number_of_electrons()
show = int(np.ceil(count / 2 + abs(calc.get_magnetic_moment()) / 2)) + 2
line = calc.fixed_density(kpts=path.kpts, symmetry='off', nbands=show + 4, convergence={{'bands': show}}, txt='layer_bands.txt')
e = np.array([[line.get_eigenvalues(kpt=i, spin=s)[:show] for i in range(len(path.kpts))] for s in range(calc.get_number_of_spins())])
reference = {{'layer': layer_energy, 'gap': edges(e, path.kpts, count, fermi_level(calc), 3 - calc.get_number_of_spins())}}
save(ribbon={{'reference': reference}})
"""

GAS = """progress(1, STEPS, 'Hydrogen gas')
attach(gas, kpts={'size': (1, 1, 1), 'gamma': True}, occupations=FermiDirac(0.01), nbands=4)
downhill(gas, 0.02, 30, 'gas.log', at=(1, STEPS, 'Hydrogen gas'))
reference['H2'] = float(gas.get_potential_energy())
save(ribbon={'reference': reference})
"""

RUN = '''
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
    run = {{'order': name}}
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
    save(ribbon={{'reference': reference, 'runs': runs}})


START = {start}
{relax}{orders}
if best is None:
    raise ValueError('the electrons of the ribbon did not settle: try a larger smearing')
ground, calc, atoms = best
nel, nspin = calc.get_number_of_electrons(), calc.get_number_of_spins()
save(energy_eV=ground['energy'], gap=ground['gap'], nelectrons=float(nel), nk_ibz=len(calc.get_ibz_k_points()), forces=atoms.get_forces().tolist(),
     symbols=atoms.get_chemical_symbols(), positions=atoms.get_positions().tolist())
if nspin == 2:
    save(magnetic_moments=ground['moments'], total_moment=ground['total'])
'''

RELAX = """progress(2, STEPS, 'Relaxing the ribbon')
if START is not None:
    atoms.set_initial_magnetic_moments(START)
attach(atoms)
# without a line search: light atoms on stiff bonds, where it takes nearly twice as long
save(relaxed=downhill(atoms, {fmax:g}, {most}, 'relax.log', at=(2, STEPS, 'Ribbon'), search=False))
"""

BANDS = """
# ---- bands along the ribbon, and how much of every state lies in the outer fifth on either side
progress(STEPS - 1, STEPS, 'Bands along the ribbon')
path = np.zeros(({points}, 3))
path[:, 0] = np.linspace(0, 0.5, len(path))
nocc = int(np.ceil(nel / 2 + abs(ground.get('total', 0)) / 2))
nshow = nocc + {empty}
bands = calc.fixed_density(kpts=path, symmetry='off', nbands=nshow + max(6, 2 * nshow // 5), convergence={{'bands': nshow}}, txt='bands.txt')
FIRST = max(0, int(nel / 2) - {below})                                   # deeper bands are left out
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
save(gap_path=gp, ribbon={{'reference': reference, 'runs': runs, 'lowest': ground['order'], 'rims': [LOW, HIGH],
     'bands': {{'x': x, 'e': e, 'low': low, 'high': high, 'first': FIRST, 'fermi': float(calc.get_fermi_level())}}}})
progress(STEPS, STEPS, 'Done')
"""


def ribbon(p, s, o, f, c):
    from .gpaw import DOWNHILL, _atoms

    x = c['job'].get('extra') or {}
    if not x.get('layer'):
        raise ValueError('a ribbon needs the layer it was cut from (use the ribbon builder)')
    info = x['info']
    at = S.from_dict(s)
    low, high = ribbons.rim_atoms(at.get_chemical_symbols(), at.positions)
    relax, compare = o.get('relax', True), bool(o.get('edge_moments')) and not p.get('spin')
    start = ribbons.start_moments(s) if compare else M.initial_moments(s, p)
    names = ['opposite', 'parallel', 'none'] if compare else ['spins' if start else 'none']
    ways = {
        'opposite': 'START',
        'spins': 'START',
        'parallel': '[abs(m) for m in START]',
        'none': 'None',
    }
    orders = []
    for i, n in enumerate(names, 3):
        label = {'spins': 'The ribbon', 'none': 'Electrons in pairs' if compare else 'The ribbon'}
        orders.append(
            f'progress({i}, STEPS, {label.get(n, f"Moments of the two edges {n}")!r})\norder({n!r}, {ways[n]})'
        )
    gas = info['hydrogen'] > 0
    different = info['rims'][0] != info['rims'][1]
    text = (DOWNHILL.strip('\n') + '\n\n' if relax or gas else '') + CASES.format(
        layer=_atoms('layer', x['layer'], M.initial_moments(x['layer'], p)),
        kpts=advisor.reference_grid(c['job'], x['layer']['cell'], S.vacuum_axis(S.from_dict(x['layer']))),
        gas=(
            "gas = Atoms(['H'] * 2, pbc=True, cell=[8.0, 8.5, 9.0], positions=[[4.0, 4.25, 4.125], [4.0, 4.25, 4.875]])\n"
            if gas
            else ''
        ),
        rows=int(info['rows']),
        low=low,
        high=high,
        steps=4 + len(names),
    )
    text += REFERENCES.format(
        path=S.path_arguments(S.from_dict(x['layer'])),
        relax_layer=(
            f'\nif np.linalg.norm(layer.get_forces(), axis=1).max() > {float(p["fmax"]):g}:     # the inside of the ribbon will move the same way\n'
            f"    downhill(layer, {float(p['fmax']):g}, 40, 'layer.log', at=(0, STEPS, 'The endless layer'))\n"
            '    layer_energy = float(layer.get_potential_energy())'
            if relax and len(x['layer']['atoms']) > 1
            else ''
        ),
    )
    text += GAS if gas else ''
    if different:
        text += (
            '\n# The two edges differ and may carry opposite charges. Without the next lines the copies of the ribbon would feel their field\n'
            "atoms.pbc = (True, False, True)\nEXTRA['poissonsolver'] = {'dipolelayer': 'xz'}\n"
        )
    text += RUN.format(
        start=repr([round(float(m), 3) for m in start]) if start else 'None',
        relax=RELAX.format(fmax=float(p['fmax']), most=int(o.get('max_steps') or 60)) if relax else '',
        orders='\n'.join(orders),
    )
    return text + BANDS.format(points=int(o.get('npoints') or 61), empty=int(o.get('empty') or 10), below=30)
