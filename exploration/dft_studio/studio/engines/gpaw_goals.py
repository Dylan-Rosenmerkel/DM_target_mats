"""The parts of the GPAW scripts that answer the plain questions: ground state, relaxation, bands, density of states, size, optics, vibrations,
stiffness, surfaces, interfaces and defects. The other questions have modules of their own.

Every function gets the parameters of the job, the structure, the options, the functional and the script that the text goes into (gpaw_script.Script)."""

from .. import methods as M
from .. import own_calculations
from .. import structures as S
from ..accuracy import COLD, COLD_ONES, WARM
from ..grids import element_grid, reference_grid
from ..kinds import character
from . import gpaw_charges, gpaw_excited
from .gpaw_pieces import CELL, DOWNHILL, QUESTIONS, REVIVED, SITE_POTENTIALS, TIDY, atoms_text, gap_shift

SOC_SCF = """
# ---- spin-orbit coupling
progress(1, 2, 'Spin-orbit coupling')
es = spin_orbit(calc)                                         # on every k-point of the full grid
gap_soc = edges(es, calc.get_bz_k_points(), nel, fermi_level(calc), 1)
{jump}save(gap_scalar=gap, gap=gap_soc)
"""


def scf(p, s, o, f, c):
    t = c.ground(2 if c.soc else 1)
    if p['functional'] == 'GLLB-SC':
        t += """

# ---- the jump of the potential at the gap: the true GLLB-SC gap is the eigenvalue gap plus this
if not gap['metal']:
    homo, lumo = calc.get_homo_lumo()
    response = calc.hamiltonian.xc.response
    ks_gap, jump = response.calculate_discontinuity(response.calculate_discontinuity_potential(homo, lumo))
    gap.update(gap=gap['gap'] + float(jump), direct_gap=gap['direct_gap'] + float(jump))
    save(gap=gap, discontinuity_eV=float(jump))"""
    if o.get('density', True):
        t += '\n\n' + DENSITY.strip('\n') + '\n\n\n' + gpaw_charges.SCRIPT.strip('\n')
    if c.soc:
        jump = """if not (gap['metal'] or gap_soc['metal']):                     # the jump belongs to this gap as well
    gap_soc.update(gap=gap_soc['gap'] + float(jump), direct_gap=gap_soc['direct_gap'] + float(jump))
"""
        t += '\n\n' + SOC_SCF.replace('{jump}', jump if p['functional'] == 'GLLB-SC' else '').strip('\n')
    return t


CORRECTED = """atoms.calc = SumCalculator([atoms.calc, BasisStress(MISSING, atoms.get_volume())])
keep_symmetry(atoms)
"""


EMPTY = '''

class KeepEmpty(FixConstraint):
    """The empty space around a layer or a ribbon has no size of its own, so no force would hold it. Only the directions along which the
    crystal repeats (rows of the cell) take part in the relaxation of the cell."""

    def __init__(self, repeats):
        own = np.linalg.svd(repeats, full_matrices=False)[2]
        self.inside = own.T @ own

    def adjust_stress(self, atoms, stress):
        stress[:] = full_3x3_to_voigt_6_stress(self.inside @ voigt_6_to_full_3x3_stress(stress) @ self.inside)

    def adjust_cell(self, atoms, cell):
        now = atoms.cell[:]
        strain = np.linalg.solve(now, cell[:]) - np.eye(3)
        cell[:] = now @ (np.eye(3) + self.inside @ strain @ self.inside)

    def todict(self):
        return {'name': 'KeepEmpty', 'kwargs': {}}


atoms.set_constraint([*atoms.constraints, KeepEmpty(atoms.cell[REPEATS])])
'''


ATTACH = 'calc = attach(atoms)\n'


LEARNER = """real = atoms.copy()                                           # what DFT sees
calc = attach(real)
search = Search(from_dft(real), sorted(set(atoms.get_chemical_symbols())), FMAX, first)
"""
AGAIN = """real.positions = atoms.positions
if revived(real):
    search.forget()
    save(converged=search.rest(atoms, FMAX, tidy(real, calc), STEPS, record)[2])
"""


def learns(job):
    """Whether a relaxation learns the forces on the way. Not when the cell moves, and not for molecules unless asked."""
    p = job['params']
    if p.get('relax_cell'):
        return False
    wish = (p.get('options') or {}).get('learn')
    return character(S.from_dict(job['structure']))[0] != 'molecule' if wish is None else bool(wish)


def relax(p, s, o, f, c):
    cell = p.get('relax_cell')
    values, pressure, again = 'atoms.get_potential_energy(), atoms.get_forces()', '', ''
    if cell:
        empty, start = S.empty_axes(S.from_dict(s)), CORRECTED
        if empty:
            start += (
                EMPTY.replace('REPEATS', repr([i for i in range(3) if i not in empty])).strip('\n') + '\n'
            )
        way = "downhill(FrechetCellFilter(atoms), FMAX, STEPS, 'relax.log', record)"
        end = 'atoms.set_constraint()\ncalc = attach(atoms)\n'
        pressure = ", 'pressure_GPa': float(-np.trace(atoms.get_stress(voigt=False)) / 3 * 160.21766)"
    elif learns(c.job):
        start, way = (LEARNER, 'search.rest(atoms, FMAX, tidy(real, calc), STEPS, record)[2]')
        if character(S.from_dict(s))[0] == 'molecule':
            start = start.replace('FMAX, first)', 'FMAX, first, loose=True)')
        end = 'real.positions = atoms.positions\natoms = real\n'
        values = 'e, f'
        again = AGAIN if p.get('spin') else ''
    else:
        start, way, end = ATTACH, "downhill(atoms, FMAX, STEPS, 'relax.log', record)", ''
    return (
        (QUESTIONS + TIDY + (REVIVED.strip('\n') + '\n' if again else '') if learns(c.job) else DOWNHILL)
        + f"""

STEPS = {int(o.get('max_steps', 60))}                      # give up after this many
FMAX = {float(p['fmax']):g}                   # eV/Angstrom
"""
        + (CELL if cell else '')
        + f"""

# ---- move the atoms{' and the cell' if cell else ''} downhill until the largest force is below FMAX
{start}frames = []


def record({'e, f' if values == 'e, f' else ''}):
    energy, forces = {values}
    frames.append({{'cell': atoms.cell[:].tolist(), 'pos': atoms.get_scaled_positions(wrap=False).tolist(), 'e': float(energy),
                   'fmax': float(np.linalg.norm(forces, axis=1).max()){pressure}}})
    save(relax={{'symbols': atoms.get_chemical_symbols(), 'frames': frames, 'target': FMAX, 'cell': {bool(cell)}}}, energy_eV=frames[-1]['e'])
    progress(len(frames), STEPS, f"Relaxation step {{len(frames)}}: largest force {{frames[-1]['fmax']:.3f}} eV/A")


save(converged={way})
{again}
# ---- final electronic structure
{end}energy = atoms.get_potential_energy()
e, k = eigenvalues(calc)
save(energy_eV=float(energy), gap=edges(e, k, calc.get_number_of_electrons(), fermi_level(calc), 3 - calc.get_number_of_spins()))
"""
    )


DENSITY = '''

def grid(a, name, info=''):
    """Store a periodic 3D array for the viewer: Fourier-resampled to at most 48 points per edge, 32-bit floats in base64."""
    import base64
    n = [min(m, max(12, int(round(48 * L / max(atoms.cell.lengths()))) // 2 * 2)) for m, L in zip(a.shape, atoms.cell.lengths())]
    f = np.fft.fftn(a) / a.size
    for ax, (m, q) in enumerate(zip(a.shape, n)):
        if q < m:
            f = np.take(f, np.r_[0:(q + 1) // 2, m - q // 2:m], axis=ax)
    b = np.fft.ifftn(f).real * f.size
    GRIDS[name] = {'shape': list(b.shape), 'min': float(b.min()), 'max': float(b.max()), 'data': base64.b64encode(b.astype('<f4').tobytes()).decode(), 'info': info}
    if world.rank == 0:
        with open('grids.json', 'w') as h:
            json.dump(GRIDS, h)


# ---- the states at the gap for the 3D viewer
GRIDS = {}
if not gap['metal'] and nspin == 1:
    n = int(round(nel / 2))
    for name, band in (('vbm', n - 1), ('cbm', n)):
        ik = int(np.argmax(e[0, :, n - 1]) if name == 'vbm' else np.argmin(e[0, :, n]))
        grid(np.abs(calc.get_pseudo_wave_function(band=band, kpt=ik)) ** 2, name, ('Highest filled' if name == 'vbm' else 'Lowest empty') + ' state, probability density at k = ' + str(k[ik].round(3).tolist()))
'''


def bands(p, s, o, f, c):
    soc = c.soc
    return (
        c.ground(3 if soc else 2)
        + f"""

# ---- bands along the standard path between high-symmetry points, with the density kept fixed
progress(1, {3 if soc else 2}, 'Bands along the path')
path = atoms.cell.bandpath({S.path_arguments(S.from_dict(s), o.get('path'))}npoints={int(o.get('npoints') or (60 if c.hybrid else 120))})
x, ticks, labels = path.get_linear_kpoint_axis()
most = nel + (abs(calc.get_magnetic_moment()) if nspin == 2 else 0)      # electrons if both spin directions held as many as the fuller one
nshow = int(np.ceil(most / 2)) + {int(o.get('empty', 12))}                      # bands to converge and plot
b = calc.fixed_density(kpts=path.kpts, symmetry='off', nbands=nshow + {c.nsoc if soc else 6}, convergence={{'bands': nshow{' + ' + str(c.nsoc - 6) if soc else ''}}}, txt='bands.txt')
ep = np.array([[b.get_eigenvalues(kpt=i, spin=s)[:nshow] for i in range(len(path.kpts))] for s in range(nspin)])
gp = edges(ep, path.kpts, nel, fermi_level(calc), 3 - nspin)
# the same k-point in both runs must give the same energies; otherwise the fixed density lost part of the potential (known for some meta-GGAs)
g0, g1 = np.where(np.abs(k).sum(1) < 1e-6)[0], np.where(np.abs(path.kpts).sum(1) < 1e-6)[0]
drift = None
if len(g0) and len(g1):
    m = min(nshow, e.shape[2])
    once, again = e[:, g0[0], :m], ep[:, g1[0], :m]
    drift = float(np.abs(once - again)[once < np.atleast_1d(fermi_level(calc))[:, None]].max(initial=0))      # filled states
save(bands={{'x': x.tolist(), 'ticks': [[float(a), str(l)] for a, l in zip(ticks, labels)], 'e': ep.tolist(), 'kpts': path.kpts.tolist(), 'electrons_per_band': 3 - nspin}}, gap_path=gp, path_vs_scf_eV=drift)
"""
        + (
            """
# ---- the same with spin-orbit coupling
progress(2, 3, 'Spin-orbit coupling')
es = spin_orbit(b)[:, :, :2 * nshow]
gp, scalar = edges(es, path.kpts, nel, fermi_level(calc), 1), gp
save(bands_soc={'x': x.tolist(), 'e': es.tolist(), 'electrons_per_band': 1}, gap_path_scalar=scalar, gap_path=gp)
"""
            if soc
            else ''
        )
        + (
            ''
            if o.get('masses') is False
            else f"""
# ---- effective masses: energies on a small stencil around each band edge (curvature by finite differences)
if not gp['metal']:
    progress({2 if soc else 1}, {3 if soc else 2}, 'Effective masses')
    H = 0.015                                                 # step in k, 1/Angstrom
    X, Y, Z = np.eye(3)
    dirs = [X, Y, Z, X + Y, X + Z, Y + Z]
    offs = np.array([0 * X] + [s_ * d for d in dirs for s_ in (1, -1)]) * H
    frac = offs @ atoms.cell[:].T / (2 * np.pi)
    out = {{'h': H, 'order': 'centre, then +/- x, y, z, xy, xz, yz'}}
    filled = {'[int(round(nel))]' if soc else '[int(round(nel / 2))] if nspin == 1 else (ep[:, 0] < np.atleast_1d(fermi_level(calc))[:, None]).sum(axis=1).tolist()'}
    for edge in ('vbm', 'cbm'):
        m = calc.fixed_density(kpts=np.array(gp['k_' + edge]) + frac, symmetry='off', nbands=nshow + {c.nsoc if soc else 6}, convergence={{'bands': nshow{' + ' + str(c.nsoc - 6) if soc else ''}}}, txt='masses.txt')
        em = {'spin_orbit(m)' if soc else '[np.array([m.get_eigenvalues(kpt=i, spin=s) for i in range(len(offs))]) for s in range(nspin)]'}
        if edge == 'vbm':                                     # of the two spin directions, the one that the edge belongs to
            em, n = max(((x, n) for x, n in zip(em, filled) if n), key=lambda q: q[0][0, q[1] - 1])
            out[edge] = em[:, max(0, n - 6):n].tolist()
        else:
            em, n = min(zip(em, filled), key=lambda q: q[0][0, q[1]])
            out[edge] = em[:, n:n + 4].tolist()
    save(mass_stencil=out)
"""
        )
    )


DENSE = """

# ---- the empty states in the same potential. The electron cycle above only looked after the filled ones{why}
progress(1, 3, 'Empty states')
KPTS = {grid}
most = nel + (abs(calc.get_magnetic_moment()) if nspin == 2 else 0)      # electrons if both spin directions held as many as the fuller one
nshow = int(np.ceil(most / 2)) + {empty}                                 # bands that reach the end of the curve
calc = calc.fixed_density(kpts={{'size': KPTS, 'gamma': True}}, nbands=nshow + 6, convergence={{'bands': nshow}}, update_fermi_level=True, txt='states.txt')
e, k = eigenvalues(calc)
gap = edges(e, k, nel, fermi_level(calc), 3 - nspin)
save(gap=gap, nk_ibz=len(k))"""


def dos(p, s, o, f, c):
    above = float(o.get('emax') or 10)
    return (
        c.ground(3)
        + DENSE.format(
            grid=tuple(int(n) for n in p['kpts']),
            empty=M.empty_bands(s, above),
            why=', on every second\n# point of the grid: exact exchange is slow, and that part of it needs far fewer points'
            if c.hybrid
            else '',
        )
        + f"""

# ---- density of states, total and by element and orbital
progress(2, 3, 'Projecting the states onto atoms')
WIDTH = {float(o.get('width', 0.05)):g}                    # Gaussian broadening, eV
ref = gap['vbm'] if not gap['metal'] else np.max(fermi_level(calc))
if not hasattr(calc, 'comm'):                               # TB09 and GLLB-SC run in the older code inside GPAW, which lacks this name
    calc.comm = calc.world
kd = calc.wfs.kd
e_skn = calc.dos(shift_fermi_level=False).eig_skn[:, :, :nshow]
# from the lowest band to where the first of the bands computed ends: above that, some states would be missing
E = np.linspace(e.min() - 1, min(ref + {above:g}, e_skn[:, :, -1].min()), 1500)
FINE = [math.ceil(60 / n) if n > 1 else 1 for n in kd.N_c]  # the bands are drawn on a mesh that much finer than the k-points


def finer(y):
    '''One band on the finer mesh: smooth curves through the k-points (cubic, from four neighbours along each direction).'''
    y = y[kd.bz2ibz_k].reshape(kd.N_c)
    for axis, m in enumerate(FINE):
        if m > 1:
            t = (np.arange(m) + 0.5) / m
            c = np.array([-t + 2 * t**2 - t**3, 2 - 5 * t**2 + 3 * t**3, t + 4 * t**2 - 3 * t**3, t**3 - t**2]) / 2
            y = np.stack([np.roll(y, -j, axis) for j in (-1, 0, 1, 2)], axis=-1) @ c
            shape = list(y.shape[:3])
            shape[axis] *= m
            y = np.moveaxis(y, -1, axis + 1).reshape(shape)
    return y.ravel()


def density(s, weights):
    '''States per eV of spin s at the energies E, once for every entry of weights[name][k-point, band]; the name None counts each state once.'''
    step, points = E[1] - E[0], np.prod(np.multiply(kd.N_c, FINE))
    rim = math.ceil(6 * WIDTH / step)                       # bins beyond both ends, whose states reach into the curve
    bins = len(E) + 2 * rim
    out = {{name: np.zeros(bins) for name in weights}}
    for n in range(e_skn.shape[2]):
        x = (finer(e_skn[s][:, n]) - E[0]) / step + rim
        i = np.floor(x).astype(int)
        ok = (i >= 0) & (i < bins - 1)
        i, x = i[ok], (x - i)[ok]
        for name, w in weights.items():
            v = 1 if name is None else np.clip(finer(w[:, n]), 0, None)[ok]
            out[name] += np.bincount(i, v * (1 - x), bins) + np.bincount(i + 1, v * x, bins)
    bell = np.exp(-0.5 * (np.arange(-rim, rim + 1) * step / WIDTH) ** 2)
    bell /= bell.sum() * step * points
    return {{name: np.convolve(y, bell, 'valid') for name, y in out.items()}}


def inside(a, l):
    '''Charge with angular momentum l inside the PAW sphere of atom a, for every k-point, band and spin.

    Unlike the plain projections (raw_pdos), which refer to orbitals of the free atom and can add up to more than one electron
    per state, this is a share of the state: what is missing to 1 lies between the spheres.'''
    st, grid = calc.setups[a], calc.setups[a].data.rgd
    phi = [f for f, k_ in zip(st.data.phi_jg, st.l_j) if k_ == l]
    first = np.cumsum([0] + [2 * k_ + 1 for k_ in st.l_j])
    rows = [first[j] + m for j, k_ in enumerate(st.l_j) if k_ == l for m in range(2 * l + 1)]
    ball = grid.r_g < max(st.rcut_j)
    S = np.array([[grid.integrate(f * g * ball) / (4 * np.pi) for g in phi] for f in phi])
    kd, bd = calc.wfs.kd, calc.wfs.bd
    w = np.zeros((kd.nibzkpts, bd.nbands, kd.nspins))
    for q in calc.wfs.kpt_u:
        if a in q.projections:
            P = q.projections[a][:, rows]
            P = P.reshape(len(P), len(phi), 2 * l + 1)
            w[q.k, bd.get_slice(), q.s] = np.einsum('nim,ij,njm->n', P.conj(), S, P).real
    calc.world.sum(w)
    return w


share = {{}}
for a, sym in enumerate(atoms.get_chemical_symbols()):
    for l in sorted(set(calc.setups[a].l_j)):
        name = f"{{sym}} {{'spdf'[l]}}"
        share[name] = share.get(name, 0) + inside(a, l)
found = [density(s, {{None: None, **{{name: w[:, :, s] for name, w in share.items()}}}}) for s in range(nspin)]
total = [2 / nspin * f[None] for f in found]
parts = {{name: 2 / nspin * sum(f[name] for f in found) for name in share}}
parts = {{name: y for name, y in parts.items() if y.max() > 1e-6}}
# saved with the zero at the top of the filled bands (metals: at the Fermi level)
save(dos={{'e': (E - ref).tolist(), 'total': [t.tolist() for t in total], 'parts': {{k_: v.tolist() for k_, v in parts.items()}}, 'how': 'spheres', 'ref': float(ref)}})
"""
    )


def converge(p, s, o, f, c):
    ec = o.get('ecuts') or [round(p['ecut'] * x / 25) * 25 for x in (0.6, 0.8, 1.0, 1.2, 1.4)]
    k0 = [int(x) for x in p['kpts']]
    ks = o.get('kgrids') or sorted(
        {tuple(max(1, round(x * r)) if x > 1 else 1 for x in k0) for r in (0.5, 0.75, 1.0, 1.25, 1.5)}
    )
    return f"""
# ---- repeat the ground state with better settings until the answer stops moving
ECUTS = {[float(x) for x in ec]}
GRIDS = {[tuple(int(v) for v in x) for x in ks]}
out = {{'ecut': [], 'kpts': []}}
total = len(ECUTS) + len(GRIDS)


def point(**kw):
    calc = attach(atoms, **kw)
    energy = atoms.get_potential_energy() / len(atoms)
    e, k = eigenvalues(calc)
    g = edges(e, k, calc.get_number_of_electrons(), fermi_level(calc), 3 - calc.get_number_of_spins())
    return [float(energy), g['gap'], len(k)]


for i, ec in enumerate(ECUTS):
    progress(i, total, f'Cutoff {{ec:g}} eV')
    out['ecut'].append([ec] + point(mode=PW(ec)))
    save(converge=out)
for i, size in enumerate(GRIDS):
    progress(len(ECUTS) + i, total, 'k-points ' + ' x '.join(map(str, size)))
    out['kpts'].append([list(size)] + point(kpts={{'size': size, 'gamma': True}}))
    save(converge=out)
"""


def eos(p, s, o, f, c):
    first, moment, also = 'V, E = [], []', '', ''
    if p.get('spin'):
        first = 'V, E, M = [], [], []      # M: how large the moments of all atoms are together'
        moment = 'M.append(float(np.abs(calc.get_magnetic_moments()).sum()))\n    '
        also = ", 'moments': M"
    return f"""
# ---- energy against volume (all volumes use the same cutoff and k-points)
from ase.eos import EquationOfState
SCALES = np.linspace({1 - float(o.get('range', 0.04)):g}, {1 + float(o.get('range', 0.04)):g}, {int(o.get('npoints', 7))})      # of the lattice constant
start = atoms.copy()
{first}
for i, x in enumerate(SCALES):
    progress(i, len(SCALES), f'Lattice scaled by {{x:.3f}}')
    atoms = start.copy()
    atoms.set_cell(start.cell * x, scale_atoms=True)
    calc = attach(atoms)
    E.append(float(atoms.get_potential_energy()))
    V.append(float(atoms.get_volume()))
    {moment}save(eos={{'V': V, 'E': E{also}}}, metal=is_metal(calc))
v0, e0, b0 = EquationOfState(V, E, eos='birchmurnaghan').fit()
x0 = (v0 / start.get_volume()) ** (1 / 3)
save(eos={{'V': V, 'E': E{also}, 'V0': float(v0), 'E0': float(e0), 'B_GPa': float(b0 * 160.21766), 'scale': float(x0), 'cellpar': (np.array(start.cell.cellpar()) * [x0, x0, x0, 1, 1, 1]).tolist(),
          'inside': bool(min(V) < v0 < max(V)), 'natoms': len(start)}}, energy_eV=float(e0))
"""


def optics(p, s, o, f, c):
    q = [int(x) for x in (o.get('q_steps') or [])]
    eta, top = float(o.get('eta', 0.1)), float(o.get('omegamax', 60))
    # with 50 eV the dielectric constant comes out 3 % too large in Si and 2 % in AlP, with 100 eV it has settled within 0.1 %
    ecut = gpaw_excited.response_size(s, o, eta, top, mol=False, usual=100.0)[0]
    return (
        c.ground(2 + (1 if q else 0), forces=False)
        + f"""

# ---- response to an electric field: random-phase approximation with local fields
from gpaw.response.df import DielectricFunction
progress(1, {2 + (1 if q else 0)}, 'Dielectric function')
{gap_shift(o)}
ETA = {eta:g}                          # broadening, eV
calc.write('gs.gpw', 'all')                                   # the response code reads the ground state from a file, one copy per process
df = DielectricFunction('gs.gpw', frequencies={{'type': 'nonlinear', 'domega0': ETA / 2, 'omega2': 15.0, 'omegamax': {top:g}}}, eta=ETA, ecut={ecut:g},
                        eshift=SCISSOR, rate=ETA, txt='response.txt')     # rate: the free electrons of a metal fade like everything else
w = np.asarray(df.get_frequencies())
out = {{'w': w.tolist(), 'eta': ETA, 'scissor': SCISSOR, 'directions': {{}}}}
for axis in {['x'] if S.is_cubic(S.from_dict(s)) else ['x', 'y', 'z']}:
    nolf, eps = [np.asarray(v) for v in df.get_dielectric_function(q_c=[0, 0, 0], direction=axis)]
    out['directions'][axis] = {{'eps1': eps.real.tolist(), 'eps2': eps.imag.tolist(), 'elf': (-1 / eps).imag.tolist(), 'eps0_nolf': float(nolf[0].real)}}
save(optics=out)
"""
        + (
            f"""
# ---- loss function at finite momentum along the first reciprocal vector (multiples of the k-point spacing)
progress(2, 3, 'Loss function at finite momentum')
b1 = 2 * np.pi * np.linalg.inv(atoms.cell[:]).T[0]
qs = []
for n in {q}:
    q_c = np.array([n / KPTS[0], 0, 0])
    _, eps = [np.asarray(v) for v in df.get_dielectric_function(q_c=q_c)]
    qs.append({{'q_invA': float(np.linalg.norm(b1) * n / KPTS[0]), 'elf': (-1 / eps).imag.tolist()}})
    save(optics=dict(out, q=qs))
"""
            if q
            else ''
        )
    )


def phonons(p, s, o, f, c):
    n = [int(x) for x in (o.get('supercell') or [2, 2, 2])]
    return f"""
# ---- finite displacements: move one atom at a time in a supercell and read the forces on all the others
import phonopy
from phonopy.structure.atoms import PhonopyAtoms
SUPERCELL = {n}
moments = atoms.get_initial_magnetic_moments()
moments = moments if moments.any() else None                  # the supercells inherit them, and phonopy uses only symmetries that keep them
cell = PhonopyAtoms(symbols=atoms.get_chemical_symbols(), cell=atoms.cell[:], scaled_positions=atoms.get_scaled_positions(), masses=atoms.get_masses(), magnetic_moments=moments)
ph = phonopy.Phonopy(cell, np.diag(SUPERCELL), primitive_matrix='P')
ph.generate_displacements(distance={float(o.get('displacement', 0.02)):g})
cells = ph.supercells_with_displacements
size = tuple(max(1, int(np.ceil(k / n))) for k, n in zip(KPTS, SUPERCELL))   # the same k-point spacing in the larger cell
forces = []
for i, sc in enumerate(cells):
    progress(i, len(cells), f'Displacement {{i + 1}} of {{len(cells)}} ({{len(sc)}} atoms)')
    at = Atoms(sc.symbols, cell=sc.cell, scaled_positions=sc.scaled_positions, magmoms=sc.magnetic_moments, pbc=True)
    calc = attach(at, kpts={{'size': size, 'gamma': True}})
    f_ = at.get_forces()
    forces.append(f_ - f_.mean(axis=0))                       # remove the tiny net force left by the real-space grid
    save(phonon_forces={{'done': i + 1, 'total': len(cells), 'max_net_force': float(np.abs(f_.mean(axis=0)).max() * len(sc))}}, metal=is_metal(calc))
ph.forces = np.array(forces)
ph.produce_force_constants(calculate_full_force_constants=False)
ph.symmetrize_force_constants()
if world.rank == 0:
    ph.save('phonopy.yaml', settings={{'force_constants': True}})
save(phonons_ready=True, supercell=SUPERCELL)
"""


def elastic(p, s, o, f, c):
    pat = S.strains(S.from_dict(s))
    cubic = len(pat) == 2
    free = len(s['atoms']) > 1
    return f"""
# ---- strain the cell a little in each independent way and read the stress (stiffness = slope of stress against strain)
DELTA = {float(o.get('strain', 0.006)):g}                    # strain amplitude
PATTERNS = {pat}{' ' * 12}# Voigt numbers xx yy zz yz xz xy{' (cubic crystal: two are enough)' if cubic else ' (a layer: within its plane)' if len(pat) == 3 else ''}
start = atoms.copy()
out = {{'patterns': PATTERNS, 'delta': DELTA, 'stress': {{}}, 'cubic': {cubic}}}
n = 0
{'rested = True' + chr(10) if free else ''}for j in PATTERNS:
    for sign in (1, -1):
        progress(n, 2 * len(PATTERNS), f"Strain {{'xx yy zz yz xz xy'.split()[j]}} {{sign * DELTA:+.3f}}")
        e = np.zeros((3, 3))
        a, b = [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)][j]
        e[a, b] += sign * DELTA / 2
        e[b, a] += sign * DELTA / 2                           # xx: DELTA; shear: engineering strain DELTA
        atoms = start.copy()
        atoms.set_cell(start.cell[:] @ (np.eye(3) + e), scale_atoms=True)
        calc = attach(atoms)
        {'rested &= bool(Downhill(atoms, logfile=None).run(fmax=' + format(min(0.003, float(p['fmax'])), 'g') + ', steps=20))       # let the atoms follow the strain' if free else 'atoms.get_potential_energy()'}
        out['stress'][f'{{j}}{{"+" if sign > 0 else "-"}}'] = (atoms.get_stress() * 160.21766).tolist()   # GPa, Voigt order
        n += 1
        save(elastic_raw=out, metal=is_metal(calc){', relaxed=rested' if free else ''})
"""


AVERAGE = '''

def potential(at, calc):
    """Electrostatic energy of an electron averaged over the xy plane: heights z (Angstrom) and V(z) (eV)."""
    v = calc.get_electrostatic_potential().mean(axis=(0, 1))
    return np.arange(len(v)) * at.cell[2, 2] / len(v), v


def bulk_reference(at, kpts, txt):
    """Valence and conduction band edges of a bulk cell measured from its own average potential."""
    calc = attach(at, txt=txt, kpts={'size': kpts, 'gamma': True})
    at.get_potential_energy()
    e, k = eigenvalues(calc)
    g = edges(e, k, calc.get_number_of_electrons(), fermi_level(calc), 3 - calc.get_number_of_spins())
    v = float(calc.get_electrostatic_potential().mean())
    return dict(g, energy=float(at.get_potential_energy()), v_mean=v, vbm_rel=g.get('vbm', g['fermi']) - v, cbm_rel=g.get('cbm', g['fermi']) - v)
'''


def slab(p, s, o, f, c):
    x = c.job.get('extra') or {}
    rel = o.get('relax')
    if not x.get('bulk_reference'):
        raise ValueError('a surface calculation needs the bulk reference cell (use the slab builder)')
    grid = reference_grid(c.job, x['bulk_reference']['cell'])
    even = (x.get('info') or {}).get('even', True)
    return (
        (DOWNHILL.strip('\n') + '\n\n\n' if rel else '')
        + AVERAGE.strip('\n')
        + f"""


# ---- bulk crystal cut the same way: where its band edges are relative to its average potential
progress(0, 2, 'Bulk reference')
{atoms_text('bulk', x['bulk_reference'], M.initial_moments(x['bulk_reference'], p))}ref = bulk_reference(bulk, {grid}, 'bulk.txt')
save(bulk=ref)

# ---- the slab with empty space on both sides
progress(1, 2, 'Slab')
"""
        + (
            'calc = attach(atoms)\n'
            if even
            else 'atoms.pbc = (True, True, False)                               # two different sides: a dipole layer keeps them from feeling each other\n'
            "calc = attach(atoms, poissonsolver={'dipolelayer': 'xy'})\n"
        )
        + (
            f"save(relaxed=downhill(atoms, {float(p['fmax']):g}, 60, 'relax.log', at=(1, 2, 'Slab')))\n"
            if rel
            else ''
        )
        + """energy = atoms.get_potential_energy()
e, k = eigenvalues(calc)
g = edges(e, k, calc.get_number_of_electrons(), fermi_level(calc), 3 - calc.get_number_of_spins())
z, v = potential(atoms, calc)
save(energy_eV=float(energy), gap=g, profile={'z': z.tolist(), 'v': v.tolist(), 'atoms_z': atoms.positions[:, 2].tolist(), 'period': PERIOD, 'even': EVEN}, symbols=atoms.get_chemical_symbols(), positions=atoms.get_positions().tolist())
""".replace('PERIOD', repr(float(x['period']))).replace('EVEN', repr(even))
    )


def interface(p, s, o, f, c):
    x = c.job['extra']
    i = x['info']
    rel = o.get('relax')
    return (
        (DOWNHILL.strip('\n') + '\n\n\n' if rel else '')
        + AVERAGE.strip('\n')
        + f"""


# ---- the two strained bulk crystals: band edges relative to their own average potential
progress(0, 3, 'Bulk {x['nameA']}')
{atoms_text('bulk_a', x['refA'], M.initial_moments(x['refA'], p))}ref_a = bulk_reference(bulk_a, {reference_grid(c.job, x['refA']['cell'])}, 'bulk_a.txt')
save(bulk_a=ref_a)
progress(1, 3, 'Bulk {x['nameB']} (strained to match)')
{atoms_text('bulk_b', x['refB'], M.initial_moments(x['refB'], p))}ref_b = bulk_reference(bulk_b, {reference_grid(c.job, x['refB']['cell'])}, 'bulk_b.txt')
save(bulk_b=ref_b)

# ---- both materials in one periodic cell: how their average potentials line up
progress(2, 3, 'Interface cell')
{atoms_text('atoms', s, M.initial_moments(s, p))}calc = attach(atoms)
{f"save(relaxed=downhill(atoms, {float(p['fmax']):g}, 60, 'relax.log', at=(2, 3, 'Interface cell')))" + chr(10) if rel else ''}energy = atoms.get_potential_energy()
z, v = potential(atoms, calc)
save(energy_eV=float(energy), forces=atoms.get_forces().tolist(), profile={{'z': z.tolist(), 'v': v.tolist(), 'atoms_z': atoms.positions[:, 2].tolist(), 'periodA': {i['periodA']!r}, 'periodB': {i['periodB']!r}, 'zA': {i['zA']!r}, 'zB': {i['zB']!r}}},
     symbols=atoms.get_chemical_symbols(), positions=atoms.get_positions().tolist())
"""
    )


def defect(p, s, o, f, c):
    x = c.job['extra']
    q = [int(v) for v in x.get('charges') or [0]]
    q = sorted(set(q) | {0}, key=lambda v: (abs(v), v))
    ref = x.get('references') or {}
    n = 1 + len(q) + len(ref)
    return (
        (DOWNHILL if o.get('relax') else '')
        + f"""
CHARGES = {q}                             # charge states of the defect, units of +e
SITE = np.array({[round(float(v), 6) for v in x['site']]})      # where the defect is (fractions of the cell)

{SITE_POTENTIALS}

# ---- the perfect crystal in the same supercell
progress(0, {n}, 'Perfect crystal')
{atoms_text('host', x['host'], M.initial_moments(x['host'], p))}calc = attach(host, txt='host.txt')
e0 = host.get_potential_energy()
e, k = eigenvalues(calc)
nel = calc.get_number_of_electrons()
g = edges(e, k, nel, fermi_level(calc), 3 - calc.get_number_of_spins())
v0 = site_potentials(calc, host)
save(host=dict(g, energy=float(e0)))
#
# ---- the defect in each charge state
# host atom that sits at the same place as each atom of the defect cell, and its distance from the defect
from ase.geometry import find_mic
start = atoms.get_positions()
d = np.array([np.linalg.norm(find_mic(host.positions - r, atoms.cell)[0], axis=1) for r in start])
twin = d.argmin(axis=1)
same = (d.min(axis=1) < 0.5) & (atoms.numbers == host.numbers[twin])
far = np.linalg.norm(find_mic(start - SITE @ atoms.cell[:], atoms.cell)[0], axis=1)
use = same & (far > 0.8 * far[same].max())                    # the outer shell: where the crystal should look undisturbed
charges = {{}}
for i, q in enumerate(CHARGES):
    progress(1 + i, {n}, f'Defect with charge {{q:+d}}')
    calc = attach(atoms, charge=q, txt=f'defect_{{q:+d}}.txt')
""".replace('\n#\n', '\n\n')
        + (
            f"""    save(relaxed=downhill(atoms, {float(p['fmax']):g}, 60, f'relax_{{q:+d}}.log', at=(1 + i, {n}, f'Defect with charge {{q:+d}}')) and RESULTS.get('relaxed', True))
"""
            if o.get('relax')
            else ''
        )
        + """    energy = atoms.get_potential_energy()
    v = site_potentials(calc, atoms)
    e, k = eigenvalues(calc)
    ef = float(np.max(fermi_level(calc)))
    share = calc.get_k_point_weights()                        # level positions averaged over the whole zone
    near = [[float(x), float(o_)] for s_ in range(e.shape[0])
            for x, o_ in zip(share @ e[s_], share @ [calc.get_occupation_numbers(kpt=j, spin=s_, raw=True)[:e.shape[2]] for j in range(len(k))]) if abs(x - ef) < 4]
    charges[str(q)] = {'energy': float(energy), 'dV': float((v[use] - v0[twin[use]]).mean()), 'dV_spread': float((v[use] - v0[twin[use]]).std()), 'fermi': ef, 'levels': near, 'fmax': float(np.linalg.norm(atoms.get_forces(), axis=1).max()),
                       'moment': float(calc.get_magnetic_moment()), 'positions': atoms.get_scaled_positions().tolist()}
    save(charges=charges, nshell=int(use.sum()))
"""
        + (
            """
# ---- elemental crystals: reference for the energy of the atoms that were added or removed
mu = {}
"""
            + '\n'.join(
                f"""progress({1 + len(q) + i}, {n}, 'Reference crystal {el}')
{atoms_text('ref', r['structure'], M.MAGMOM if p.get('spin') and el in M.MAGMOM else None)}attach(ref, txt='ref_{el}.txt', kpts={{'size': {element_grid(r, c.hybrid)}, 'gamma': True}}, occupations=FermiDirac({(COLD if p['engine'] in COLD_ONES else WARM) if r.get('metal') else float(p['smearing'])}))
mu['{el}'] = float(ref.get_potential_energy() / len(ref))
save(mu=mu)"""
                for i, (el, r) in enumerate(ref.items())
            )
            + '\n'
            if ref
            else ''
        )
    )


def own(p, s, o, f, c):
    x = c.job['extra']
    more = ', earlier()' if own_calculations.read(x['source'])['earlier'] else ''
    return own_calculations.MAIN.replace('{options!r}', repr(x['options'])).replace('{more}', more)
