"""Texts that several GPAW scripts share: how a structure is written, the functions at the start of every script, ways to relax, and others.

Each is a part of a program: it runs in the folder of the job, not here."""


def _number(v):
    """Up to 12 decimals: GPAW loses the symmetries of a hexagonal cell that is written with 8."""
    head, tail = f'{float(v) + 0.0:.12f}'.split('.')
    return f'{head}.{tail.rstrip("0") or "0"}'


def rows_text(rows, ind='         '):
    return '[' + (',\n' + ind).join('[' + ', '.join(_number(v) for v in r) + ']' for r in rows) + ']'


def atoms_text(name, s, moments=None):
    """Lines that build the structure. moments: one for each atom, or {element: moment}."""
    sy = [a[0] for a in s['atoms']]
    runs = []
    for e in sy:  # ['Si', 'Si', 'O'] -> ['Si'] * 2 + ['O']
        if runs and runs[-1][0] == e:
            runs[-1][1] += 1
        else:
            runs.append([e, 1])
    t = ' + '.join(f"['{e}'] * {n}" if n > 1 else f"['{e}']" for e, n in runs)
    out = f'{name} = Atoms({t}, pbc=True,\n    cell={rows_text(s["cell"])},\n    scaled_positions={rows_text([a[1:4] for a in s["atoms"]])})\n'
    if moments:
        each = [moments.get(e, 0.0) for e in sy] if isinstance(moments, dict) else moments
        out += f'{name}.set_initial_magnetic_moments([{", ".join(f"{m:g}" for m in each)}])   # starting guess (Bohr magnetons)\n'
    return out


# The header has three parts. The built-in engine takes the first and the last from here (builtin_moves.py)
KEEP = '''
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
'''


CALCULATOR = '''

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
'''


LEVELS = '''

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
'''


EDGES = '''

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
'''


IS_METAL = '''

def is_metal(calc):
    """Whether a finished calculation found a metal. Metals need more k-points, and the results page checks that."""
    return edges(*eigenvalues(calc), calc.get_number_of_electrons(), fermi_level(calc), 3 - calc.get_number_of_spins())['metal']
'''


COMMON = KEEP + CALCULATOR + LEVELS + EDGES + IS_METAL


SOC = '''

def spin_orbit_states(calc):
    """GPAW's own object with the levels and how they are mixed."""
    kw = {'zora': True} if 'zora' in inspect.signature(soc_eigenstates).parameters else {}
    return soc_eigenstates(calc, **kw)


def spin_orbit(calc):
    """Bands with spin-orbit coupling, added after the self-consistent run (second variation). zora=True keeps the operator finite near heavy
    nuclei: without it GPAW's PbTe gap is wrong by 0.3 eV or more (exploration/physics/soc_zora.py). Older GPAW versions have no such option."""
    return np.asarray(spin_orbit_states(calc).eigenvalues())[None]
'''


# meta-GGAs and spin-orbit coupling. PbTe, InSb and Ge: LDA in place of PBE there moves the bands near the gap by 0.2 meV or less
SPHERE = '''

def spherical_potential():
    """Spin-orbit coupling asks for the potential inside the sphere of each atom, and GPAW has no such form of a meta-GGA. PBE stands in:
    so close to the nucleus its own field is all that counts."""
    from gpaw import spinorbit
    from gpaw.xc import XC as functional

    own = spinorbit.get_radial_potential_derivative
    spinorbit.get_radial_potential_derivative = lambda setup, xc, *more, **kw: own(setup, functional('PBE'), *more, **kw)


spherical_potential()
'''


FERMI = '''

def near_fermi(e, k, ef, nel, per_band, near=0.4):
    """The bands around the Fermi level (eV, measured from it): what a picture of the Fermi surface needs. None if no band crosses it."""
    e = e - np.atleast_1d(ef)[:, None, None]
    low, high = e.min(axis=1), e.max(axis=1)
    if not ((low < 0) & (high > 0)).any():
        return None
    n = np.flatnonzero(((low < near) & (high > -near)).any(axis=0))
    return {'grid': KPTS, 'k': np.round(k, 6).tolist(), 'e': np.round(e[:, :, n[0]:n[-1] + 1], 5).tolist(), 'first': int(n[0]), 'electrons_per_band': per_band, 'electrons': float(nel)}


def near_gap(e, k, ef, nel, per_band, each=4):
    """The filled and empty bands next to the gap (eV, measured from the highest filled state): what the bands in 3D need. None if there are none."""
    if len(e) == 1:
        filled = [int(round(nel / per_band))] if abs(nel / per_band - round(nel / per_band)) < 1e-3 else [0]
    else:
        n = (e < np.atleast_1d(ef)[:, None, None]).sum(axis=2)
        filled = [int(x) for x in n[:, 0]] if (n == n[:, :1]).all() else [0]
    first, last = max(0, min(filled) - each), min(e.shape[2] - 2, max(filled) + each)       # the highest bands are the least converged
    if min(filled) < 1 or last <= max(filled):
        return None
    top = max(x[:, n - 1].max() for x, n in zip(e, filled))
    return {'grid': KPTS, 'k': np.round(k, 6).tolist(), 'e': np.round(e[:, :, first:last] - top, 5).tolist(), 'first': first, 'filled': filled, 'electrons_per_band': per_band}
'''


GROUND = """
# ---- ground state
progress(0, {total}, 'Self-consistent ground state')
calc = attach(atoms)
energy = {energy}
nel = calc.get_number_of_electrons()
nspin = calc.get_number_of_spins()
e, k = eigenvalues(calc)
gap = edges(e, k, nel, fermi_level(calc), 3 - nspin)
save(energy_eV=float(energy), nelectrons=float(nel), gap=gap, nk_ibz=len(k){forces})
{moments}"""


DATASETS = """# GPAW ships PAW datasets made with LDA, PBE, revPBE, RPBE and GLLB-SC. This job uses the {name} datasets with the
# functional above: the core electrons stay frozen as {name} made them, the valence electrons feel the functional itself.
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


use_datasets('{name}')
"""


EXCHANGE = """# GPAW has no name for this functional but knows all its parts: it is {base} with another exchange
def use_exchange(old, new):
    from gpaw.xc import vdw

    make = vdw.LibXC
    vdw.LibXC = lambda name: make(name.replace(old, new))


use_exchange('{old}', '{new}')
"""


REVIVED = '''
def revived(at):
    """Every step starts from the electrons of the one before, so moments that vanish once stay away. Where all of them have, this starts once more from
    the moments that were given, as pw.x does. True if that lowers the energy: then the atoms have to go on."""
    parts, start = [at.calc], at.get_initial_magnetic_moments()
    if not start.any():
        return False
    for x in parts:                                           # the program may stand in a sum, with a van der Waals term or a part of the stress
        parts += getattr(getattr(x, 'mixer', None), 'calcs', [])
    calc = next(x for x in parts if hasattr(x, 'create_new_calculation'))
    if np.abs(calc.get_magnetic_moments()).max() > 0.05:
        return False
    before = at.get_potential_energy()
    for size in (1, 1e-3):                                    # the second start leads back, should the moments cost energy
        at.set_initial_magnetic_moments(size * start)
        calc.create_new_calculation(at)
        for x in parts:
            if x is not calc:
                x.results = {}
        change = at.get_potential_energy() - before
        if change < 0.001:
            break
    return change < -0.001
'''


DOWNHILL = (
    REVIVED
    + '''

def downhill(target, fmax, steps, log, each=None, at=None):
    """Move the atoms, and the cell when target is a FrechetCellFilter, until the largest force is below fmax; True when that worked.
    The search starts from the stiffness of the bonds (bonds.py), which takes a third to a half of the usual steps.
    each: called after every step. at: (done, total, label) for the progress display when there is no such function."""

    def show():
        f = np.linalg.norm(target.get_forces(), axis=1).max()
        progress(*at[:2], f'{at[2]}, relaxation step {mover.nsteps}: largest force {f:.3f} eV/A')

    for turn in range(2):
        mover = Downhill(target, logfile=log)
        if each or at:
            mover.attach(each or show)
        done = bool(mover.run(fmax=fmax, steps=steps))
        if turn or not revived(getattr(target, 'atoms', target)):
            return done
'''
)


QUESTIONS = '''
# ---- DFT answers questions, a model learns from the answers and does the steps between them (learned_search.py)
def first(f):
    """The model lives in the first process, which tells all others what comes out."""
    return broadcast(f() if world.rank == 0 else None, 0)


def from_dft(real):
    """Answers the questions of the search: energy and forces, starting from the electron density of the last answer."""

    def ask(at):
        real.positions = at.positions
        return float(real.get_potential_energy()), real.get_forces()

    return ask
'''


TIDY = '''

def tidy(at, calc):
    """Averages forces over the symmetries that GPAW works with, screw axes included, so that no step breaks them."""
    at.get_potential_energy()                                 # GPAW looks for them when it starts
    found = calc.dft.ibzwfs.ibz.symmetries
    return even(at.cell[:], found.rotation_scc, found.atommap_sa)


'''


BASIS_STRESS = '''

class BasisStress(Calculator):
    """The part of the stress that is lost with a finite cutoff. A larger cell holds more plane waves, which lowers the energy, but the
    stress of GPAW counts a fixed set. Without this term cells shrink: cubic BN by 7 % in length at 350 eV.
    missing: stress at a much higher cutoff minus the stress at this one, eV/A^3, in Voigt order, for a cell of this volume. It is a tensor:
    in layered crystals the part across the layers differs, and an average would put the layers several per cent too far apart."""

    implemented_properties = ['energy', 'forces', 'stress']

    def __init__(self, missing, volume):
        super().__init__()
        self.whole = np.array(missing) * volume

    def calculate(self, atoms=None, properties=('energy',), system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        self.results = {'energy': 0.0, 'forces': np.zeros((len(atoms), 3)), 'stress': self.whole / atoms.get_volume()}
'''


SAME_SYMMETRY = '''

def keep_symmetry(at):
    """Hold the symmetry of `at` while it moves: rounding errors must not lower it. Atoms with different moments count as different atoms,
    since the order of the moments may stretch the crystal along a direction that the atoms alone do not single out."""
    each = list(zip(at.numbers.tolist(), at.get_initial_magnetic_moments().round(3).tolist()))
    marked = at.copy()
    marked.numbers = [1 + sorted(set(each)).index(x) for x in each]
    rule = FixSymmetry(marked, symprec=1e-3)                  # this also takes out the rounding errors that are there already
    at.set_cell(marked.cell)
    at.positions = marked.positions
    at.set_constraint(rule)
'''


MISSING_STRESS = """

# ---- the stress that this cutoff misses, from one calculation with a much higher one
MOST = max(1.5 * ECUT, min(2.2 * ECUT, 1000))
progress(0, STEPS, f'Stress at {MOST:.0f} eV, to correct the one at {ECUT:.0f} eV')
fine = atoms.copy()
attach(fine, mode=PW(MOST))
fine = fine.get_stress()
progress(0, STEPS, f'Stress at {ECUT:.0f} eV')
attach(atoms)
MISSING = fine - atoms.get_stress()
save(basis_stress_GPa=(MISSING * 160.21766).tolist())
"""


CELL = BASIS_STRESS + SAME_SYMMETRY + MISSING_STRESS


SITE_POTENTIALS = '''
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
'''


CLOSED = """
if SCISSOR and gap['metal']:
    raise ValueError('This functional closes the gap, so the empty bands cannot be moved up. Use one made for gaps (TB09, HSE06), or leave the true gap out.')"""


def gap_shift(o):
    """Lines of a job script that set how far the empty bands move: a number, or whatever brings the computed gap to the true one."""
    if o.get('scissor') in (None, '') and o.get('gap_target'):
        return f"SCISSOR = max(0.0, {float(o['gap_target']):g} - max(0.0, gap['gap'] or 0.0))    # eV added to every empty band, so that the gap becomes {float(o['gap_target']):g} eV{CLOSED}"
    shift = float(o.get('scissor') or 0)
    return f'SCISSOR = {shift:g}                      # eV added to every empty band (to correct the gap){CLOSED if shift else ""}'
