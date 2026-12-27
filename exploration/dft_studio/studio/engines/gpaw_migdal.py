"""GPAW job script for the goal "Migdal effect": how readily each nucleus shakes electrons loose when something strikes it.

A nucleus that starts to move with the speed v drags its field through the electrons. First-order perturbation theory in v, with the screened
field, gives the chance of the electronic energy w (atomic units, v small against w/k):

    dP/dw = v^2 S(w) / (3 pi w^4),    S(w) = pi sum_{i -> f} |<f| grad V_ion + grad V_induced(w) |i>|^2 delta(w - e_f + e_i)

The published formula (Knapen, Kozaczuk, Lin, PRL 127, 081805 (2021)) replaces the matrix element by a sum of squares over plane waves. That loses
the cancellation between them close to the nucleus and gives several times too much (exploration/physics/README.md, section 6). Here the field
is taken as a whole: a smooth potential on the grid, and the rest inside a sphere with GPAW's all-electron partial waves.

migdal() returns the part of calc.py that follows the shared header (see gpaw.py)."""

import math

from . import gpaw_inner
from .gpaw_excited import PLANE
from .gpaw_full import FULL, HYBRID
from .gpaw_pieces import gap_shift

TOP, SCREEN, ETA = (
    40,
    4.5,
    0.3,
)  # largest energy (eV), largest momentum that screens (1/A), broadening of the screening (eV)

BODY = '''
BOHR, HARTREE = 0.529177210903, 27.211386245988
if SCISSOR + max(0.0, gap['gap'] or 0.0) < 0.05:
    raise ValueError('This calculation needs a gap, and there is none here. If the material has one that this functional misses, give the true gap in the options.')

# ---- the same density on the full grid, with empty bands
nocc = int(round(nel / 2))
progress(1, 100, f'{BANDS} bands on the full grid')
full = calc.fixed_density(kpts={'size': KPTS, 'gamma': True}, symmetry='off', nbands=BANDS + max(6, BANDS // 10), convergence={'bands': BANDS}, txt='bands.txt')
full.write('bands.gpw', 'all')
del full
world.barrier()
calc = GPAW('bands.gpw', txt=None, communicator=serial_comm)                 # every process reads the states it needs from the file
wfs, volume = calc.wfs, atoms.get_volume() / BOHR**3
position = atoms.positions / BOHR
grid = calc.get_bz_k_points()
reciprocal = 2 * np.pi * np.linalg.inv(atoms.cell / BOHR).T
N = np.array(wfs.gd.N_c)
eps = np.array([calc.get_eigenvalues(kpt=i)[:BANDS] for i in range(len(grid))]) / HARTREE
eps[:, nocc:] += SCISSOR / HARTREE


# ---- the field of one ion: nucleus and core electrons, which move together
class Ion:
    """grad V of an ion. V is replaced by a smooth function inside `radius`; onsite[x, i, j] is what that misses, between partial waves."""

    def __init__(self, setup):
        d, g = setup.data, setup.data.rgd
        r = np.maximum(g.r_g, 1e-10)
        core = cumulative_trapezoid(d.nc_g * r**2, r, initial=0)             # core electrons inside r
        core *= d.Nc / core[-1] if d.Nc else 0
        self.electrons, self.outer, self.r, self.dr = core, d.Z - d.Nc, r, g.dr_g        # outer: electrons that respond, semicore included
        slope = (d.Z - core) / r**2                                          # dV/dr for an electron, V = -(Z - core)/r and so on
        cut = 0.9 * min(d.rcut_j)
        i = int(np.searchsorted(r, cut))
        near = slice(i - 6, i + 7)
        c = np.polyfit(r[near] - r[i], slope[near], 5)
        x = r[i]
        a = np.linalg.solve([[x, x**3, x**5], [1, 3 * x**2, 5 * x**4], [0, 6 * x, 20 * x**3]], [c[-1], c[-2], 2 * c[-3]])
        smooth = np.where(r < x, a[0] * r + a[1] * r**3 + a[2] * r**5, slope)
        self.rest = slope - smooth
        angular = [(j, l * l + m) for j, l in enumerate(d.l_j) for m in range(2 * l + 1)]
        G, inside = gaunt(max(max(d.l_j), 1)), r < 1.001 * max(d.rcut_j)
        self.onsite = np.zeros((3, len(angular), len(angular)))
        for a1, (j1, L1) in enumerate(angular):
            for a2, (j2, L2) in enumerate(angular):
                w = [G[L1, L2, L] for L in (3, 1, 2)]                        # x, y, z
                if np.any(w):
                    y = d.phi_jg[j1] * d.phi_jg[j2] * slope - d.phit_jg[j1] * d.phit_jg[j2] * smooth
                    self.onsite[:, a1, a2] = np.sqrt(4 * np.pi / 3) * np.array(w) * np.sum((y * r**2 * g.dr_g)[inside])

    def potential(self, k):
        """Fourier transform of the smooth potential."""
        table = np.linspace(0.02, k.max() * 1.001, 1500)
        t = table[:, None] * self.r[None]
        j1 = np.where(t > 1e-3, np.sin(t) / np.maximum(t, 1e-9) ** 2 - np.cos(t) / np.maximum(t, 1e-9), t / 3)
        charge = self.outer + table * (j1 @ ((self.electrons[-1] - self.electrons) * self.dr))
        charge -= table * (j1 @ (self.rest * self.r**2 * self.dr))
        return -4 * np.pi * np.interp(k, table, charge) / k**2


ions = {}
for a, s in enumerate(atoms.get_chemical_symbols()):
    ions.setdefault(s, Ion(wfs.setups[a]))
symbols = atoms.get_chemical_symbols()
data = ResponseGroundStateAdapter(calc).pawdatasets.by_atom

# ---- momenta: those that symmetry leaves
mapping, mesh = spglib.get_ir_reciprocal_mesh(KPTS, (atoms.cell[:], atoms.get_scaled_positions(), atoms.numbers), is_shift=[0, 0, 0])
momenta = np.unique(mapping)
index = np.stack(np.meshgrid(*[(np.arange(n) + n // 2) % n - n // 2 for n in N], indexing='ij'), -1).reshape(-1, 3)
STEP = 0.25 / HARTREE                                                        # width of an energy bin
bins = int(min((eps[:, -1].max() - eps[:, 0].min()), 1.6 * WMAX / HARTREE) / STEP) + 3
energy = STEP * np.arange(bins)
shake = {s: np.zeros(bins) for s in ions}                                    # S(w), averaged over the atoms of an element
usual = {s: np.zeros(bins) for s in ions}                                    # the published formula with the charge of the outer electrons


def states(i, bands):
    """Periodic parts on the grid, and the projections on the partial waves."""
    p = wfs.kpt_u[i]
    return np.array([wfs.pd.ifft(p.psit_nG[n], p.q) for n in bands]), [p.P_ani[a][bands] for a in range(len(atoms))]


for step, m in enumerate(momenta):
    progress(4 + 94 * step / len(momenta), 100, f'Momentum {step + 1} of {len(momenta)}')
    q = mesh[m] / np.array(KPTS)
    q -= np.floor(q + 1e-9)
    K = (index + q) @ reciprocal
    k = np.linalg.norm(K, axis=1)
    small, some = (k > 1e-6) & (k < SCREEN * BOHR), k > 1e-6                  # plane waves that screen, plane waves of the field
    coulomb = 4 * np.pi / k[small] ** 2
    field, density = [], []
    for a, s in enumerate(symbols):
        field.append((1j * K[some] * (ions[s].potential(k[some]) * np.exp(-1j * K[some] @ position[a]))[:, None]).conj() / volume)
        density.append(np.exp(-1j * K[small] @ position[a])[:, None, None] * calculate_pair_density_correction(K[small], pawdata=data[a]))
    size = small.sum() + 3 * len(atoms)
    A = np.zeros((bins, size, size), complex)                                # sum over transitions of |vector><vector|, by energy
    for i in range(world.rank, len(grid), world.size):
        j = int(np.argmin(np.abs((grid - grid[i] - q + 0.5) % 1 - 0.5).sum(axis=1)))
        shift = np.rint(grid[i] + q - grid[j]).astype(int)
        phase = np.exp(-2j * np.pi * (index @ (shift / N))).reshape(N)
        (u, P), (v, R) = states(i, range(nocc)), states(j, range(nocc, BANDS))
        v = v * phase
        vectors, where = [], []
        for n in range(nocc):
            pair = np.fft.fftn(u[n].conj()[None] * v, axes=(1, 2, 3)).reshape(len(v), -1) * (volume / N.prod())
            x = pair[:, small].copy()                                        # <n|exp(-iKr)|c>
            y = []
            for a, s in enumerate(symbols):
                x += (P[a][n].conj() @ density[a] @ R[a].T).T
                y.append(pair[:, some] @ field[a] + (P[a][n].conj() @ ions[s].onsite @ R[a].T).T)       # <n|grad V|c>
            vectors.append(np.concatenate([x, *y], axis=1))
            where.append(eps[j, nocc:] - eps[i, n])
        vectors, where = np.concatenate(vectors), np.concatenate(where) / STEP
        low = where.astype(int)
        for b in np.unique(low[low < bins - 1]):                             # shared between the two nearest bins
            t = vectors[low == b]
            f = (where[low == b] - b)[:, None]
            A[b] += (t * (1 - f)).T @ t.conj()
            A[b + 1] += (t * f).T @ t.conj()
    world.sum(A)
    A *= 2 / len(grid) / volume
    G, w = small.sum(), (mapping == m).mean()
    for b in range(world.rank + 1, bins, world.size):
        if energy[b] * HARTREE > WMAX or not A[b].any():
            continue
        z = energy[b] + 1j * ETA / HARTREE
        chi0 = np.tensordot(1 / (z - energy) - 1 / (z + energy), A, axes=(0, 0))
        inverse = np.linalg.inv(np.eye(G) - chi0[:G, :G] * coulomb)
        induced = coulomb[:, None] * (inverse @ chi0[:G, G:])                # the electrons answer to the field, and act on each other
        weight = np.concatenate([induced, np.eye(size - G)])
        exact = np.einsum('gi,gh,hi->i', weight.conj(), A[b], weight, optimize=True).real / STEP
        bare = np.eye(G) + coulomb[:, None] * (inverse @ chi0[:G, :G])
        diagonal = np.einsum('gi,gh,hi->i', bare.conj(), A[b][:G, :G], bare, optimize=True).real / STEP
        for a, s in enumerate(symbols):
            share = np.pi * volume * w / symbols.count(s)
            shake[s][b] += share * exact[3 * a:3 * a + 3].sum()
            usual[s][b] += share * ((4 * np.pi * CHARGE[s] / k[small]) ** 2 * diagonal).sum() / volume**2
for x in (*shake.values(), *usual.values()):
    world.sum(x)
last = int(min(WMAX / HARTREE / STEP, bins - 1))
save(migdal={'w': (energy[1:last] * HARTREE).tolist(), 'S': {s: x[1:last].tolist() for s, x in shake.items()}, 'usual': {s: x[1:last].tolist() for s, x in usual.items()},
             'charge': CHARGE, 'active': {s: float(i.outer) for s, i in ions.items()}, 'bands': BANDS, 'top': float((eps[:, -1] - eps[:, nocc - 1].max()).min() * HARTREE),
             'screen': SCREEN, 'momenta': len(momenta), 'step': STEP * HARTREE, 'scissor': SCISSOR})
'''


ALL_BANDS = "nbands=BANDS + max(6, BANDS // 10), convergence={'bands': BANDS}, txt='bands.txt')\n"
FILLED_FIRST = (
    "nbands=nocc + 4, convergence={'bands': nocc}, txt='bands.txt')\nfull_bands_of_hybrid(full, BANDS)\n"
)


def sizes(p, volume, electrons, atoms):
    """(bands, size of the response matrix, energies). Bands: filled ones and free electrons up to the highest energy. volume: cubic Angstrom."""
    o = p.get('options') or {}
    top = float(o.get('w_max') or TOP)
    free = volume / (6 * math.pi**2)
    bands = int(o.get('nbands') or electrons / 2 + 1.1 * free * ((top + 5) / PLANE) ** 1.5 + 4)
    return bands, int(free * float(o.get('k_screen') or SCREEN) ** 3) + 3 * atoms, int(1.6 * top / 0.25)


def seconds(at, p, npw, nv, nk):
    """Time on one core after the ground state: the bands on the full grid, every pair of k-points, the screening at every energy."""
    many, n, bins = sizes(p, at.get_volume(), 2 * nv, len(at))
    K = math.prod(p['kpts'])
    pairs = nk * K * nv * max(1, many - nv)
    wave = npw * math.log2(max(npw, 2))
    t = 2100 * K * many * wave
    t += pairs * (35 * wave + 8 * n**2) + nk * bins * (3 * n**3 + 2.5 * n**2 * bins)
    return t * 1e-9


def migdal(p, s, o, f, c):
    import numpy as np

    from .. import dm

    charge = {e: dm.outer_electrons(e) for e in dict.fromkeys(a[0] for a in s['atoms'])}
    volume = abs(np.linalg.det(np.array(s['cell'], float)))
    n = sizes(p, volume, sum(gpaw_inner.valence(f).get(a[0], 10) for a in s['atoms']), len(s['atoms']))[0]
    settings = (
        f'\n\n# ---- settings of the shake-off\nBANDS = {n}                                  # empty states included\n'
        f'WMAX = {float(o.get("w_max") or TOP):g}                                    # largest energy given to the electrons, eV\n'
        f'SCREEN = {float(o.get("k_screen") or SCREEN):g}                                  # plane waves that screen the ion, 1/Angstrom\n'
        f'ETA = {float(o.get("eta") or ETA):g}                                    # broadening of the screening, eV\n'
        f'CHARGE = {charge!r}                           # outer electrons of each element, for the comparison with the published formula\n'
        + gap_shift(o)
    )
    body = BODY
    if c.hybrid:  # the filled states on the full grid first: the exchange with them makes the empty ones
        settings = FULL + HYBRID + settings
        body = body.replace(ALL_BANDS, FILLED_FIRST)
    return c.ground('100', forces=False) + settings + body
