"""GPAW job script for the goal "Conductivity and Seebeck": the numbers that decide how charge moves through a crystal.

Transport needs energies and velocities on a mesh far denser than a density needs. The script does not fit the bands. At every k-point of the
electron cycle it keeps the lowest BANDS states and solves the Hamiltonian of a nearby momentum k+q in the basis exp(iqr) psi_n(k):

    H(q) = <psi_m| exp(-iqr) H(k+q) exp(iqr) |psi_n>,    S(q) likewise,    v = c+ (dH/dq - E dS/dq) c

Only the kinetic energy and the projectors of the PAW method depend on q, so both matrices are cheap and exact. The energies are upper bounds and
converge with BANDS (silicon, 8x8x8 points, 65 bands: 1 meV). Bands cross as they should, and spin-orbit coupling comes in without approximation
beyond the usual one (from the partial waves).

What is done with these bands, the mesh and the counting, stands in planewave/flow.py: the built-in engine counts in the same way.

transport() returns the part of calc.py that follows the shared header (see gpaw.py)."""

import math

import numpy as np

from .. import structures as S
from .gpaw_full import FULL

TOP = 80  # eV: highest state of the basis
SPACING = 0.04  # 1/bohr: first mesh. Going to 0.02 changes the masses of silicon at 300 K by less than 0.2 %
START = 0.1  # 1/bohr: so far a point of the mesh may speak for its surroundings
WINDOW = 1.0  # eV: energies kept beyond an edge
BOHR = 0.529177210903

BODY = '''
BOHR, HARTREE = 0.529177210903, 27.211386245988
volume = atoms.get_volume() / BOHR**3


def keep_states(n):
    """The lowest n states at every k-point. Every process needs all of them: they meet in the folder states."""
    global BANDS, wfs
    BANDS = n
    progress(1, 100, f'{n} states at every k-point')
    full_bands(calc, n)
    wfs = calc.wfs
    os.makedirs('states', exist_ok=True)
    for kpt in wfs.kpt_u:
        waves = np.asarray(kpt.psit_nG[:n]) * np.sqrt(volume) / np.prod(wfs.gd.N_c)            # plane-wave coefficients
        np.savez(f'states/{kpt.k}-{kpt.s}.npz', u=waves, K=wfs.pd.get_reciprocal_vectors(q=kpt.q, add_q=True), e=np.asarray(kpt.eps_n[:n]))
    world.barrier()


keep_states(BANDS)
position, reciprocal = atoms.positions / BOHR, 2 * np.pi * np.linalg.inv(atoms.cell / BOHR).T
KPTS = np.array(KPTS)
new = getattr(getattr(calc, 'dft', None), 'potential', None) is not None      # GPAW runs some functionals with its older code, which packs these matrices
dH = {a: [np.asarray(x).real for x in calc.dft.potential.dH_asii[a]] if new else [unpack_hermitian(np.asarray(x)) for x in calc.hamiltonian.dH_asp[a]] for a in range(len(atoms))}
tau = getattr(calc.dft.potential, 'dedtaut_sR', None) if new else None       # meta-GGA: the potential that acts on the kinetic-energy density
tau = None if tau is None else np.asarray(tau.data)
start = wfs.kd.ibzk_kc
pauli = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])


# ---- the projectors of the PAW method at any momentum
def transform(spline):
    """Radial Fourier transform 4 pi int r^2 j_l(kr) r^l p(r) dr, as a function."""
    l, r = spline.get_angular_momentum_number(), np.linspace(0, spline.get_cutoff(), 1500)
    k = np.linspace(0, 1.3 * np.sqrt(2 * ECUT / HARTREE) + 1, 900)
    y = 4 * np.pi * simpson(spherical_jn(l, k[:, None] * r) * r ** (l + 2) * spline.map(r), x=r)
    return l, CubicSpline(k, y)


radial = {}
for a, setup in enumerate(wfs.setups):
    radial.setdefault(setup.symbol, [transform(p) for p in setup.pt_j])


def projectors(a, K):
    """<exp(iKr)|projector> for every projector of atom a: [plane wave, projector]."""
    k = np.linalg.norm(K, axis=1)
    out = [(-1j) ** l * f(k) * spherical(l * l + m, K / np.maximum(k, 1e-12)[:, None]) for l, f in radial[wfs.setups[a].symbol] for m in range(2 * l + 1)]
    return np.array(out).T * np.exp(-1j * K @ position[a])[:, None]


def spherical(L, n):
    """Real spherical harmonics up to l = 3 in the order of GPAW, for unit vectors n."""
    x, y, z = n.T
    zero = (np.abs(n).sum(axis=1) > 0) * 1.0                                 # at K = 0 only l = 0 counts
    c = np.sqrt(1 / np.pi)
    return [0.5 * c + 0 * x, np.sqrt(0.75) * c * y, np.sqrt(0.75) * c * z, np.sqrt(0.75) * c * x,
            np.sqrt(3.75) * c * x * y, np.sqrt(3.75) * c * y * z, np.sqrt(5 / 16) * c * (3 * z * z - zero), np.sqrt(3.75) * c * x * z, np.sqrt(15 / 16) * c * (x * x - y * y),
            np.sqrt(35 / 32) * c * y * (3 * x * x - y * y), np.sqrt(105 / 4) * c * x * y * z, np.sqrt(21 / 32) * c * y * (5 * z * z - zero), np.sqrt(7 / 16) * c * z * (5 * z * z - 3 * zero),
            np.sqrt(21 / 32) * c * x * (5 * z * z - zero), np.sqrt(105 / 16) * c * z * (x * x - y * y), np.sqrt(35 / 32) * c * x * (x * x - 3 * y * y)][L]


ORDER = 4
POWERS = [(i, j, n - i - j) for n in range(ORDER + 1) for i in range(n + 1) for j in range(n + 1 - i)]


def monomials(q):
    """Products x^i y^j z^k up to fourth order, their three slopes and six second derivatives (order PAIRS): [1 + 3 + 6, point, power]."""
    p = np.array([np.ones_like(q), q, q**2, q**3, q**4])                     # [power, point, direction]
    d1 = np.array([0 * q] + [n * p[n - 1] for n in range(1, ORDER + 1)])
    d2 = np.array([0 * q] + [n * d1[n - 1] for n in range(1, ORDER + 1)])
    out = []
    for order in [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (2, 0, 0), (0, 2, 0), (0, 0, 2), (0, 1, 1), (1, 0, 1), (1, 1, 0)]:
        x, y, z = ((p, d1, d2)[n] for n in order)
        out.append([x[i, :, 0] * y[j, :, 1] * z[k, :, 2] for i, j, k in POWERS])
    return np.array(out).transpose(0, 2, 1)


class Near:
    """Energies and velocities around one k-point of the electron cycle, for one spin direction (or both, with spin-orbit coupling)."""

    def __init__(self, i, spin, target=None):
        """target: a single step, for which nothing is approximated but the number of states."""
        with np.load(f'states/{i}-{spin}.npz') as state:
            u, K, levels = state['u'], state['K'], state['e']
        corner = np.abs(CELL).max(axis=0) * 1.01
        q = np.array(np.meshgrid(*[np.linspace(-1, 1, 5) if x > 0 else [0] for x in corner])).reshape(3, -1).T * corner
        if target is not None:
            q = np.array([0 * target, target])                               # through these two points the polynomials are exact
        fit = np.linalg.pinv(monomials(q)[0])
        # exp(-iq R) of an atom at R cancels in H and S. Left in, it would be the hardest part to fit: in a long cell it turns several times
        p = [np.array([u.conj() @ projectors(a, K + x) * np.exp(1j * x @ position[a]) for x in q]) / np.sqrt(volume) for a in range(len(atoms))]     # [q, state, projector]
        self.p = [np.tensordot(fit, x, axes=(1, 0)) for x in p]              # as polynomials in q
        self.e, self.overlap = np.diag(levels).astype(complex), u.conj() @ u.T
        self.slope, self.one = np.array([(u.conj() * K[:, v]) @ u.T for v in range(3)]), np.eye(BANDS, dtype=complex)
        if tau is not None:                                                  # meta-GGA: an extra kinetic energy, tau in place of 1
            G = np.rint((K - start[i] @ reciprocal) @ np.linalg.inv(reciprocal)).astype(int) % tau.shape[1:]
            waves = np.zeros((4, BANDS, *tau.shape[1:]), complex)
            waves[(slice(None), slice(None), *G.T)] = [u, *(u * x for x in K.T)]
            waves = (np.fft.ifftn(waves, axes=(2, 3, 4)) * np.sqrt(tau[0].size)).reshape(4, BANDS, -1)
            left = waves[0].conj() * tau[spin].ravel()
            slope = np.array([left @ w.T for w in waves[1:]])
            self.overlap, self.slope = self.overlap + left @ waves[0].T, self.slope + (slope + slope.conj().swapaxes(1, 2)) / 2
        self.dH, self.dO = [dH[a][spin].astype(complex) for a in range(len(atoms))], [s.dO_ii.astype(complex) for s in wfs.setups]
        if target is None:
            self.shrink()

    def shrink(self):
        """Fewer basis states: those that the bands in the window use at the corners, faces and the centre of the cell."""
        global SOC
        with_spin, SOC = SOC, False
        e, c = self.solve(CELL, vectors=True)
        SOC = with_spin
        # every lower band too: a basis without them would show false states in between
        c = np.concatenate([x[:, y < window.high + 0.12] for x, y in zip(c, e)], axis=1)
        s, x = np.linalg.eigh(c @ c.conj().T)
        x = x[:, s > 1e-5]
        T = x.conj().T
        self.p = [T @ p for p in self.p]
        self.e, self.overlap, self.slope, self.one = T @ self.e @ x, T @ self.overlap @ x, T @ self.slope @ x, T @ x

    def operators(self):
        """The strengths of the projectors in H and S, in the space of both spins if they are coupled."""
        for a, (d, o) in enumerate(zip(self.dH, self.dO)):
            if SOC:
                d, o = np.kron(np.eye(2), d) + sum(np.kron(s, x) for s, x in zip(pauli, coupling[a])), np.kron(np.eye(2), o)
            yield d, o

    def matrices(self, q):
        """H and S with their slopes [1 + 3, point, state, state], and the projections with their derivatives [1 + 3 + 6, point, state, projector]."""
        n, m = len(self.e), monomials(q)
        H, S = np.zeros((4, len(q), n, n), complex), np.zeros((4, len(q), n, n), complex)
        H[0] = self.e + np.tensordot(q, self.slope, axes=(1, 0)) + (q**2).sum(axis=1)[:, None, None] / 2 * self.overlap
        S[0] = self.one
        for v in range(3):
            H[1 + v] = self.slope[v] + q[:, v, None, None] * self.overlap
        for p, d, o in zip(self.p, self.dH, self.dO):                        # e contains the projectors at q = 0
            H[0] -= p[0] @ d @ dagger(p[0])
            S[0] -= p[0] @ o @ dagger(p[0])
        P = [np.tensordot(m, p, axes=(2, 0)) for p in self.p]
        if SOC:
            H, S, P = np.kron(np.eye(2), H), np.kron(np.eye(2), S), [np.kron(np.eye(2), x) for x in P]
        for x, (d, o) in zip(P, self.operators()):
            T = dagger(x[0])
            for M, D in ((H, d), (S, o)):
                M[0] += x[0] @ D @ T
                for v in range(3):
                    y = x[1 + v] @ D @ T
                    M[1 + v] += y + dagger(y)
        return H, S, P

    def solve(self, q, size=None, vectors=False):
        """At the momenta k+q: the number of bands below the window, then energies [point, band], velocities [point, band, direction] and, for a mesh
        of the given size (1/bohr), curvatures [point, band, 3, 3] of the bands that reach the window. vectors: all energies and coefficients instead."""
        H, S, P = self.matrices(np.asarray(q))
        if vectors:
            return diagonalise(H[0], S[0])
        return window.bands(H, S, lambda w, e: self.second(P, w, e), size)[0]

    def second(self, P, w, e):
        """Diagonal of the second derivative of H - e S between the states w: [pair of directions, point, band]."""
        n, out = len(self.e), []
        kinetic = sum((x.conj() * (self.overlap @ x)).sum(axis=1).real for x in (w[:, :n], w[:, n:]) if x.shape[1])
        rows = [np.array([dagger(w) @ y for y in x]) for x in P]             # [derivative, point, band, projector]
        for n, (a, b) in enumerate(PAIRS):
            y = (a == b) * kinetic
            for x, (d, o) in zip(rows, self.operators()):
                for D, f in ((d, 1), (o, -e)):
                    y = y + 2 * f * ((x[4 + n] @ D * x[0].conj()).sum(axis=2) + (x[1 + a] @ D * x[1 + b].conj()).sum(axis=2)).real
            out.append(y)
        return out

    def model(self, q, size):
        """The same as solve() at one momentum, and a small Hamiltonian for the momenta around it: the states near the window, coupled to each other
        exactly and to all others in second order (Loewdin). It costs next to nothing, however large the crystal."""
        H, S, P = self.matrices(q[None])
        out, every, c = window.bands(H, S, lambda w, e: self.second(P, w, e), size)
        every, c = every[0], c[0]
        near = window.near(every)
        w, n = c[:, near], len(self.e)
        slopes = [np.array([c.conj().T @ (M[1 + x, 0] @ w) for x in range(3)]) for M in (H, S)]           # [direction, any state, near state]
        rows = [x[:, 0].conj().swapaxes(1, 2) @ w for x in P]                # [derivative, projector, near state]
        B, b = np.zeros((2, 3, 3, len(near), len(near)), complex)
        plain = sum(x.conj().T @ self.overlap @ x for x in (w[:n], w[n:]) if len(x))
        for i, (x, y) in enumerate(PAIRS):
            for M, D in ((B, 0), (b, 1)):
                m = plain * (x == y and D == 0)
                for z, strength in zip(rows, self.operators()):
                    u = z[4 + i].conj().T @ strength[D] @ z[0] + z[1 + x].conj().T @ strength[D] @ z[1 + y]
                    m = m + u + u.conj().T
                M[x, y] = M[y, x] = m
        return out, Around(window, every, near, slopes, (B, b), size)


# ---- what is wanted: states within WINDOW of the band edges, or of the Fermi level of a metal
METAL = bool(gap['metal'])
per_band = 1 if SOC or nspin == 2 else 2
ef = float(np.max(fermi_level(calc))) / HARTREE
filled = None if METAL else [int(round(nel / per_band))] if nspin == 1 else [int((np.load(f'states/0-{s}.npz')['e'] < ef).sum()) for s in range(nspin)]      # bands, where there is a gap
near = [ef] if METAL else [gap['vbm'] / HARTREE, gap['cbm'] / HARTREE]       # where the mesh is refined
window = Window(near[0] - WINDOW / HARTREE, near[-1] + WINDOW / HARTREE)
if SOC:
    from gpaw.mpi import broadcast
    kw = {'zora': True} if 'zora' in inspect.signature(soc).parameters else {}
    inner = calc.hamiltonian.xc if calc.hamiltonian.xc.type in ('LDA', 'GGA') else functional('LDA')      # close to a nucleus it hardly matters
    held = calc.dft.density.D_asii if new else calc.density.D_asp            # every process may hold some of the atoms only
    held = {a: np.array([pack_density(np.asarray(x).real) for x in D]) if new else np.asarray(D) for a, D in held.items()}
    parts = [broadcast(held if world.rank == rank else None, rank, comm=world) for rank in range(world.size)]
    held = {a: D for part in parts for a, D in part.items()}
    filling = [held[a] for a in range(len(atoms))]
    coupling = [soc(s, inner, D, **kw) for s, D in zip(wfs.setups, filling)]

turns = [s * u for u in wfs.kd.symmetry.op_scc for s in ((1, -1) if wfs.kd.symmetry.time_reversal else (1,))]
turns = [np.array(x) for x in {tuple(map(tuple, u.tolist())) for u in turns}]
zone = Zone(reciprocal, KPTS, start, turns, FLAT)
CELL = zone.cell()                                                           # centre, corners and faces of what belongs to one k-point


# ---- two tests of the bands between the k-points, from the first point along each direction
def tested():
    """Largest errors of a band (eV). First: a whole step of the k-point grid away, at a neighbour whose energies the electron cycle knows. The
    mesh never goes farther than half a step, where too few states do about ten times less harm. Second: of the fitted projectors, as far away as the mesh
    goes from a k-point."""
    global SOC
    SOC, wanted, far, fitted = False, SOC, 0.0, 0.0
    off = lambda e, right: np.abs(e - right)[(right > window.low) & (right < window.high)].max(initial=0) * HARTREE
    for s in range(nspin):
        for x in [x for i, x in enumerate(np.eye(3) / KPTS) if i != FLAT]:
            q = x @ reciprocal
            for u in turns:
                d = np.abs(((start[0] + x) @ u.T - start + 0.5) % 1 - 0.5).max(axis=1)
                if d.min() < 1e-6:
                    known = np.load(f'states/{int(np.argmin(d))}-{s}.npz')['e']
                    far = max(far, off(Near(0, s, q).solve([q], vectors=True)[0][0], known))
                    break
        q = max(CELL, key=np.linalg.norm)
        for i in {0, len(start) - 1}:
            right, e = Near(i, s, q).solve([q], vectors=True)[0][0], Near(i, s).solve([q], vectors=True)[0][0]
            fitted = max(fitted, off(e, right[:len(e)]))
    SOC = wanted
    return far, fitted


miss, fitted = tested()
most = int(0.9 * volume * (2 * ECUT / HARTREE)**1.5 / (6 * np.pi**2))         # nearly as many states as plane waves
for more in (1.7, 1.7):                                                      # tight orbitals can need more states
    if miss > 0.15 and BANDS < most:
        keep_states(min(most, int(more * BANDS)))
        miss, fitted = tested()
assert miss < 0.3, f'the bands between the k-points are wrong by {miss:.2f} eV: use more bands or a denser grid of k-points'

# ---- density of states and of velocity squared, by energy
flow = Flow(zone, window, Near, near, filled=filled, spins=nspin, holds=per_band, joined=SOC, reach=START, spacing=SPACING, finer=np.array(FINER) / HARTREE)
mine = flow.share(world.rank, world.size)
row = flow.count(mine, lambda step: progress(10 + 88 * step / len(mine), 100, f'Bands on the fine mesh: {step + 1} of {len(mine)} regions'))
rows = np.zeros((world.size, len(row)))
rows[world.rank] = row
world.sum(rows)
height = None if FLAT is None else atoms.get_volume() / float(np.linalg.norm(np.cross(*np.delete(atoms.cell[:], FLAT, axis=0))))
save(transport={'electrons': float(nel), 'volume': volume, 'bands': BANDS, 'soc': SOC, 'fitted': float(fitted), 'miss': float(f'{miss:.3g}'), 'height': height, **flow.result(rows)})
world.barrier()
if world.rank == 0:
    shutil.rmtree('states')                                                  # hundreds of megabytes that nothing needs any more
'''


def seconds(at, p, npw, nk):
    """Time on one core after the ground state. nk: irreducible k-points of the electron cycle.

    First every state at those points (one full diagonalisation each); then the Hamiltonian around each of them, whose cost is that of the overlaps
    between the kept states and the projectors; then the regions of the finer mesh. Fitted to runs on Al, Cu, Si, MgO, GaAs (with and without
    spin-orbit coupling) and ZnO."""
    length = 2 * math.pi * BOHR * np.linalg.norm(np.linalg.inv(at.cell[:]).T, axis=1)
    flat = S.vacuum_axis(at)
    denser = math.prod(finer(n, b) for x, (n, b) in enumerate(zip(p['kpts'], length)) if x != flat)
    regions = 1 + 0.6 * (denser - 1)  # of those around one k-point, symmetry leaves about this many
    overlaps = bands(p, at.get_volume(), len(at)) * npw * sum(projectors(z) for z in at.numbers)
    return nk * (4.2e-10 * npw**3 + 0.11 + 2.7e-7 * overlaps + 0.009 * regions)


def finer(n, length):
    """How many times finer than n k-points the mesh starts in one direction. length: of the reciprocal vector, 1/bohr."""
    return max(1, 2 * math.ceil((length / n / START - 1) / 2) + 1)


def projectors(z):
    """How many projectors the PAW files of GPAW have for an element: two for every orbital it treats, s, p, d and f."""
    if z < 5:
        return 5
    if 57 <= z <= 71:
        return 32
    return 18 if 21 <= z <= 30 or 39 <= z <= 51 or z == 56 or z >= 72 else 13


def bands(p, volume, atoms):
    """States kept at every k-point: free electrons up to TOP. volume: cubic Angstrom."""
    o = p.get('options') or {}
    return int(
        o.get('nbands') or max(volume / (6 * math.pi**2) * ((TOP + 5) / 3.80998) ** 1.5, 20 * atoms) + 6
    )


def transport(p, s, o, f, c):
    at = S.from_dict(s)
    volume = at.get_volume()
    settings = (
        f'\n\n# ---- settings of the transport calculation\nBANDS = {bands(p, volume, len(s["atoms"]))}                                   # states kept at every k-point\n'
        f'SPACING = {float(o.get("spacing") or SPACING):g}                               # largest distance of the points of the first mesh, 1/bohr\n'
        f'START = {START:g}                               # so far a point may speak for its surroundings, 1/bohr\n'
        f'FINER = [0.25, 0.08]                          # eV: this close to a band edge (or the Fermi level) the mesh is refined 3 and 6 times\n'
        f'WINDOW = {float(o.get("window") or WINDOW):g}                                   # energies kept on each side, eV\n'
        f'FLAT = {S.vacuum_axis(at)!r}                                    # the axis with vacuum, for a single layer\n'
        f'SOC = {bool(p.get("soc"))}\n'
    )
    return c.ground('100', forces=False) + settings + FULL + BODY
