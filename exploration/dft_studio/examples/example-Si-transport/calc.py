"""Si: conductivity and mobility: Conductivity and mobility with GPAW and TB09 / mBJ. Written by DFT Studio.

Run it anywhere GPAW is installed:   mpirun -n 4 gpaw python calc.py
Text output goes to gpaw.txt (further calculations: gpaw_2.txt, ...), numbers to results.json.
"""

import inspect
import json
import os
import shutil
import time

import numpy as np
from ase import Atoms
from gpaw import GPAW, PW, FermiDirac
from gpaw.mpi import world
from gpaw.spinorbit import soc
from gpaw.utilities import pack_density, unpack_hermitian
from gpaw.xc import XC as functional
from scipy.integrate import simpson
from scipy.interpolate import CubicSpline
from scipy.special import spherical_jn

# ---- settings
XC = 'TB09'
ECUT = 500                    # plane-wave cutoff, eV
KPTS = (11, 11, 11)              # k-points along each reciprocal vector
SMEARING = 0.01               # Fermi-Dirac width, eV
CONVERGENCE = {'density': 1e-06}
EMPTY = 0.5                     # empty bands for each atom, besides four
EXTRA = {'mixer': {'backend': 'pulay', 'beta': 0.25, 'nmaxold': 3, 'weight': 1}, 'parallel': {'domain': 1, 'band': 1}}

def DISPERSION(calc):
    return calc                                              # no van der Waals correction in this job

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

def carried(calc, **kw):
    """The finished calculation `calc` of the older code inside GPAW as one of the newer code: the same potential, density and datasets.
    Its states are solved again in that potential. xc is only a label from here on: nothing computes a potential any more."""
    from gpaw.utilities import unpack_density, unpack_hermitian

    old, ham = calc, calc.hamiltonian
    whole = lambda x: np.array([ham.gd.collect(y, broadcast=True) for y in x])

    def matrices(parts, unpack):
        out = []
        for a, setup in enumerate(old.setups):
            x = np.zeros((nspin, setup.ni * (setup.ni + 1) // 2))
            if a in parts:
                x[:] = parts[a]
            parts.partition.comm.sum(x)
            out.append(np.array([unpack(y) for y in x]))
        return out

    V, n = whole(ham.vt_sG), whole(old.density.nt_sG)
    H, D = matrices(ham.dH_asp, unpack_hermitian), matrices(old.density.D_asp, unpack_density)
    name = ham.xc.get_setup_name()                            # the newer code has no functional called GLLBSC, only its datasets
    new = calculator(xc='PBE' if name == 'GLLBSC' else name, gpts=ham.gd.N_c, nbands=old.get_number_of_bands(), txt='carried.txt')
    new.create_new_calculation(atoms)
    dft = new.dft
    assert [s.ni for s in dft.setups] == [s.ni for s in old.setups], 'different datasets'
    for x, y in ((dft.potential.vt_sR, V), (dft.density.nt_sR, n)):
        x.scatter_from(y)
    for x, y in ((dft.potential.dH_asii, H), (dft.density.D_asii, D)):
        for a, z in x.items():
            z[:] = y[a]
    new = new.fixed_density(update_fermi_level=True, txt='carried.txt', **kw)
    if not kw:                                                # the same momenta: the energies must come out the same
        a, b = eigenvalues(old)[0], eigenvalues(new)[0]
        filled = int(np.ceil(nel / 2))
        miss = float(np.abs(a - b)[:, :, :filled].max())
        assert miss < 2e-3, f'the potential did not survive the move: energies differ by {miss:.4f} eV'
    return new


# ---- ground state
progress(0, 100, 'Self-consistent ground state')
calc = attach(atoms)
energy = atoms.get_potential_energy()                          # this functional defines no energy; the number only tracks convergence
nel = calc.get_number_of_electrons()
nspin = calc.get_number_of_spins()
calc = carried(calc)                                          # the same potential in the newer code of GPAW, for what follows
e, k = eigenvalues(calc)
gap = edges(e, k, nel, fermi_level(calc), 3 - nspin)
save(energy_eV=float(energy), nelectrons=float(nel), gap=gap, nk_ibz=len(k))

# ---- settings of the transport calculation
BANDS = 77                                   # states kept at every k-point
SPACING = 0.04                               # largest distance of the points of the first mesh, 1/bohr
FINER = [0.25, 0.08]                          # eV: this close to a band edge (or the Fermi level) the mesh is refined 3 and 6 times
WINDOW = 1                                   # energies kept on each side, eV
FLAT = None                                    # the axis with vacuum, for a single layer
SOC = False


def full_bands(calc, n):
    """The lowest n bands at every k-point, by exact diagonalisation."""
    from inspect import signature
    known = lambda f, *names: list(signature(f).parameters) == list(names)
    if hasattr(calc, '_wfs_dft'):                             # calc.wfs would go on showing the states from before
        calc._wfs_dft = None, None

    def potential(V, G):
        """The matrix V(G' - G) of a potential V on the grid, for the plane waves with the indices G[3, plane wave]."""
        V, size = np.fft.fftn(V) / V.size, np.array(V.shape)[:, None]
        return np.array([V[tuple((G - G[:, i:i + 1]) % size)] for i in range(G.shape[1])])

    if getattr(calc, 'old', True):                            # the older code, which still computes some functionals
        from gpaw.old.wavefunctions.pw import PWWaveFunctions as holder
        name, own = 'hs', holder.hs
        if not known(own, 'self', 'ham', 'q', 's', 'md') or calc.wfs.bd.comm.size > 1:
            return calc.diagonalize_full_hamiltonian(nbands=n)

        def matrices(self, ham, q=-1, s=0, md=None):
            if ham.xc.type == 'MGGA' and np.any(ham.xc.dedtaut_sG[s]):
                return own(self, ham, q, s, md)
            N, dv, size = self.gd.N_c.prod(), self.gd.dv, len(self.pd.Q_qG[q])
            H = potential(ham.vt_sG[s], np.array(np.unravel_index(self.pd.Q_qG[q], self.gd.N_c))) * (dv / N)
            H.flat[::size + 1] += 0.5 * dv / N * self.pd.G2_qG[q]
            S = np.zeros_like(H)
            S.flat[::size + 1] = dv / N
            P, first = self.pt.expand(q), 0                   # projectors [plane wave, atom and channel]
            for a in self.pt.my_atom_indices:
                dO = self.setups[a].dO_ii
                p = P[:, first:first + len(dO)]
                first += len(dO)
                H += (p.conj() @ (unpack_hermitian(ham.dH_asp[a][s]) / N**2)) @ p.T
                S += (p.conj() @ (dO / N**2)) @ p.T
            return H, S

        from gpaw.utilities import unpack_hermitian
        options = {'expert': True}                            # only the bands that are wanted
    else:
        try:
            from gpaw.new.pw import fulldiag as holder
        except ImportError:
            return calc.diagonalize_full_hamiltonian(nbands=n)
        name, own, options = 'pw_matrix', holder.pw_matrix, {}
        if not known(own, 'pw', 'pt_aiG', 'dH_aii', 'dS_aii', 'vt_R', 'dedtaut_R', 'comm'):
            return calc.diagonalize_full_hamiltonian(nbands=n)

        def matrices(pw, pt_aiG, dH_aii, dS_aii, vt_R, dedtaut_R, comm):
            if comm.size > 1:
                return own(pw, pt_aiG, dH_aii, dS_aii, vt_R, dedtaut_R, comm)
            size, G = pw.shape[0], np.asarray(pw.indices_cG)
            H, S = [holder.create_distribution(size, size, comm, -1, 1).matrix(complex) for _ in range(2)]
            H.data[:] = potential(vt_R.data, G) * pw.dv
            if dedtaut_R is not None:                         # meta-GGA: half the gradient, times this potential, times the gradient
                K = pw.reciprocal_vectors()
                H.data += 0.5 * pw.dv * (K @ K.T) * potential(dedtaut_R.data, G)
            S.data[:] = 0
            H.data.flat[::size + 1] += pw.dv * pw.ekin_G
            S.data.flat[::size + 1] += pw.dv
            pt_aiG._lazy_init()
            P, first = pt_aiG._lfc.expand(), 0                # projectors [plane wave, atom and channel]
            for a, dH_ii in dH_aii.items():
                p = P[:, first:first + len(dH_ii)]
                first += len(dH_ii)
                H.data += (p.conj() @ dH_ii) @ p.T
                S.data += (p.conj() @ dS_aii[a]) @ p.T
            return H, S

    setattr(holder, name, matrices)
    try:
        calc.diagonalize_full_hamiltonian(nbands=n, **options)
    finally:
        setattr(holder, name, own)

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


PAIRS = ((0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1))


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


def stencil(n, grid):
    """The points of an n times finer mesh that are closest to the origin of the mesh 1/grid, as fractions, and their weights (sum 1)."""
    free = np.arange(3) != FLAT                                              # nothing moves across the vacuum of a single layer
    i = np.stack(np.meshgrid(*[np.arange(-n, n + 1) if x else [0] for x in free], indexing='ij'), -1).reshape(-1, 3)
    near = np.stack(np.meshgrid(*[[-1, 0, 1] if x else [0] for x in free], indexing='ij'), -1).reshape(-1, 3)
    d = np.linalg.norm(((i[:, None] / n - near[None]) / grid) @ reciprocal, axis=2)
    own = np.linalg.norm((i / n / grid) @ reciprocal, axis=1)
    keep = own < d.min(axis=1) + 1e-9
    w = 1 / (d[keep] < own[keep, None] + 1e-9).sum(axis=1)
    return i[keep] / n / grid, w / w.sum()


def dagger(x):
    """Hermitian conjugate of a stack of matrices."""
    return np.ascontiguousarray(x.conj().swapaxes(-1, -2))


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
        """Fewer basis states: those that the bands up to HIGH use at the corners, faces and the centre of the cell."""
        global SOC
        with_spin, SOC = SOC, False
        e, c = self.solve(CELL, vectors=True)
        SOC = with_spin
        # every lower band too: a basis without them would show false states in between
        c = np.concatenate([x[:, y < HIGH + 0.12] for x, y in zip(c, e)], axis=1)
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
        return bands(H, S, lambda w, e: self.second(P, w, e), size)[0]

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
        out, every, c = bands(H, S, lambda w, e: self.second(P, w, e), size)
        every, c = every[0], c[0]
        near = np.flatnonzero((every > LOW - MARGIN) & (every < HIGH + MARGIN))
        far = np.setdiff1d(np.arange(len(every)), near)
        w, e = c[:, near], every[near]
        A, a = [np.array([c.conj().T @ (M[1 + x, 0] @ w) for x in range(3)]) for M in (H, S)]             # [direction, any state, near state]
        mix = A[:, far] - a[:, far] * e                                      # coupling to the other states, at the energy of the near one
        gap = e - every[far, None]
        weight = gap / (gap**2 + (np.abs(mix) ** 2).sum(axis=0) * size**2 + 1e-12)
        n = len(self.e)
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
            u = mix[x].conj().T @ (mix[y] * weight) / 2 + (mix[x] * weight).conj().T @ mix[y] / 2
            B[x, y] += u + u.conj().T
            B[y, x] = B[x, y]
        return out, Around(near[0], e, A[:, near], a[:, near], B, b)


class Around:
    """The bands around one momentum from a few states: H = E + q.A + qq.B/2 and S = 1 + q.a + qq.b/2."""

    def __init__(self, lower, e, A, a, B, b):
        self.lower = int(lower)                                              # bands below these states
        self.zero, self.one, self.two = (np.diag(e).astype(complex), np.eye(len(e), dtype=complex)), (A, a), (B, b)

    def solve(self, q, size):
        out = []
        for zero, one, two in zip(self.zero, self.one, self.two):
            slope = np.tensordot(q, two, axes=(1, 0))                        # [point, direction, state, state]
            M = np.array([zero + np.tensordot(q, one, axes=(1, 0)) + (slope * q[:, :, None, None]).sum(axis=1) / 2] + [one[x] + slope[:, x] for x in range(3)])
            out.append(M)
        first, *found = bands(*out, self.second, size)[0]
        return self.lower + first, *found

    def second(self, w, e):
        return [(w.conj() * (self.two[0][a, b] @ w)).sum(axis=1).real - e * (w.conj() * (self.two[1][a, b] @ w)).sum(axis=1).real for a, b in PAIRS]


def diagonalise(H, S):
    L = np.linalg.inv(np.linalg.cholesky(S))
    R = dagger(L)
    e, c = np.linalg.eigh(L @ H @ R)
    return e, R @ c


def bands(H, S, second, size=None):
    """(number of bands below the window, energies, velocities, curvatures), all energies, all states. H, S: with their slopes, [1 + 3, point, state, state]."""
    every, c = diagonalise(H[0], S[0])
    first, last = int((every < LOW).all(axis=0).sum()), int((every < HIGH).any(axis=0).sum())
    e, w = every[:, first:last], np.ascontiguousarray(c[:, :, first:last])
    change = [H[1 + x] @ w - (S[1 + x] @ w) * e[:, None, :] for x in range(3)]
    v = np.array([(w.conj() * y).sum(axis=1).real for y in change]).transpose(1, 2, 0)
    if size is None:
        return (first, e, v), every, c
    # second-order perturbation theory. Bands that mix within the cell are not perturbations of each other: their term is damped
    mix = np.array([dagger(c) @ y for y in change])                          # [direction, point, any state, band]
    gap = e[:, None, :] - every[:, :, None]
    weight = gap / (gap**2 + (np.abs(mix) ** 2).sum(axis=0) * size**2 + 1e-12)
    own = np.array([(w.conj() * (S[1 + x] @ w)).sum(axis=1).real for x in range(3)]).transpose(1, 2, 0)
    bend = np.zeros((*e.shape, 3, 3))
    for (a, b), y in zip(PAIRS, second(w, e)):
        y = y + 2 * (mix[a].conj() * mix[b] * weight).sum(axis=1).real - v[..., a] * own[..., b] - v[..., b] * own[..., a]
        bend[..., a, b] = bend[..., b, a] = y
    return (first, e, v, bend), every, c


# ---- what is wanted: states within WINDOW of the band edges, or of the Fermi level of a metal
METAL, WINDOW, BIN = bool(gap['metal']), WINDOW / HARTREE, 0.0005 / HARTREE
MARGIN = 15 / HARTREE                                                        # states this far beyond the window enter the bands around a point exactly
per_band = 1 if SOC or nspin == 2 else 2
ef = float(np.max(fermi_level(calc))) / HARTREE
filled = [int(round(nel / per_band))] if nspin == 1 else [int((np.load(f'states/0-{s}.npz')['e'] < ef).sum()) for s in range(nspin)]      # bands, where there is a gap
near = [ef] if METAL else [gap['vbm'] / HARTREE, gap['cbm'] / HARTREE]       # where the mesh is refined
LOW, HIGH = near[0] - WINDOW, near[-1] + WINDOW
bins = int((HIGH - LOW) / BIN) + 1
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

# ---- the mesh: MESH points along each vector, those that symmetry leaves, each one written as a point k of the electron cycle plus q. Around each of
# them Around() gives the bands, on a mesh whose points are at most SPACING apart and which is refined where that matters
START = 0.1                                                                  # 1/bohr: so far a point may speak for its surroundings
CELL = stencil(2, KPTS)[0] @ reciprocal                                      # centre, corners and faces of what belongs to one k-point
length = np.linalg.norm(reciprocal, axis=1)
MESH = np.array([n * max(1, 2 * int(np.ceil((b / n / START - 1) / 2)) + 1) if x != FLAT else 1 for x, (n, b) in enumerate(zip(KPTS, length))])
turns = [s * u for u in wfs.kd.symmetry.op_scc for s in ((1, -1) if wfs.kd.symmetry.time_reversal else (1,))]
turns = [np.array(x) for x in {tuple(map(tuple, u.tolist())) for u in turns}]
grid = np.stack(np.meshgrid(*[np.arange(n) for n in MESH], indexing='ij'), -1).reshape(-1, 3)
label = np.ravel_multi_index(grid.T, MESH)
for u in turns:
    x = grid / MESH @ u.T * MESH
    if np.abs(x - np.rint(x)).max() < 1e-6:                                  # the mesh has the symmetry
        label = np.minimum(label, np.ravel_multi_index((np.rint(x).astype(int) % MESH).T, MESH))
points, weights = np.unique(label, return_counts=True)
points, weights = grid[points] / MESH, weights / len(grid)
centre = np.rint(points * KPTS) / KPTS                                       # a corner of the skewed cell can be closer to a neighbour
around = np.stack(np.meshgrid(*[[-1, 0, 1] if x != FLAT else [0] for x in range(3)], indexing='ij'), -1).reshape(-1, 3) / KPTS
d = np.linalg.norm((points[:, None] - centre[:, None] - around[None]) @ reciprocal, axis=2)
centre = centre + around[np.argmin(d, axis=1)]
home, offset = np.zeros(len(points), int) - 1, np.zeros_like(points)
for u in turns:
    x = centre @ u.T                                                         # u turns this point into one of the irreducible ones
    d = np.abs((x[:, None] - start[None] + 0.5) % 1 - 0.5).max(axis=2)
    i = np.argmin(d, axis=1)
    use = (d[np.arange(len(x)), i] < 1e-6) & (home < 0)
    home[use], offset[use] = i[use], ((points - centre) @ u.T)[use]
assert (home >= 0).all(), 'a point without a partner on the grid of the electron cycle'


def merged(q, w, own):
    """Points that the symmetries of k turn into each other become one."""
    image = np.rint(np.array([q @ u.T for u in own]) * 2 * MESH * np.prod(SPLIT, dtype=int)).astype(int)
    size = np.abs(image).max() + 1
    code = ((image[..., 0] + size) * (2 * size) + image[..., 1] + size) * (2 * size) + image[..., 2] + size
    _, first, back = np.unique(code.max(axis=0), return_index=True, return_inverse=True)
    return q[first], np.bincount(back.ravel(), w)


# ---- two tests of the bands between the k-points, from the first point along each direction
def tested():
    """Largest errors of a band (eV). First: a whole step of the k-point grid away, at a neighbour whose energies the electron cycle knows. The
    mesh never goes farther than half a step, where too few states do about ten times less harm. Second: of the fitted projectors, as far away as the mesh
    goes from a k-point."""
    global SOC
    SOC, wanted, far, fitted = False, SOC, 0.0, 0.0
    off = lambda e, right: np.abs(e - right)[(right > LOW) & (right < HIGH)].max(initial=0) * HARTREE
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

# ---- density of states and of velocity squared, by energy. Channel 0: filled bands (or a metal), 1: empty bands
total = np.zeros((2, 7, bins))
below, extreme = 0.0, [(-np.inf, 0, 0, 0), (np.inf, 0, 0, 0)]
rough = max(1, int(np.ceil(max(b / n for x, (b, n) in enumerate(zip(length, MESH)) if x != FLAT) / SPACING - 1e-9)))
reach = np.linalg.norm(stencil(2, MESH * rough * 3)[0] @ reciprocal, axis=1).max()              # half a diagonal of the cell, 1/bohr
SPLIT = [rough, 3] + ([2] if not METAL and reach > 0.006 else [])            # every cell is cut, then those near an edge
FINER = [1e9] + FINER[:len(SPLIT) - 1]
fine = [stencil(4, MESH * np.prod(SPLIT[:n], dtype=int)) for n in range(len(SPLIT) + 1)]


def deposit(level, w, spin, first, e, v, bend):
    """Spreads every state over the cell of its point, with the energy quadratic in q and the velocity linear."""
    global below
    shift, share = fine[level][0] @ reciprocal, fine[level][1]
    move = bend @ shift.T                                                    # [point, band, direction, part of the cell]
    x = (e[..., None] + v @ shift.T + (move * shift.T).sum(axis=2) / 2 - LOW) / BIN
    v = v[..., None] + move
    y = w[:, None, None] * share * per_band
    y = np.broadcast_to(y, x.shape)
    below += first * w.sum() * per_band + y[x < 0].sum()
    band = np.broadcast_to((first + np.arange(e.shape[1]))[None, :, None], x.shape)
    tensor = [np.ones(x.shape)] + [v[:, :, a] * v[:, :, b] for a, b in PAIRS]
    inside = (x >= 0) & (x < bins - 1)
    for channel in (0,) if METAL else (0, 1):
        use = inside if METAL else inside & ((band < filled[spin]) == (channel == 0))
        low = x[use].astype(int)
        part = x[use] - low
        for c, z in enumerate(tensor):
            z = z[use] * y[use]
            total[channel, c] += np.bincount(low, z * (1 - part), bins) + np.bincount(low + 1, z * part, bins)


def settle(k, i, spin, x, weight, own):
    """Counts the states in the cell of one point k+x of the mesh; near an edge it goes on with a finer mesh. own: the symmetries that keep k+x."""
    global evaluated
    q, w, edge = np.zeros((1, 3)), np.array([weight]), np.linalg.norm(CORNER[0], axis=1).max()
    found, around = k.model(x @ reciprocal, edge)
    for level in range(len(SPLIT) + 1):
        size, again = np.linalg.norm(CORNER[level], axis=1).max(), []
        for n in range(0, len(q), 256):
            p, y = q[n:n + 256], w[n:n + 256]
            first, e, v, bend = found if level == 0 else around.solve(p @ reciprocal, size)
            evaluated += len(p)
            for channel in () if METAL else (0, 1):
                a = filled[spin] - 1 + channel - first
                if 0 <= a < e.shape[1]:
                    b = int(np.argmin(e[:, a])) if channel else int(np.argmax(e[:, a]))
                    if (e[b, a] < extreme[1][0]) if channel else (e[b, a] > extreme[0][0]):
                        extreme[channel] = (float(e[b, a]), i, spin, tuple(x + p[b]))
            split = np.zeros(len(p), bool)
            if level < len(SPLIT):
                split[:] = level == 0 and SPLIT[0] > 1
                if e.shape[1]:
                    reach = np.abs(v @ CORNER[level].T).max(axis=2) + 0.7 * size**2 / 0.1
                    for z in near:
                        split |= (np.abs(e - z) < reach + FINER[level] / HARTREE).any(axis=1)
            deposit(level, y[~split], spin, first, e[~split], v[~split], bend[~split])
            if split.any():
                o, z = stencil(SPLIT[level], MESH * np.prod(SPLIT[:level], dtype=int))
                again.append(((p[split][:, None] + o[None]).reshape(-1, 3), (y[split][:, None] * z[None]).ravel()))
        if not again:
            break
        q, w = merged(np.concatenate([p for p, _ in again]), np.concatenate([y for _, y in again]), own)


CORNER = [stencil(2, MESH * np.prod(SPLIT[:n], dtype=int))[0] @ reciprocal for n in range(len(SPLIT) + 1)]     # the edge of the cell of a point
work = [(i, s, x, y) for s in range(nspin) for i in range(len(start)) for x, y in zip(offset[home == i], weights[home == i])]
if len(start) * nspin >= 4 * world.size:
    mine = [n for n, (i, s, _, _) in enumerate(work) if (s * len(start) + i) % world.size == world.rank]         # whole k-points
else:
    mine = list(range(world.rank, len(work), world.size))
evaluated = 0
last = None
for step, n in enumerate(mine):
    i, spin, x, y = work[n]
    progress(10 + 88 * step / len(mine), 100, f'Bands on the fine mesh: {step + 1} of {len(mine)} regions')
    if last != (i, spin):
        k, last = Near(i, spin), (i, spin)
    settle(k, i, spin, x, y, [u for u in turns if np.abs(((start[i] + x) @ u.T - start[i] - x + 0.5) % 1 - 0.5).max() < 1e-6])
world.sum(total)
below, evaluated = world.sum_scalar(below), world.sum_scalar(evaluated)

# ---- the tensor has the symmetry of the crystal
turn = [np.linalg.inv(reciprocal) @ u.T @ reciprocal for u in turns]         # the same rotations for Cartesian row vectors
for channel in range(2):
    m = np.zeros((3, 3, bins))
    for n, (a, b) in enumerate(PAIRS):
        m[a, b] = m[b, a] = total[channel, 1 + n]
    m = sum(np.einsum('ca,db,cde->abe', u, u, m) for u in turn) / len(turn)
    total[channel, 1:] = [m[a, b] for a, b in PAIRS]
out = {'metal': METAL, 'electrons': float(nel), 'volume': volume, 'below': below, 'step': BIN * HARTREE, 'mesh': MESH.tolist(), 'points': int(evaluated), 'bands': BANDS, 'soc': SOC, 'fitted': float(fitted), 'miss': float(f'{miss:.3g}'), 'height': None if FLAT is None else atoms.get_volume() / float(np.linalg.norm(np.cross(*np.delete(atoms.cell[:], FLAT, axis=0))))}


def part(channel, zero):
    """The part of the spectrum that is not empty; energies are measured from `zero`."""
    use = np.flatnonzero(total[channel, 0])
    a, b = (use[0], use[-1] + 1) if len(use) else (0, 1)
    return {'start': float((LOW + a * BIN - zero) * HARTREE), 'dos': [float(f'{x:.5g}') for x in total[channel, 0, a:b] / BIN],
            'v2': [[float(f'{x:.5g}') for x in y[a:b] / BIN] for y in total[channel, 1:]]}


def extremum(channel):
    """The highest filled or lowest empty state: energy, place, how many equal places there are, and its masses."""
    sign = 1 if channel else -1
    found = np.zeros((world.size, 6))
    found[world.rank] = [extreme[channel][0] if np.isfinite(extreme[channel][0]) else sign * 1e9, *extreme[channel][1:3], *(extreme[channel][3] or (0, 0, 0))]
    world.sum(found)
    _, i, spin, *q = found[np.argmin(sign * found[:, 0])]
    k, q, n = Near(int(i), int(spin)), np.array(q) @ reciprocal, filled[int(spin)] - 1 + channel

    def band(q):
        first, e, v, bend = k.solve(q, 1e-3)
        return e[:, n - first], v[:, n - first], bend[0, n - first], e, first

    e, v, m, every, first = band(q[None])
    a, b = (n - n % 2, n - n % 2 + 2) if SOC else (n, n + 1)                 # with spin-orbit coupling the two spins count as one
    others = np.delete(every[0], range(max(0, a - first), b - first))
    single = not len(others) or np.abs(others - e[0]).min() > 0.004 / HARTREE
    plane = np.linalg.qr(reciprocal[np.arange(3) != FLAT].T)[0].T             # the directions in which the electrons can move
    if single:
        for _ in range(6):                                                   # Newton steps to the extremum itself
            _, v, m, _, _ = band(q[None])
            m = plane @ m @ plane.T
            if np.linalg.eigvalsh(sign * m)[0] <= 0:
                break
            move = np.linalg.solve(m, plane @ v[0]) @ plane
            q = q - move * min(1, 0.02 / max(np.linalg.norm(move), 1e-12))
        e, _, m, _, _ = band(q[None])
        mass = np.linalg.eigvalsh(sign * plane @ m @ plane.T)
        mass = sorted((1 / mass).tolist()) if (mass > 0).all() else None
    else:
        mass = None
    place = start[int(i)] + q @ np.linalg.inv(reciprocal)
    star = []
    for u in turns:
        x = place @ u.T
        if not any(np.abs((x - y + 0.5) % 1 - 0.5).max() < 2e-3 for y in star):
            star.append(x)
    return {'energy': float(e[0]), 'k': np.round((place + 0.5) % 1 - 0.5, 4).tolist(), 'valleys': len(star), 'masses': mass}


if METAL:
    save(transport={**out, 'fermi': ef * HARTREE, 'parts': [part(0, ef)]})
else:
    top, bottom = extremum(0), extremum(1)
    save(transport={**out, 'gap': (bottom['energy'] - top['energy']) * HARTREE, 'valence': {**top, 'energy': top['energy'] * HARTREE}, 'conduction': {**bottom, 'energy': bottom['energy'] * HARTREE},
                    'parts': [part(0, top['energy']), part(1, bottom['energy'])]})
world.barrier()
if world.rank == 0:
    shutil.rmtree('states')                                                  # hundreds of megabytes that nothing needs any more

save(finished=True, wall_s=time.time() - T0)
progress(1, 1, 'Finished')
