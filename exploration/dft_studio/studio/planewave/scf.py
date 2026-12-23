"""The ground state: Hamiltonian at each momentum, its lowest states, and the density that agrees with them.

For a small crystal the Hamiltonian between plane waves is set up as a matrix, <G|V|G'> = V(G - G'). Multiplying by it uses the processor far better
than the two Fourier transforms per state of the usual programs, up to some thousand plane waves. The energies are the same."""

import math

import numpy as np
import scipy.linalg
from scipy import fft
from scipy.special import erfc

from . import functionals
from .crystal import good_size
from .pseudo import harmonics

FULL = 400  # plane waves: smaller matrices are diagonalised outright
INSULATOR = 5  # a gap of this many smearing widths: the bands are filled or empty
EXACT = 1200  # plane waves: up to here the local potential is also kept as a matrix in double precision, which beats Fourier transforms
CARE = 0.05  # residual of the states over the root of the error of the density
ROUGH = 1e-4  # Hartree: residual that single precision reaches safely


def smear(x, kind='gauss'):
    """Occupation (0 to 1) at x = (mu - e) / width, and the energy correction per state in units of the width."""
    x = np.clip(x, -200, 200)
    if kind == 'gauss':
        return erfc(-x) / 2, -np.exp(-np.minimum(x * x, 200)) / (2 * math.sqrt(math.pi))
    if kind == 'cold':  # Marzari and Vanderbilt 1999
        y = x - 1 / math.sqrt(2)
        g = np.exp(-np.minimum(y * y, 200)) / math.sqrt(math.pi)
        return erfc(-y) / 2 + g / math.sqrt(2), y * g / math.sqrt(2)
    raise ValueError(f'unknown smearing {kind}')


def fill(energies, weights, electrons, width=0.0, kind='gauss'):
    """(occupations 0 to 2 [k, band], Fermi level, energy correction). energies: [k, band].

    Cold smearing fills states a little below the Fermi level with more than one electron per spin. The number of electrons therefore also comes out
    right with the Fermi level 0.93 widths above the highest filled band, although there is a gap. Such a filling changes with every meV and the
    cycle never settles, so across a gap the bands are filled as they are without smearing."""
    n = electrons / 2
    filled = int(round(n))
    whole = abs(filled - n) < 1e-8
    if not width and not whole:
        raise ValueError('an odd number of electrons needs a smearing')
    top = float(energies[:, filled - 1].max())
    bottom = float(energies[:, filled].min()) if energies.shape[1] > filled else None
    if not width or (kind == 'cold' and whole and bottom is not None and bottom - top > INSULATOR * width):
        f = np.zeros_like(energies)
        f[:, :filled] = 2
        return f, (top + bottom) / 2 if width else top, 0.0
    a, b = energies.min() - 10 * width, energies.max() + 10 * width
    for _ in range(100):
        mu = (a + b) / 2
        count = weights @ smear((mu - energies) / width, kind)[0].sum(axis=1)
        a, b = (mu, b) if count < n else (a, mu)
    f, s = smear((mu - energies) / width, kind)
    return 2 * f, mu, float(2 * width * weights @ s.sum(axis=1))


class Momentum:
    """The Hamiltonian at one momentum: H = kinetic + V(G - G') + B D B^+.

    The local part is kept as a matrix in single precision, which is enough to find the states; double() gives the exact product for the last digits,
    from a second matrix as long as that is small, else by Fourier transforms.
    With an inversion centre at the origin all of it is real."""

    def __init__(self, crystal, k, m=None):
        """m: the plane waves. If they are not given, all below the cutoff at this momentum."""
        c = crystal
        self.crystal, self.k = c, np.array(k, float)
        if m is None:
            m = c.m[(((c.m + self.k) @ c.reciprocal) ** 2).sum(axis=1) <= 2 * c.cutoff]
            self.size = c.grid
        else:  # a grid on which the product with V has room
            self.size = tuple(
                max(n, good_size(int(2 * x + y + 1)))
                for n, x, y in zip(c.grid, np.abs(m).max(axis=0), c.reach)
            )
        self.m = m = m[np.lexsort(m.T[::-1])]  # neighbours in memory are neighbours in the matrix
        self.kinetic = (((m + self.k) @ c.reciprocal) ** 2).sum(axis=1) / 2
        self.at = tuple((m % self.size).T)
        self.B, self.D = projectors(c, m, self.k)
        if c.real_matrix:
            self.B, self.D = np.hstack([self.B.real, self.B.imag]), scipy.linalg.block_diag(self.D, self.D)
        self.BD = self.B @ self.D
        self.thin = [
            np.asfortranarray(x.astype(np.float32 if c.real_matrix else np.complex64))
            for x in (self.B, self.BD)
        ]
        self.spread = np.einsum('ij,ij->i', self.BD, self.B.conj()).real
        self.local = self.exact = None

    def set(self, V, matrix=True):
        """Takes over the potential V(G). matrix: also as the matrix that single() needs."""
        c = self.crystal
        self.diagonal = self.kinetic + V[0].real + self.spread
        self.grid = c.real(V, self.size)
        self.local = self.exact = None
        if not matrix:
            return
        # V(G) on a box that holds every difference of two waves; it is 0 beyond the cutoff. label(G) - label(G') + zero = label(G - G')
        reach = np.maximum(c.reach, 2 * np.abs(self.m).max(axis=0))
        step = np.array([(2 * reach[1] + 1) * (2 * reach[2] + 1), 2 * reach[2] + 1, 1])
        exact = len(self.m) <= EXACT
        kind = np.dtype(float if c.real_matrix else complex)
        thin = np.dtype(np.float32 if c.real_matrix else np.complex64)
        table = np.zeros(np.prod(2 * reach + 1), kind if exact else thin)
        zero, label = reach @ step, self.m @ step
        table[c.m @ step + zero] = V.real if c.real_matrix else V
        self.local = np.empty((len(label), len(label)), table.dtype)
        for i in range(0, len(label), 256):
            np.take(table, np.subtract.outer(label[i : i + 256], label) + zero, out=self.local[i : i + 256])
        self.local.flat[:: len(label) + 1] += self.kinetic.astype(table.real.dtype)
        if exact:
            self.exact, self.local = self.local, self.local.astype(thin)

    def forget(self):
        """Gives back the memory of the matrices: hundreds of megabytes over all momenta."""
        self.local = self.exact = None

    def single(self, x):
        """H x in single precision."""
        B, BD = self.thin
        return self.local @ x + BD @ (B.conj().T @ x)

    def potential(self, x):
        """V x in double precision, by Fourier transforms."""
        out = np.empty_like(x)
        for i in range(0, x.shape[1], 8):
            y = x[:, i : i + 8]
            box = np.zeros((y.shape[1], *self.size), complex)
            box[(slice(None), *self.at)] = y.T
            box = fft.fftn(
                fft.ifftn(box, axes=(1, 2, 3), overwrite_x=True) * self.grid, axes=(1, 2, 3), overwrite_x=True
            )[(slice(None), *self.at)].T
            out[:, i : i + 8] = box.real if self.crystal.real_matrix else box
        return out

    def double(self, x):
        """H x in double precision."""
        if self.exact is not None:
            return self.exact @ x + self.BD @ (self.B.conj().T @ x)
        return self.kinetic[:, None] * x + self.BD @ (self.B.conj().T @ x) + self.potential(x)

    def matrix(self, V=None):
        """The whole Hamiltonian in double precision."""
        if V is not None:
            self.set(V)
        if self.exact is not None:
            return self.exact + self.BD @ self.B.conj().T
        return self.double(np.eye(len(self.m), dtype=float if self.crystal.real_matrix else complex))


def projectors(c, m, k):
    """The projectors of all atoms [plane wave, projector] and the matrix of their strengths."""
    q = (m + k) @ c.reciprocal
    size = np.linalg.norm(q, axis=1)
    columns, blocks = [], []
    shapes = {}
    for key, p in c.species.items():
        Y = {l: harmonics(l, q) for l in set(p.l)}
        shapes[key] = [
            (l, i, 4 * np.pi / math.sqrt(c.volume) * (-1j) ** l * p.projector(i, size) * Y[l])
            for i, l in enumerate(p.l)
        ]
    for x, p in zip(c.places, c.kinds):
        phase = np.exp(-2j * np.pi * (m + k) @ x)
        for l in sorted(set(p.l)):
            mine = [(i, f) for l_, i, f in shapes[id(p)] if l_ == l]
            D = p.D[np.ix_([i for i, _ in mine], [i for i, _ in mine])]
            for n in range(2 * l + 1):
                columns += [f[n] * phase for _, f in mine]
                blocks.append(D)
    if not columns:
        return np.zeros((len(m), 0), complex), np.zeros((0, 0))
    return np.array(columns).T, scipy.linalg.block_diag(*blocks)


def lowest(point, n, start=None, tol=1e-6, rounds=60):
    """The n lowest states at a Momentum: (energies, states [wave, state], number of products with H).

    Block Davidson: the space grows by the preconditioned residuals of the states that are not finished. It runs in single precision as far as that
    carries, then once more in double precision from there."""
    size = len(point.m)
    if size <= FULL or n > size // 4:
        e, c = scipy.linalg.eigh(point.matrix(), subset_by_index=(0, n - 1), driver='evr')
        return e, c, 0
    real = point.crystal.real_matrix
    if start is None or start.shape[1] < n:
        part = np.argsort(point.diagonal, kind='stable')[: min(FULL, size)]
        H = point.local[np.ix_(part, part)] + point.thin[1][part] @ point.thin[0][part].conj().T
        start = np.zeros((size, n), np.float32 if real else np.complex64)
        start[part] = scipy.linalg.eigh(H, subset_by_index=(0, n - 1))[1]
    products = 0
    if tol >= ROUGH:
        stages = [(point.single, np.float32 if real else np.complex64, tol)]
    else:
        stages = [
            (point.single, np.float32 if real else np.complex64, ROUGH),
            (point.double, float if real else complex, tol),
        ]
    if start.dtype.itemsize > 8 and tol < ROUGH / 3:
        stages = stages[1:]  # already better than single precision can tell
    for apply, kind, limit in stages:
        V = np.linalg.qr(start.astype(kind))[0]
        W = apply(V)
        products += V.shape[1]
        for _ in range(rounds):
            e, y = np.linalg.eigh(V.conj().T @ W)
            x, hx = V @ y[:, :n], W @ y[:, :n]
            r = hx - x * e[:n]
            todo = np.flatnonzero(np.linalg.norm(r, axis=0) > limit)
            if not len(todo):
                break
            if V.shape[1] + len(todo) > 5 * n:
                keep = min(2 * n, V.shape[1])
                V, W = V @ y[:, :keep], W @ y[:, :keep]
            z = point.diagonal[:, None] - e[todo]
            t = (r[:, todo] / (0.5 * (1 + z + np.sqrt(1 + (z - 1) ** 2)))).astype(kind)
            t /= np.linalg.norm(t, axis=0)
            for _ in range(2):
                t -= V @ (V.conj().T @ t)
                t = np.linalg.qr(t)[0]
            V, W = np.hstack([V, t]), np.hstack([W, apply(t)])
            products += len(todo)
        start = x
    return e[:n].astype(float), x, products


class Mixer:
    """Pulay mixing of the density, with the error measured by its electrostatic energy.

    forget: steps whose error is this many times that of the best one are left out. With smeared occupations they belong to another filling of the
    levels, and the mixing assumes that all steps answer to the density in the same way."""

    def __init__(self, crystal, share=0.7, screening=0.0, memory=8, forget=None):
        g2 = crystal.g2
        self.weight = np.where(g2 > 1e-10, 1 / np.maximum(g2, 1e-10), 0)
        self.step = share * (g2 / (g2 + screening**2) if screening else np.where(g2 > 1e-10, 1.0, 0))
        self.memory, self.forget, self.old, self.change = memory, forget, [], []

    def error(self, d):
        return float((self.weight * np.abs(d) ** 2).sum())

    def __call__(self, rho, new):
        self.old.append(rho)
        self.change.append(new - rho)
        self.old, self.change = self.old[-self.memory :], self.change[-self.memory :]
        if self.forget:
            errors = [self.error(d) for d in self.change]
            keep = [i for i, x in enumerate(errors) if x <= self.forget * min(errors) or i == len(errors) - 1]
            self.old, self.change = [self.old[i] for i in keep], [self.change[i] for i in keep]
        n = len(self.old)
        A = np.array([[np.vdot(a * self.weight, b).real for b in self.change] for a in self.change])
        scale = np.sqrt(np.maximum(A.diagonal(), 1e-300))
        M = np.ones((n + 1, n + 1))
        M[:n, :n], M[n, n] = A / scale[:, None] / scale, 0
        M[n, :n] = M[:n, n] = 1 / scale
        c = np.linalg.lstsq(M, np.eye(n + 1)[n], rcond=1e-14)[0][:n] / scale
        return sum(x * (r + self.step * d) for x, r, d in zip(c, self.old, self.change))


class Energy:
    """The parts of the energy that depend on the density, and the potential that follows from it."""

    def __init__(self, crystal, functional='PBE'):
        c = self.crystal = crystal
        self.functional = functionals.FUNCTIONALS[functional] if isinstance(functional, str) else functional
        self.local = c.from_atoms('local')
        self.core = c.from_atoms('core')
        self.coulomb = np.where(c.g2 > 1e-10, 4 * np.pi / np.maximum(c.g2, 1e-10), 0)

    def __call__(self, rho):
        """({local, hartree, xc} energies, potential V(G)) for the density rho(G)."""
        c = self.crystal
        hartree = self.coulomb * rho
        total = rho + self.core
        n = c.real(total)
        slope = np.array([c.real(1j * c.G[:, x] * total) for x in range(3)])
        e, by_n, by_s = functionals.evaluate(self.functional, n, (slope**2).sum(axis=0))
        xc = c.waves(by_n)
        for x in range(3):
            xc -= 1j * c.G[:, x] * c.waves(2 * by_s * slope[x])
        energies = {
            'local': c.volume * np.vdot(rho, self.local).real,
            'hartree': c.volume * np.vdot(rho, hartree).real / 2,
            'xc': c.volume * e.mean(),
        }
        return energies, self.local + hartree + xc


def add_density(out, point, states, weights):
    """Adds sum w |psi|^2 to `out` on the grid."""
    c = point.crystal
    for i in range(0, states.shape[1], 8):
        y = states[:, i : i + 8]
        box = np.zeros(
            (y.shape[1], *c.grid), np.complex64 if y.dtype.itemsize <= 8 and y.dtype != float else complex
        )
        box[(slice(None), *point.at)] = y.T
        box = fft.ifftn(box, axes=(1, 2, 3), norm='forward', overwrite_x=True)
        out += (
            np.tensordot(
                weights[i : i + 8], box.real.astype(float) ** 2 + box.imag.astype(float) ** 2, axes=1
            )
            / c.volume
        )


def ground_state(
    crystal,
    size,
    shift=(0, 0, 0),
    functional='PBE',
    width=0.0,
    smearing='gauss',
    bands=None,
    tol=5e-10,
    rounds=60,
    log=None,
    density=None,
    each=map,
):
    """The self-consistent ground state on a grid of momenta.

    tol: electrostatic energy of the last change of the density (Hartree). log(step, energy, change of the density, products with H): called after
    every step. density: rho(G) to start from; without it the free atoms. each: works like map; one that runs in several threads makes use of
    several processors. Returns a dictionary with the total energy and its parts, the bands [k, band], the momenta, the potential V(G) and the
    density."""
    c = crystal
    k, w = c.kpoints(size, shift)
    points = [Momentum(c, x) for x in k]
    filled = int(math.ceil(c.electrons / 2 - 1e-9))
    bands = bands or (max(filled + 4, int(1.2 * filled)) if width else filled)
    energy = Energy(c, functional)
    rho = c.symmetrise(c.from_atoms('density') if density is None else density)
    rho *= c.electrons / (rho[0].real * c.volume)
    mix = Mixer(c, 0.7, 0.8, memory=6, forget=300) if width else Mixer(c, 0.7)
    states = [None] * len(k)
    parts, V = energy(rho)
    error = 1e-2
    for step in range(rounds):
        limit = max(1e-8, min(1e-3, CARE * math.sqrt(error)))

        def states_at(p, start, V=V, limit=limit):
            p.set(V)
            found = lowest(p, bands, start, limit)
            p.forget()
            return found

        e, states, products = zip(*each(states_at, points, states))
        e = np.array(e)
        f, level, extra = fill(e, w, c.electrons, width, smearing)

        def density_at(p, x, weights):
            box = np.zeros(c.grid)
            add_density(box, p, x[:, weights > 1e-12], weights[weights > 1e-12])
            return box

        box = sum(each(density_at, points, states, w[:, None] * f))
        new = c.symmetrise(c.waves(box))
        error = mix.error(new - rho) * 2 * np.pi * c.volume
        single = float((w[:, None] * f * e).sum())
        if log:  # energy functional of Harris and Foulkes: needs only the old density
            total = single - c.volume * np.vdot(V, rho).real + sum(parts.values()) + c.ewald + extra
            log(step + 1, total, error, sum(products))
        if error < tol and limit < 4 * CARE * math.sqrt(tol):
            break
        rho = mix(rho, new)
        parts, V = energy(rho)
    # the energy functional of Kohn and Sham at the new density
    single -= c.volume * np.vdot(V, new).real
    parts, V_new = energy(new)
    total = single + sum(parts.values()) + c.ewald + extra
    return {
        'energy': total,
        'parts': {'single': single, **parts, 'ions': c.ewald, 'smearing': extra},
        'bands': e,
        'occupations': f,
        'fermi': level,
        'k': k,
        'weights': w,
        'V': V_new,
        'V_used': V,
        'density': new,
        'energy_of': energy,
        'steps': step + 1,
        'converged': error < tol,
        'states': states,
        'points': points,
    }
