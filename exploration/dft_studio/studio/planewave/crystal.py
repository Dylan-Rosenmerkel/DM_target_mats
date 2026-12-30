"""The crystal, its plane waves, its symmetry and the energy of its bare ions. Hartree atomic units."""

import functools
import math
from typing import NamedTuple

import numpy as np
import scipy.fft
import spglib
from scipy.special import erfc

from .hubbard import Shells

BOHR = 0.529177210903  # Angstrom
HARTREE = 27.211386245988  # eV


def good_size(n, shifts=()):
    """The next number that is fast to transform, with factors 2, 3 and 5, and that puts every shift of a symmetry (a fraction) on a grid point. A cell
    that repeats a smaller one seven times needs a factor 7 as well."""
    t = np.asarray(shifts, float)
    step = next((s for s in range(1, 49) if (np.abs(s * t - np.rint(s * t)) < 1e-4).all()), 1)
    n = -(-n // step)
    while True:
        m = n
        for p in (2, 3, 5):
            while m % p == 0:
                m //= p
        if m == 1:
            return n * step
        n += 1


def usual_origin(cell, places, numbers):
    """The origin of the space group in the international tables, as a fraction of this cell. From there all shifts of the symmetries are simple
    fractions, wherever the atoms of the crystal were put."""
    d = spglib.get_symmetry_dataset((cell, places, numbers), symprec=1e-5)
    d = d if isinstance(d, dict) else vars(d)
    return -np.linalg.solve(d['transformation_matrix'], d['origin_shift'])


class Symmetry(NamedTuple):
    """The operations x -> R x + t that leave a crystal as it is, in fractions of its cell. They count from an origin where the shifts t are simple
    fractions; `moved` takes the atoms there."""

    rotations: np.ndarray
    shifts: np.ndarray
    moved: np.ndarray


def exact(shifts):
    """Shifts of symmetries as the fractions that they are. They are found with small errors, like the places of the atoms."""
    for n in range(1, 49):
        whole = np.rint(n * shifts)
        if np.abs(n * shifts - whole).max() < 1e-4:
            return whole / n
    return shifts


def evened(places, kinds):
    """The places of the atoms, exactly opposite to each other as an inversion centre at the origin wants them. Symmetries are found with a small
    tolerance. But states are multiplied by the potential in pairs, as the real and the imaginary part of one function, and unless V(G) is real to the
    last digit, a little of each state gets into the other. The search for the states then cannot finish."""
    out = np.array(places)
    for i, x in enumerate(places):
        apart = places + x
        apart -= np.rint(apart)
        far = np.abs(apart).sum(axis=1) + [0 if kind == kinds[i] else np.inf for kind in kinds]
        out[i] -= apart[np.argmin(far)] / 2
    return out


NONE = Symmetry(np.eye(3, dtype=int)[None], np.zeros((1, 3)), np.zeros(3))


def symmetry_of(cell, places, numbers):
    """The Symmetry of a crystal. With an inversion centre, the origin is there."""
    found = spglib.get_symmetry((cell, places, numbers), symprec=1e-5)
    rotations, shifts = found['rotations'], found['translations']
    for R, t in zip(rotations, shifts):
        if (-np.eye(3) == R).all():  # x -> t - x: the centre t/2 becomes the origin
            moved = -t / 2
            break
    else:
        moved = -usual_origin(cell, places, numbers)
    shifts = shifts + moved - rotations @ moved
    return Symmetry(rotations, exact(shifts - np.rint(shifts)), moved)


class Crystal:
    """cell: rows in bohr; places: fractions of them; kinds: a Pseudo for every atom; cutoff: of the wave functions, Hartree.
    symmetry: whether to look for symmetry operations. A Symmetry, or another Crystal, lends its own, and its origin.
    spinor: with spin-orbit coupling. Every state then has a part with spin up and one with spin down and holds one electron, not two.
    U: {element: (shell such as '3D', Hubbard U in Hartree)}, see hubbard.py.
    charge: of the cell, in units of the elementary charge. It sits in a uniform background that makes the whole neutral.
    layer: for a slab with two different sides, where its dipole layer is (a fraction of the third side of the cell), see layer.py.
    moments: of a magnet, those that the atoms start with, in Bohr magnetons. The electrons with spin up and with spin down then have a density, a
    potential and states of their own, so that a state holds one electron, too. Atoms with different moments are different atoms for the symmetry.
    unpaired: how many electrons more have spin up than spin down, if that number is to stay; else the energy decides."""

    def __init__(
        self,
        cell,
        places,
        kinds,
        cutoff,
        symmetry=True,
        *,
        spinor=False,
        U=None,
        charge=0,
        layer=None,
        moments=None,
        unpaired=None,
    ):
        if spinor and moments is not None:
            raise ValueError('A magnet with spin-orbit coupling is more than this program can do.')
        self.moments = None if moments is None else np.array(moments, float)
        self.spins, self.unpaired = 1 if moments is None else 2, unpaired
        self.spinor, self.layer = spinor, layer
        self.holds = 1 if spinor or self.spins == 2 else 2  # electrons in a state
        self.room = 1 if spinor else 2  # electrons in a band, with both directions of the spin
        self.cell, self.places, self.kinds, self.cutoff = (
            np.array(cell, float),
            np.array(places, float),
            list(kinds),
            cutoff,
        )
        self.volume = abs(np.linalg.det(self.cell))
        self.reciprocal = 2 * np.pi * np.linalg.inv(self.cell).T
        self.electrons = sum(p.z for p in self.kinds) - charge
        self.species = list(dict.fromkeys(self.kinds))
        alike = [*zip(map(id, self.kinds), [0.0] * len(self.kinds) if moments is None else self.moments)]
        numbers = [list(dict.fromkeys(alike)).index(x) + 1 for x in alike]
        if isinstance(symmetry, bool):
            symmetry = symmetry_of(self.cell, self.places, numbers) if symmetry else NONE
        self.rotations, self.shifts, self.moved = symmetry.rotations, symmetry.shifts, symmetry.moved
        self.places = self.places + self.moved
        # whether there is an inversion centre, which is then at the origin
        self.inversion = any(
            (-np.eye(3) == R).all() and np.abs(t - np.rint(t)).max() < 1e-6
            for R, t in zip(self.rotations, self.shifts)
        )
        if self.inversion:
            self.places = evened(self.places, numbers)
        # plane waves of the density: |G|^2 / 2 < 4 cutoff
        top = np.sqrt(8 * cutoff)
        reach = (top * np.linalg.norm(self.cell, axis=1) / (2 * np.pi)).astype(int) + 1
        m = np.stack(np.meshgrid(*[np.arange(-n, n + 1) for n in reach], indexing='ij'), -1).reshape(-1, 3)
        g2 = ((m @ self.reciprocal) ** 2).sum(axis=1)
        keep = np.flatnonzero(g2 <= top**2)
        keep = keep[np.argsort(g2[keep], kind='stable')]
        self.m, self.g2 = m[keep], g2[keep]
        self.G = self.m @ self.reciprocal
        waves = len(self.m) / 8 * (2 if spinor else 1)
        # About so many numbers are the filled states of one momentum
        self.size = waves * math.ceil(self.electrons / self.room)
        self.reach = reach = np.abs(self.m).max(axis=0)
        self.grid = tuple(good_size(2 * int(n) + 1, self.shifts[:, x]) for x, n in enumerate(reach))
        self.right = np.flatnonzero(self.m[:, 2] >= 0)  # half of them tell all about a real function
        self.at = {}  # for each grid of transforms where the waves sit there, see _sits()
        self.number = np.full(2 * reach + 1, -1)  # index of the plane wave m, or -1
        self.number[tuple((self.m + reach).T)] = np.arange(len(self.m))
        self._shells()
        self.structure = {
            p: sum(self.phases(x) for x, kind in zip(self.places, self.kinds) if kind is p)
            for p in self.species
        }
        # with an inversion centre at the origin V(G) and the whole Hamiltonian are real, but for the spin-orbit coupling
        self.real_matrix = not spinor and self.inversion
        self.ewald = self._ewald()
        # a crystal to compare with may lack the element that has a U
        self.U = {e: x for e, x in (U or {}).items() if any(p.element == e for p in self.species)}
        self.shells = Shells(self, self.U) if self.U else None

    def phases(self, x, some=slice(None)):
        """exp(-iGx) for the plane waves of the density, or some of them, and a place x (fractions of the cell)."""
        out = 1.0
        for m, top, part in zip(self.m[some].T, self.reach, x):
            out = out * np.exp(-2j * np.pi * part * np.arange(-top, top + 1))[m + top]
        return out

    def index(self, m):
        """Where the plane waves m stand in the list, or -1."""
        out, inside = np.full(len(m), -1), (np.abs(m) <= self.reach).all(axis=1)
        out[inside] = self.number[tuple((m[inside] + self.reach).T)]
        return out

    def _shells(self):
        """Lengths of the plane waves, each once."""
        q = np.sqrt(self.g2)
        new = np.concatenate([[True], np.diff(q) > 1e-7])
        self.lengths, self.shell = q[new], np.cumsum(new) - 1

    def from_atoms(self, name):
        """A sum over the atoms: 'local' potential, 'density', 'core' charge or its 'kinetic' energy [plane wave], per volume."""
        out = np.zeros(len(self.m), complex)
        for p in self.species:
            if name in ('core', 'kinetic') and p.core is None:
                continue
            shapes = {
                'local': p.local_at,
                'density': p.density_at,
                'core': p.core_at,
                'kinetic': p.core_kinetic_at,
            }
            out += shapes[name](self.lengths)[self.shell] * self.structure[p]
        return out / self.volume

    def free_atoms(self):
        """[spin, plane wave]: the density of the free atoms, and in a magnet one for each direction of the spin."""
        n = self.from_atoms('density')
        if self.spins == 1:
            return n[None]
        shapes = {p: p.density_at(self.lengths)[self.shell] / p.z / self.volume for p in self.species}
        more = sum(m * shapes[p] * self.phases(x) for m, p, x in zip(self.moments, self.kinds, self.places))
        return np.array([n + more, n - more]) / 2

    def felt(self, spin, V, W, U):
        """What the electrons with this direction of the spin feel, out of the potentials of a magnet. Those of other crystals are the same for all."""
        if self.spins == 1 or V.ndim == 1:
            return V, W, U
        n = len(U or ()) // 2
        return V[spin], None if W is None else W[spin], U and U[spin * n : (spin + 1) * n]

    def turned(self, i):
        """What symmetry number i does to a function f(G): (where the value of every plane wave goes, the factor it gets)."""
        to = self.number[tuple((self.m @ self.rotations[i] + self.reach).T)]
        return to, self.phases(-self.shifts[i])

    @functools.cached_property
    def stars(self):
        """The plane waves that the symmetries turn into each other. A function with the symmetry of the crystal has f(G) = f(G') a* if symmetry number i
        takes G to G' with the factor a, see turned(). So it is known from one wave of each star.
        (Where the others of the star are for each of the first waves [wave, rotation], the mean of a* over all symmetries with this rotation, the star
        of every plane wave, its factor a*)."""
        ways = {}  # a cell of several smaller ones has many symmetries with the same rotation, one for each of the small cells
        for i, R in enumerate(self.rotations):
            ways.setdefault(R.tobytes(), []).append(i)
        step = np.array([(2 * self.reach[1] + 1) * (2 * self.reach[2] + 1), 2 * self.reach[2] + 1, 1])
        first, by = self.m @ step, np.full(len(self.m), -1)  # -1: it is the first one itself
        own = first.copy()
        for some in ways.values():
            to = self.m @ (self.rotations[some[0]] @ step)
            by[to < first] = some[0]
            first = np.minimum(first, to)
        heads = np.flatnonzero(first == own)
        order = np.argsort(own[heads])
        star = order[np.searchsorted(own[heads], first, sorter=order)]
        factor = np.ones(len(self.m), complex)
        for i in np.unique(by[by >= 0]):
            mine = by == i
            factor[mine] = self.phases(-self.shifts[i], mine).conj()
        where, mean = [], []
        for some in ways.values():
            where.append(self.index(self.m[heads] @ self.rotations[some[0]]))
            mean.append(sum(self.phases(self.shifts[i], heads) for i in some) / len(some) / len(ways))
        return np.array(where).T, np.array(mean).T, star, factor

    @functools.cached_property
    def balanced(self):
        """Whether a shift or an inversion takes every atom of a magnet to one of the same kind with the opposite moment. The bands of both directions of
        the spin are then the same at every momentum."""
        if self.spins == 1 or not self.moments.any():
            return self.spins == 2
        first = int(np.abs(self.moments).argmax())
        partners = [
            [q is p and abs(n + m) < 1e-9 for q, n in zip(self.kinds, self.moments)]
            for p, m in zip(self.kinds, self.moments)
        ]
        for j in np.flatnonzero(partners[first]):
            for sign in (1, -1):
                way = sign * self.places + self.places[j] - sign * self.places[first]
                apart = way[:, None] - self.places
                near = np.linalg.norm((apart - np.rint(apart)) @ self.cell, axis=2) < 1e-4
                if (near & partners).any(axis=1).all():
                    return True
        return False

    def symmetrise(self, f):
        """The part of f(G) that every symmetry of the crystal leaves alone."""
        if len(self.rotations) == 1:
            return f
        where, mean, star, factor = self.stars
        return (f[where] * mean).sum(axis=1)[star] * factor

    def __getstate__(self):
        """What another process needs to know of the crystal. The stars take much memory, and only the first process
        asks for them."""
        return {**{k: v for k, v in vars(self).items() if k != 'stars'}, 'at': {}}

    def finer(self, factor):
        """A grid with more points along each direction that all symmetries leave alone."""
        return tuple(good_size(2 * int(factor * n) + 1, self.shifts[:, x]) for x, n in enumerate(self.reach))

    def _sits(self, grid):
        """Where each plane wave, or the opposite one, sits on a grid of transforms whose last direction has only the waves from 0 on."""
        if grid not in self.at:
            a, b, c = np.where(self.m[:, 2] < 0, -self.m.T, self.m.T)
            self.at[grid] = (a % grid[0] * grid[1] + b % grid[1]) * (grid[2] // 2 + 1) + c
        return self.at[grid]

    def real(self, f, grid=None):
        """f(G) on the grid in real space (or on another grid that holds all of it). The function there must be real: f(-G) = f(G)*."""
        grid = grid or self.grid
        x = np.zeros((*grid[:2], grid[2] // 2 + 1), complex)
        x.ravel()[self._sits(grid)[self.right]] = f[self.right]
        return scipy.fft.irfftn(x, grid, norm='forward', overwrite_x=True)

    def waves(self, f):
        """The plane waves of a real function on the grid, or on another one that holds all of them."""
        out = scipy.fft.rfftn(f, norm='forward').ravel()[self._sits(f.shape)]
        return np.where(self.m[:, 2] < 0, out.conj(), out)

    def grid_of(self, size, shift=(0, 0, 0)):
        """(all momenta of a regular grid in fractions, the numbers of those that symmetry leaves, for each momentum the place of its partner among
        those). shift: 1 along a direction puts the grid half a step away from zero."""
        size, shift = np.array(size), np.array(shift)
        k = np.stack(np.meshgrid(*[np.arange(n) for n in size], indexing='ij'), -1).reshape(-1, 3)
        twice, label = 2 * k + shift, np.arange(len(k))
        for u in {tuple((s * R).ravel()) for R in self.rotations for s in (1, -1)}:
            # k R in units of the grid: k_j R_ji size_i / size_j. Only the turns that carry the whole grid into itself count: they are a group
            step = np.reshape(u, (3, 3)) * size / size[:, None]
            whole = np.rint(step).astype(int)
            if np.abs(step - whole).max() < 1e-6 and not ((shift @ whole - shift) % 2).any():
                image = (twice @ whole - shift) // 2 % size
                label = np.minimum(label, np.ravel_multi_index(tuple(image.T), size))
        chosen, partner = np.unique(label, return_inverse=True)
        x = twice / (2 * size)
        return x - np.floor(x + 0.5 - 1e-9), chosen, partner

    def kpoints(self, size, shift=(0, 0, 0)):
        """Momenta (fractions) that symmetry leaves of a regular grid, and their weights (sum 1)."""
        k, chosen, partner = self.grid_of(size, shift)
        return k[chosen], np.bincount(partner) / len(k)

    def _ewald(self):
        """Energy of the ions in a uniform background of electrons."""
        z = np.array([p.z for p in self.kinds])
        eta = 2.8 / self.volume ** (1 / 3)
        near = 7.0 / eta
        n = np.ceil(near * np.linalg.norm(self.reciprocal, axis=1) / (2 * np.pi)).astype(int) + 1
        T = np.stack(np.meshgrid(*[np.arange(-x, x + 1) for x in n], indexing='ij'), -1).reshape(-1, 3)
        E = 0.0
        for i in range(len(z)):
            apart = self.places[i] - self.places
            apart -= np.rint(apart)  # atoms may be given outside of the cell
            d = np.linalg.norm(apart[:, None] @ self.cell + T @ self.cell, axis=2)
            with np.errstate(divide='ignore', invalid='ignore'):
                y = np.where((d > 1e-8) & (d < near), erfc(eta * d) / d, 0)
            E += z[i] * (z @ y.sum(axis=1)) / 2
        n = np.ceil(14 * eta * np.linalg.norm(self.cell, axis=1) / (2 * np.pi)).astype(int) + 1
        m = np.stack(np.meshgrid(*[np.arange(-x, x + 1) for x in n], indexing='ij'), -1).reshape(-1, 3)
        g2 = ((m @ self.reciprocal) ** 2).sum(axis=1)
        m, g2 = m[g2 > 1e-10], g2[g2 > 1e-10]
        S = np.abs(np.exp(2j * np.pi * m @ self.places.T) @ z) ** 2
        E += 2 * np.pi / self.volume * (S * np.exp(-g2 / (4 * eta**2)) / g2).sum()
        return E - eta / np.sqrt(np.pi) * (z**2).sum() - np.pi * z.sum() ** 2 / (2 * self.volume * eta**2)
