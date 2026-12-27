"""How many k-points: grids that are dense enough for the question and keep the symmetry of the crystal."""

import math

import numpy as np

from .accuracy import QUALITY
from .symmetries import spglib

# goals that sum over all momenta after the ground state: how much closer together these must be
DENSER = {'dos': 0.6, 'optics': 0.75, 'tddft': 0.75, 'plasmon': 0.75, 'ribbon': 0.75}
WIDE = 1.7  # how much wider the spacing may be for exact exchange in Studio's own engine
ELEMENT = 0.2  # 1/A: spacing for the crystals of the elements that a defect is compared with
TC_SPACING = {'quick': 0.7, 'standard': 0.5, 'tight': 0.35}  # between the momenta of a coupling run, 1/A
# Goals that need the momenta k = -k at the edge of the zone
EVEN = ('optics', 'tddft', 'plasmon', 'topology')
# every pair of k-points contributes to the Migdal effect, so few are enough
MIGDAL_SPACING = {'quick': 0.7, 'standard': 0.5, 'tight': 0.35}
GW_SPACING = {'quick': 0.5, 'standard': 0.35, 'tight': 0.25}


def reciprocal_lengths(cell):
    """Lengths of the three reciprocal vectors, 1/A with 2 pi."""
    return 2 * np.pi * np.linalg.norm(np.linalg.inv(np.asarray(cell)), axis=0)


def turns(at):
    """The rotations of a crystal, and what time reversal makes of them, as integer matrices for momenta in fractions of the reciprocal vectors."""
    d = spglib and spglib.get_symmetry((at.cell[:], at.get_scaled_positions(), at.numbers), symprec=1e-3)
    if d is None:
        return np.stack([np.eye(3, dtype=int), -np.eye(3, dtype=int)])
    R = np.rint(np.linalg.inv(d['rotations'])).astype(int).transpose(0, 2, 1)
    return np.unique(np.concatenate([R, -R]), axis=0)


def keeping(n, R):
    """Which of the rotations R turn the grid of n[0] x n[1] x n[2] momenta into itself."""
    n = np.asarray(n)
    return ((n[:, None] * R) % n == 0).all(axis=(1, 2))


def different(n, R):
    """How many momenta of a grid have to be computed: those that no rotation turns into each other."""
    n = np.asarray(n)
    grid = np.stack(np.meshgrid(*map(np.arange, n), indexing='ij'), -1).reshape(-1, 3)
    first = np.full(len(grid), len(grid))
    for r in R[keeping(n, R)]:
        x = np.rint((grid / n) @ r.T * n).astype(int) % n
        first = np.minimum(first, (x[:, 0] * n[1] + x[:, 1]) * n[2] + x[:, 2])
    return len(np.unique(first))


def tied(at, flat=None):
    """The axes that need the same number of k-points so that every rotation of the crystal turns the grid into itself. In a body-centred
    tetragonal crystal these are all three, although its reciprocal vectors differ in length."""
    R, empty = turns(at), [] if flat is None else np.atleast_1d(flat)
    for group in ([], [0, 1], [0, 2], [1, 2], [0, 1, 2]):
        n = [17 if i in group else x for i, x in enumerate((7, 11, 13))]
        if keeping([1 if i in empty else x for i, x in enumerate(n)], R).all():
            return group
    return []


def kgrid(cell, dk, flat=None):
    """Points per direction so that the spacing along each reciprocal vector is at most dk (1/A, with 2 pi). flat: axis with vacuum, or several.

    With the atoms instead of only the cell the grid also gets the symmetry of the crystal wherever that leaves no more momenta to compute."""
    b = reciprocal_lengths(getattr(cell, 'cell', cell)[:])
    n = [max(1, int(math.ceil(x / dk - 1e-6))) for x in b]
    flat = [] if flat is None else [int(i) for i in np.atleast_1d(flat)]
    for i in flat:
        n[i] = 1
    if hasattr(cell, 'cell') and len({x for i, x in enumerate(n) if i not in flat}) > 1:
        group = tied(cell, flat)
        same = [max(n[j] for j in group) if i in group and i not in flat else x for i, x in enumerate(n)]
        if same != n and different(same, R := turns(cell)) <= different(n, R):
            return same
    return n


def reference_grid(job, cell, flat=None):
    """k-points for the crystal that a surface, an interface or a ribbon is compared with: as close together as those of the run itself, so that both
    are equally accurate. cell: of that crystal; for surfaces and interfaces its first two vectors are those of the run."""
    k, b = job['params']['kpts'], reciprocal_lengths(job['structure']['cell'])
    along = [0] if job['goal'] == 'ribbon' else [0, 1]
    n = kgrid(cell, max(b[i] / k[i] for i in along), flat)
    return tuple(n) if job['goal'] == 'ribbon' else (int(k[0]), int(k[1]), n[2])


def element_grid(reference, hybrid):
    """k-points for the crystal of an element that an atom of a defect comes from or goes to. With exact exchange the time grows with the square of their
    number: a crystal of two atoms would take longer than the defect."""
    n = [int(v) for v in reference['kpts']]
    if not hybrid or reference.get('metal'):
        return tuple(n)
    return tuple(min(a, b) for a, b in zip(n, kgrid(reference['structure']['cell'], WIDE * ELEMENT)))


def spacing_factor(kind, metal, goal):
    """How much wider than for a plain ground state of a semiconductor the k-point spacing may be, or how much narrower it must be.

    Forces on displaced atoms: 1.4 times the spacing keeps them within 0.1 % in Si and GaAs. In Al the error is 3 % already at the usual
    spacing of a metal, so metals get no such discount (speed/force_grid.py).
    """
    x = 0.7 if metal else 1.6 if kind in ('molecular', 'porous') else 1.0
    if goal in ('phonons', 'heat', 'conduct', 'defect', 'barrier', 'dynamics', 'facets') and not metal:
        x *= 1.4
    return x * DENSER.get(goal, 1)


def spacing(quality, kind, metal, goal):
    """Largest distance between k-points (1/A). GW with the interaction cut off at the edge of the k-point supercell needs few points: the
    gap of silicon moves by 10 meV or less from 0.5 to 0.2 per Angstrom. Parities only need a sound density."""
    if goal == 'gw':
        return GW_SPACING[quality]
    if goal == 'migdal':
        return MIGDAL_SPACING[quality]
    if goal == 'tc':
        return TC_SPACING[quality] / 2
    x = QUALITY[quality]['dk'] * spacing_factor(kind, metal, goal)
    return max(x, 0.25) if goal == 'topology' else x


def own_grids(at, k, dk, flat, metal, goal):
    """The grids for Studio's own engine where they differ from the usual grid k with the spacing dk: {'plain': None or {kpts, text}, 'exact': the same
    for functionals with exact exchange}.

    The grid is for the ground state only, because spectra are summed on a finer mesh that the engine makes itself.

    With exact exchange the time grows with the square of the number of momenta there. The gap of silicon is 13 meV larger with 4 x 4 x 4 of them than with 6 x 6 x 6 in
    HSE06, and 53 meV in PBE0. If the difference falls like 1/n^2, the grid for "standard", 6 x 6 x 6, is right to about 10 and 40 meV."""
    dk /= DENSER.get(goal, 1)

    def grid(spacing, text):
        n = [min(a, b) for a, b in zip(k, kgrid(at, spacing, flat))]
        return {'kpts': n, 'text': text} if n != k else None

    if goal == 'topology':
        plain = 'For the ground state only. The parities and the Wannier centres are computed at momenta of their own.'
    else:
        plain = 'For the ground state, which needs no more. The spectrum is then summed on a much finer mesh of its own.'
    exact = 'Coarser than usual: with exact exchange the time grows with the square of the number of k-points, and the gap of silicon is already right to about 0.01 eV with HSE06 and 0.04 eV with PBE0.'
    return {'plain': grid(dk, plain), 'exact': None if metal else grid(WIDE * dk, exact)}


def coarse(grid):
    """The grid on which a hybrid finds its density before a run that needs a dense one."""
    return [(int(n) + 1) // 2 for n in grid]
