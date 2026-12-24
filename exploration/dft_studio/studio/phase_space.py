"""Electron-phonon coupling that does not depend on the width of the Fermi surface.

A run replaces the two delta functions at the Fermi level by Gaussians of a finite width w on a finite grid of k-points. The coupling of the
vibrations with momentum q is then

    lambda_q(w) ~ <|g|^2>_q  X_q(w) / N(w),      X_q(w) = sum_nmk d_w(e_nk) d_w(e_mk+q),      N(w) = sum_nk d_w(e_nk).

The matrix elements g vary slowly, the number of electron pairs X_q does not. X_q and N need only the band energies, so they can be computed
again on a much denser grid with a narrow Gaussian, and lambda_q is multiplied by the ratio of the two. This is the weighted average of
Koretsune and Arita, Comput. Phys. Commun. 220, 239 (2017), arXiv:1610.09441.

One momentum needs more care: at q = 0 every band pairs with itself and X_0 grows without limit as the width shrinks. That peak can be
integrated, so its mean over the cell of the momentum grid is used there."""

import warnings

import numpy as np

NARROW = 0.12  # eV, width on the dense grid
DENSE = 72  # points of the dense grid along each reciprocal vector, about


def delta(x, w):
    return np.exp(-((x / w) ** 2)) / (w * np.pi**0.5)


def unfold(cell, atoms, k, e, grid, moments=None, turns=None):
    """Band energies on the whole grid, e[n1, n2, n3, band], from those at symmetry-distinct k-points (fractional). None if some are missing.
    moments: of the atoms, for a magnet; only rotations between atoms with equal moments are then used. turns: the matrices M by which k-points
    were left out (e(k) = e(k @ M)), where the program names them; otherwise they are found from the crystal."""
    if turns is None:
        turns = _turns(cell, atoms, moments)
    n = np.array(grid)
    out = np.full((*n, e.shape[1]), np.nan)
    for M in turns:
        q = (k @ M) * n
        i = np.rint(q).astype(int)
        if np.abs(q - i).max() < 1e-2:
            out[tuple((i % n).T)] = e
    return None if np.isnan(out).any() else out


def _turns(cell, atoms, moments):
    """Matrices M with e(k) = e(k @ M) from the symmetry of the crystal, with those of time reversal: e(k) = e(-k)."""
    import spglib
    from ase.data import atomic_numbers

    kinds = [atomic_numbers[a[0]] for a in atoms]
    if moments is not None:
        seen = []
        for i, (z, m) in enumerate(zip(list(kinds), moments)):
            same = (j for j, (y, o) in enumerate(seen) if y == z and abs(m - o) < 0.05)
            kinds[i] = next(same, len(seen))
            if kinds[i] == len(seen):
                seen.append((z, m))
        kinds = [v + 1 for v in kinds]
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        s = spglib.get_symmetry_dataset((np.array(cell), [a[1:4] for a in atoms], kinds), symprec=1e-4)
    return [sign * np.linalg.inv(r) for r in np.unique(s.rotations, axis=0) for sign in (1, -1)]


def densify(e, times):
    """Cubic interpolation of the periodic bands to a grid that is times[i] finer along axis i."""
    from scipy.ndimage import map_coordinates, spline_filter1d

    x = np.array(np.meshgrid(*[np.arange(n * t) / t for n, t in zip(e.shape, times)], indexing='ij'))
    out = []
    for b in range(e.shape[-1]):
        c = e[..., b]
        for axis in range(3):
            if c.shape[axis] > 1:
                c = spline_filter1d(c, axis=axis, mode='grid-wrap')
        out.append(map_coordinates(c, x, order=3, mode='grid-wrap', prefilter=False))
    return np.stack(out, -1)


def pairs(e, ef, w):
    """(X_q for every q of the grid, N): electron pairs and states at the Fermi level, per cell and spin."""
    a = delta(e - ef, w).sum(-1)
    f = np.fft.rfftn(a)
    return np.fft.irfftn(np.abs(f) ** 2, a.shape, axes=(0, 1, 2)) / a.size, float(a.mean())


def cell_mean(x, points):
    """Mean of the periodic field x over the box of points[i] grid points around every point; faces are shared with the next box."""
    for axis, p in enumerate(points):
        w = np.ones(p) if p % 2 else np.array([0.5, *np.ones(p - 1), 0.5])
        h = len(w) // 2
        x = sum(v / p * np.roll(x, s, axis) for v, s in zip(w, range(-h, h + 1)))
    return x


def correction(cell, e, ef, widths, q, qgrid):
    """Factors for lambda_q(w). e: band energies on the whole k-point grid (eV); q: momenta in units of the steps of that grid.

    -> {dos: states at the Fermi level (per eV, spin and cell; tetrahedron method), dense: the same from the interpolated bands, point:
    [q][width], cell: [q][width]}. The two densities of states agree when the k-point grid is dense enough. `point` takes X_q at
    the momentum itself (its cell for q = 0) and gives the answer; `cell` takes the mean over the cell of every momentum. The two agree when
    the momentum grid is dense enough."""
    from ase.dft.dos import linear_tetrahedron_integration

    n = np.array(e.shape[:3])
    reach = 4 * max(widths)
    e = e[..., (e.min((0, 1, 2)) < ef + reach) & (e.max((0, 1, 2)) > ef - reach)]
    times = np.array([1 if v == 1 else max(2, round(DENSE / v)) for v in n])
    x, dense = pairs(densify(e, times), ef, NARROW)
    box = cell_mean(x, n * times // np.array(qgrid))
    q = np.array(q, int)

    def at(field, shift):
        return field[tuple((shift % np.array(field.shape)).T)]

    zero = (q % n == 0).all(1)
    best = np.where(zero, at(box, q * times), at(x, q * times)) / dense
    mean = at(box, q * times) / dense
    now = []
    for w in widths:
        y, states = pairs(e, ef, w)
        now.append(at(y, q) / states)
    now = np.maximum(np.array(now).T, 1e-9)
    dos = linear_tetrahedron_integration(np.array(cell), e, np.array([ef - 0.02, ef, ef + 0.02])).mean()
    return {
        'dos': float(dos),
        'dense': dense,
        'point': (best[:, None] / now).round(5).tolist(),
        'cell': (mean[:, None] / now).round(5).tolist(),
    }
