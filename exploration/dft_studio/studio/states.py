"""Densities of states from band energies on a grid of k-points.

Every band is drawn on a finer mesh and each point of the mesh counted in its energy bin, so no state is lost, however flat its band is. Programs
that evaluate the curve at single energies miss bands narrower than their energy step."""

import math

import numpy as np

MESH = 60  # points of the finer mesh along each direction in which the bands move
MOST = 6e7  # points times bands; large cells have flat bands and need a coarser mesh
POINTS = 6000  # energies of a curve, at most


def finer(y, times):
    """The periodic field y[n1, n2, n3] on a mesh times[i] finer along direction i: cubic curves through four neighbours along each direction."""
    for axis, m in enumerate(times):
        if m > 1:
            t = (np.arange(m) + 0.5) / m
            c = (
                np.array(
                    [-t + 2 * t**2 - t**3, 2 - 5 * t**2 + 3 * t**3, t + 4 * t**2 - 3 * t**3, t**3 - t**2]
                )
                / 2
            )
            y = np.stack([np.roll(y, -j, axis) for j in (-1, 0, 1, 2)], axis=-1) @ c
            shape = list(y.shape[:3])
            shape[axis] *= m
            y = np.moveaxis(y, -1, axis + 1).reshape(shape)
    return y


def mesh(shape, bands):
    """How much finer the mesh is along each direction."""
    along = [n for n in shape if n > 1]
    size = min(MESH, (MOST / max(bands, 1)) ** (1 / max(len(along), 1)))
    return [max(1, math.ceil(size / n)) if n > 1 else 1 for n in shape]


def density(e, shares, low, high, width):
    """States per eV (one for each band and k-point of the zone) between two energies.

    e[n1, n2, n3, band]: energies on the whole grid, eV. shares: {name: the same shape}, the part of every state that belongs to the name.
    width: standard deviation of the Gaussian that every state is spread over. -> (energies, all states, {name: its share})."""
    step = max(0.4 * width, (high - low) / POINTS)
    E = low + step * np.arange(max(2, int((high - low) / step) + 1))
    times = mesh(e.shape[:3], e.shape[3])
    rim = math.ceil(6 * width / step)  # bins beyond both ends, whose states reach into the curve
    bins = len(E) + 2 * rim
    out = np.zeros((1 + len(shares), bins))
    for n in range(e.shape[3]):
        x = (finer(e[..., n], times).ravel() - low) / step + rim
        i = np.floor(x).astype(int)
        ok = (i >= 0) & (i < bins - 1)
        if not ok.any():
            continue
        i, x = i[ok], (x - i)[ok]
        for row, w in zip(out, [None, *shares.values()]):
            v = 1.0 if w is None else np.clip(finer(w[..., n], times).ravel()[ok], 0, None)
            row += np.bincount(i, v * (1 - x), bins) + np.bincount(i + 1, v * x, bins)
    bell = np.exp(-0.5 * (np.arange(-rim, rim + 1) * step / width) ** 2)
    bell /= bell.sum() * step * np.prod(e.shape[:3]) * np.prod(times)
    out = np.array([np.convolve(row, bell, 'valid') for row in out])
    return E, out[0], dict(zip(shares, out[1:]))
