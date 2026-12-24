"""A compact cell for Quantum ESPRESSO, with everything it returns turned back to the cell of the job.

The primitive cell of a rhombohedral or body-centred crystal with a long axis consists of three long vectors with small angles between them. Its
box of grid points grows with the product of their lengths and is mostly wasted: SrSn2As2 needs 72 x 72 x 72 points for what fits into 32 x 32 x 72.
The same lattice also has short vectors. In that cell a ground state of SrSn2As2 takes 34 s instead of 135 s, with the same energy.

T is a matrix of integers with determinant 1: compact cell = T @ cell. Positions and momenta in space stay what they are; only their fractions change."""

import numpy as np
from ase.geometry import minkowski_reduce

GAIN = 1.25  # the grid must shrink by this factor to be worth it
GOALS = {'scf', 'relax', 'bands', 'dos', 'converge', 'eos'}


def same_grid(n, T):
    """Whether the grid of n[0] x n[1] x n[2] momenta holds the same momenta in both cells, and so does every grid made from it by one rule for
    each direction: only directions with the same number of points may mix."""
    n = np.asarray(n)
    return all((n[:, None] == n)[X != 0].all() for X in (T, inverse(T)))


def inverse(T):
    return np.rint(np.linalg.inv(T)).astype(int)


def grids(p):
    """Every grid of momenta that the settings of a job can lead to."""
    o = p.get('options') or {}
    yield p['kpts']
    yield from o.get('kgrids') or ()
    if o.get('nq'):
        yield o['nq']


def choose(job):
    """T, or None if the cell of the job is compact enough or must stay as it is."""
    if job['goal'] not in GOALS:
        return None
    cell = np.array(job['structure']['cell'], float)
    small, T = minkowski_reduce(cell)
    if np.linalg.det(T) < 0:
        T = -T
    long, short = (np.prod(np.linalg.norm(c, axis=1)) for c in (cell, small))
    return T if long > GAIN * short and all(same_grid(n, T) for n in grids(job['params'])) else None


def crystal(s, T):
    """A structure of Studio in the compact cell; every atom stays where it is in space."""
    X = inverse(T)
    return {
        **s,
        'cell': (T @ np.array(s['cell'], float)).tolist(),
        'atoms': [[a[0], *(np.array(a[1:4], float) @ X).tolist(), *a[4:]] for a in s['atoms']],
    }


def momenta(K, T):
    """Fractions of the reciprocal vectors of the compact cell."""
    return np.asarray(K) @ T.T


def frame(f, T):
    """One step of a relaxation, back in the cell of the job."""
    return {
        **f,
        'cell': (inverse(T) @ np.array(f['cell'])).tolist(),
        'pos': f['pos'] and (np.array(f['pos']) @ T).tolist(),
    }


def result(x, T):
    """What pw.x stored, back in the cell of the job. Energies, forces and stress are the same in both."""
    X = inverse(T)
    T = np.asarray(T)
    k = x['kfrac'] @ X.T
    turns = None if x['turns'] is None else np.rint(T.T @ x['turns'] @ X.T).astype(int)
    return {**x, 'cell': X @ x['cell'], 'kfrac': k, 'turns': turns}


def field(y, T):
    """A periodic function on the grid of the compact cell -> on a grid of the cell of the job.

    Both grids get the same number of points N along every direction. Then each point of one is a point of the other, and what is needed in between
    follows from the Fourier series of y, which for a density is complete."""
    from scipy.signal import resample

    N = max(y.shape)
    for axis, n in enumerate(y.shape):
        if n < N:
            y = resample(y, N, axis=axis)
    i = np.stack(np.meshgrid(*[np.arange(N)] * 3, indexing='ij'), -1) @ inverse(T) % N
    return y[i[..., 0], i[..., 1], i[..., 2]]
