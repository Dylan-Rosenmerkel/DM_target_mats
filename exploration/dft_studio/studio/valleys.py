"""The energy bands as bodies in the space of momenta: a landscape over a plane through the zone, and the surfaces of one energy around the band edges.

Both need the bands on a full grid of k-points: of a metal those near the Fermi level, which fermi_surface.keep() stores, of an insulator the four below
and the four above the gap, which keep() here stores. Between the k-points they are interpolated as for the Fermi surface."""

import base64
import functools
import json
import os

import numpy as np

from . import fermi_surface as F
from . import structures as S
from .files import fingerprint, read_json

EACH = 4  # bands kept on either side of a gap
FINE = 44  # squares along the longer side of the plane
AXES = {'x': np.eye(3)[0], 'y': np.eye(3)[1], 'z': np.eye(3)[2]}


def count(e, electrons, fermi, per_band):
    """Filled bands for each spin direction of e[spin, k, band], or None if that differs from one momentum to the next."""
    e = np.asarray(e, float)
    if len(e) == 1:
        n = electrons / per_band
        return [int(round(n))] if abs(n - round(n)) < 1e-3 else None
    n = (e < np.atleast_1d(np.asarray(fermi, float))[:, None, None]).sum(axis=2)
    return None if (n != n[:, :1]).any() else [int(x) for x in n[:, 0]]


def keep(k, e, filled, grid, per_band, turns=None):
    """What the pictures need of the energies e[spin, k, band] (eV) of an insulator or of bands that only touch. filled: number of filled bands for
    each spin direction, see count(). None if there is nothing on one side of the gap."""
    if filled is None:
        return None
    e = np.asarray(e, float)
    filled = [int(n) for n in np.broadcast_to(filled, len(e))]
    if min(filled) < 1 or max(filled) >= e.shape[2]:
        return None
    top = max(x[:, n - 1].max() for x, n in zip(e, filled))
    first, last = max(0, min(filled) - EACH), min(e.shape[2], max(filled) + EACH)
    return {
        'grid': [int(n) for n in grid],
        'k': np.round(k, 6).tolist(),
        'e': np.round(e[:, :, first:last] - top, 5).tolist(),  # from the highest filled state
        'first': first,
        'filled': filled,
        'electrons_per_band': int(per_band),
        **({} if turns is None else {'turns': np.array(turns).tolist()}),
    }


def stored(r):
    return r.get('zone') or r.get('fermi')


class Zone:
    """The bands of a run on the dense grid, and the first Brillouin zone around them."""

    def __init__(self, job, r):
        s, kept = job['structure'], stored(r)
        self.cell = np.array(s['cell'], float)
        self.dense = F.bands(self.cell, s['atoms'], kept, r.get('magnetic_moments')) if kept else None
        if self.dense is None:
            raise ValueError('This run did not keep its bands on a grid of momenta.')
        self.B = 2 * np.pi * np.linalg.inv(self.cell).T
        self.n = np.array(self.dense[0].shape[:3])
        self.planes = F.zone(self.B)
        self.grid, self.first = kept['grid'], kept['first']
        self.filled = kept.get('filled')
        self.toward = np.linalg.inv(self.B / self.n[:, None])  # d/dk (Cartesian) = toward @ d/d(grid step)
        self.flat = [i for i in range(3) if kept['grid'][i] == 1]

    def slope(self, e):
        """Change of a band with the momentum, eV Angstrom, on the grid."""
        return np.stack([(np.roll(e, -1, a) - np.roll(e, 1, a)) / 2 for a in range(3)], -1) @ self.toward.T

    def at(self, field, K):
        """A field on the grid at Cartesian momenta."""
        return F._sample(field, K @ np.linalg.inv(self.B / self.n[:, None]))

    def is_filled(self, spin, band):
        """Whether the band of an insulator lies below the gap. None for a metal."""
        return None if self.filled is None else self.first + band < self.filled[spin]

    def edges(self):
        """Highest filled and lowest empty energy on the dense grid."""
        v = [
            e[..., b].max()
            for s, e in enumerate(self.dense)
            for b in range(e.shape[-1])
            if self.is_filled(s, b)
        ]
        c = [
            e[..., b].min()
            for s, e in enumerate(self.dense)
            for b in range(e.shape[-1])
            if not self.is_filled(s, b)
        ]
        return float(max(v)), float(min(c))


def polygon(planes, normal, height):
    """The cut of the zone with the plane k . normal = height: its corners in order, Cartesian."""
    u = np.linalg.svd(normal[None])[2][1:]
    p = height * normal
    a, b = planes[0] @ u.T, planes[1] - planes[0] @ p  # a . x <= b in the plane
    use = np.linalg.norm(a, axis=1) > 1e-9
    if (b[~use] < -1e-9).any():
        return None
    a, b = a[use], b[use]
    corners = []
    for i in range(len(a)):
        for j in range(i):
            if abs(np.linalg.det(a[[i, j]])) > 1e-9:
                x = np.linalg.solve(a[[i, j]], b[[i, j]])
                if (a @ x <= b + 1e-7).all() and not any(np.linalg.norm(x - y) < 1e-6 for y in corners):
                    corners.append(x)
    if len(corners) < 3:
        return None
    X = np.array(corners)
    d = X - X.mean(0)
    return X[np.argsort(np.arctan2(d[:, 1], d[:, 0]))] @ u + p


def tiles(corners):
    """The polygon as many small triangles [t, 3, 3]."""
    p = corners[0]
    u = corners[1] - p
    u /= np.linalg.norm(u)
    n = np.cross(corners[1] - p, corners[2] - p)
    n /= np.linalg.norm(n)
    v = np.cross(n, u)
    x = np.stack([(corners - p) @ u, (corners - p) @ v], 1)
    low, size = x.min(0), np.ptp(x, axis=0)
    step = size.max() / FINE
    i, j = np.meshgrid(*[np.arange(int(np.ceil(s / step - 1e-6))) for s in size], indexing='ij')
    at = lambda a, b: p + np.outer(low[0] + step * (i + a), u) + np.outer(low[1] + step * (j + b), v)  # noqa: E731
    P = np.concatenate(
        [np.stack([at(0, 0), at(1, 0), at(1, 1)], 1), np.stack([at(0, 0), at(1, 1), at(0, 1)], 1)]
    )
    middle = corners.mean(0)
    cuts = []
    for a, b in zip(corners, np.roll(corners, -1, 0)):
        out = np.cross(b - a, n)
        out /= np.linalg.norm(out)
        cuts.append(out if out @ (a - middle) > 0 else -out)
    cuts = np.array(cuts)
    return F.clip(P, (cuts, (cuts * corners).sum(1)))


def best_plane(z):
    """The plane through the centre, across x, y or z, that comes nearest to both band edges."""
    if z.flat:
        b = np.linalg.inv(z.cell).T[z.flat[0]]
        return next((k for k, n in AXES.items() if abs(n @ b) > 0.999 * np.linalg.norm(b)), 'z')
    if z.filled is None:
        return 'z'
    top, low = z.edges()
    miss = {}
    for name in ('z', 'x', 'y'):
        P = polygon(z.planes, AXES[name], 0)
        K = tiles(P).reshape(-1, 3)
        E = [
            (z.is_filled(s, b), z.at(e[..., b : b + 1], K))
            for s, e in enumerate(z.dense)
            for b in range(e.shape[-1])
        ]
        miss[name] = (top - max(x.max() for f, x in E if f)) + (min(x.min() for f, x in E if not f) - low)
    return min(miss, key=lambda k: round(miss[k], 3))


def _loaded(folder):
    job, r = (read_json(os.path.join(folder, f)) for f in ('job.json', 'results.json'))
    return job, r


@functools.lru_cache(maxsize=4)
def _zone(folder, stamp):
    return Zone(*_loaded(folder))


def zone_of(folder):
    return _zone(folder, json.dumps(fingerprint(os.path.join(folder, 'results.json'))))


def names(folder):
    from . import tools as T

    b = T.bz(S.from_dict(_loaded(folder)[0]['structure']))
    return {k: b[k] for k in ('faces', 'points') if k in b}


def _short(x):
    """Numbers for the browser: 16-bit integers and what the largest stands for."""
    top = float(np.abs(x).max()) or 1.0
    return {'top': top, 'data': base64.b64encode(np.rint(x / top * 32767).astype('<i2').tobytes()).decode()}


def landscape(folder, axis=None, at=0.0):
    """The bands above the plane k . axis = at * (the furthest the zone reaches that way).

    -> {axis, axes to choose from, outline, points in the plane, k: corners of the triangles, bands: [{band, spin, filled, e, g, low, high}], ...};
    energies in eV from the highest filled state or the Fermi level, g: slope along x, y, z. k, e and g are packed by _short()."""
    z = zone_of(folder)
    axis = axis if axis in AXES else best_plane(z)
    normal = AXES[axis]
    known = names(folder)
    top = max(float(np.array(f)[:, 'xyz'.index(axis)].max()) for f in known['faces'])
    height = float(np.clip(at, 0, 0.98)) * top
    corners = polygon(z.planes, normal, height)
    K = tiles(corners).reshape(-1, 3)
    bands = []
    for s, e in enumerate(z.dense):
        for b in range(e.shape[-1]):
            f = e[..., b]
            y = z.at(f[..., None], K)[:, 0]
            bands.append(
                {
                    'band': z.first + b,
                    'spin': s,
                    'filled': z.is_filled(s, b),
                    'low': float(y.min()),
                    'high': float(y.max()),
                    'e': _short(y),
                    'g': _short(z.at(z.slope(f), K)),
                }
            )
    return {
        'axis': axis,
        'axes': [axis] if z.flat else list(AXES),
        'height': height,
        'top': top,
        'outline': np.round(corners, 5).tolist(),
        'points': {k: p for k, p in known['points'].items() if abs(np.dot(p, normal) - height) < 1e-3},
        'k': _short(K),
        'bands': bands,
        'spins': len(z.dense),
        'metal': z.filled is None,
        'grid': z.grid,
    }


def pockets(folder, x=0.1):
    """The surfaces on which the energy is x (eV) above the lowest empty state, and x below the highest filled one."""
    z = zone_of(folder)
    if z.filled is None:
        raise ValueError('A metal has a Fermi surface instead.')
    if not 0 < x <= 3:
        raise ValueError('The distance from the band edge must lie between 0 and 3 eV.')
    top, low = z.edges()
    out, fastest, size = [], 0, float(np.abs(z.B).sum())
    for s, e in enumerate(z.dense):
        for b in range(e.shape[-1]):
            full = z.is_filled(s, b)
            f = e[..., b] - (top - x if full else low + x)
            if f.min() >= 0 or f.max() < 0:
                continue
            P, _ = F.triangles(f)
            Q = F.folded(P @ (z.B / z.n[:, None]), z.B, z.planes)
            v = z.at(z.slope(f), Q)
            inside = float(((f < 0) if not full else (f >= 0)).mean())
            fastest = max(fastest, float(np.percentile(np.linalg.norm(v.reshape(-1, 3), axis=1), 99.5)))
            out.append({'band': z.first + b, 'spin': s, 'filled': full, 'share': inside, 'pos': Q, 'v': v})
    return {
        'sheets': [F.packed(q, size, fastest) for q in out],
        'size': size,
        'x': x,
        'gap': low - top,
        'spins': len(z.dense),
        'grid': z.grid,
        'zone': names(folder),
    }


def sections(job, r, extra):
    if not stored(r) or max(stored(r)['grid']) < 3:
        return []
    kept = stored(r)
    extra['zone'] = {'metal': 'filled' not in kept, 'grid': kept['grid']}
    return [
        {
            'id': 'zone',
            'title': 'Energy bands in 3D',
            'items': [],
            'folded': 'turn the bands with the mouse',
        }
    ]
