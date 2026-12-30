"""The goal `berry`: which way electrons drift and point in every band. Turns the model of a run, Wannier functions (curvature.py) or the bands around
single momenta from the built-in engine (planewave/patches.py), into the page of the run.

The numbers for the page and for lists are computed once, when the run ends; the bands above a plane of momenta when somebody looks at them."""

import functools
import json
import os
import time

import numpy as np

from . import curvature as C
from . import models
from . import structures as S
from . import tools as T
from . import valleys as V
from .files import fingerprint, stored
from .items import item
from .planewave.patches import Patches
from .symmetries import spglib

VERSION = 4
BUDGET = 25.0  # s for the momenta of one evaluation; decides how many there are
NEAR = 4  # bands shown on either side of the gap or the Fermi level
SMALL = 0.05  # A^2: less curvature than this is none
SPLIT = 1e-3  # eV: a smaller distance between the two spins counts as none
LEAST = 1e-3  # A^2: less curvature than this counts as none
# A spin Hall conductivity that is smaller than this may as well be zero. In the gap that of MoS2 moves by 0.0008 e^2/h from a cutoff of 400 eV to 1088 eV
FAINT = {'e²/h': 0.004, 'S/cm': 2.0}
SHORT = 0.35  # 1/A: a band edge closer than this to a momentum with k = -k was moved there by the spin
AXES = 'xyz'


def has_inversion(at):
    """Whether the crystal is its own mirror image through a point. None if the symmetry cannot be found."""
    x = spglib and spglib.get_symmetry(
        (at.cell[:], at.get_scaled_positions(), at.get_atomic_numbers()), symprec=1e-3
    )
    return None if not x else any((r == -np.eye(3)).all() for r in x['rotations'])


def even_grid(cell, flat, number):
    """About `number` momenta, equally dense in every direction."""
    b = np.linalg.norm(np.linalg.inv(cell), axis=0)
    use = [i for i in range(3) if i != flat]
    step = (np.prod(b[use]) / number) ** (1 / len(use))
    return [1 if i == flat else max(4, round(b[i] / step)) for i in range(3)]


def affordable(work, budget=BUDGET):
    """How many momenta `work(k)` does within the budget, from a trial with 64 of them; the second trial counts, when the libraries are awake."""
    k = np.random.default_rng(0).random((64, 3))
    for _ in range(2):
        start = time.perf_counter()
        work(k)
        each = (time.perf_counter() - start) / len(k)
    return budget / each


class Run:
    """The model of a finished run and what the pages ask it."""

    def __init__(self, job, folder):
        self.structure, self.at = job['structure'], S.from_dict(job['structure'])
        self.facts = models.facts(job, folder)
        self.flat = S.vacuum_axis(self.at)
        # its results also hold the current of the spin
        self.engine = job['engine'] == 'builtin' and not self.facts.own
        if self.engine:
            self.model, self.whole = Patches.load(os.path.join(folder, models.PATCHES), models.together), True
            self.first = self.model.first
        else:
            self.model, self.whole = C.from_run(folder, job['structure'])
            self.first = ((job.get('meta') or {}).get('plan') or {}).get('first', 0)
        self.filled = self.facts.filled
        if not 0 < self.filled < self.model.n:
            raise ValueError('This model holds the filled bands only.')
        self.per_band = 2 if self.facts.double else 1
        self.magnetic = not self.facts.reversal
        # neither curvature nor spin, by symmetry
        if self.facts.own:  # the atoms do not tell the symmetry of what a person wrote
            self.none = self.inversion = not self.magnetic and self._flat()
        else:
            self.inversion = has_inversion(self.at)
            self.none = bool(self.inversion) and not self.magnetic
        self.B = 2 * np.pi * np.linalg.inv(np.array(self.structure['cell'], float)).T
        self.normal = None
        if self.flat is not None:
            n = np.cross(*(self.B[i] for i in range(3) if i != self.flat))
            self.normal = (
                n / np.linalg.norm(n) * (1 if n @ np.array(self.structure['cell'])[self.flat] > 0 else -1)
            )

    def _flat(self):
        """Whether all bands together have no curvature at a dozen momenta without any symmetry."""
        k = self._still(np.random.default_rng(5).random((12, 3)))
        return bool(np.abs(self.model.states(k, self.filled, only=())['sea']).max() < 1e-4)

    def grid(self, work, most):
        return even_grid(self.structure['cell'], self.flat, min(affordable(work), most))

    def along(self, W):
        """The component that counts: across a layer, else the vector itself."""
        return W if self.normal is None else W @ self.normal

    def edge(self, band, sign):
        """The momentum (fractions) where a band is highest (sign 1) or lowest (-1), and its energy: the best of a grid, then closer and closer."""
        k = C.even(even_grid(self.structure['cell'], self.flat, 1500 if self.flat is not None else 3000))
        k = np.concatenate([self._still(k - 0.5), self.special()[1]])
        e = sign * self.model.energies(k)[:, band]
        best, value = k[e.argmax()], e.max()
        width = 1.5 / np.array(
            even_grid(self.structure['cell'], self.flat, 1500 if self.flat is not None else 3000)
        )
        for _ in range(7):
            q = best + self._still(C.even([1 if i == self.flat else 7 for i in range(3)]) - 0.5) * 2 * width
            e = sign * self.model.energies(q)[:, band]
            if e.max() > value + 1e-9:  # stay on a momentum of high symmetry as long as nothing beats it
                best, value = q[e.argmax()], e.max()
            width = width / 2.5
        return best, float(sign * value)

    def _still(self, k):
        k = np.array(k, float)
        if self.flat is not None:
            k[:, self.flat] = 0
        return k

    def special(self):
        """Names and fractions of the momenta of high symmetry."""
        p = T.bz(self.at).get('frac') or {'G': [0, 0, 0]}
        return list(p), self._still(list(p.values()))

    def name(self, k):
        """'K' or 'near K' or '(0.1, 0.2, 0)' for a momentum in fractions."""
        names, q = self.special()
        d = [min(self._length(s * k - x) for s in (1, -1)) for x in q]
        i = int(np.argmin(d))
        label = 'Gamma' if names[i] == 'G' else names[i]
        if d[i] < 0.01:
            return label
        return f'near {label}' if d[i] < 0.12 else f'({", ".join(f"{x:.3f}" for x in k)})'

    def nearest(self, k):
        """How far (1/A) the closest momentum of high symmetry is."""
        return min(self._length(k - x) for x in self.special()[1])

    def _length(self, k):
        """Of a momentum in 1/A, up to a reciprocal vector."""
        k = k - np.round(k)
        near = np.stack(np.meshgrid(*[(-1, 0, 1)] * 3, indexing='ij'), -1).reshape(-1, 3)
        return float(np.linalg.norm((k + near) @ self.B, axis=1).min())


def _round(x, n=4):
    return None if x is None else (np.round(np.asarray(x, float), n) + 0.0).tolist()  # + 0.0 makes -0 a 0


def compute(job, r, folder):
    """Everything about a run except the bands above a plane."""
    run = Run(job, folder)
    m, n = run.model, run.filled
    zone = m.energies(C.even(even_grid(m.cell, run.flat, 2500 if run.flat is not None else 5000)))
    gap = float(zone[:, n].min() - zone[:, n - 1].max())
    metal = r['gap']['metal'] if run.engine else gap < run.facts.closed or run.facts.level != n
    grid = run.grid(lambda k: m.states(k, n, only=()), 20000)
    level = None
    if metal:
        level = r['gap']['fermi'] if run.engine else C.fermi_level(m, run.facts.level, grid)
    out = {
        'layer': run.flat is not None,
        'normal': _round(run.normal),
        'inversion': run.inversion,
        'magnetic': run.magnetic,
        'none': run.none,
        'whole': run.whole,
        'spin': m.S is not None,
        'metal': metal,
        'grid': grid,
        'bands': [m.n, n, run.first],
    }
    sea = level if metal else n
    names, k = run.special()
    x = m.states(k, sea)
    e, W = x['e'], C.levels(x['e'], x['W'])
    s = None if x['s'] is None else C.levels(e, x['s'])
    lies = run.flat is not None and abs(run.normal[2]) > 0.999  # light along z falls on the layer
    light = m.states(k, n, only=('p',))['p'] if lies and not metal else None
    zero = level
    if not metal:
        spots = {'top': run.edge(n - 1, 1), 'bottom': run.edge(n, -1)}
        zero = spots['top'][1]
        out['gap'] = spots['bottom'][1] - spots['top'][1]
        out['edges'] = {side: _edge(run, side, q) for side, (q, _) in spots.items()}
    out['zero'] = zero
    out['points'] = [
        {
            'name': a,
            'k': _round(q),
            'e': _round(e[i, n - 1 : n + 1] - zero),
            'W': _round(x['sea'][i]),
            'top': _round(W[i, n - 1]),
            'bottom': _round(W[i, n]),
            's': None if s is None else _round(s[i, n - 1]),
            'split': None if s is None or n < 2 else float(e[i, n - 1] - e[i, n - 2]),
            'light': None if light is None else _turning(light[i], e[i], run.per_band),
        }
        for i, (a, q) in enumerate(zip(names, k))
    ]
    if not run.none:
        q = C.even(grid) - 0.5
        if not run.magnetic:
            q = q[C.one_of_two(grid)[0]]  # at -k the opposite
        q = np.concatenate([run._still(q), k])
        f = run.along(m.states(q, sea, only=())['sea'])
        size = np.abs(f) if f.ndim == 1 else np.linalg.norm(f, axis=1)
        i = int(size.argmax())
        most, value = q[i], f[i]
        if not run.magnetic and run.nearest(-most) < run.nearest(most) - 1e-6:
            most, value = -most, -value  # the one of the pair k, -k that the table of momenta lists
        out['largest'] = {'k': _round(most), 'name': run.name(most), 'W': _round(value)}
        if not run.magnetic:
            out['uneven'] = _uneven(run, q, f, sea)
        b, path = _path(job, r, run)
        if b and path and len(path) == len(b['x']):
            out['path'] = _along_path(run, np.array(path, float), b, sea, zero, n)
    if run.magnetic:
        out['hall'] = _sweep(run, out, spin=False)
    if m.S is not None:
        out['spin_hall'] = _swept(run, r, out) if run.engine else _sweep(run, out, spin=True)
    return out


def _path(job, r, run):
    """The bands along the lines of high symmetry that the curvature is drawn on, and their momenta."""
    if run.engine:
        b = r.get('bands_soc') or r.get('bands')
    elif run.facts.own:
        b = r.get('bands')
    else:
        return (r.get('wannier') or {}).get('bands'), job['meta'].get('kpts')
    return b, (b or {}).get('kpts')


def _speed(v):
    """Three digits, written out: 11,000 m/s."""
    v = float(f'{v:.3g}')
    return f'{v:,.0f} m/s' if v >= 100 else f'{v:g} m/s'


def _uneven(run, k, W, sea):
    """How far the model is from what holds at -k in a crystal without magnetism: the opposite curvature. As a share of the largest curvature there."""
    some = np.argsort(np.abs(W) if W.ndim == 1 else np.linalg.norm(W, axis=1))[:: -max(1, len(W) // 200)]
    back = run.along(run.model.states(-k[some], sea, only=())['sea'])
    return float(np.abs(W[some] + back).max() / max(np.abs(W[some]).max(), 1e-9))


def _turning(p, e, per_band):
    """From -1 to 1: how much more light that turns counter-clockwise, seen from above, lifts an electron over the gap here than light of the other
    sense. p [empty, filled, 2]; from the highest filled level to the lowest empty one of either spin. States that share an energy e [band] count together: one
    of them alone is an arbitrary mixture."""
    n, joined = p.shape[1], np.diff(e) < C.LEVEL
    first, last = n - 1, n + (per_band == 1)
    while first > 0 and joined[first - 1]:
        first -= 1
    while last < len(joined) and joined[last]:
        last += 1
    p = p[: last - n + 1, first:].sum((0, 1))
    return None if p.sum() < 1e-6 else float((p[0] - p[1]) / p.sum())


def _edge(run, side, k):
    """What a hole (side 'top') or an electron ('bottom') at the band edge is like."""
    m, n = run.model, run.filled
    band, other = (n - 1, n - 2) if side == 'top' else (n, n + 1)
    x = m.states([k])
    W = C.levels(x['e'], x['W'])[0, band]
    out = {'k': _round(k), 'name': run.name(k), 'W': _round(W)}
    if x['s'] is None or not 0 <= other < m.n:
        return out
    out['split'] = float(abs(x['e'][0, band] - x['e'][0, other]))
    if out['split'] < SPLIT or run.none:
        return out
    out['s'] = _round(C.levels(x['e'], x['s'])[0, band])
    # an edge pushed away from a momentum with k = -k, where both spins have the same energy
    still = np.array([q for q in np.ndindex(2, 2, 2) if run.flat is None or not q[run.flat]]) / 2
    d = [run._length(k - q) for q in still]
    i = int(np.argmin(d))
    if 0.002 < d[i] < SHORT and not run.magnetic:
        e = m.energies([still[i]])[0]
        gain = (x['e'][0, band] - e[band]) * (1 if side == 'top' else -1)
        if gain > 1e-4 and abs(e[band] - e[other]) < SPLIT:
            out['rashba'] = {
                'from': run.name(still[i]),
                'distance': d[i],
                'energy': float(gain),
                'alpha': C.rashba(gain, d[i]),
            }
    return out


def _along_path(run, k, b, sea, zero, n):
    """Curvature of the filled states, and the spin of the bands near the gap, along the band path."""
    m = run.model
    x = m.states(k, sea)
    keep = slice(max(0, n - 2 * NEAR), min(m.n, n + 2 * NEAR))
    out = {
        'x': _round(b['x'], 5),
        'ticks': b['ticks'],
        'W': _round(run.along(x['sea']), 3),
        'e': _round(x['e'][:, keep] - zero),
    }
    if x['s'] is not None:
        out['s'] = _round(C.levels(x['e'], x['s'])[:, keep], 2)
    return out


def _sweep(run, x, spin):
    """The Hall conductivity of charge or spin against the Fermi level: {E, y, unit, at: value at the Fermi level or in the gap, error}.

    For a layer in e^2 / h (spin: hbar / e of that), for a crystal in S/cm. y [energy, 3] runs over (yz, zx, xy) for charge, and over the three cases in
    which spin, current and field are at right angles for the spin."""
    m = run.model
    zero = x['zero']
    middle = 0.0 if x['metal'] else x['gap'] / 2
    room = run.facts.scale * (1.0 if x['metal'] else 0.6) + (0 if x['metal'] else x['gap'] / 2)
    E = np.linspace(middle - room, middle + room, 81)
    grid = run.grid(lambda k: m.states(k, only=('J' if spin else 'W',)), 30000)
    y, error = C.hall(m, E + zero, grid, spin, reversal=not run.magnetic)
    if not spin:
        y, error = y * run.per_band, error * run.per_band
    return _line(run, E, y, error, grid)


def _swept(run, r, x):
    """The same for the current of the spin, which the built-in engine has added up already."""
    s = r['patches']['spin_current']
    return _line(run, np.array(s['E']) - x['zero'], np.array(s['y']), np.array(s['error']), s['mesh'])


def _line(run, E, y, error, grid):
    unit = 'S/cm'
    if run.flat is not None:
        cell = run.model.cell
        height = abs(np.linalg.det(cell)) / np.linalg.norm(
            np.cross(*(cell[i] for i in range(3) if i != run.flat))
        )
        scale = height * 1e-8 / (C.CONDUCTANCE / (2 * np.pi))
        y, error, unit = y * scale, error * scale, 'e²/h'
    return {
        'E': _round(E),
        'y': _round(y, 4),
        'at': _round(y[40], 4),
        'error': _round(error[40], 4),
        'unit': unit,
        'grid': grid,
    }


def first(job, r, folder):
    """The evaluation of a finished run, kept in its folder."""
    version = [VERSION, models.stamp(folder)] + [
        fingerprint(p) if os.path.exists(p) else None
        for p in (os.path.join(folder, f) for f in ('wannier_tb.dat', 'spin.npz'))
    ]
    return stored(folder, 'berry.json', version, lambda: compute(job, r, folder))


def outdated(r):
    """Whether the results of a run hold an evaluation by an older version of this file. Before version 4 the spin Hall conductivity had the wrong sign."""
    return bool(r.get('berry')) and r['berry'].get('version', [0])[0] != VERSION


# ---------------------------------------------------------------- the bands above a plane
@functools.lru_cache(maxsize=2)
def _run(folder, stamp):
    return Run(V._loaded(folder)[0], folder)


def run_of(folder):
    return _run(folder, json.dumps(models.stamp(folder)))


def _axis(run, folder):
    """The plane through the centre that shows most: of a layer its own, else the one through the band edges."""
    if run.flat is not None:
        b = run.B[run.flat]
        return next((a for a in AXES if abs(V.AXES[a] @ b) > 0.999 * np.linalg.norm(b)), 'z')
    r = V._loaded(folder)[1].get('berry') or {}
    away = np.zeros(3)
    for x in (r.get('edges') or {}).values():
        q = np.array(x['k']) - np.round(x['k'])
        away += np.abs(q @ run.B)
    return min('zxy', key=lambda a: round(away[AXES.index(a)], 3))


def landscape(folder, axis=None, at=0.0):
    """Like valleys.landscape(), from the Wannier model, with the curvature W and the spin s of every band; k and the values are given once for each
    point of the plane, and `corners` lists the three points of each triangle."""
    run = run_of(folder)
    axis = axis if axis in V.AXES else _axis(run, folder)
    at = round(float(np.clip(at, 0, 0.98)), 2) if run.flat is None else 0.0
    return _landscape(folder, json.dumps(models.stamp(folder)), axis, at)


@functools.lru_cache(maxsize=8)
def _landscape(folder, stamp, axis, at):
    from . import fermi_surface as F

    run, normal = _run(folder, stamp), V.AXES[axis]
    known = V.names(folder)
    top = max(float(np.array(f)[:, AXES.index(axis)].max()) for f in known['faces'])
    corners = V.polygon(F.zone(run.B), normal, at * top)
    P = V.tiles(corners).reshape(-1, 3)
    _, use, index = np.unique(np.round(P, 6), axis=0, return_index=True, return_inverse=True)
    K = P[use]
    r = V._loaded(folder)[1].get('berry') or {}
    metal, zero, n = r.get('metal'), r.get('zero') or 0.0, run.filled
    x = run.model.states(K @ np.linalg.inv(run.B))
    e = x['e'] - zero
    W = C.levels(x['e'], x['W'])
    s = None if x['s'] is None else C.levels(x['e'], x['s'])
    near = NEAR * (1 if run.per_band == 2 else 2)
    if metal:
        use = [b for b in range(run.model.n) if e[:, b].min() < 0.05 and e[:, b].max() > -0.05]
    else:
        use = list(range(max(0, n - near), min(run.model.n, n + near)))
    bands = [
        {
            'band': run.first + b,
            'spin': 0,
            'filled': None if metal else b < n,
            'low': float(e[:, b].min()),
            'high': float(e[:, b].max()),
            'e': V._short(e[:, b]),
            'g': V._short(x['v'][:, b]),
            'W': V._short(W[:, b]),
            **({} if s is None else {'s': V._short(s[:, b])}),
        }
        for b in use
    ]
    return {
        'axis': axis,
        'axes': [axis] if run.flat is not None else list(V.AXES),
        'height': at * top,
        'top': top,
        'outline': np.round(corners, 5).tolist(),
        'points': {k: p for k, p in known['points'].items() if abs(np.dot(p, normal) - at * top) < 1e-3},
        'corners': index.ravel().tolist(),
        'k': V._short(K),
        'bands': bands,
        'spins': 1,
        'metal': bool(metal),
        'none': run.none,
        'layer': run.flat is not None,
        'per_band': run.per_band,
    }


# ---------------------------------------------------------------- the page of a run
def _way(s, normal=None):
    """The direction of a spin in words."""
    s = np.array(s, float)
    size = np.linalg.norm(s)
    if size < 0.05:
        return 'no direction of its own'
    u = s / size
    i = int(np.abs(u).argmax())
    if abs(u[i]) > 0.98:
        return f'along {"-" if u[i] < 0 else "+"}{AXES[i]}'
    return 'along (' + ', '.join(f'{x:.2f}' for x in u) + ')'


def _case(x, h):
    """Which of the three pairs of axes to name: of a layer the one within it, of a crystal the largest."""
    return int(np.abs(x['normal'] if x['layer'] else h['at']).argmax())


def _length(W):
    return float(np.linalg.norm(np.atleast_1d(W)))


def _value(W):
    """A curvature as a number of the page: with its sign for a layer."""
    return float(W) if np.ndim(W) == 0 else _length(W)


def sections(job, r, folder, extra):
    x = r.get('berry')
    if job['goal'] not in ('berry', 'hamiltonian') or not x:
        return []
    extra['berry'] = x
    I = []
    if x['none']:
        I.append(
            item(
                'Berry curvature',
                'none',
                '',
                'The model is the same with time reversed, and at every momentum k as at -k. Together these two symmetries forbid any curvature and any splitting by spin'
                if job['goal'] == 'hamiltonian'
                else 'The crystal is its own mirror image through a point and not magnetic. Together these two symmetries forbid any curvature and any splitting by spin',
            )
        )
    else:
        W = x['largest']
        I.append(
            item(
                'Largest curvature of the filled states',
                _value(W['W']),
                'A^2',
                f'At {W["name"]}. In a field of 1 V per micrometre these electrons drift sideways with {_speed(C.drift(_length(W["W"])))}',
            )
            if _length(W['W']) >= LEAST
            else item('Curvature of the filled states', 'none', '', 'Zero at every momentum')
        )
    I += [i for side in ('top', 'bottom') for i in _edge_items(x, side)]
    if x.get('hall'):
        h = x['hall']
        i = _case(x, h)
        I.append(
            item(
                'Hall conductivity without a magnetic field',
                h['at'][i],
                h['unit'],
                f'Current along {"yzx"[i]}, field along {"zxy"[i]}. {_state(x)}',
                error=h['error'][i],
            )
        )
    if x.get('spin_hall'):
        h = x['spin_hall']
        c = _case(x, h)
        unit = '(hbar/e) ' + h['unit']
        I.append(
            item(
                'Spin Hall conductivity',
                h['at'][c],
                unit,
                f'Spin along {AXES[c]}, carried along {"yzx"[c]} by a field along {"zxy"[c]}. {_state(x)}',
                error=h['error'][c],
            )
            if job['goal'] == 'hamiltonian' or x['metal'] or np.abs(h['at']).max() > FAINT[h['unit']]
            else item(
                'Spin Hall conductivity',
                f'below {FAINT[h["unit"]]:g}',
                unit,
                f'{_state(x)}. So small a number is within the error that the cutoff and the mesh leave.',
            )
        )
    return [
        {
            'id': 'berry',
            'title': 'Curvature and spin of the bands',
            'items': I,
            **({} if x['none'] else _table(x)),
        }
    ]


def _state(x):
    return 'At the Fermi level' if x['metal'] else 'With the Fermi level in the gap'


def _edge_items(x, side):
    q = (x.get('edges') or {}).get(side)
    if not q or 'split' not in q or x['none']:
        return []
    what = 'Highest filled band' if side == 'top' else 'Lowest empty band'
    if q['split'] < SPLIT / 1000:
        return [item(f'{what}, split by spin', 'no', '', f'At {q["name"]} both spins have the same energy')]
    out = [
        item(
            f'{what}, split by spin',
            1000 * q['split'],
            'meV',
            f'At {q["name"]}, where the band has its {"top" if side == "top" else "bottom"}'
            + (
                f'; the spin points {_way(q["s"])} there'
                + ('' if x['magnetic'] else ' and the other way at -k')
                if q.get('s')
                else ''
            ),
        )
    ]
    a = q.get('rashba')
    if a:
        out.append(
            item(
                f'Rashba strength, {"holes" if side == "top" else "electrons"}',
                a['alpha'],
                'eV A',
                f'The {"top" if side == "top" else "bottom"} of the band lies {a["distance"]:.3f} 1/A away from {a["from"]} and {1000 * a["energy"]:.0f} meV '
                f'{"above" if side == "top" else "below"} the energy there',
            )
        )
    return out


def _table(x):
    """The momenta of high symmetry."""
    layer = x['layer']
    normal = np.array(x['normal'] or [0, 0, 1])
    of = (
        (lambda W: f'{round(float(np.dot(W, normal)), 2) + 0.0:.2f}')
        if layer
        else (lambda W: ', '.join(f'{round(v, 2) + 0.0:.2f}' for v in W))
    )
    where = '' if layer else ' along x, y, z'
    cols = ['Momentum', f'All filled states{where} (A^2)', 'Highest filled band', 'Lowest empty band']
    if x['spin']:
        cols += ['Split by spin (meV)', 'Spin of the highest filled band']
    light = layer and any(p.get('light') is not None for p in x['points'])
    if light:
        cols.append('Light absorbed at the gap')
    rows = []
    for p in x['points']:
        row = ['Gamma' if p['name'] == 'G' else p['name'], of(p['W']), of(p['top']), of(p['bottom'])]
        if x['spin']:
            split = p.get('split') or 0
            row += [f'{1000 * split:.1f}', _way(p['s']) if split > SPLIT else 'both']
        if light:
            row.append(_sense(p.get('light')))
        rows.append(row)
    return {
        'table': {'cols': cols, 'rows': rows},
        'folded': 'the momenta of high symmetry',
        'note': None
        if x['magnetic']
        else 'At the opposite momentum -k every curvature and every spin is reversed.',
    }


def _sense(v):
    if v is None:
        return 'none'
    if abs(v) < 0.02:
        return 'both senses alike'
    return f'{100 * (1 + abs(v)) / 2:.0f} % turning {"counter-clockwise" if v > 0 else "clockwise"}'


def headline(r):
    """The answer in a few words, for lists."""
    x = r.get('berry')
    if not x:
        return None
    if x.get('hall'):
        i = _case(x, x['hall'])
        return f'Hall conductivity {x["hall"]["at"][i]:.3g} {x["hall"]["unit"]}'
    if x['none']:
        if x.get('spin_hall') and x['metal']:
            return f'spin Hall conductivity {max(x["spin_hall"]["at"], key=abs):.3g} (hbar/e) S/cm'
        return 'no curvature, by symmetry'
    most = _length(x['largest']['W'])
    out = f'curvature up to {most:.3g} A^2' if most >= LEAST else 'no curvature'
    split = ((x.get('edges') or {}).get('top') or {}).get('split') or 0
    return out + (f', spins split by {1000 * split:.0f} meV' if split > SPLIT else '')


def trust(job, r, extra, add):
    x = r.get('berry')
    if job['goal'] not in ('berry', 'hamiltonian') or not x:
        return
    if not x['whole']:
        add(
            'warn',
            'Positions between orbitals missing',
            'This run is from an older version of Studio and kept only where the orbitals sit, not how they overlap. The curvature can be off by some ten per cent. Repeat the run.',
        )
    known = ((r.get('wannier') or {}).get('symmetry_meV') or 0) > 5  # result_trust.trust() says so
    own = job['goal'] == 'hamiltonian'
    if not own and not known and x.get('uneven', 0) > 0.1 and np.linalg.norm(x['largest']['W']) > 0.1:
        add(
            'warn',
            'The orbitals broke a symmetry',
            f'Without magnetism the curvature at two opposite momenta must be opposite. Here it differs by up to {100 * x["uneven"]:.0f} %. Repeat with a finer grid for the orbitals.',
        )
    if not x['spin'] and not own:
        add(
            'info',
            'Without spin-orbit coupling',
            'Both spins have the same bands here, so nothing can be said about splitting by spin. For that, repeat the run with spin-orbit coupling, in the built-in engine or Quantum ESPRESSO.',
        )
    if x.get('spin_hall') and r.get('wannier') and not x['metal']:
        add(
            'info',
            'Spin Hall conductivity in the gap',
            'Here it is a small rest of large contributions that cancel, some of them from empty bands that the orbitals leave out. In a single layer of MoS2 these are worth about 0.01 e²/h. '
            'The built-in engine includes every band.',
        )
    if not own and not x['none'] and not x['metal']:
        add(
            'info',
            'The gap sets the size',
            f'Curvature near the band edges goes roughly as one over the gap squared, which is {x["gap"]:.2f} eV here. A functional with a larger, more correct gap gives less curvature.',
        )
    for name, h in (('Hall conductivity', x.get('hall')), ('Spin Hall conductivity', x.get('spin_hall'))):
        if h and x['metal'] and max(h['error']) > 0.1 * max(np.abs(h['at']).max(), 1e-9):
            add(
                'warn',
                f'{name}: more momenta needed',
                f'Sharp spots of curvature near the Fermi level leave an uncertainty of {max(h["error"]):.2g} {h["unit"]}.',
            )


def tables(row, T_, extra):
    x = extra.get('berry')
    if not x:
        return
    p = x.get('path')
    if p:
        W = np.array(p['W'])
        head = ['curvature_A2'] if W.ndim == 1 else [f'curvature_{a}_A2' for a in AXES]
        T_['curvature_along_path'] = '\n'.join(
            [row('distance_per_A', *head)] + [row(a, *np.atleast_1d(w)) for a, w in zip(p['x'], W)]
        )
        if p.get('s'):
            n = len(p['e'][0])
            head = [f'{q}{i + 1}' for i in range(n) for q in ('band', 'sx', 'sy', 'sz')]
            T_['spin_along_path'] = '\n'.join(
                [row('distance_per_A', *head)]
                + [
                    row(a, *[v for b, q in zip(e, s) for v in (b, *q)])
                    for a, e, s in zip(p['x'], p['e'], p['s'])
                ]
            )
    for key, name, axes in (
        ('hall', 'hall_conductivity', ('yz', 'zx', 'xy')),
        ('spin_hall', 'spin_hall_conductivity', ('spin_x_yz', 'spin_y_zx', 'spin_z_xy')),
    ):
        h = x.get(key)
        if h:
            unit = 'S_per_cm' if h['unit'] == 'S/cm' else 'e2_per_h'
            T_[name] = '\n'.join(
                [row('energy_eV', *[f'{a}_{unit}' for a in axes])]
                + [row(e, *y) for e, y in zip(h['E'], h['y'])]
            )
