"""Small pictures for lists: a crystal seen from the side, and the main curve of a finished run.

Both are sent as numbers, not as images, so that the page can draw them sharply at any size and in both colour schemes."""

import functools
import math
import os

import numpy as np

from . import library
from . import structures as S
from .kinds import character

UNIT = 0.05  # A per step of the integer coordinates
MOST = 420  # atoms in one picture


# ---------------------------------------------------------------- crystals
def _camera(cell):
    """Rows: right, up and towards the eye. The same first view as in the 3D viewer: the a* face from slightly above."""

    def unit(v):
        return v / (np.linalg.norm(v) or 1)

    n = unit(np.cross(cell[0], cell[1]))
    z = unit(unit(np.cross(cell[1], cell[2])) + 0.32 * n + 0.24 * unit(cell[1]))
    x = unit(np.cross(n, z))
    return np.array([x, np.cross(z, x), z])


def _repeats(at):
    """A long, thin cell is repeated sideways until the picture has a usable shape."""
    a, b, c = at.cell.lengths()
    n = [1, 1, 1]
    for i, own in enumerate((a, b)):
        while own * n[i] * 1.9 < c and len(at) * math.prod(n) * (n[i] + 1) / n[i] <= MOST / 2:
            n[i] += 1
    return n


def crystal(at, whole=None, cell=True):
    """{w, h, e: elements, a: [x, y, depth, element, ...], b: [i, j, ...], c: corners of the cell} in steps of 0.05 A.

    Atoms are sorted from back to front. `whole`: molecules (tools.molecules) that must not be cut at the cell faces.
    `cell`: False for a molecule in an empty box, where the box would only make it small."""
    n = [1, 1, 1] if whole else _repeats(at)
    v = S.view_molecules(at, whole) if whole else S.view(at.repeat(n) if n != [1, 1, 1] else at, MOST)
    atoms = v['atoms']
    if len(atoms) > MOST:
        atoms = [x for x in atoms if x[0] != 'H']  # the skeleton is what one recognises
    keep = {id(x): k for k, x in enumerate(atoms)}
    old = {k: keep[id(x)] for k, x in enumerate(v['atoms']) if id(x) in keep}
    R = _camera(np.array(v['cell']))
    X = np.array([x[1:] for x in atoms]) @ R.T
    corner = np.array([[i, j, k] for i in (0, 1) for j in (0, 1) for k in (0, 1)]) @ np.array(v['cell']) @ R.T
    elements = list(dict.fromkeys(x[0] for x in atoms))
    every = np.vstack([X, corner] if cell else [X])[:, :2]
    lo, hi = every.min(axis=0), every.max(axis=0)
    depth = X[:, 2] - X[:, 2].min()
    depth = np.rint(9 * depth / max(depth.max(), 1e-9)).astype(int)
    order = np.lexsort((X[:, 0], X[:, 2]))
    place = {int(k): i for i, k in enumerate(order)}

    def grid(P):
        """Right and down from the top left corner."""
        return np.rint(np.c_[P[:, 0] - lo[0], hi[1] - P[:, 1]] / UNIT).astype(int)

    A = grid(X)
    return {
        'w': int((hi[0] - lo[0]) / UNIT),
        'h': int((hi[1] - lo[1]) / UNIT),
        'e': elements,
        'a': [
            q for k in order for q in (int(A[k, 0]), int(A[k, 1]), int(depth[k]), elements.index(atoms[k][0]))
        ],
        'b': [place[old[i]] for pair in v['bonds'] if pair[0] in old and pair[1] in old for i in pair],
        'c': grid(corner).ravel().tolist() if cell else [],
    }


def _draw(at, molecular, porous=False):
    """Picture of any structure: molecules stay whole, a single one is shown without its box."""
    from . import tools

    if porous:  # the cages of a framework show in the full cell only
        full = S.conventional(at)
        return crystal(full if len(full) <= 1.5 * MOST else at)
    if not molecular:
        return crystal(at)
    units = tools.molecules(at)
    if not units or not all(u['finite'] for u in units) or max(u['natoms'] for u in units) < 2:
        return crystal(at)
    return crystal(at, units, cell=character(at)[0] != 'molecule')


@functools.lru_cache(maxsize=4096)
def _of(key, stamp):
    if key.startswith('job:'):
        from . import runner
        from .files import read_json

        j = read_json(os.path.join(runner.folder(key[4:]), 'job.json'))
        at = S.from_dict(j['structure'])
        return _draw(at, len(at) < 200)
    r = library.get(key)
    at = S.from_dict(r)
    molecular = r.get('source') == 'molecular' or (key.startswith('usr-') and len(at) < 200)
    return _draw(at, molecular, r.get('source') == 'porous')


def many(ids):
    """{id: picture} for materials of the shelf and for runs ('job:ID'); one that cannot be drawn is left out."""
    out = {}
    for i in ids[:400]:
        try:
            out[i] = _of(i, None if i.startswith(('job:', 'usr-')) else 0)
        except (KeyError, ValueError, OSError, TypeError):
            continue
    return out


# ---------------------------------------------------------------- runs
def _box(xs, ys, x, y, most=70):
    """Curves as integers 0..1000 in a box: x to the right, y downwards. NaN starts a new line."""
    xs, ys = np.asarray(xs, float), np.asarray(ys, float)
    keep = np.unique(np.linspace(0, len(xs) - 1, min(most, len(xs))).astype(int))
    u = np.rint(1000 * (xs[keep] - x[0]) / ((x[1] - x[0]) or 1)).astype(int)
    v = np.rint(1000 * (y[1] - np.clip(ys[keep], *y)) / ((y[1] - y[0]) or 1)).astype(int)
    return np.c_[u, v].ravel().tolist()


def _bands(b, gap):
    """Filled and empty bands around the gap, each a line."""
    x = np.array(b['x'])
    span = (x[0], x[-1])
    e = np.vstack([np.array(s, float).T for s in b['e']])
    metal = gap.get('metal') or gap.get('vbm') is None
    mid = gap.get('fermi') or 0.0 if metal else (gap['vbm'] + gap['cbm']) / 2
    half = 0 if metal else (gap['cbm'] - gap['vbm']) / 2
    y = (mid - half - 5.5, mid + half + 4.5)
    out = {'filled': [], 'empty': [], 'line': []}
    for n in e:
        if n.max() < y[0] or n.min() > y[1]:
            continue
        kind = 'line' if metal else ('filled' if n.mean() < mid else 'empty')
        out[kind].append(_box(x, n, span, y))
    return out


def _curve(x, y, area=False, dots=False, zero=False):
    x, y = np.asarray(x, float), np.asarray(y, float)
    lo, hi = float(np.nanmin(y)), float(np.nanmax(y))
    if zero:
        lo = min(lo, 0.0)
    pad = 0.06 * ((hi - lo) or 1)
    top = (lo if zero else lo - pad, hi + pad)
    return {'line': [_box(x, y, (x[0], x[-1]), top, 140)], 'area': area, 'dots': dots}


def _arrows(name, n=6):
    """The order of the moments, layer after layer, from the name of an arrangement such as 'Antiferromagnetic [1 1 1] ↑↓'."""
    pattern = [c for c in name if c in '↑↓'] or ['↑']
    out = {'filled': [], 'empty': []}
    for i in range(n):
        x, up = round(1000 * (i + 0.5) / n), pattern[i % len(pattern)] == '↑'
        foot, tip = (760, 240) if up else (240, 760)
        wing = tip + (110 if up else -110)
        out['empty' if up else 'filled'].append([x, foot, x, tip, x - 32, wing, x, tip, x + 32, wing])
    return out


def _hull(x):
    """The convex hull of two elements with a dot at every stable phase, or the triangle of three with the lines inside it."""
    L, els = x['phases'], x['elements']

    def share(p, e):
        return p['n'].get(e, 0) / sum(p['n'].values())

    if len(els) == 2:
        on = sorted({i for t in x['ties'] for i in t}, key=lambda i: share(L[i], els[1]))
        return _curve([share(L[i], els[1]) for i in on], [L[i]['formation'] for i in on], dots=True)
    if len(els) != 3:
        return None

    def at(p):
        return [round(1000 * (share(p, els[2]) + share(p, els[0]) / 2)), round(1000 * (1 - share(p, els[0])))]

    return {'line': [at(L[i]) + at(L[j]) for i, j in x['ties']]}


def _solid(body, look=(0.5, 1.0, 0.45)):
    """The edges of a body of polygons that face the reader."""
    d = np.array(look) / np.linalg.norm(look)
    right = np.array([-d[1], d[0], 0]) / math.hypot(d[0], d[1])
    screen = np.c_[right, np.cross(d, right)]
    out = []
    for p in body['polygons']:
        if np.dot(p['normal'], d) > 1e-6:
            q = np.array(p['corners'] + p['corners'][:1]) @ screen
            out.append(np.rint(500 + 480 * q * (1, -1)).astype(int).ravel().tolist())
    return {'line': out}


def _columns(points, kinds):
    """Levels around the gap at each kind of special momentum, as short bars side by side."""
    show = [p for i, p in enumerate(points) if kinds.index(kinds[i]) == i]
    y, out = (-3.0, 3.0), {'filled': [], 'empty': []}
    for i, p in enumerate(show):
        for e, _ in p['levels']:
            v = e - p['gap'] / 2
            if y[0] < v < y[1]:
                out['filled' if v < 0 else 'empty'].append(
                    _box([i + 0.12, i + 0.88], [v, v], (0, len(show)), y)
                )
    return out


def _landing(x):
    """The energy of a guest at each of its places, a step below the line of the free guest (or above it)."""
    e = [p['energy'] for p in x['places'] if 'energy' in p]
    y = (min(0.0, *e) - 0.08 * np.ptp([0.0, *e]), max(0.0, *e) + 0.08 * np.ptp([0.0, *e]))
    out = {'filled': [], 'empty': [], 'line': [_box([0, len(e)], [0, 0], (0, len(e)), y)]}
    for i, v in enumerate(e):
        a, b = i + 0.2, i + 0.8
        out['filled' if v < 0 else 'empty'].append(_box([a, a, b, b], [0, v, v, 0], (0, len(e)), y))
    return out


def own(x):
    """The first map or the first curves of a calculation that a person added. A film or a structure is shown as the crystal itself."""
    if x.get('movies') or x.get('volumes'):
        return None
    if x.get('maps'):
        z = np.array(x['maps'][0]['z'], float)
        z = z[tuple(np.ix_(*(np.unique(np.linspace(0, n - 1, 45).round().astype(int)) for n in z.shape)))]
        lo, hi = np.nanmin(z), np.nanmax(z)
        z = np.nan_to_num((z - lo) / ((hi - lo) or 1))
        return {'map': np.rint(100 * z).astype(int).tolist()}
    if not x.get('curves'):
        return None
    c = x['curves'][0]
    u = np.array(c['x'], float)
    lines = np.array(list(c['y'].values()) if isinstance(c['y'], dict) else [c['y']], float)
    u, lines = np.log(u) if c.get('logx') else u, np.log(lines) if c.get('log') else lines
    good = np.isfinite(u) & np.isfinite(lines).all(axis=0)
    if good.sum() < 2:
        return None
    u, lines = u[good], lines[:, good]
    room = 0.08 * np.ptp(lines) or 1
    y = lines.min() - room, lines.max() + room
    return {'line': [_box(u, q, (u.min(), u.max()), y) for q in lines[:4]], 'dots': len(u) < 25}


def _bands_of(r):
    b = r.get('bands_soc') or r['bands']
    return _bands({**(r.get('bands') or {}), **b}, r.get('gap_path') or r.get('gap') or {})


def _dos(r):
    e, y = np.array(r['dos']['e']), np.sum(r['dos']['total'], axis=0)
    w = (e > -9) & (e < 9)
    e, y = e[w], y[w]
    top, g = (0, 1.08 * y.max()), r.get('gap') or {}
    if g.get('metal') or g.get('gap') is None:
        return {'line': [_box(e, y, (e[0], e[-1]), top, 160)], 'area': True}
    cut = e < g['gap'] / 2
    return {
        'filled': [_box(e[cut], y[cut], (e[0], e[-1]), top, 90)],
        'empty': [_box(e[~cut], y[~cut], (e[0], e[-1]), top, 90)],
        'area': True,
    }


def _curvature(path):
    W = np.array(path['W'])
    return _curve(path['x'], W if W.ndim == 1 else np.linalg.norm(W, axis=1), area=True, zero=True)


def _relaxation(frames):
    e = [f['e'] for f in frames if f.get('e') is not None]
    return _curve(range(len(e)), e, dots=True) if len(e) > 1 else None


def _convergence(c):
    e = c.get('ecut') or c.get('kpts')
    x = [q[0] for q in e] if isinstance(e[0][0], (int, float)) else range(len(e))
    return _curve(x, [q[1] for q in e], dots=True)


def _loss(o):
    w = np.array(o['w'])
    return _curve(
        w[w < 40], np.mean([d['elf'] for d in o['dirs'].values()], axis=0)[w < 40], area=True, zero=True
    )


def _molecule(m):
    return _curve(m['w'], m['kernels'][m['main']]['strength'], area=True, zero=True)


def _migdal(m):
    y = np.sum(list(m['curves'].values()), axis=0)
    return _curve(np.array(m['w'])[y > 0], np.log10(y[y > 0]))


def _seebeck_points(x):
    """[(temperature or density of carriers, Seebeck coefficient)] where it is known, if that is enough for a curve."""
    v = (x.get('transport') or {}).get('view')
    s = (v['temperature'] if v['metal'] else v['density']) if v else {'x': [], 'seebeck': []}
    use = [(a if v['metal'] else math.log10(a), y) for a, y in zip(s['x'], s['seebeck']) if y is not None]
    return use if len(use) > 3 else None


def _phonons(p):
    f, x = np.array(p['freq_meV']), np.array(p['x'])
    top = (min(0.0, float(f.min())), 1.05 * float(f.max()))
    return {'line': [_box(x, n, (x[0], x[-1]), top) for n in f.T]}


def _defect(x):
    """The gap and the levels in it, or None."""
    d = x.get('defect') or {}
    return (
        {'gap': d['gap'], 'levels': [round(q['above_vbm'], 3) for q in d['levels']]}
        if d.get('gap') and d.get('levels')
        else None
    )


def _gap(r):
    g = r.get('gap') or {}
    return {'gap': g['gap'], 'levels': []} if g.get('gap') and not g.get('metal') else None


def _order(x):
    """The name of the magnetic order with the lowest energy, or None."""
    m = x.get('magnetic')
    return m['names'][m['lowest']] if m and m['kind'] != 'none' else None


def _part(of, *keys):
    """What stands under these keys, one inside the other, or None."""
    for k in keys:
        of = (of or {}).get(k)
    return of


# What there is to draw in a run, the first that is there: (where it is in the results r or in what was derived from them x, how it is drawn)
KINDS = (
    (lambda r, x: r.get('own'), own),
    (lambda r, x: _part(r, 'berry', 'path'), _curvature),
    (lambda r, x: r if _part(r.get('bands_soc') or r.get('bands'), 'e') else None, _bands_of),
    (lambda r, x: r if r.get('dos') else None, _dos),
    (lambda r, x: r.get('eos'), lambda e: _curve(e['V'], e['E'], dots=True)),
    (lambda r, x: _part(r, 'relax', 'frames'), _relaxation),
    (lambda r, x: r.get('converge'), _convergence),
    (lambda r, x: x['optics'] if _part(x, 'optics', 'dirs') else None, _loss),
    (lambda r, x: x.get('molecule'), _molecule),
    (lambda r, x: r.get('loss_line'), lambda q: _curve(q[0]['w'], q[0]['elf'], area=True, zero=True)),
    (lambda r, x: _part(x, 'coupling', 'curve'), lambda c: _curve(c['w'], c['a2f'], area=True, zero=True)),
    (lambda r, x: x.get('migdal'), _migdal),
    (lambda r, x: _seebeck_points(x), lambda s: _curve(*np.array(s).T)),
    (
        lambda r, x: _part(x, 'barrier', 'curve'),
        lambda b: _curve(np.array(b['s']), np.array(b['E']), area=True),
    ),
    (lambda r, x: x.get('dynamics'), lambda d: _curve(np.array(d['w']), np.array(d['dos']), area=True)),
    (lambda r, x: x.get('stability'), _hull),
    (lambda r, x: _part(x, 'facets', 'body'), _solid),
    (lambda r, x: x.get('adsorb'), _landing),
    (lambda r, x: _part(x, 'stm', 'small'), lambda s: {'relief': s}),
    (lambda r, x: _order(x), _arrows),
    (
        lambda r, x: (
            (r['topology']['points'], x['topology']['kinds']) if _part(r, 'topology', 'points') else None
        ),
        lambda t: _columns(*t),
    ),
    (lambda r, x: x['heat'] if 'T' in (x.get('heat') or {}) else None, lambda h: _curve(h['T'], h['x'])),
    (
        lambda r, x: x['conduct'] if 'ways' in (x.get('conduct') or {}) else None,
        lambda c: _curve(c['T'], np.log(c['ways'][0]['kappa']).tolist()),
    ),
    (lambda r, x: x.get('phonons'), _phonons),
    (lambda r, x: r.get('profile'), lambda p: _curve(p['z'], p['v'])),
    (lambda r, x: _defect(x) or _gap(r), lambda picture: picture),
)


def run(r, extra):
    """The main result of a finished run as a few curves, or None. extra: what result_sections.sections derived from the results.

    filled / empty: electron bands or states below and above the gap; line: everything else; levels: heights of states in the gap."""
    for find, draw in KINDS:
        found = find(r, extra)
        if found:
            return draw(found)
    return None
