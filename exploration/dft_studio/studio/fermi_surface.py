"""The Fermi surface of a metal: the points in momentum space where a band crosses the Fermi level.

Input is what a ground-state run knows anyway: the band energies on a regular grid of k-points. They are interpolated to a denser grid, cut at
the Fermi level inside small tetrahedra, where the energy is taken as linear, and folded into the first Brillouin zone for the picture. The same
triangles give integrals over the surface. With v = grad_k e the density of states and the plasma frequency of the free carriers are

    N = V / (2 pi)^3  sum_n  int dS / |v|,          (hbar w_p)^2_ab = (e^2 / eps0) (g / (2 pi)^3)  sum_n  int dS v_a v_b / |v|,

with g = 2 electrons per state, or 1 for one spin direction or with spin-orbit coupling."""

import base64
import copy
import functools
import itertools
import json
import os

import numpy as np

from . import phase_space
from . import structures as S
from .files import read_json

DRAWN = 44  # points of the grid behind the picture along each reciprocal vector, about
COULOMB = 4 * np.pi * 14.3996454  # e^2 / eps0, eV Angstrom
HBAR = 6.582119569e-16  # eV s
GOALS = ('scf', 'dos')  # goals whose k-points lie on a full grid; tc keeps its own, denser one
NEAR = 0.4  # eV; bands this close to the Fermi level are kept
CORNERS = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]])
TETRAHEDRA = np.array([[0, 5, 1, 6], [0, 1, 2, 6], [0, 2, 3, 6], [0, 3, 7, 6], [0, 7, 4, 6], [0, 4, 5, 6]])


def keep(k, e, ef, grid, per_band, electrons, turns=None):
    """The part of the band energies e[spin, k, band] (eV) that a Fermi surface needs, for results.json: every band that comes within NEAR of
    the Fermi level. electrons: of the cell. turns: how the program left out k-points, if it says so. None for an insulator."""
    e = np.asarray(e, float) - np.atleast_1d(np.asarray(ef, float))[:, None, None]
    if not ((e.min(1) < 0) & (e.max(1) > 0)).any():
        return None
    first, last = np.flatnonzero(((e.min(1) < NEAR) & (e.max(1) > -NEAR)).any(0))[[0, -1]]
    return {
        'grid': [int(n) for n in grid],
        'k': np.round(k, 6).tolist(),
        'e': np.round(e[:, :, first : last + 1], 5).tolist(),  # from the Fermi level
        'first': int(first),
        'electrons_per_band': int(per_band),
        'electrons': float(electrons),
        **({} if turns is None else {'turns': np.array(turns).tolist()}),
    }


def filled(E, slope):
    """Share of the zone where the periodic field E is below zero. slope: change of E over one grid step, summed over the three directions; a
    point on the border counts in part."""
    return float(np.clip(0.5 - E / np.maximum(slope, 1e-9), 0, 1).mean())


def level(dense, slopes, want):
    """The energy below which the bands hold `want` bands' worth of states, from the Fermi level of the run. Zero if it is out of reach."""

    def count(x):
        return sum(
            filled(E[..., b] - x, s[..., b]) for E, s in zip(dense, slopes) for b in range(E.shape[-1])
        )

    lo, hi = -NEAR, NEAR
    if not count(lo) < want < count(hi):
        return 0.0
    for _ in range(24):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if count(mid) < want else (lo, mid)
    return (lo + hi) / 2


def triangles(E):
    """Where the periodic field E[n1, n2, n3] crosses zero: (corners [t, 3, 3] in grid steps, gradient of each tetrahedron per grid step)."""
    n = np.array(E.shape)
    start = np.stack(np.meshgrid(*[np.arange(v) for v in n], indexing='ij'), -1).reshape(-1, 3)
    V = np.stack([E[tuple(((start + c) % n).T)] for c in CORNERS], -1)
    hit = (V.min(1) < 0) & (V.max(1) >= 0)
    start, V = start[hit], V[hit]
    out, slope = [], []
    for t in TETRAHEDRA:
        v, c = V[:, t], CORNERS[t]
        g = np.linalg.solve((c[1:] - c[0]).astype(float), (v[:, 1:] - v[:, :1]).T).T
        order = np.argsort(v, 1)
        v = np.take_along_axis(v, order, 1)
        p = start[:, None] + c[order]
        below = (v < 0).sum(1)

        def cut(m, a, b):
            """Crossing point on the edge between corners a and b."""
            s = v[m, a] / (v[m, a] - v[m, b])  # noqa: B023
            return p[m, a] + s[:, None] * (p[m, b] - p[m, a])  # noqa: B023

        for count, faces in (
            (1, [((0, 1), (0, 2), (0, 3))]),
            (3, [((3, 0), (3, 1), (3, 2))]),
            (2, [((0, 2), (0, 3), (1, 3)), ((0, 2), (1, 3), (1, 2))]),
        ):
            m = below == count
            for f in faces:
                out.append(np.stack([cut(m, a, b) for a, b in f], 1))
                slope.append(g[m])
    return np.concatenate(out), np.concatenate(slope)


def reach(inside):
    """In how many independent directions a region of the periodic grid runs through the whole crystal of momenta: 0 for closed pockets, 1
    for cylinders, 2 for sheets, 3 for a network."""
    from scipy.ndimage import label

    n = np.array(inside.shape)
    names, _ = label(np.tile(inside, (3, 3, 3)))
    middle = names[tuple(slice(v, 2 * v) for v in n)]
    best = 0
    linked = []
    for t in itertools.product((-1, 0, 1), repeat=3):
        if t > (0, 0, 0):  # -t says the same
            other = names[tuple(slice(v * (1 + s), v * (2 + s)) for v, s in zip(n, t))]
            linked.append((t, set(np.unique(middle[(middle == other) & (middle > 0)]))))
    for name in set().union(*(x for _, x in linked)):
        best = max(best, int(np.linalg.matrix_rank([t for t, x in linked if name in x])))
    return best


def kind(e):
    """electrons, when the filled states are the enclosed ones; holes, when the empty ones are; open, when neither is."""
    filled, empty = reach(e < 0), reach(e >= 0)
    return 'electrons' if filled < empty else 'holes' if empty < filled else 'open'


def zone(B):
    """The planes k.n = d that bound the first Brillouin zone of the reciprocal vectors B (rows): unit vectors n, distances d."""
    T = np.array([t for t in itertools.product((-2, -1, 0, 1, 2), repeat=3) if any(t)]) @ B
    d = np.linalg.norm(T, axis=1) / 2
    n = T / (2 * d[:, None])
    # a plane bounds the zone if the point half-way to its lattice point is inside all others
    face = np.array([((n[i] * d[i]) @ n.T <= d + 1e-9).all() for i in range(len(d))])
    return n[face], d[face]


def clip(P, planes):
    """Cut the triangles P[t, 3, 3] at every plane and keep what lies inside."""
    for n, d in zip(*planes):
        h = P @ n - d
        inside = h <= 1e-9
        count = inside.sum(1)
        parts = [P[count == 3]]
        for c in (1, 2):
            m = count == c
            if not m.any():
                continue
            # the corner that stands alone comes first; turning the triangle keeps its sense
            alone = np.argmax(inside[m] == (c == 1), 1)
            turn = (alone[:, None] + np.arange(3)) % 3
            q, g = np.take_along_axis(P[m], turn[..., None], 1), np.take_along_axis(h[m], turn, 1)
            x = q[:, 0] + (g[:, 0] / (g[:, 0] - g[:, 1]))[:, None] * (q[:, 1] - q[:, 0])
            y = q[:, 0] + (g[:, 0] / (g[:, 0] - g[:, 2]))[:, None] * (q[:, 2] - q[:, 0])
            if c == 1:
                parts.append(np.stack([q[:, 0], x, y], 1))
            else:
                parts += [np.stack([x, q[:, 1], q[:, 2]], 1), np.stack([x, q[:, 2], y], 1)]
        P = np.concatenate(parts)
    return P


def folded(K, B, planes):
    """The triangles K[t, 3, 3] and all that the periods of the crystal make of them, cut at the first Brillouin zone."""
    centre = K.mean(1)
    size = np.linalg.norm(K - centre[:, None], axis=2).max() + 1e-6
    parts = []
    for t in np.array(list(itertools.product((-2, -1, 0, 1, 2), repeat=3))) @ B:
        near = ((centre + t) @ planes[0].T <= planes[1] + size).all(1)
        if near.any():
            parts.append(clip(K[near] + t, planes))
    Q = np.concatenate(parts)
    area = np.linalg.norm(np.cross(Q[:, 1] - Q[:, 0], Q[:, 2] - Q[:, 0]), axis=1)
    return Q[area > 1e-12 * np.linalg.norm(B, axis=1).sum() ** 2]


def _sample(field, x):
    """Linear interpolation of the periodic field[n1, n2, n3, ...] at points x, in grid steps."""
    n = np.array(field.shape[:3])
    i = np.floor(x).astype(int)
    f = x - i
    out = 0
    for c in itertools.product((0, 1), repeat=3):
        w = np.prod(np.where(c, f, 1 - f), axis=-1)
        out = out + w[..., None] * field[tuple(np.moveaxis((i + c) % n, -1, 0))]
    return out


def bands(cell, atoms, F, moments=None):
    """Band energies from the Fermi level on the dense grid, e[spin][n1, n2, n3, band]. None when k-points are missing."""
    grid = np.array(F['grid'])
    times = [1 if n == 1 else max(1, round(DRAWN / n)) for n in grid]
    out = []
    for e in F['e']:
        full = phase_space.unfold(
            cell, atoms, np.array(F['k']), np.array(e), grid, moments, F.get('turns') and np.array(F['turns'])
        )
        if full is None:
            return None
        out.append(phase_space.densify(full, times))
    return out


def _turns(cell, atoms, moments=None):
    """The rotations of the crystal as Cartesian matrices."""
    at = S.from_dict({'cell': np.array(cell).tolist(), 'atoms': atoms})
    kinds = 100 * at.numbers + np.rint(10 * np.array(moments if moments is not None else 0.0)).astype(int)
    ops = S.spglib.get_symmetry((cell, at.get_scaled_positions(), kinds), symprec=1e-3)
    C = cell.T
    return [C @ r @ np.linalg.inv(C) for r in ops['rotations']]


def compute(cell, atoms, F, moments=None, picture=True):
    """Every sheet of the Fermi surface and the integrals over it.

    The Fermi level of a run depends on its smearing and grid. It is found again here from the interpolated bands, so that the surface encloses
    exactly the electrons of the crystal.

    -> {sheets: [{band, spin, filled, kind, dos, speed, area, pos, v}], dos, speed, plasma, shift}. Energies in eV, momenta in 1/Angstrom.
    filled: share of the zone below the Fermi level; kind: see kind(); dos: states per eV and cell; speed: mean of |v| over the states at the
    Fermi level, m/s; plasma: tensor of (hbar w_p)^2, eV^2; shift: how far the Fermi level moved."""
    cell = np.array(cell, float)
    dense = bands(cell, atoms, F, moments)
    if dense is None:
        return None
    B = 2 * np.pi * np.linalg.inv(cell).T
    volume = abs(np.linalg.det(cell))
    per = F['electrons_per_band']
    planes = zone(B)
    n = np.array(dense[0].shape[:3])
    toward = np.linalg.inv(B / n[:, None])  # d/dk (Cartesian) = toward @ d/d(grid step)
    sheets, tensor = [], np.zeros((3, 3))
    steps = [sum(np.abs(np.roll(e, -1, a) - np.roll(e, 1, a)) for a in range(3)) / 2 for e in dense]
    shift = level(dense, steps, F['electrons'] / per - len(dense) * F['first'])
    for s, E in enumerate(dense):
        for b in range(E.shape[-1]):
            e = E[..., b] - shift
            if e.min() >= 0 or e.max() < 0:
                continue
            P, g = triangles(e)
            g = g @ toward.T  # eV Angstrom
            K = P @ (B / n[:, None])
            area = np.linalg.norm(np.cross(K[:, 1] - K[:, 0], K[:, 2] - K[:, 0]), axis=1) / 2
            speed = np.linalg.norm(g, axis=1)
            w = per * volume / (2 * np.pi) ** 3 * area / np.maximum(speed, 1e-9)
            tensor += np.einsum('t,ta,tb->ab', w, g, g) / volume
            sheet = {
                'band': F['first'] + b,
                'spin': s,
                'filled': filled(e, steps[s][..., b]),
                'kind': kind(e),
                'dos': float(w.sum()),
                'speed': float((w * speed).sum() / w.sum() / HBAR * 1e-10),
                'area': float(area.sum()),
            }
            if picture:
                slope = (
                    np.stack([(np.roll(e, -1, a) - np.roll(e, 1, a)) / 2 for a in range(3)], -1) @ toward.T
                )
                Q = folded(K, B, planes)
                v = _sample(slope, Q @ np.linalg.inv(B / n[:, None]))
                sheet['pos'], sheet['v'] = Q, v
            sheets.append(sheet)
    if not sheets:
        return None
    turns = _turns(cell, atoms, moments)  # the tetrahedra are not as symmetric as the crystal
    tensor = np.mean([R @ tensor @ R.T for R in turns], 0)
    N = sum(x['dos'] for x in sheets)
    return {
        'sheets': sheets,
        'dos': N,
        'speed': sum(x['dos'] * x['speed'] for x in sheets) / N,
        'plasma': COULOMB * tensor,
        'shift': shift,
    }


def packed(sheet, size, fastest):
    """A sheet for the browser: positions as 16-bit integers of `size`, normals as 8-bit integers, speed as a share of the fastest."""
    v = sheet['v'].reshape(-1, 3)
    speed = np.linalg.norm(v, axis=1)
    data = {
        'pos': np.rint(sheet['pos'].reshape(-1, 3) / size * 32767).astype('<i2'),
        'nor': np.rint(v / np.maximum(speed, 1e-9)[:, None] * 127).astype('i1'),
        'fast': np.rint(np.clip(speed / fastest, 0, 1) * 255).astype('u1'),
    }
    return {
        **{k: x for k, x in sheet.items() if k not in ('pos', 'v')},
        **{k: base64.b64encode(x.tobytes()).decode() for k, x in data.items()},
    }


def bxsf(job, r):
    """The same bands as a file for XCrySDen, FermiSurfer and other programs. Energies in eV, zero at the Fermi level."""
    s, F = job['structure'], r['fermi']
    dense = bands(s['cell'], s['atoms'], F, r.get('magnetic_moments'))
    shift = of(job, r)['shift']
    B = np.linalg.inv(np.array(s['cell'], float)).T
    E = np.concatenate(dense, -1) - shift
    E = np.concatenate([E, E[:1]], 0)  # the format repeats the first plane at the end
    E = np.concatenate([E, E[:, :1]], 1)
    E = np.concatenate([E, E[:, :, :1]], 2)
    L = [' BEGIN_INFO', '   Fermi Energy: 0.0', ' END_INFO', ' BEGIN_BLOCK_BANDGRID_3D', '   band_energies']
    L += [
        '   BEGIN_BANDGRID_3D',
        f'     {E.shape[-1]}',
        '     ' + ' '.join(map(str, E.shape[:3])),
        '     0.0 0.0 0.0',
    ]
    L += ['     ' + ' '.join(f'{x:.8f}' for x in b) for b in B]
    for b in range(E.shape[-1]):
        L.append(f'   BAND: {b + 1}')
        v = E[..., b].reshape(-1)
        L += ['     ' + ' '.join(f'{x:.5f}' for x in v[i : i + 8]) for i in range(0, len(v), 8)]
    return '\n'.join([*L, '   END_BANDGRID_3D', ' END_BLOCK_BANDGRID_3D', ''])


@functools.lru_cache(maxsize=64)
def _integrals(text):
    return compute(*json.loads(text), picture=False)


def of(job, r):
    """compute() without the picture for a run, or None when it has no usable band energies on a grid. Remembered: a page asks often."""
    if not r.get('fermi'):
        return None
    s = job['structure']
    return copy.deepcopy(
        _integrals(json.dumps([s['cell'], s['atoms'], r['fermi'], r.get('magnetic_moments')]))
    )


@functools.lru_cache(maxsize=16)
def _view(folder, stamp):
    from . import tools as T

    job, r = (read_json(os.path.join(folder, f)) for f in ('job.json', 'results.json'))
    s = job['structure']
    x = compute(s['cell'], s['atoms'], r['fermi'], r.get('magnetic_moments')) if r.get('fermi') else None
    if not x:
        return None
    b = T.bz(S.from_dict(job['structure']))
    size = float(np.abs(np.array(b['b'])).sum())
    speeds = np.concatenate([np.linalg.norm(q['v'].reshape(-1, 3), axis=1) for q in x['sheets']])
    fastest = float(np.percentile(speeds, 99.5))
    return {
        'sheets': [packed(q, size, fastest) for q in x['sheets']],
        'size': size,
        'fastest': fastest / HBAR * 1e-10,
        'spins': len(r['fermi']['e']),
        'zone': {k: b[k] for k in ('faces', 'points') if k in b},
    }


def view(folder):
    """What the 3D picture needs, for a finished run."""
    return _view(folder, os.path.getmtime(os.path.join(folder, 'results.json')))


def sections(job, r, extra):
    from .analysis import item

    x = of(job, r)
    if not x:
        return []
    extra['fermi'] = x
    P = np.sqrt(np.clip(np.linalg.eigvalsh(x['plasma']), 0, None))
    x['plasma_eV'] = np.sqrt(np.clip(np.diag(x['plasma']), 0, None)).tolist()
    spins = len(r['fermi']['e']) == 2
    flat = P[0] < 0.1 * P[2]
    same = P[2] - P[0] < 0.02 * P[2]
    x['plasma'] = x['plasma'].tolist()
    items = [
        item('Speed of the electrons', x['speed'] / 1e6, '10^6 m/s', 'Average over the Fermi surface. Light: 300', 'v_fermi'),
        item(
            'Plasma frequency' if same else 'Plasma frequency along x, y, z',
            float(P.mean()) if same else ', '.join(f'{v:.2f}' for v in x['plasma_eV']),
            'eV',
            'Of the free carriers alone; bound electrons shift the edge seen in a mirror to lower energies'
            + ('. Nearly zero: the crystal does not conduct that way' if flat else ''),
            'plasma',
        ),
        item('States at the Fermi level', x['dos'], '1/eV', 'Per cell' + (', both spins' if spins or r['fermi']['electrons_per_band'] == 2 else ''), 'dos_fermi'),
    ]  # fmt: skip
    rows = []
    for q in x['sheets']:
        per = r['fermi']['electrons_per_band']
        n = {'electrons': q['filled'], 'holes': 1 - q['filled']}.get(q['kind'])
        rows.append(
            [
                f'{q["band"] + 1}' + (' up' if q['spin'] == 0 else ' down') * spins,
                q['kind'],
                '' if n is None else f'{n * per:.3f}',
                f'{100 * q["filled"]:.1f} %',
                round(q['dos'], 3),
                round(q['speed'] / 1e6, 2),
            ]
        )
    soc = job['params'].get('soc') and job['params'].get('engine') == 'gpaw'
    return [
        {
            'id': 'fermi',
            'title': 'Fermi surface',
            'items': items,
            'table': {
                'cols': [
                    'Band',
                    'Carriers',
                    'Per cell',
                    'Band filled',
                    'States at the Fermi level (1/eV)',
                    'Speed (10^6 m/s)',
                ],
                'rows': rows,
            },
            'folded': 'One row per sheet',
            'note': 'All momenta at which an electron can take up an arbitrarily small energy. Only these electrons carry current, screen charges and form Cooper pairs. Electrons: the surface encloses filled states. Holes: it encloses empty ones. Open: it runs through the whole space of momenta and encloses neither.'
            + (' Without spin-orbit coupling.' if soc else ''),
        }
    ]


def trust(extra, add):
    x = extra.get('fermi')
    if x:
        ok = abs(x['shift']) < 0.05
        add(
            'ok' if ok else 'warn',
            'k-points of the Fermi surface',
            f'On a denser grid the same bands put the Fermi level {1000 * x["shift"]:+.0f} meV from where the run has it. The surface is drawn at the new level.'
            + ('' if ok else ' A density of states run, or more k-points, gives a safer shape.'),
        )


def tables(row, T, extra):
    x = extra.get('fermi')
    if x:
        T['fermi_surface'] = '\n'.join(
            ['band,spin,kind,filled_share,states_per_eV,mean_speed_m_per_s,area_per_A2']
            + [
                row(q['band'] + 1, q['spin'] + 1, q['kind'], q['filled'], q['dos'], q['speed'], q['area'])
                for q in x['sheets']
            ]
        )
