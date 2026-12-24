"""What does a scanning tunnelling microscope see on a surface? Pictures at a voltage, and the spectrum of every spot.

A sharp tip above a surface takes a current that is proportional to the density, at its place r, of the states between the Fermi energy and the
voltage V (Tersoff and Hamann 1985):

    I(r, V)  ~  sum over states n with E_F < E_n < E_F + eV  of  |psi_n(r)|^2,

and the slope dI/dV at the voltage V counts the states of that one energy. A job collects both above the slab (engines/tunnel.py -> stm.npz); this
file chooses what to collect, reads it, and makes the picture of a microscope that keeps its current or its height."""

import base64
import math
import os

import numpy as np

from . import methods as M
from . import structures as S
from .symmetries import spglib

VOLTAGES = (0.5, 1.0, 2.0)  # both signs of each
HEIGHTS = (1.0, 8.0, 0.25)  # A above the outermost atom: first, last, step
TIP = 5.0  # A: height at which the spectra are taken
DENSE = 2  # the grid of the states against the one of the density
ROOM = 9.0  # A of empty space at least


# ---------------------------------------------------------------- what a job collects
def voltages(text):
    """'0.5 1 2' or '-1.5, 0.3': a number without a sign stands for both signs."""
    out = set()
    for x in str(text or '').replace('−', '-').replace(',', ' ').replace(';', ' ').split():
        try:
            v = float(x)
        except ValueError:
            raise ValueError(f'"{x}" is not a voltage. Write numbers, for example 0.5 1 2.') from None
        if not 0 < abs(v) <= 5:
            raise ValueError(
                'A voltage lies between 0 and 5 V: above that the current no longer comes from states at the surface.'
            )
        out |= {v} if x[0] in '+-' else {v, -v}
    return sorted(out) or sorted([*VOLTAGES, *(-v for v in VOLTAGES)])


def middle(at):
    """The same slab in the middle of its cell along the third edge, atoms on both sides of the border brought together."""
    at = at.copy()
    height = at.cell[2, 2]
    z = np.sort(at.positions[:, 2] % height)
    gaps = np.diff(np.r_[z, z[0] + height])
    i = int(gaps.argmax())
    start = z[(i + 1) % len(z)]  # the lowest atom after the widest gap
    at.positions[:, 2] = (at.positions[:, 2] - start + 1e-6) % height - 1e-6
    at.positions[:, 2] += (height - np.ptp(at.positions[:, 2])) / 2 - at.positions[:, 2].min()
    return at


def upright(cell):
    """The third edge stands on the plane of the other two, and that plane is horizontal."""
    c = np.array(cell, float)
    size = np.linalg.norm(c, axis=1)
    return bool(np.abs(c[:2, 2]).max() < 1e-4 * size.max() and np.abs(c[2, :2]).max() < 1e-4 * size.max())


def ways(at, soc=False):
    """Symmetries of a slab for tunnel.Microscope: (2 x 2 integers, shift, turned over?). For a magnet those that keep the density of both spin
    directions together, so a turn may exchange them."""
    alone = [([[1, 0], [0, 1]], [0.0, 0.0], False)]
    if spglib is None:
        return alone
    m = at.get_initial_magnetic_moments()
    cell = (at.cell[:], at.get_scaled_positions(), at.numbers)
    if np.abs(m).max(initial=0) > 1e-3:
        m = np.c_[0 * m, 0 * m, m] if soc and m.ndim == 1 else m
        d = spglib.get_magnetic_symmetry((*cell, m), symprec=1e-3, with_time_reversal=True, is_axial=soc)
    else:
        d = spglib.get_symmetry(cell, symprec=1e-3)
    if d is None:
        return alone
    out = []
    for R, t in zip(d['rotations'], d['translations']):
        # a slab with empty space around it has no others, unless the cell holds two slabs
        if not (R[2, :2].any() or R[:2, 2].any()) and (
            R[2, 2] < 0 or abs(t[2] - round(t[2])) * at.cell[2, 2] < 0.01
        ):
            out.append((R[:2, :2].tolist(), [round(float(v) % 1, 8) for v in t[:2]], bool(R[2, 2] < 0)))
    return out


def plan(structure, p):
    """Everything about a job that follows from the slab and the options."""
    o = p.get('options') or {}
    slab = S.from_dict(structure)
    if not upright(slab.cell[:]):
        raise ValueError(
            'The empty space must lie along the third edge of the cell, and that edge must stand upright on the surface.'
        )
    slab = middle(slab)
    room = slab.cell[2, 2] - np.ptp(slab.positions[:, 2])
    first, last, step = HEIGHTS
    if room < ROOM:
        raise ValueError(
            f'There are only {room:.1f} Å of empty space above the surface. {ROOM:g} Å are needed, so that the tip feels one surface alone.'
        )
    many = max(1, int(o.get('dense') or DENSE))
    dense = [max(1, many * int(k)) for k in p['kpts'][:2]]
    a, b = (np.linalg.norm(slab.cell[i]) for i in (0, 1))
    if abs(a - b) < 1e-3 * a and abs(abs(slab.cell[0] @ slab.cell[1]) / (a * b) - 0.5) < 1e-3:
        # hexagonal: many layers have their states of lowest energy at the corners of the zone, which only multiples of three contain
        dense = [3 * math.ceil(k / 3) for k in dense]
    volts = voltages(o.get('voltages'))
    symmetry = ways(slab_with_moments(slab, p), bool(p.get('soc')))
    return {
        'slab': S.to_dict(slab),
        'room': float(room),
        'voltages': volts,
        'heights': np.arange(first, last + 1e-9, step).round(4).tolist(),
        'ways': symmetry,
        'even': any(turned for *_, turned in symmetry),
        'dense': [*dense, 1],
        'empty': M.empty_bands(structure, max(max(map(abs, volts)), 1.0) + 0.3),
    }


def slab_with_moments(slab, p):
    m = M.initial_moments(S.to_dict(slab), p)
    if m is not None and np.abs(m).max(initial=0) > 0:
        slab = slab.copy()
        slab.set_initial_magnetic_moments(m)
    return slab


def settings(x):
    """The constants at the top of the part of a job that uses tunnel.Microscope."""
    rows = ',\n        '.join(map(repr, x['ways']))
    return (
        f'VOLTAGES = {x["voltages"]}               # on the sample; negative: filled states\n'
        f'HEIGHTS = np.arange({x["heights"][0]:g}, {x["heights"][-1] + 1e-3:g}, {HEIGHTS[2]:g})                         # A above the outermost atom\n'
        f'TIP = {TIP:g}                                                       # A: height of the spectra\n'
        f'DENSE = {tuple(x["dense"])}                                       # k-points for the states\n'
        f'WAYS = [{rows}]   # symmetries of the slab: turn, shift, turned over?'
    )


def dipole(x):
    """Settings of pw.x for a slab with two different sides: (control, system). A dipole layer in the empty space, at the border of the cell, keeps the
    sides from feeling each other."""
    height = x['slab']['cell'][2][2]
    wide = round(min(0.1, 0.15 * x['room'] / height), 4)
    return {'tefield': True, 'dipfield': True}, {
        'edir': 3,
        'emaxpos': round(1 - wide / 2, 4),
        'eopreg': wide,
        'eamp': 0.0,
    }


# ---------------------------------------------------------------- reading the result
def load(folder):
    with np.load(os.path.join(folder, 'stm.npz')) as f:
        return {k: f[k] for k in f.files}


def height_of(current, heights, level):
    """Height at which the current has the given value, for every point: current[height, x, y] falls with the height, nearly exponentially, so its
    logarithm is taken as straight between two heights. Points where the level lies outside the range get the nearest end."""
    y = np.log(np.maximum(current, 1e-30))
    target = math.log(level)
    above = y > target
    # the last height from above at which the current is still larger: what the tip meets first on its way down
    i = len(heights) - 1 - np.argmax(above[::-1], axis=0)
    i = np.where(above.any(axis=0), i, 0)
    j = np.minimum(i + 1, len(heights) - 1)
    a, b = (np.take_along_axis(y, k[None], 0)[0] for k in (i, j))
    part = np.where(a > b, (a - target) / np.where(a > b, a - b, 1), 0)
    return heights[i] + np.clip(part, 0, 1) * (heights[j] - heights[i])


def level_for(current, heights, mean):
    """The current that a tip kept at this current would have at `mean` height on average."""
    y = np.log(np.maximum(current, 1e-30))
    low, high = y.min(), y.max()
    for _ in range(50):
        half = (low + high) / 2
        low, high = (half, high) if height_of(current, heights, math.exp(half)).mean() > mean else (low, half)
    return math.exp((low + high) / 2)


def decay(current, heights, at=TIP):
    """By which factor the mean current falls for each A at this height."""
    y = np.log(np.maximum(current.mean(axis=(1, 2)), 1e-30))
    i = int(np.clip(np.searchsorted(heights, at), 1, len(heights) - 2))
    return float(np.exp((y[i - 1] - y[i + 1]) / (heights[i + 1] - heights[i - 1])))


def outer(at, side, deep=2.6):
    """Atoms near the surface, as the tip sees them: element, place in the plane in fractions, and depth below the outermost atom."""
    z = at.positions[:, 2]
    depth = z.max() - z if side == 0 else z - z.min()
    f = at.get_scaled_positions(wrap=True)
    return [
        [at.symbols[i], float(f[i, 0]), float(f[i, 1]), float(depth[i])]
        for i in np.argsort(depth)
        if depth[i] < deep
    ]


def over(place, atoms, cell):
    """The atom nearest to a spot of the picture, seen from the height of the outermost atoms: (element, depth, distance along the surface)."""
    best = None
    for e, x, y, depth in atoms:
        d = np.array(place) - (x, y)
        d -= np.round(d)
        r = min(np.linalg.norm((d + (i, j)) @ cell[:2, :2]) for i in (-1, 0, 1) for j in (-1, 0, 1))
        if best is None or math.hypot(r, depth) < math.hypot(best[2], best[1]) - 1e-3:
            best = (e, float(depth), float(r))
    return best


def slab_of(r):
    from ase import Atoms

    return Atoms(r['symbols'], positions=r['positions'], cell=r['cell'], pbc=True)


def summary(r, folder):
    """Small numbers about every picture, for the page, the lists and the report."""
    try:
        d = load(folder)
    except (OSError, ValueError, KeyError):
        return None
    at, heights = slab_of(r), d['heights']
    low, high = r['stm']['levels']
    shots = []
    for i, v in enumerate(d['voltages']):
        c = d['current'][i, 0]
        if c[np.searchsorted(heights, TIP)].max() < 1e-12:
            continue  # no state between the levels and this voltage
        z = height_of(c, heights, level_for(c, heights, TIP))
        spot = np.unravel_index(z.argmax(), z.shape)
        below = over(np.array(spot) / z.shape, outer(at, 0), at.cell[:])
        shots.append(
            {
                'n': i,
                'voltage': float(v),
                'relief': float(np.ptp(z)),
                'decay': decay(c, heights),
                'bright': below[0],
                'depth': below[1],
                'aside': below[2],
                'whole': not (v > 0 and high + v > r['stm']['reach'] + 1e-6),
            }
        )
    # a small picture for lists: about 16 points along each edge, from 0 (deep) to 9 (high)
    small = None
    if shots:
        best = next((x for x in shots if x['voltage'] < 0), shots[0])
        z = height_of(
            d['current'][best['n'], 0], heights, level_for(d['current'][best['n'], 0], heights, TIP)
        )
        z = z[tuple(np.meshgrid(*[np.arange(16) * n // 16 for n in z.shape], indexing='ij'))]
        z = np.rint(9 * (z - z.min()) / max(np.ptp(z), 1e-6)).astype(int)
        small = {'cell': np.round(d['cell'][:2, :2], 3).tolist(), 'n': 16, 'z': ''.join(map(str, z.ravel()))}
    return {
        'shots': shots,
        'small': small,
        'spectrum': {
            'E': np.round(d['energies'], 4).tolist(),
            'mean': [float(f'{v:.4g}') for v in d['spectra'][:, 0].mean(axis=(1, 2))],
        },
        'metal': high - low < 1e-6,
        'gap': high - low,
        'sides': int(d['current'].shape[1]),
        'tip': float(d['tip']),
        'blur': float(d['blur']),
        'relaxed': r.get('relaxed'),
        'fmax': r.get('fmax'),
        'room': float(at.cell[2, 2] - np.ptp(at.positions[:, 2])),
    }


def first(x):
    """The picture that stands for a run: the lowest voltage on the side of the filled states, or whatever there is."""
    below = [q for q in x['shots'] if q['voltage'] < 0]
    return max(below, key=lambda q: q['voltage']) if below else x['shots'][0] if x['shots'] else None


def volt(v):
    return f'{v:+g}\u00a0V'.replace('-', '−')


def headline(x):
    q = first(x)
    return q and f'relief {100 * q["relief"]:.2g} pm at {volt(q["voltage"])}'


def bright(q):
    if q['aside'] > 1.25:
        return 'between the atoms'
    where = f'above {q["bright"]}' if q['aside'] < 0.6 else f'{q["aside"]:.1f} Å beside {q["bright"]}'
    return where + (f', which lies {q["depth"]:.1f} Å deeper' if q['depth'] > 0.3 else '')


def sections(job, r, extra):
    x = r.get('pictures')
    if not x or not x['shots']:
        return []
    extra['stm'] = x
    q = first(x)
    items = [
        {
            'label': 'Relief of the picture',
            'value': float(f'{100 * q["relief"]:.2g}'),
            'unit': 'pm',
            'note': f'Between the highest and the lowest point at {volt(q["voltage"])}, with the tip {TIP:g} Å above the outermost atoms',
        },
        {'label': 'Brightest spot', 'value': bright(q), 'unit': '', 'note': f'At {volt(q["voltage"])}'},
        {
            'label': 'When the tip rises by 1 Å',
            'value': f'{q["decay"]:.2g} times less current',
            'unit': '',
            'note': 'This is why the microscope sees heights so well.',
        },
    ]
    return [
        {
            'id': 'stm',
            'title': 'What the tip sees',
            'items': items,
            'table': {
                'cols': ['Voltage (V)', 'Relief (pm)', 'Brightest spot', 'Current falls per Å'],
                'rows': [
                    [volt(s['voltage'])[:-2], f'{100 * s["relief"]:.3g}', bright(s), f'{s["decay"]:.1f}-fold']
                    for s in x['shots']
                ],
            },
            'folded': 'every voltage',
            'note': f'Tip {TIP:g} Å above the outermost atoms on average, at constant current.',
        }
    ]


def trust(extra, add):
    x = extra.get('stm')
    if not x:
        return
    cut = [volt(q['voltage']) for q in x['shots'] if not q['whole']]
    if cut:
        add(
            'warn',
            'States are missing',
            f'Not all empty states up to {", ".join(cut)} were computed, so the current there is too small. Use a lower voltage.',
        )
    if x['blur'] > 0.25:
        add(
            'info',
            'A smooth spectrum',
            f'Steep bands move by more than an eV from one k-point to the next, so the spectra are smoothed over about {x["blur"]:.1f} eV. A dip or a peak narrower than that needs more k-points.',
            {'label': 'Three times finer', 'params': {'options': {'dense': 6}}},
        )
    if not x['relaxed']:
        add(
            'info',
            'Atoms as given',
            'The atoms were not relaxed. Many surfaces buckle or pair their atoms, and the picture shows exactly that.',
            {'label': 'Let the atoms move', 'params': {'options': {'relax': True}}},
        )
    elif (x.get('fmax') or 0) > 0.1:
        add(
            'warn',
            'Atoms at rest',
            f'A force of {x["fmax"]:.2f} eV/Å is left, so some atoms have not found their place.',
        )
    if not x['metal']:
        add(
            'info',
            'How the voltage counts',
            f'There is a gap of {x["gap"]:.2f} eV. A negative voltage counts from its lower edge, a positive one from its upper edge. In an experiment add the distance of the Fermi energy from that edge; '
            'the gap itself is too small with most functionals.',
        )
    add(
        'info',
        'A tip without a shape',
        'The tip is a single point that touches nothing (Tersoff and Hamann). A real one is blunt, so its picture has less relief, and close to the surface it pulls at the atoms.',
    )


def tables(row, T, extra):
    x = extra.get('stm')
    if not x:
        return
    T['pictures'] = '\n'.join(
        [
            'voltage_V,relief_pm,brightest_near,distance_from_that_atom_A,depth_of_that_atom_A,current_falls_per_A'
        ]
        + [
            row(q['voltage'], 100 * q['relief'], q['bright'], q['aside'], q['depth'], q['decay'])
            for q in x['shots']
        ]
    )
    s = x['spectrum']
    T['tunnel_spectrum'] = '\n'.join(
        ['energy_eV,states_per_eV_A3'] + [row(*v) for v in zip(s['E'], s['mean'])]
    )


# ---------------------------------------------------------------- for the page
def packed(x):
    return base64.b64encode(np.asarray(x, '<f4').tobytes()).decode()


def view(folder, side=0):
    """All that the page needs to draw pictures by itself: log10 of the current at every voltage, height and point, and the spectra."""
    from .files import read_json

    r, d = read_json(os.path.join(folder, 'results.json')), load(folder)
    side = min(int(side), d['current'].shape[1] - 1)
    at = slab_of(r)
    c, s = d['current'][:, side], d['spectra'][:, side]
    cell = d['cell'][:2, :2] * ([1, -1] if side else [1, 1])  # what is seen from below is the mirror image
    return {
        'cell': cell.tolist(),
        'shape': list(c.shape[-2:]),
        'voltages': d['voltages'].tolist(),
        'heights': d['heights'].tolist(),
        'energies': d['energies'].tolist(),
        'tip': float(d['tip']),
        'current': packed(np.log10(np.maximum(c, 1e-30))),
        'spectra': packed(s),
        'atoms': outer(at, side),
        'side': side,
    }
