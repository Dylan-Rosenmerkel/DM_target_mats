"""Hops of atoms: which ones a crystal offers, the start and the end of a path for the calculation, and what its result means.

A hop is a move of one atom into an empty place next to it: a vacancy (then the vacancy moves the other way) or the next equal hole of the
crystal. engines/gpaw_barrier.py finds the lowest pass between the two ends. The rate follows from the height E of the pass and the frequency f
with which the atom tries (Vineyard 1957, with the vibrations of the moving atom only):

    rate = f exp(-E / kT),    f = product of its frequencies at the start / product of its stable frequencies on the pass
    D_ab = 1/2 rate * sum over the equal hops from one place of l_a l_b
"""

import math

import numpy as np
from ase import Atoms
from ase.data import covalent_radii

from . import methods as M
from . import structures as S
from . import tools
from .grids import kgrid
from .items import item
from .kinds import character

KB = 8.617333262e-5  # eV/K
H = 4.135667696e-15  # eV s
TRY = 1e13  # 1/s, when the vibrations were not computed: a typical frequency of atoms in solids
LENGTH = 8.0  # A: shortest edge of the cell that holds one hop


# ---------------------------------------------------------------- the hops of a crystal
def _shifts(reach):
    return np.array([[i, j, k] for i in reach for j in reach for k in reach])


def _operations(at):
    data = S.spglib.get_symmetry((at.cell[:], at.get_scaled_positions(), at.numbers), symprec=1e-3)
    return data['rotations'], data['translations']


def _images(at, x):
    """The places that symmetry makes equal to the fractional position x, inside the cell."""
    out = []
    for R, t in zip(*_operations(at)):
        y = (R @ x + t) % 1.0
        if not any(np.linalg.norm(((y - z) - np.round(y - z)) @ at.cell[:]) < 0.05 for z in out):
            out.append(y)
    return np.array(out)


def moves(at, base, places, most=5):
    """The different hops from the fractional position `base` to one of `places` (fractional, repeated with the crystal), shortest first:
    [{vector (A), length, count, vectors, room, equal}]. Hops that the symmetry of the place turns into each other are one entry."""
    cell = at.cell[:]
    d = (np.asarray(places)[None] + _shifts(range(-2, 3))[:, None]).reshape(-1, 3) - base
    r = np.linalg.norm(d @ cell, axis=1)
    order = np.argsort(r, kind='stable')
    d, r = d[order][r[order] > 0.3], r[order][r[order] > 0.3]
    if not len(d):
        return []
    near = r < 1.9 * r[0]
    d, r = d[near][:200], r[near][:200]
    around = [R for R, t in zip(*_operations(at)) if _same(R @ base + t, base, cell)]
    out, left = [], np.ones(len(d), bool)
    for i in range(len(d)):
        if not left[i]:
            continue
        star = np.zeros(len(d), bool)
        for R in around:
            star |= np.linalg.norm((d - R @ d[i]) @ cell, axis=1) < 0.05
        star &= left
        left &= ~star
        out.append(
            {
                'vector': (d[i] @ cell).tolist(),
                'length': float(r[i]),
                'count': int(star.sum()),
                'vectors': (d[star] @ cell).tolist(),
                'room': room(at, base, d[i]),
            }
        )
        if len(out) == most:
            break
    return out


def _same(x, y, cell):
    d = np.asarray(x) - y
    return np.linalg.norm((d - np.round(d)) @ cell) < 0.05


def room(at, base, step):
    """The narrowest place on the straight way: distance from the nearest atom minus its covalent radius (A). The atoms at both ends of the
    way are the ones that move or are missing, so they do not count."""
    cell = at.cell[:]
    atoms = (at.get_scaled_positions()[None] + _shifts(range(-2, 4))[:, None]).reshape(-1, 3)
    size = np.tile(covalent_radii[at.numbers], len(atoms) // len(at))
    free = (np.linalg.norm((atoms - base) @ cell, axis=1) > 0.05) & (
        np.linalg.norm((atoms - base - step) @ cell, axis=1) > 0.05
    )
    way = np.linspace(0.05, 0.95, 19)[:, None] * step + base
    return float(min((np.linalg.norm((atoms[free] - x) @ cell, axis=1) - size[free]).min() for x in way))


# ---------------------------------------------------------------- start and end
def _enlarged(at, q):
    flat = S.vacuum_axis(at)
    flat = [] if flat is None else [flat]
    n = q.get('n') or S.repeats(at.cell[:], len(at), flat, float(q.get('length') or LENGTH))
    n = [1 if i in flat else int(x) for i, x in enumerate(n)]
    return n, S.supercell(at, n)


def _find(at, x):
    """Index of the atom at the Cartesian position x."""
    d = np.linalg.solve(at.cell[:].T, (at.positions - x).T).T
    return int(np.argmin(np.linalg.norm((d - np.round(d)) @ at.cell[:], axis=1)))


def hop(at, q):
    """One hop in a crystal. q: kind 'vacancy' (index: the atom that is missing) or 'interstitial' (pos, element), both in the cell given;
    choice: which of the moves; charge of the cell. Returns (the cell at the start, what the run needs to know, k-points, every move)."""
    kind, extra = q['kind'], {}
    if kind == 'vacancy':
        i = int(q['index'])
        base, element = at.get_scaled_positions()[i], at.symbols[i]
        L = moves(at, base, at.get_scaled_positions()[at.numbers == at.numbers[i]])
        title = f'{element} vacancy moves'
    elif kind == 'interstitial':
        base, element = np.array(q['pos'], float), S._symbols([q['element']])[0]
        L = moves(at, base, _images(at, base))
        title = f'extra {element} atom moves'
    else:
        raise S.StructureError(f'unknown kind of hop {kind}')
    if not L:
        raise S.StructureError('This place has no equal neighbour that an atom could jump to.')
    move = L[min(int(q.get('choice') or 0), len(L) - 1)]
    n, big = _enlarged(at, q)
    start, step = base @ at.cell[:], np.array(move['vector'])
    if kind == 'vacancy':  # the neighbour fills the gap: it starts at the other end
        gap, mover = _find(big, start), _find(big, start + step)
        if gap == mover:
            raise S.StructureError('The cell is too small for this hop: the atom would jump to its own copy.')
        cell = tools.edit(big, 'vacancy', {'indices': [gap]})
        mover, step = mover - (mover > gap), -step
    else:
        cell = tools.edit(big, 'add', {'element': element, 'pos': base / np.array(n)})
        mover = len(cell) - 1
        if _far(big, step) < 0.5:
            raise S.StructureError('The cell is too small for this hop: the atom would jump to its own copy.')
    if len(cell) > 300:
        raise S.StructureError(f'{len(cell)} atoms: choose a smaller cell')
    extra = {
        'kind': kind,
        'element': element,
        'moves': {str(mover): step.tolist()},
        'charge': int(q.get('charge') or 0),
        'equal': kind == 'interstitial' or _equal_sites(at, i, move['vector']),
        'length': move['length'],
        'vectors': move['vectors'],
        'n': n,
        'title': title,
    }
    return cell, extra, kgrid(cell.cell[:], 0.35), L


def _far(at, step):
    d = np.linalg.solve(at.cell[:].T, step)
    return np.linalg.norm((d - np.round(d)) @ at.cell[:])


def _equal_sites(at, i, vector):
    data = S.spglib.get_symmetry_dataset((at.cell[:], at.get_scaled_positions(), at.numbers), symprec=1e-3)
    return bool(data.equivalent_atoms[i] == data.equivalent_atoms[_find(at, at.positions[i] + vector)])


def _molecule(at):
    return character(at)[0] == 'molecule'


def inside_out(at):
    """A molecule that turns inside out like an umbrella: every atom moves to its mirror image in the plane that fits the molecule best."""
    if not _molecule(at):
        raise S.StructureError('Only a single molecule can turn inside out.')
    x = at.positions - at.positions.mean(axis=0)
    normal = np.linalg.svd(x)[2][2]
    height = x @ normal
    if np.abs(height).max() < 0.1:
        raise S.StructureError('This molecule is flat: its mirror image is the molecule itself.')
    return _between(at, -2 * height[:, None] * normal, 'mirror', 'the molecule turns inside out')


def ends(a, b):
    """The way from one structure to another with the same atoms. Every atom goes to the nearest place of its element."""
    from scipy.optimize import linear_sum_assignment

    if sorted(a.numbers) != sorted(b.numbers):
        raise S.StructureError(f'The two structures do not hold the same atoms: {a.symbols} and {b.symbols}.')
    crystal = not _molecule(a)
    if crystal and np.abs(a.cell[:] - b.cell[:]).max() > 0.02:
        raise S.StructureError(
            'The two structures have different cells. A path needs the same cell at both ends.'
        )
    move = np.zeros((len(a), 3))
    for z in set(a.numbers):
        i, j = np.flatnonzero(a.numbers == z), np.flatnonzero(b.numbers == z)
        d = b.positions[j][None] - a.positions[i][:, None]
        if crystal:
            f = np.linalg.solve(a.cell[:].T, d.reshape(-1, 3).T).T
            d = ((f - np.round(f)) @ a.cell[:]).reshape(d.shape)
        r, c = linear_sum_assignment((d**2).sum(axis=2))
        move[i[r]] = d[r, c]
    if np.linalg.norm(move, axis=1).max() < 0.1:
        raise S.StructureError('The two structures are the same.')
    return _between(a, move, 'ends', 'from one structure to the other')


def _between(at, move, kind, title):
    size = np.linalg.norm(move, axis=1)
    extra = {
        'kind': kind,
        'moves': {str(i): move[i].tolist() for i in np.flatnonzero(size > 1e-6)},
        'charge': 0,
        'molecule': _molecule(at),
        'equal': kind == 'mirror',
        'length': float(np.linalg.norm(move)),
        'title': title,
    }
    return at, extra, [1, 1, 1] if extra['molecule'] else kgrid(at.cell[:], 0.3), []


def frames(at, moves_, n=7):
    """The straight way, to look at: positions (A) of every atom in n pictures."""
    step = np.zeros((len(at), 3))
    for i, v in moves_.items():
        step[int(i)] = v
    return [(at.positions + x * step).round(4).tolist() for x in np.linspace(0, 1, n)]


def film(at, pictures, movers, molecule=False):
    """What the 3D view needs to lead the atoms along a way, with the hop in the middle of the cell: the drawing of the first picture, and for
    every picture how far each drawn atom has gone (Angstrom). movers: the atoms that matter, first the one that goes farthest."""
    X = np.array(pictures)
    at = at.copy()
    at.positions = X[0]
    middle = X[:, movers].mean(axis=(0, 1))
    at.positions += at.cell[:].sum(axis=0) / 2 - middle
    if molecule:
        owner = np.arange(len(at))
        v = {
            'cell': at.cell[:].tolist(),
            'nocell': True,
            'atoms': [[s, *p] for s, p in zip(at.symbols, at.positions.round(4).tolist())],
        }
        v['bonds'] = S._bonds(at.positions, at.numbers, long=S.long_bonds(at))
    else:
        at.wrap()
        owner, v = S.drawn(at)[1], S.view(at)
    return {
        'view': v,
        'off': (X - X[0])[:, owner].round(4).tolist(),
        'movers': np.flatnonzero(np.isin(owner, movers)).tolist(),
    }


# ---------------------------------------------------------------- the result
class Path:
    """A finished path: the energy along it as a smooth curve, and the rate over it."""

    def __init__(self, x):
        from scipy.interpolate import CubicHermiteSpline

        self.x, self.s, self.E = x, np.array(x['s']), np.array(x['E'], float)
        slope = np.array(x['slope'], float)
        better = x.get('dense')
        if (
            better
        ):  # exact at the start, the pass and the end; a smooth step between them leaves the pass where it is
            at = [0, x['climbed'], len(self.s) - 1]
            step = CubicHermiteSpline(self.s[at], [0, better['pass'], better['end']], [0, 0, 0])
            self.E, slope = self.E + step(self.s), slope + step(self.s, 1)
        self.curve = CubicHermiteSpline(self.s, self.E, slope)
        fine = np.linspace(0, self.s[-1], 2001)
        y = self.curve(fine)
        climbed = x.get('climbed')
        self.top = float(self.E[climbed]) if climbed is not None else float(y.max())
        self.where = float(self.s[climbed]) if climbed is not None else float(fine[np.argmax(y)])
        self.forward, self.backward = self.top - float(self.E[0]), self.top - float(self.E[-1])
        self.low = float(min(self.E[0], self.E[-1]))

    def sampled(self, n=121):
        fine = np.linspace(0, self.s[-1], n)
        return fine, self.curve(fine)

    def stop(self):
        """The energy (eV) of a resting place on the way, or None: a valley at least 0.03 eV deep between two passes."""
        y = self.curve(np.linspace(0, self.s[-1], 2001))
        left, right = np.maximum.accumulate(y), np.maximum.accumulate(y[::-1])[::-1]
        depth = np.minimum(left, right) - y
        i = int(np.argmax(depth))
        return float(y[i]) if depth[i] > 0.03 else None

    def tries(self, T):
        """(attempts per second, 'computed' | 'typical' | 'gas')."""
        v = self.x.get('vibrations')
        if v and self.saddle_ok():
            stable = [f for f in v['pass'] if f > 0]
            return 1e12 * math.prod(v['start']) / math.prod(stable), 'computed'
        return (KB * T / H, 'gas') if self.x['kind'] == 'mirror' else (TRY, 'typical')

    def saddle_ok(self):
        """One way down on each side and no other: a true pass, as far as the moving atom can tell."""
        v = self.x.get('vibrations')
        return bool(v) and min(v['start']) > 0 and sum(f < 0 for f in v['pass']) == 1

    def zero_point(self):
        """How much the vibrations at zero temperature change the barrier (eV): the moving atom is confined differently on the pass."""
        v = self.x.get('vibrations')
        if not v or not self.saddle_ok():
            return None
        return 0.5 * H * 1e12 * (sum(f for f in v['pass'] if f > 0) - sum(v['start']))

    def rate(self, T, back=False):
        """Hops per second over this pass."""
        return self.tries(T)[0] * math.exp(-(self.backward if back else self.forward) / (KB * T))

    def spread(self, T):
        """Diffusion tensor (cm^2/s) of the gap or the extra atom, when all hops from a place are of this kind."""
        L = self.x.get('vectors')
        if not L or not self.x.get('equal'):
            return None
        v = np.array(L) * 1e-8
        return 0.5 * self.rate(T) * v.T @ v

    def directions(self):
        """In how many directions the crystal goes on: three, or two for a single layer, because nothing moves on across it."""
        at = Atoms(self.x['symbols'], positions=self.x['positions'][0], cell=self.x['cell'], pbc=True)
        return max(1, 3 - len(S.empty_axes(at)))

    def mean_spread(self, T):
        """The mean of spread() over these directions."""
        return float(np.trace(self.spread(T)) / self.directions())

    def temperature(self, per_second=1.0):
        """Temperature (K) at which the atom hops this often, or None when it always does."""
        a, b = 1.0, 5000.0
        if self.forward <= 0 or self.rate(b) < per_second:
            return None
        for _ in range(60):
            m = math.sqrt(a * b)
            a, b = (m, b) if self.rate(m) < per_second else (a, m)
        return a


# ---------------------------------------------------------------- the page of a run
ROOM = 300.0
TEMPERATURES = (150, 1500)  # K: range of the curves


def _easy(per_second):
    """A rate in words that mean something: '3 times a second', 'once in 2 hours'."""
    if per_second <= 0:
        return 'never'
    if per_second >= 1:
        return f'{per_second:.2g} times a second'
    t = 1 / per_second
    for size, name in ((3.156e7, 'year'), (86400, 'day'), (3600, 'hour'), (60, 'minute'), (1, 'second')):
        if t >= size:
            return f'once in {t / size:.2g} {name}s'
    return ''


def _digits(e):
    """An energy (eV) without the digits that no calculation of this kind can stand for. The tables keep them all."""
    return round(e, 2 if abs(e) >= 0.1 else 3)


def sections(job, r, extra):
    x = r.get('barrier')
    if not x or len(x['s']) < 3 or x['s'][-1] <= 0:
        return []
    p = Path(x)
    s, E = p.sampled()
    T = np.geomspace(*TEMPERATURES, 60)
    tries, how = p.tries(ROOM)
    D = p.spread(ROOM)
    out = extra['barrier'] = {
        'curve': {'s': s.round(4).tolist(), 'E': E.round(5).tolist()},
        'pictures': {
            's': x['s'],
            'E': p.E.tolist(),
            'pass': x.get('climbed'),
            'asked': (x.get('learned') or {}).get('asked'),  # None: DFT computed every picture
        },
        'film': film(
            Atoms(x['symbols'], cell=x['cell'], pbc=True), x['positions'], x['movers'], x.get('molecule')
        ),
        'forward': p.forward,
        'backward': p.backward,
        'tries': tries,
        'how': how,
        'T': T.tolist(),
        'rate': [p.rate(t) for t in T],
        'once': p.temperature(),
        'zero_point': p.zero_point(),
        'vibrations': x.get('vibrations'),
        'finished': x.get('climbed') is not None,
    }
    if D is not None:
        out['diffusion'] = [p.mean_spread(t) for t in T]
    rate, n = p.rate(ROOM), len(x.get('vectors') or [])
    alike = f', over this pass. {n} alike lead away from every place' if n > 1 else ''
    I = [
        item(
            'Height of the barrier',
            _digits(p.forward),
            'eV',
            'From the start to the top of the pass',
            'barrier',
        ),
        item('Hops at 300 K', float(f'{rate:.2g}'), '1/s', _easy(rate) + alike, 'barrier'),
    ]
    if not x.get('equal') and abs(p.forward - p.backward) > 5e-4:
        I.append(
            item(
                'The way back',
                _digits(p.backward),
                'eV',
                f'The end lies {abs(p.forward - p.backward):.2f} eV {"above" if p.backward < p.forward else "below"} the start',
                'barrier',
            )
        )
    if out['once']:
        I.append(
            item(
                'One hop a second at',
                round(out['once']),
                'K',
                'Below it the atom is practically frozen in place',
                'barrier',
            )
        )
    if D is not None:
        axes = sorted(
            np.argsort(np.diag(D), kind='stable')[-p.directions() :]
        )  # without the one across a layer
        d = np.diag(D)[axes]
        where = (
            ''
            if np.ptp(d) < 0.02 * d.max()
            else 'Mean of the directions; ' + ', '.join(f'{v:.2g} along {"xyz"[i]}' for i, v in zip(axes, d))
        )
        what = 'the gap' if x['kind'] == 'vacancy' else 'the extra atom'
        I.append(
            item(
                'Diffusion coefficient at 300 K',
                float(f'{p.mean_spread(ROOM):.2g}'),
                'cm^2/s',
                where or f'Of {what}, by hops of this kind alone',
                'barrier',
            )
        )
    I.append(
        item(
            'Attempts',
            float(f'{tries / 1e12:.2g}'),
            '10^12 /s',
            {
                'computed': 'From the vibrations of the moving atom at the start and on the pass',
                'typical': 'Assumed: a usual value for atoms in solids',
                'gas': 'kT/h at 300 K, for a molecule by itself',
            }[how],
            'barrier',
        )
    )
    z = p.zero_point()
    if z is not None and abs(z) > 0.01:
        I.append(
            item(
                'Barrier with zero-point motion',
                _digits(p.forward + z),
                'eV',
                'The atom is never quite at rest, which matters for light ones',
                'barrier',
            )
        )
    return [{'id': 'barrier', 'title': 'The way over', 'items': I}]


def headline(r):
    p = Path(r['barrier'])
    return f'barrier {p.forward:.2f} eV'


def trust(job, r, extra, add):
    x = r.get('barrier')
    if not (x and extra.get('barrier') and r.get('finished')):
        return
    p, o = Path(x), job['params'].get('options') or {}
    fmax = max(float(job['params'].get('fmax') or 0.03), 0.03)
    good = r.get('settled') and not r.get('ends_moving')
    add(
        'ok' if good else 'warn',
        'The path has settled',
        f'The largest force on a picture is {x["residual"]:.2f} eV/Å; the limit was {fmax:g}.'
        + (
            ''
            if good
            else ' The barrier can still change. Look at the curve: a few hundredths of an eV are common.'
        ),
    )
    learned = x.get('learned')
    if learned and not good:
        add(
            'warn',
            'Learned forces did not lead to the pass',
            f'After {learned["calls"]} questions to DFT the search gave up. It can be repeated with DFT at every step, which is slower but takes nothing for granted.',
            {'label': 'Repeat with DFT alone', 'params': {'options': {**o, 'learn': False}}},
        )
    elif learned and learned['errors'] and learned['errors'][-1]:
        off = abs(learned['errors'][-1][0])
        add(
            'ok' if off < 0.02 else 'warn',
            'Learned forces, checked by DFT',
            f'DFT was asked {learned["calls"]} times, and the forces on the pass are its own. Its last question went to the picture that it had been farthest from: '
            f'there the model had foreseen the energy to {1000 * off:.0f} meV.',
        )
    if x.get('equal'):
        off = abs(x['E'][-1])
        add(
            'ok' if off < 0.02 else 'warn',
            'Equal places have equal energy',
            f'Symmetry makes the two ends the same. Their energies differ by {1000 * off:.1f} meV.'
            + (
                ''
                if off < 0.02
                else ' One of them found a deeper place nearby: use the lower one as the start.'
            ),
        )
    if x.get('dense'):
        change = x['dense']['pass']
        add(
            'ok' if abs(change) < 0.1 else 'warn',
            'Heights on a denser grid',
            f'With {" × ".join(map(str, x["dense"]["kpts"]))} k-points for the start and the pass the barrier {"rises" if change > 0 else "falls"} by {abs(change):.3f} eV. '
            'The numbers here include that.'
            + (
                ''
                if abs(change) < 0.1
                else ' It is a large step: repeat the whole search with more k-points.'
            ),
        )
    v = x.get('vibrations')
    if v:
        down = sum(f < 0 for f in v['pass'])
        side = not o.get('aside', x['kind'] != 'vacancy')
        add(
            'ok' if p.saddle_ok() else 'warn',
            'A true pass',
            'From the top the energy falls in one direction only, along the path.'
            if p.saddle_ok()
            else f'At the top the energy falls in {down} directions, not in one. '
            + (
                'The atom would rather leave the straight line: there is a lower pass to the side.'
                if down > 1
                else 'The highest picture is not quite on the pass, or the start is no resting place.'
            ),
            {'label': 'Let it step aside', 'params': {'options': {**o, 'aside': True}}}
            if down > 1 and side
            else None,
        )
    if p.stop() is not None:
        add(
            'info',
            'A resting place on the way',
            f'Between the ends the energy dips to {p.stop() - p.low:.2f} eV. The atom can stop there and turn back, so the true rate is about half as high.',
        )
    n = len(x['symbols'])
    if x['kind'] in ('vacancy', 'interstitial'):
        add(
            'ok' if n > 60 else 'info' if n > 40 else 'warn',
            'Room for the atoms around it',
            f'The cell holds {n} atoms. Atoms make way when one squeezes past, and a small cell keeps them from doing so. '
            + (
                'The barrier can be off by about 0.1 eV. Repeat with a longer edge of the cell before you quote it.'
                if n <= 40
                else 'Repeat in a larger cell before you quote the barrier.'
                if n <= 60
                else 'That is usually enough.'
            ),
        )
    moving = (
        x['symbols'] if x.get('molecule') else [x['symbols'][i] for i in x['movers']]
    )  # a molecule is free to turn: all of it moves
    if 'H' in moving:
        add(
            'info',
            'Hydrogen can tunnel',
            'It is light enough to pass through the barrier instead of over it. At room temperature and below the true rate can be many times the one '
            'shown here, which counts only atoms that climb.',
        )
    f = M.functional_of(job['params'])
    if x.get('molecule') and not f.get('hybrid'):
        add(
            'info',
            'Barriers of molecules',
            f'{f["name"]} usually puts them 0.1 to 0.3 eV too low. A hybrid such as PBE0 comes closer.',
        )


def tables(r, row, T, extra):
    x = extra.get('barrier')
    if not x:
        return
    T['path'] = '\n'.join(
        ['length_A,energy_eV', *(row(*v) for v in zip(x['pictures']['s'], x['pictures']['E']))]
    )
    head, more = 'temperature_K,hops_per_s', []
    if x.get('diffusion'):
        head, more = head + ',diffusion_cm2_s', [x['diffusion']]
    T['hops'] = '\n'.join([head, *(row(*v) for v in zip(x['T'], x['rate'], *more))])
