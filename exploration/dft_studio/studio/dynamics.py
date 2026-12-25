"""Atoms in motion: what a molecular-dynamics run says about a material.

The run (engines/gpaw_dynamics.py) leaves the way of every atom in trajectory.npz. From it follow

    how far the atoms swing        <u^2> along one direction, the B factor 8 pi^2 <u^2> of crystallography
    whether they wander off        <|r(t) - r(0)|^2> = 6 D t for long times (4 D t in a layer)
    how they are arranged          g(r), the density of neighbours at distance r relative to evenly spread atoms
    which vibrations are at work   the power spectrum of the velocities: the phonon density of states at this temperature

The first part of the run, in which the crystal warms up, is left out everywhere. Lengths in Angstrom, times in ps, energies in eV."""

import math
import os

import numpy as np
from ase import Atoms
from ase.data import atomic_masses, chemical_symbols

from . import advisor
from . import structures as S

THZ = 4.135667696  # meV
MELTED = 0.15  # of the distance to the neighbours: a crystal whose atoms swing farther has melted (Lindemann; metals melt at 0.1 to 0.15)
FRAMES = 200  # looked at for g(r)
AWAY = 1.5  # A: an atom this far from its place has left it


class Run:
    """trajectory.npz without its warm-up and without the drift of the whole crystal."""

    def __init__(self, folder):
        with np.load(os.path.join(folder, 'trajectory.npz')) as f:
            x, v = f['x'].astype(float), f['v'].astype(float)
            self.cell, self.numbers, self.dt, first = (
                f['cell'],
                f['numbers'],
                float(f['dt']) / 1000,
                int(f['first']),
            )
        self.first = first if len(x) > first + 10 else 0
        self.mass = atomic_masses[self.numbers]
        part = self.mass[:, None] / self.mass.sum()
        self.all = x - (x * part).sum(axis=1, keepdims=True) + (x[0] * part).sum(axis=0)
        self.x, self.v = self.all[self.first :], v[self.first :]
        self.v = self.v - (self.v * part).sum(axis=1, keepdims=True)
        self.elements = [chemical_symbols[z] for z in dict.fromkeys(self.numbers.tolist())]
        self.of = {e: np.flatnonzero(self.numbers == chemical_symbols.index(e)) for e in self.elements}
        start = Atoms(self.numbers, positions=x[0], cell=self.cell, pbc=True)
        self.flat, self.molecule = S.vacuum_axis(start), advisor.character(start)[0] == 'molecule'


def heights(cell):
    """Distance between opposite faces of the cell (A)."""
    return 1 / np.linalg.norm(np.linalg.inv(cell), axis=0)


# ---------------------------------------------------------------- the four quantities
def spread(x):
    """Mean of |r(t0 + t) - r(t0)|^2 over atoms and starting times t0, for t up to half of the run. x: [time, atom, direction]."""
    T = len(x)
    n = 2 ** math.ceil(math.log2(2 * T))
    f = np.fft.rfft(x, n, axis=0)
    both = np.fft.irfft(np.abs(f) ** 2, n, axis=0)[:T].sum(axis=2)  # sum over t0 of r(t0) . r(t0 + t)
    square = np.vstack([(x**2).sum(axis=2), np.zeros(x.shape[1])])
    out, total = np.zeros((T, x.shape[1])), 2 * square.sum(axis=0)
    for t in range(T):
        out[t] = (total - 2 * both[t]) / (T - t)
        total = total - square[t] - square[T - 1 - t]
    return out[: T // 2 + 1].mean(axis=1).clip(0)


def diffusion(run, which):
    """(D in A^2/ps, its uncertainty) of the atoms `which`, from the slope of their spread; the uncertainty from four parts of the run."""
    axes = [i for i in range(3) if i != run.flat]

    def slope(x):
        y = spread(x)
        a, b = len(y) // 4, len(y)
        return np.polyfit(np.arange(a, b) * run.dt, y[a:b], 1)[0] / (2 * len(axes))

    x = run.x[:, which][:, :, axes]
    parts = [slope(p) for p in np.array_split(x, 4)] if len(x) >= 80 else []
    return slope(x), float(np.std(parts, ddof=1) / 2) if parts else None


def swing(run, which):
    """<u^2> along one direction, around the mean place of every atom."""
    x = run.x[:, which]
    return float(((x - x.mean(axis=0)) ** 2).mean())


def distances(run, step=0.05):
    """g(r) for every pair of elements up to half the height of the cell: {r, pairs: {(a, b): g}, near: {(a, b): (first peak, neighbours)}}."""
    top = min(
        8.0, heights(run.cell).min() / 2
    )  # up to here there is one copy of every neighbour, the one that rounding finds
    edges = np.arange(0, top + step / 2, step)
    r = (edges[1:] + edges[:-1]) / 2
    shell, volume, inverse = 4 * math.pi * r**2 * step, abs(np.linalg.det(run.cell)), np.linalg.inv(run.cell)
    frames = run.x[:: max(1, len(run.x) // FRAMES)]
    pairs, near = {}, {}
    for n, a in enumerate(run.elements):
        for b in run.elements[n:]:
            count = np.zeros(len(r))
            for x in frames:
                d = x[run.of[a], None] - x[None, run.of[b]]
                d -= np.rint(d @ inverse) @ run.cell
                d2 = (d**2).sum(axis=2)
                count += np.histogram(np.sqrt(d2[d2 > 1e-6]), edges)[0]
            count /= len(frames) * len(run.of[a])
            g = count / (shell * len(run.of[b]) / volume)
            pairs[a, b] = g
            smooth = np.convolve(g, [0.25, 0.5, 0.25], 'same')
            if smooth.max() > 0:
                peak = int(np.argmax(smooth))  # the first shell is the highest one, or stands before it
                early = [
                    i
                    for i in range(1, peak)
                    if smooth[i] > 0.4 * smooth[peak] and smooth[i] >= smooth[i - 1 : i + 2].max()
                ]
                peak = early[0] if early else peak
                behind = smooth[peak : peak + int(1.6 / step)]
                near[a, b] = float(r[peak]), float(count[: peak + int(np.argmin(behind)) + 1].sum())
    return {'r': r, 'pairs': pairs, 'near': near}


def vibrations(run, width=1.0):
    """Density of states of the vibrations (states per meV and atom; three for every atom), from the velocities: {w (meV), total, parts: {element: ..}}."""
    T = len(run.v)
    window = np.hanning(T + 2)[1:-1][:, None, None]
    n = 2 ** math.ceil(math.log2(4 * T))
    power = (np.abs(np.fft.rfft(run.v * window, n, axis=0)) ** 2).sum(axis=2) * run.mass  # [frequency, atom]
    w = np.fft.rfftfreq(n, run.dt) * THZ
    k = np.arange(-math.ceil(4 * width / w[1]), math.ceil(4 * width / w[1]) + 1) * w[1]
    blur = np.exp(-(k**2) / (2 * width**2))
    blur /= blur.sum()
    parts = {e: np.convolve(power[:, i].sum(axis=1), blur, 'same') for e, i in run.of.items()}
    total = sum(parts.values())
    # nothing above the energy that holds 99.9 % of the motion
    share = np.cumsum(total) / total.sum()
    last = min(len(w), int(np.searchsorted(share, 0.999) * 1.15) + 2)
    norm = 3 / (total.sum() * w[1])
    return {
        'w': w[:last],
        'total': norm * total[:last],
        'parts': {e: norm * y[:last] for e, y in parts.items()},
    }


# ---------------------------------------------------------------- the page
def evaluate(folder, r):
    """Everything for the page and the tables, from the files of a run; None while there is too little to see."""
    m = r.get('md')
    if not m or not os.path.exists(os.path.join(folder, 'trajectory.npz')):
        return None
    run = Run(folder)
    if len(run.x) < 20:
        return None
    s = np.array(m['series'])
    use = s[:, 0] >= m['settle'] * m['step_fs'] / 1000
    T = float(s[use, 1].mean())
    g, v = distances(run), vibrations(run)
    neighbour = min((d for d, _ in g['near'].values()), default=None)
    out = {
        'T': T,
        'length': (len(run.x) - 1) * run.dt,
        'elements': {},
        'time': np.arange(len(spread(run.x[:, :1]))) * run.dt,
        'g': g,
        'v': v,
        'flat': run.flat,
    }
    for e, i in run.of.items():
        y, u2 = spread(run.x[:, i]), swing(run, i)
        D, error = diffusion(run, i)
        half, end = y[len(y) // 2], y[-1]
        # atoms that wander off: far from where they were, and farther the longer one waits
        away = bool(neighbour and end > (0.3 * neighbour) ** 2 and end > 1.35 * half and 2 * (error or 0) < D)
        out['elements'][e] = {'spread': y, 'u2': u2, 'D': D, 'error': error, 'away': away}
    swinging = [math.sqrt(3 * q['u2']) / neighbour for q in out['elements'].values()] if neighbour else [0]
    wander = [e for e, q in out['elements'].items() if q['away']]
    out['state'] = (
        'molecule'
        if run.molecule
        else 'melted'
        if len(wander) == len(run.elements) and min(swinging) > MELTED
        else 'partly'
        if wander
        else 'solid'
    )
    out['wander'], out['swing'] = wander, max(swinging)
    return out


def film(folder, whole=False, most=120):
    """What the 3D view needs to show the motion: {view: the cell at the start, off: for every picture how far each drawn atom is from there,
    movers: drawn atoms that leave their places, ps: time of each picture}. The last half picosecond, or the whole run."""
    run = Run(folder)
    x = run.all
    pick = np.arange(len(x))
    pick = (
        pick[:: max(1, math.ceil(len(x) / most))]
        if whole
        else pick[-min(len(x), most, max(20, int(0.5 / run.dt))) :]
    )
    return {
        **pictures([chemical_symbols[z] for z in run.numbers], run.cell, x[pick], run.molecule, x[0]),
        'ps': (pick * run.dt).round(4).tolist(),
    }


def pictures(symbols, cell, x, molecule=False, start=None):
    """Positions x [picture, atom, 3] for the 3D view: {view, off, movers}, see film(). start: the drawn crystal, the first picture if not given."""
    start = x[0] if start is None else start
    at = Atoms(symbols, positions=start, cell=cell, pbc=not molecule)
    if molecule:
        view = {
            'cell': np.asarray(cell).tolist(),
            'nocell': True,
            'atoms': [[s, *p] for s, p in zip(at.symbols, start.round(4).tolist())],
        }
        view['bonds'] = S._bonds(at.positions, at.numbers, long=S.long_bonds(at))
        owner = np.arange(len(at))
    else:
        owner, view = S.drawn(at)[1], S.view(at)
    off = x - start
    gone = np.linalg.norm(off, axis=2).max(axis=0) > AWAY
    return {
        'view': view,
        'off': off[:, owner].round(3).tolist(),
        'movers': [] if molecule else np.flatnonzero(gone[owner]).tolist(),
    }


def harmonic(folder, r, T):
    """<u^2> (A^2) of every element at the temperature T from the vibrations of the learned forces, or {}."""
    from . import analysis

    if not r.get('phonons_ready'):
        return {}
    try:
        P = analysis.phonons(folder)
    except ImportError:  # phonopy; the section "Vibrations" says so
        return {}
    return {e: float(np.interp(T, P['thermal']['T'], y)) for e, y in (P.get('swing') or {}).items()}


def headline(r):
    m = r['md']
    s = np.array(m['series'])
    use = s[:, 0] >= m['settle'] * m['step_fs'] / 1000
    settled = max(0.0, m['done'] - m['settle']) * m['step_fs'] / 1000
    asked = f', DFT asked {m["calls"]} times' if m['learned'] else ''
    return f'{s[use, 1].mean() if use.any() else s[-1, 1]:.0f} K for {settled:.1f} ps{asked}'


def _digits(x, n=3):
    return float(f'{x:.{n}g}')


def sections(job, r, folder, extra):
    from .analysis import item

    d = evaluate(folder, r)
    if not d:
        return []
    m = r['md']
    text = {
        'solid': ('Solid', 'Every atom swings around its place'),
        'partly': (f'{" and ".join(d["wander"])} moves', 'The other atoms stay in their places'),
        'melted': ('Liquid', 'All atoms leave their places'),
        'molecule': (),
    }[d['state']]
    items = [
        *([item('State', text[0], '', text[1], 'dynamics')] if text else []),
        item('Temperature', round(d['T']), 'K', f'Mean over {d["length"]:.1f} ps', 'dynamics'),
    ]
    quantum = harmonic(folder, r, d['T']) if d['state'] == 'solid' else {}
    for e, q in (
        d['elements'].items() if text else ()
    ):  # a free molecule turns and drifts: neither a swing nor diffusion
        if q['away']:
            cm = q['D'] * 1e-4  # A^2/ps in cm^2/s
            items.append(
                item(
                    f'Diffusion of {e}',
                    _digits(cm, 2),
                    'cm^2/s',
                    'From how fast the atoms spread',
                    'dynamics',
                    error=q['error'] and _digits(q['error'] * 1e-4, 1),
                )
            )
        else:
            items.append(
                item(
                    f'Swing of {e}',
                    round(math.sqrt(q['u2']), 3),
                    'A',
                    f'Root mean square along one direction; B factor {8 * math.pi**2 * q["u2"]:.2f} Å²',
                    'dynamics',
                )
            )
            if e in quantum:
                items.append(
                    item(
                        f'Swing of {e} with zero-point motion',
                        round(math.sqrt(quantum[e]), 3),
                        'A',
                        f'From the vibrations of the same forces, B factor {8 * math.pi**2 * quantum[e]:.2f} Å². Compare this one with diffraction',
                        'dynamics',
                    )
                )
    if m['learned']:
        items.append(
            item(
                'Steps that needed DFT',
                m['calls'],
                '',
                f'Of {m["done"]}. The others used forces learned from these',
                'dynamics',
            )
        )
    name = lambda p: f'{p[0]}–{p[1]}'  # noqa: E731
    extra['dynamics'] = {
        'series': {
            't': [x[0] for x in m['series']],
            'T': [x[1] for x in m['series']],
            'E': [x[2] for x in m['series']],
            'total': [x[3] for x in m['series']],
        },
        'settle': m['settle'] * m['step_fs'] / 1000,
        'target': m['temperature'],
        'r': d['g']['r'].tolist(),
        'g': {name(p): np.round(y, 3).tolist() for p, y in d['g']['pairs'].items()},
        'time': np.round(d['time'], 4).tolist(),
        'spread': {e: [_digits(v, 4) for v in q['spread']] for e, q in d['elements'].items()},
        'w': np.round(d['v']['w'], 3).tolist(),
        'dos': [_digits(v, 4) for v in d['v']['total']],
        'parts': {e: [_digits(v, 4) for v in y] for e, y in d['v']['parts'].items()}
        if len(d['elements']) > 1
        else {},
        'length': d['length'],
        'near': [[name(p), round(x, 2), round(n, 1)] for p, (x, n) in d['g']['near'].items()],
        'state': d['state'],
        'swing': d['swing'],
    }
    return [{'id': 'dynamics', 'title': 'How the atoms move', 'items': items}]


def trust(job, r, extra, add):
    m, d = r.get('md'), extra.get('dynamics')
    if not (m and d and r.get('finished')):
        return
    if m['learned'] and m.get('confirmed'):
        c = np.array(m['confirmed'])
        error, size = np.sqrt((c[:, 2] ** 2).mean()), np.sqrt((c[:, 3] ** 2).mean())
        q = error / size
        add(
            'ok' if q < 1.5 * m['target'] else 'warn' if q < 0.3 else 'bad',
            'DFT agrees with the learned forces',
            f'On {len(c)} arrangements that they were never compared with, the learned forces are off by {error:.3f} eV/Å, {100 * q:.1f} % of their size, '
            f'and the energies by {1000 * np.sqrt((c[:, 1] ** 2).mean()):.1f} meV per atom.'
            + (
                ''
                if q < 1.5 * m['target']
                else ' Ask for a smaller error in the options, or let DFT do every step.'
            ),
        )
    T = np.array(d['series']['T'])[np.array(d['series']['t']) >= d['settle']]
    off = T.mean() / m['temperature'] - 1
    expected = math.sqrt(2 / (3 * m['atoms'] - 3))
    if m['thermostat']:
        add(
            'ok' if abs(off) < 0.05 else 'warn',
            'Temperature',
            f'{T.mean():.0f} K on average, asked for {m["temperature"]:g}. It swings by {T.std():.0f} K; for {m["atoms"]} atoms {expected * m["temperature"]:.0f} K is natural.'
            + ('' if abs(off) < 0.05 else ' Let it settle for longer.'),
        )
    else:
        E, t = np.array(d['series']['total']), np.array(d['series']['t'])
        drift = 1000 * np.polyfit(t, E, 1)[0] / m['atoms'] if len(t) > 5 else 0.0
        add(
            'ok' if abs(drift) < 2 else 'warn',
            'Energy is conserved',
            f'The total energy drifts by {drift:+.2f} meV per atom and picosecond.'
            + ('' if abs(drift) < 2 else ' Use a shorter time step.'),
        )
    add(
        'info',
        'Atoms as classical particles',
        'Newton’s equations leave out zero-point motion. Below about half the Debye temperature real atoms swing more than here, light ones most of all.',
    )
    if d['state'] == 'molecule':
        return
    cell = np.array(job['structure']['cell']) * np.array(m['repeat'])[:, None]
    flat = S.vacuum_axis(S.from_dict(job['structure']))
    edge = min(h for i, h in enumerate(heights(cell)) if i != flat)
    add(
        'ok' if edge > 8 else 'warn',
        'Size of the cell',
        f'{m["atoms"]} atoms, {edge:.1f} Å across.'
        + (
            ' Waves longer than the cell are missing: atoms swing a few percent more in a larger one.'
            if edge > 8
            else ' Every atom feels its own copies. Repeat the cell more often.'
        ),
    )
    if d['state'] != 'solid':
        add(
            'ok' if d['length'] > 10 else 'warn',
            'Length of the run',
            f'{d["length"]:.1f} ps. Diffusion needs 10 ps and more to be good to 20 %.',
        )


def tables(r, row, T, extra):
    d = extra.get('dynamics')
    if not d:
        return
    s = d['series']
    T['temperature_energy'] = '\n'.join(
        ['time_ps,temperature_K,potential_energy_eV,total_energy_eV']
        + [row(*x) for x in zip(s['t'], s['T'], s['E'], s['total'])]
    )
    T['pair_distances'] = '\n'.join(
        [row('distance_A', *[f'g_{k.replace("–", "-")}' for k in d['g']])]
        + [row(*x) for x in zip(d['r'], *d['g'].values())]
    )
    T['spreading'] = '\n'.join(
        [row('time_ps', *[f'{e}_A2' for e in d['spread']])]
        + [row(*x) for x in zip(d['time'], *d['spread'].values())]
    )
    T['vibrations_in_motion'] = '\n'.join(
        [row('energy_meV', 'states_per_meV_atom', *d['parts'])]
        + [row(*x) for x in zip(d['w'], d['dos'], *d['parts'].values())]
    )
