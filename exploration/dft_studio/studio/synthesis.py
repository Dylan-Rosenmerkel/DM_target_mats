"""Can it be made? What first principles say about the way to a crystal, for one that nobody has made as well.

The energies come from a finished run of the goal "Stability": the material, its elements and every other compound of the same elements that Studio
knows, all computed alike. Heat and gases are added here. The free energy of formation of a solid, per atom, is

    G(T) = H + g(T) - sum_i c_i G_i(T),

with H the computed energy of formation, G_i(T) the measured free energy of element i in the state it has at that temperature (thermo.json) and
g(T) what the vibrations of the solid add. g follows from a run of the vibrations if there is one, and otherwise from the descriptor of Bartel et al.,
Nat. Commun. 9, 4168 (2018), which needs only the volume and the masses and is good to about 0.05 eV per atom. Gases that are compounds, such as
water, enter with their measured free energy. A pressure p of a gas X2 instead of 1 bar moves the free energy of X by kT ln(p) / 2.

A crystal can form if a mixture of starting materials lies higher. It stays if no mixture of other phases lies lower. All mixtures of a given
composition with as many phases as elements are listed once (mixes); at every temperature and pressure the lowest of them then is a matrix product
away. How fast atoms find their places is another matter: energies can rule a way out, they cannot promise that it works."""

import itertools
import math
import os

import numpy as np
from scipy.integrate import trapezoid

from . import analysis, config, facets, library, runner, stability
from . import structures as S
from .files import data, read_json
from .kinds import character
from .stability import composition, formula

KB = 8.617333262e-5  # eV / K
GUESS = (
    5e-5  # eV / K per atom: the error of the entropy from the descriptor, checked on 15 measured compounds
)
COLD, HOT = 300, 2000  # K: where the tables begin and end
GASES = ('O', 'N', 'H', 'F', 'Cl')  # elements that are gases of two atoms at every temperature of the tables
CLOSE = stability.CLOSE  # eV per atom: between compounds the errors of a functional largely cancel
ELEMENTS = 0.15  # eV per atom: against pure elements they do not
WEAK = (
    'PBE',
    'PBE+D3',
    'PBE+D3zero',
    'PBE+D2',
    'PBE+TS',
    'PBE+MBD',
    'RPBE',
    'revPBE',
)  # find compounds not stable enough, see stability.trust
# Most crystals that were made although something else lies lower are no higher above it than this
# (W. Sun et al., Sci. Adv. 2, e1600225 (2016)).
MADE = 0.07  # eV per atom
FAR = 0.2  # eV per atom
TINY = 1e-9
TRIES = 1e39  # attempts to start a crystal, per m^3 and second, the usual size in the classical theory


# ---------------------------------------------------------------- free energies
def table(kind, name, T):
    """A row of thermo.json at the temperatures T (K)."""
    x = data('thermo')
    return np.interp(T, x['T'], x[kind][name])


def reduced_mass(n):
    """Of a compound {element: atoms}: the mean over all pairs of elements, in atomic mass units (Bartel et al., equation 6)."""
    from ase.data import atomic_masses, atomic_numbers

    m = {e: atomic_masses[atomic_numbers[e]] for e in n}
    pairs = sum((n[a] + n[b]) * m[a] * m[b] / (m[a] + m[b]) for a, b in itertools.combinations(n, 2))
    return pairs / ((len(n) - 1) * sum(n.values()))


def descriptor(n, volume, T):
    """What heat adds to a solid compound, eV per atom, counted from its enthalpy at room temperature. volume: A^3 per atom."""
    T = np.asarray(T, float)
    return (-2.48e-4 * math.log(volume) - 8.94e-5 * reduced_mass(n) / volume) * T + 0.181 * np.log(T) - 0.882


def from_vibrations(e, dos, natoms, T):
    """The same from a density of vibrations (states per meV at the energies e in meV)."""
    e, dos = np.asarray(e, float), np.asarray(dos, float)
    keep = e > 0.05
    e, dos = e[keep] / 1000, dos[keep] * 1000
    dos = dos * 3 * natoms / trapezoid(dos, e)
    weight = np.gradient(e) * dos / natoms

    def free(t):
        return float(np.sum(weight * (e / 2 + KB * t * np.log(-np.expm1(-e / (KB * t))))))

    room = 298.15
    energy = float(np.sum(weight * e * (0.5 + 1 / np.expm1(e / (KB * room)))))
    return np.array([free(t) - energy for t in np.atleast_1d(T)])


class Phases:
    """The phases of a stability run with heat and gases. n: list of {element: atoms}; G(T, p) -> free energy of formation, eV per atom."""

    def __init__(self, x, raw, functional, vibrations=None):
        """x: stability.summary(). raw: results.json['stability']. vibrations: {index of the phase: (energies in meV, density, atoms)}."""
        self.L = x['phases']
        self.n = [y['n'] for y in self.L]
        self.elements = x['elements']
        self.target = self.n[0]
        self.share = np.array([[n.get(e, 0) / sum(n.values()) for e in self.elements] for n in self.n])
        self.H = np.array([y['formation'] for y in self.L])
        self.vibrations = vibrations or {}
        self.corrected = (
            functional in stability.CORRECTED
            and 'O' in self.elements
            and any(y['gas'] and set(y['n']) == {'O'} for y in self.L)
        )
        if self.corrected:
            # the molecule stays the zero from which oxygen is counted, everything that holds oxygen moves
            bound = np.array([len(n) > 1 for n in self.n])
            self.H = self.H - bound * self.share[:, self.elements.index('O')] * stability.O2_CORRECTION / 2
        known = [y for y in raw['phases'] if y.get('energy') is not None]
        self.volume = [y['volume'] / len(y['symbols']) for y in known]
        # the lowest computed form of an element is its zero; other forms of it keep their distance at every temperature
        self.open = [e for e in self.elements if e in GASES]

    def G(self, T, p=None):
        """[phase, temperature]. p: {element: pressure in bar of the gas made of it}, 1 bar otherwise; numbers or one for each temperature."""
        T = np.atleast_1d(np.asarray(T, float))
        out = np.zeros((len(self.L), len(T)))
        mu = np.array([table('elements', e, T) for e in self.elements])
        for i, (y, n) in enumerate(zip(self.L, self.n, strict=True)):
            gas = data('thermo')['gases']
            if len(n) == 1:
                out[i] = self.H[i]
            elif y['gas'] and formula(n) in gas:
                out[i] = table('gases', formula(n), T) / sum(n.values())
            else:
                g = (
                    from_vibrations(*self.vibrations[i], T)
                    if i in self.vibrations
                    else descriptor(n, self.volume[i], T)
                )
                out[i] = self.H[i] + g - self.share[i] @ mu
        for e, bar in (p or {}).items():
            # the elements are counted from their state under this pressure
            if e in self.elements:
                out -= (
                    np.outer(self.share[:, self.elements.index(e)], np.ones(len(T)))
                    * KB
                    * T
                    * np.log(bar)
                    / 2
                )
                pure = [i for i, n in enumerate(self.n) if set(n) == {e}]
                out[pure] = self.H[pure][:, None]
        return out


# ---------------------------------------------------------------- mixtures
def mixes(share, point, use=None):
    """Every mixture of at most as many phases as there are elements that has a given composition.

    share: [phase, element], each row adds up to one; point: [element]; use: indices of the phases that may take part.
    -> weights [mixture, phase]: the shares of the atoms."""
    share, point = np.asarray(share, float), np.asarray(point, float)
    use = range(len(share)) if use is None else use
    live = point > TINY
    use = [i for i in use if share[i][~live].sum() < TINY]
    out = []
    for k in range(1, int(live.sum()) + 1):
        for some in itertools.combinations(use, k):
            A = share[list(some)].T
            if np.linalg.matrix_rank(A, tol=1e-7) < k:
                continue
            w, *_ = np.linalg.lstsq(A, point, rcond=None)
            if np.abs(A @ w - point).max() < 1e-7 and w.min() > 1e-7:
                row = np.zeros(len(share))
                row[list(some)] = w
                out.append(row)
    return np.array(out).reshape(-1, len(share))


def lowest(W, G):
    """The lowest mixture at every temperature: (energy per atom, its row in W). G: [phase, temperature]."""
    E = W @ G
    best = E.argmin(axis=0)
    return E[best, np.arange(E.shape[1])], best


def rest_of(P):
    """Indices of the phases that are not another form of the material, and those that are."""
    forms = [i for i, n in enumerate(P.n) if n == P.target and i]
    return [i for i in range(1, len(P.n)) if i not in forms], forms


# ---------------------------------------------------------------- what the page shows
def against_heat(P, p=None, T=None):
    """How far the material is from falling apart at every temperature, meV per atom: below zero it holds together."""
    T = np.arange(COLD, HOT + 1, 25.0) if T is None else np.asarray(T, float)
    G = P.G(T, p)
    other, forms = rest_of(P)
    out = {'T': T.tolist(), 'formation': (1000 * G[0]).round(3).tolist()}
    W = mixes(P.share, P.share[0], other)
    E, which = lowest(W, G)
    out['above'] = (1000 * (G[0] - E)).round(3).tolist()
    # the temperatures where another mixture takes over as the cheapest way to fall apart
    ways, start = [], 0
    for i in range(1, len(T) + 1):
        if i == len(T) or which[i] != which[start]:
            ways.append({'from': float(T[start]), 'to': float(T[i - 1]), 'into': written(P, W[which[start]])})
            start = i
    out['ways'] = ways
    if forms:
        best = G[forms].min(axis=0)
        out['forms'] = (1000 * (G[0] - best)).round(3).tolist()
    return out


def balanced(P, w):
    """The mixture w (shares of the atoms) as whole numbers of formula units: ([(units, phase)], units of the material)."""
    from fractions import Fraction

    N = sum(P.target.values())
    parts = [
        (Fraction(float(w[i]) * N / sum(P.n[i].values())).limit_denominator(60), i)
        for i in np.flatnonzero(w > 1e-7)
    ]
    scale = math.lcm(*(k.denominator for k, _ in parts))
    return [(k * scale, i) for k, i in parts], scale


def name(P, i, k=1):
    """k units of a phase as chemists write them; gases of two atoms in molecules."""
    from fractions import Fraction

    n = P.n[i]
    text = formula(n)
    if len(n) == 1 and next(iter(n)) in (*GASES, 'Br') and P.L[i]['gas']:
        k, text = Fraction(k, 2), f'{next(iter(n))}2'
    elif i and len(n) > 1 and sum(m == n for m in P.n) > 1:
        text = P.L[i]['name']
    return (f'{k} ' if k != 1 else '') + text


def written(P, w, back=False):
    """'2 Mg + O2' for a mixture; with back the reaction that makes the material from it."""
    parts, scale = balanced(P, w)
    left = ' + '.join(name(P, i, k) for k, i in parts)
    return f'{left} \u2192 {f"{scale} " if scale != 1 else ""}{formula(P.target)}' if back else left


def ways(P, T, p=None, most=12):
    """Reactions that make the material from phases of the run at one temperature, strongest drive first, and what each pair of their
    starting materials would rather do.

    -> [{text, start: [phases], drive (meV per atom, above zero: runs by itself), rival, spare}]. rival: the compound that two neighbouring
    grains of the starting materials form with the strongest drive, if that is not the material; spare: by how much, meV per atom."""
    G = P.G([T], p)[:, 0]
    other, _ = rest_of(P)
    out = []
    for w in mixes(P.share, P.share[0], other):
        drive = float(w @ G - G[0])
        start = [int(i) for i in np.flatnonzero(w > 1e-7)]
        if len(start) < 2:
            continue
        first = min(
            (contact(P, G, a, b) for a, b in itertools.combinations(start, 2)),
            key=lambda x: x['drive'],
            default=None,
        )
        mine = drive if len(start) == 2 else 0.0
        out.append(
            {
                'text': written(P, w, back=True),
                'start': start,
                'drive': 1000 * drive,
                'first': None if first is None or first['phase'] is None else first,
                'direct': len(start) == 2 and (first is None or first['phase'] in (None, 0)),
                'spare': None
                if first is None or first['phase'] in (None, 0)
                else 1000 * (-first['drive'] - mine),
            }
        )
    out.sort(key=lambda x: (not x['direct'], -x['drive']) if x['drive'] > 0 else (2, -x['drive']))
    return out[:most]


def contact(P, G, a, b):
    """What forms where a grain of phase a touches one of phase b: the compound between them with the lowest reaction energy.

    -> {phase: index or None, drive: eV per atom, below zero when it forms, part: share of the atoms that come from a}."""
    best = {'phase': None, 'drive': 0.0, 'part': None}
    d = P.share[a] - P.share[b]
    for i in range(len(P.n)):
        if i in (a, b):
            continue
        x = float((P.share[i] - P.share[b]) @ d / (d @ d)) if d @ d > TINY else -1
        if not 1e-6 < x < 1 - 1e-6 or np.abs(P.share[b] + x * d - P.share[i]).max() > 1e-6:
            continue
        gain = float(G[i] - x * G[a] - (1 - x) * G[b])
        if gain < best['drive'] - 1e-9:
            best = {'phase': i, 'drive': gain, 'part': x}
    return best


def steps(P, T, start, p=None, least=1e-3):
    """What a powder of the starting materials turns into, if at every moment the two grains that gain most by it react.

    start: indices of phases; their amounts are those that give the material. -> {steps: [{a, b, into, drive (meV per atom), left: {name: share}}],
    ends: 'material', 'mixture' or 'stuck', left}. After Bianchini et al., Nat. Mater. 19, 1088 (2020): solids react in pairs, where they touch."""
    G = P.G([T], p)[:, 0]
    W = mixes(P.share, P.share[0], start)
    W = W[[set(np.flatnonzero(w > 1e-7)) == set(start) for w in W]]
    if not len(W):
        raise ValueError('These starting materials do not add up to the material.')
    have = {i: float(W[0][i]) for i in start}
    out = []
    for _ in range(12):
        pairs = [(contact(P, G, a, b), a, b) for a, b in itertools.combinations(sorted(have), 2)]
        pairs = [x for x in pairs if x[0]['phase'] is not None and x[0]['drive'] < -least]
        if not pairs:
            break
        x, a, b = min(pairs, key=lambda y: y[0]['drive'])
        # atoms that react until one of the two is used up
        amount = min(have[a] / x['part'], have[b] / (1 - x['part']))
        have[a] -= amount * x['part']
        have[b] -= amount * (1 - x['part'])
        have[x['phase']] = have.get(x['phase'], 0) + amount
        have = {i: v for i, v in have.items() if v > 1e-6}
        out.append(
            {
                'a': name(P, a),
                'b': name(P, b),
                'into': name(P, x['phase']),
                'mine': x['phase'] == 0,
                'drive': -1000 * x['drive'],
                'left': {name(P, i): round(v, 4) for i, v in sorted(have.items())},
            }
        )
    ends = 'material' if set(have) == {0} else 'stuck' if 0 not in have else 'mixture'
    return {'steps': out, 'ends': ends, 'start': {name(P, i): round(float(W[0][i]), 4) for i in start}}


def gas_map(P, e, low=-25.0, high=3.0):
    """Which solids are there when the atoms of the material sit in a gas of element e: at every temperature and pressure the lowest mixture.

    -> {T, p: log10 of the pressure in bar, which: [pressure][temperature] -> index into names, names, mine: index of the material alone}."""
    T = np.arange(COLD, HOT + 1, 10.0)
    p = np.linspace(low, high, 141)
    k = P.elements.index(e)
    solid = [i for i in range(len(P.n)) if P.share[i, k] < 1 - TINY and not P.L[i]['gas']]
    kept = [j for j in range(len(P.elements)) if j != k]
    if not kept or P.share[0, kept].sum() < TINY:
        return None
    # counted per atom of the other elements, which cannot leave
    solid = [i for i in solid if P.share[i, kept].sum() > TINY]
    content = P.share[solid][:, kept].sum(axis=1)
    share = P.share[solid][:, kept] / content[:, None]
    point = P.share[0, kept] / P.share[0, kept].sum()
    W = mixes(share, point)
    G = P.G(T)[solid] / content[:, None]
    taken = (P.share[solid, k] / content)[:, None]
    which = np.array([lowest(W, G - taken * KB * T * math.log(10) * q / 2)[1] for q in p])
    order = [int(i) for i in dict.fromkeys(which.ravel().tolist())]
    labels, index = [], {}
    for i in order:
        some = [solid[j] for j in np.flatnonzero(W[i] > 1e-7)]
        # two forms of one compound are one field of the map
        text = ' + '.join(dict.fromkeys(formula(P.n[j]) for j in some))
        index[i] = labels.index(text) if text in labels else len(labels)
        if text not in labels:
            labels.append(text)
    me = formula(P.target)
    return {
        'element': e,
        'T': T.tolist(),
        'p': p.tolist(),
        'which': [[index[int(i)] for i in row] for row in which],
        'names': labels,
        'mine': labels.index(me) if me in labels else None,
    }


def window(P, T, p=None):
    """The chemical potentials between which the material is stable at one temperature, eV, counted from the elements.

    Two elements: {low, high} of the second one with the phases that end it. Three: the corners of a polygon in the plane of the first two."""
    G = P.G([T], p)[:, 0]
    N = {e: P.target[e] for e in P.elements}
    whole = float(G[0] * sum(N.values()))  # eV per formula unit
    d = len(P.elements)
    if d not in (2, 3):
        return None
    free = P.elements[:-1] if d == 3 else P.elements[1:]
    last = P.elements[-1] if d == 3 else P.elements[0]
    # last = (whole - sum_i N_i mu_i) / N_last; every other phase gives sum_e n_e mu_e <= G
    A, B, who = [], [], []
    for i, n in enumerate(P.n):
        if n == P.target:
            continue
        x = [n.get(e, 0) - n.get(last, 0) * N[e] / N[last] for e in free]
        A.append(x)
        B.append(float(G[i] * sum(n.values())) - n.get(last, 0) * whole / N[last])
        who.append(i)
    A, B = np.array(A), np.array(B)
    if d == 2:
        up = [(b / a[0], i) for a, b, i in zip(A, B, who, strict=True) if a[0] > TINY]
        down = [(b / a[0], i) for a, b, i in zip(A, B, who, strict=True) if a[0] < -TINY]
        (high, i), (low, j) = min(up), max(down)
        return {
            'elements': free,
            'low': float(low),
            'high': float(high),
            'open': bool(high > low),
            'ends': [name(P, j), name(P, i)],
        }
    corners = []
    for i, j in itertools.combinations(range(len(A)), 2):
        M = A[[i, j]]
        if abs(np.linalg.det(M)) < 1e-9:
            continue
        x = np.linalg.solve(M, B[[i, j]])
        if (A @ x <= B + 1e-9).all():
            corners.append((x, i, j))
    if not corners:
        return {'elements': free, 'last': last, 'open': False, 'corners': [], 'sides': []}
    points = np.array([c[0] for c in corners])
    mid = points.mean(axis=0)
    order = np.argsort(np.arctan2(*(points - mid).T[::-1]))
    sides = []
    for a, b in zip(order, np.roll(order, -1), strict=True):
        shared = {corners[a][1], corners[a][2]} & {corners[b][1], corners[b][2]}
        sides.append(name(P, who[shared.pop()]) if shared else '')
    return {
        'elements': free,
        'last': last,
        'open': len(corners) > 2,
        'corners': points[order].round(5).tolist(),
        'sides': sides,
        'deepest': [float(whole / N[e]) for e in free],
    }


# ---------------------------------------------------------------- the first small crystals
def ball(gamma):
    """The body whose surface lies at a distance equal to its energy (eV/A^2) everywhere: its volume."""
    return 4 * math.pi / 3 * gamma**3


def grown(b):
    """The same for a shape of facets.py, which is stored in units of its own size."""
    size = b['mean'] * b['area'] / (3 * b['volume'])
    return b['volume'] * size**3


def nucleation(drive, T, volume):
    """The hill that the first small crystals must climb. drive: what forming them releases, eV per A^3. volume: ball() or grown().

    A crystal s times as large as that body costs 3 s^2 volume of surface (Wulff) and gains s^3 volume drive: the top is at s = 2 / drive.
    -> {barrier: eV, kT: the same in units of kT, across: size at the top in A, as the diameter of a ball}, or None without a drive."""
    if drive <= 0:
        return None
    barrier = 4 * volume / drive**2
    return {
        'barrier': barrier,
        'kT': barrier / (KB * T),
        'across': 4 / drive * (3 * volume / (4 * math.pi)) ** (1 / 3),
    }


# ---------------------------------------------------------------- something to grow it on
# Crystals that are sold as polished plates: name and faces.
PLATES = {
    'cur-Si-diamond': ('Silicon', ('100', '111')),
    'cur-Ge-diamond': ('Germanium', ('100', '111')),
    'cur-GaAs-zincblende': ('GaAs', ('100', '111')),
    'cur-InP-zincblende': ('InP', ('100', '111')),
    'cur-GaN-wurtzite': ('GaN', ('001',)),
    'cur-ZnO-wurtzite': ('ZnO', ('001',)),
    'cur-Al2O3-corundum': ('Sapphire', ('001',)),
    'cur-MgO-rocksalt': ('MgO', ('100', '111')),
    'cur-SrTiO3-perovskite': ('SrTiO3', ('100', '110', '111')),
    'cur-CaF2-fluorite': ('CaF2', ('100', '111')),
    'cur-BaF2-fluorite': ('BaF2', ('111',)),
    'cur-TiO2-rutile': ('Rutile', ('110',)),
    'cur-C-graphite': ('Graphite', ('001',)),
}


def plates(at, most=12, area=110.0, strain=0.04):
    """Crystals that this one could grow on: the smallest cells that a face of both shares, best fit first. area: the largest cell, A^2.

    -> [{on, id, face, mine, area, strain (per cent, the largest in the plane)}]"""
    at = S.primitive(at)
    if S.empty_axes(at):
        faces = [(0, 0, 1)]
    else:
        faces = [tuple(x['hkl']) for x in facets.planes(at, 2)]
    mine = []
    for hkl in faces:
        try:
            mine.append((hkl, S.oriented(at, hkl, tilted=True)))
        except S.StructureError:
            continue
    out = []
    for i, (plate, cuts) in PLATES.items():
        r = library.get(i)
        b = r and S.primitive(S.from_dict(r))
        if not r or composition(b.get_chemical_symbols()) == composition(at.get_chemical_symbols()):
            continue
        for face in cuts:
            u = S.oriented(b, tuple(map(int, face)), tilted=True)
            for hkl, film in mine:
                L = S.match(u, film, area, strain)
                if L:  # a small cell and a small strain are both worth something: 1 per cent counts as much as 40 A^2
                    x = min(L, key=lambda x: 100 * x['strain'] + x['area'] / 40)
                    out.append(
                        {
                            'on': plate,
                            'id': i,
                            'face': facets.label(tuple(map(int, face))),
                            'mine': facets.label(hkl),
                            'area': float(x['area']),
                            'strain': 100 * float(x['strain']),
                        }
                    )
    out.sort(key=lambda x: x['strain'] + x['area'] / 40)
    return out[:most]


# ---------------------------------------------------------------- everything known about one material
GOALS = ('stability', 'phonons', 'heat', 'conduct', 'dfpt', 'facets', 'elastic')


def finished(goals):
    """The finished runs with one of these goals, newest first: [(id, job)]."""
    out = []
    for base in (config.JOBS, config.EXAMPLES):
        for i in os.listdir(base) if os.path.isdir(base) else ():
            d = os.path.join(base, i)
            j = read_json(os.path.join(d, 'job.json')) or {}
            if (
                j.get('goal') in goals
                and (read_json(os.path.join(d, 'state.json')) or {}).get('status') == 'done'
            ):
                out.append((i, j))
    return sorted(out, key=lambda x: -(x[1].get('created') or 0))


def runs():
    """The finished runs that this page can start from."""
    return [
        {'id': i, 'created': j.get('created') or 0, **{k: j.get(k) for k in ('name', 'formula')}}
        for i, j in finished(('stability',))
    ]


def relatives(crystals):
    """Finished runs on the given crystals, [{goal: id}] in the same order. The newest run of every goal counts."""
    known = [(at, composition(at.get_chemical_symbols())) for at in crystals]
    out = [{} for _ in crystals]
    for i, j in finished(GOALS):
        if not (j.get('structure') or {}).get('atoms'):
            continue
        n = composition([a[0] for a in j['structure']['atoms']])
        for found, (at, mine) in zip(out, known, strict=True):
            if n == mine and j['goal'] not in found and S.same(at, S.from_dict(j['structure']), 0.08, 0.12):
                found[j['goal']] = i
    return out


def vibrations(i):
    """(energies in meV, density, atoms, holds its shape) from a run of the vibrations, or None."""
    d = runner.folder(i)
    if os.path.exists(os.path.join(d, 'phonopy.yaml')):
        x = analysis.phonons(d)
        return x['dos']['e_meV'], x['dos']['dos'], x['natoms'], x['stable']
    return None


class Case:
    """One material: its stability run and every other finished run on the same crystals."""

    def __init__(self, job, r):
        raw = r.get('stability')
        self.x = raw and stability.summary(raw, job['params']['functional'])
        if not self.x:
            raise ValueError(
                'This run has no energies to compare. Choose a finished run of the goal "Stability".'
            )
        if len(self.x['phases'][0]['n']) < 2:
            raise ValueError('An element is not made from others. This page is for compounds.')
        self.job, self.at = job, S.from_dict(job['structure'])
        crystals, place = [self.at], [0]
        for i, y in enumerate(self.x['phases'][1:], 1):
            s = library.get(y['id']) if y.get('id') and not y['gas'] else None
            if s:
                crystals.append(S.primitive(S.from_dict(s)))
                place.append(i)
        self.runs, *others = relatives(crystals)
        self.holds, self.shaken, seen = None, None, {}
        for i, found in zip(place, [self.runs, *others], strict=True):
            for g in ('heat', 'phonons', 'conduct', 'dfpt'):
                v = vibrations(found[g]) if g in found else None
                if v:
                    if i == 0:
                        self.holds, self.shaken = v[3], found[g]
                    if v[3]:
                        seen[i] = v[:3]
                    break
        self.P = Phases(self.x, raw, job['params']['functional'], seen)

    def error(self, T, w):
        """How much higher and how much lower than computed the material may lie, compared with the mixture w: two numbers in eV per atom.
        They come from the functional, and from heat where that was only estimated."""
        some = [0, *np.flatnonzero(w > 1e-7)]
        n = [self.P.n[i] for i in some]
        heat = T * (
            GUESS
            if any(i not in self.P.vibrations and len(n) > 1 for i, n in zip(some, n, strict=True))
            else GUESS / 5
        )
        if all(x == n[0] for x in n):  # two forms of one compound: most of the error is the same in both
            return CLOSE + heat / 2, CLOSE + heat / 2
        if all(len(x) > 1 for x in n):
            return CLOSE + heat, CLOSE + heat
        if self.job['params']['functional'] in WEAK:
            return CLOSE + heat, ELEMENTS + heat
        return 2 / 3 * ELEMENTS + heat, 2 / 3 * ELEMENTS + heat


def span(heat):
    """Where the material holds together: {sure: [from, to] or None, maybe: [from, to] or None} in K."""
    T, a, high, low = (np.asarray(heat[k]) for k in ('T', 'total', 'higher', 'lower'))

    def ends(good):
        i = np.flatnonzero(good)
        return [float(T[i[0]]), float(T[i[-1]])] if len(i) else None

    return {'sure': ends(a + high < 0), 'maybe': ends(a - low < 0)}


def about(T):
    return f'{round(T, -1):.0f} K'


def hull(c, heat):
    """Is something else lower, without heat?"""
    above, way = heat['cold'], heat['cold_way']
    high, low = heat['cold_error']
    if heat['cold_form']:
        apart = f'The other form {way} lies'
    else:
        apart = f'{way} together lie' if ' + ' in way else f'{way} lies'
    size = f'{abs(above):.2f} eV per atom' if abs(above) >= 1 else f'{abs(1000 * above):.0f} meV per atom'
    if above + high < 0:
        return 'good', f'No. {apart} {size} higher.'
    if above < low:
        return 'unsure', f'Too close to tell. {apart} {size} {"lower" if above > 0 else "higher"}.'
    if above < MADE:
        return (
            'unsure',
            f'A little. {apart} {size} lower. Many crystals that exist lie this high: they were made on a way that avoids the lower mixture.',
        )
    return 'bad', f'Yes. {apart} {size} lower. Few crystals that have been made lie so high.'


def warmth(where):
    """What heat does to that."""
    sure, maybe = where['sure'], where['maybe']
    if not maybe:
        return 'bad', f'No. From {COLD} K on something else is lower.'
    if not sure:
        return 'unsure', 'The energies are too close to say at which temperatures.'
    if sure[0] > COLD:
        return 'unsure', f'Heat helps: only from about {about(sure[0])} on it is surely the lowest.'
    if sure[1] >= HOT:
        return 'good', f'Yes, up to {HOT} K, where the tables end, unless it melts before.'
    end = (
        f'. Above {about(maybe[1])} it falls apart.'
        if maybe[1] < HOT
        else ', and perhaps further: the energies are too close to say.'
    )
    return 'good' if sure[1] > 600 else 'unsure', f'Surely up to about {about(sure[1])}{end}'


def evidence(c, heat, where):
    """What speaks for and against the material: [{key, title, state, text, run or goal}]. state: good, bad, unsure or open."""
    out = []

    def add(key, title, state, text, **kw):
        out.append({'key': key, 'title': title, 'state': state, 'text': text, **kw})

    add('hull', 'Is something else lower?', *hull(c, heat), run=c.job['id'])
    add('heat', 'Does it survive heat?', *warmth(where))
    if c.holds is None:
        add('shape', 'Does it hold its shape?', 'open', 'Only its vibrations can tell.', goal='phonons')
    elif c.holds:
        add(
            'shape',
            'Does it hold its shape?',
            'good',
            'Yes. After every small push its atoms swing back.',
            run=c.shaken,
        )
    else:
        text = 'No. One of its vibrations runs away: the atoms settle in another arrangement.'
        add('shape', 'Does it hold its shape?', 'bad', text, run=c.shaken)
    if 'elastic' in c.runs:
        i = c.runs['elastic']
        raw = results(i).get('elastic_raw')
        x = raw and analysis.elastic(raw, c.at)
        if x:
            text = (
                'Yes, whichever way it is bent.'
                if x['stable']
                else 'No. One way of bending it lowers its energy.'
            )
            add('elastic', 'Does it resist bending?', 'good' if x['stable'] else 'bad', text, run=i)
    return out


def results(i):
    return read_json(os.path.join(runner.folder(i), 'results.json')) or {}


def unseen(P):
    """Pairs of elements of which no compound was compared."""
    seen = {frozenset(n) for n in P.n}
    return [x for x in itertools.combinations(P.elements, 2) if frozenset(x) not in seen]


def verdict(c, L, cold):
    """{word, text, note, state}: the answer in a few words, and what it rests on."""
    state = {x['key']: x['state'] for x in L}
    open_ = state['shape'] == 'open'
    note = None
    if all(len(n) == 1 or n == c.P.target for n in c.P.n):
        note = 'Only the elements were compared, no other compound of them. The answer can still turn.'
    elif gaps := unseen(c.P):
        note = f'No compound of only {" or of ".join(" and ".join(x) for x in gaps)} was compared. If there is one, the answer can still turn.'
    if 'bad' in (state['shape'], state.get('elastic')):
        word, text = (
            'Not like this',
            'This arrangement of the atoms does not last. The vibration that runs away leads to the one that does.',
        )
    elif state['hull'] == 'bad':
        word, text = 'Unlikely', 'The atoms gain much by forming something else.'
        if cold < FAR:
            text = 'The atoms gain by forming something else. It would have to be kept from that: as a thin film, under pressure, or made so cold that the atoms cannot move far.'
    elif state['hull'] == 'good' and state['heat'] != 'bad':
        word, text = (
            'Worth trying',
            'Nothing that was compared lies lower' + ('.' if open_ else ', and it holds its shape.'),
        )
    else:
        word, text = 'Perhaps', 'Something else lies about as low. The way it is made decides.'
        if cold < 0:
            text = (
                'It lies lowest, but by less than the energies can tell.'
                if state['hull'] == 'unsure'
                else 'It lies lowest only while it is cold, or under the gas chosen below.'
            )
    if open_ and word != 'Unlikely':
        text += ' Whether it holds its shape is not known yet.'
    return {
        'word': word,
        'text': text,
        'note': note,
        'state': {'Worth trying': 'good', 'Perhaps': 'unsure'}.get(word, 'bad'),
    }


def conditions(c, q):
    """(temperature, {element: pressure in bar}) from a request, kept within what the tables cover."""
    T = float(np.clip(float(q.get('T') or 1000), COLD, HOT))
    return T, {
        e: float(np.clip(float(v), 1e-30, 1e6)) for e, v in (q.get('p') or {}).items() if e in c.P.open
    }


def balance(c, p):
    """against_heat() with the resting crystal, the other forms and the error of every number."""
    P = c.P
    other, forms = rest_of(P)
    W = mixes(P.share, P.share[0], other)
    E, best = lowest(W, P.H[:, None])
    cold, w = float(P.H[0] - E[0]), W[int(best[0])]
    way, form = written(P, w), False
    if forms and P.H[0] - P.H[forms].min() > cold:
        i = min(forms, key=lambda i: P.H[i])
        cold, way, form, w = float(P.H[0] - P.H[i]), P.L[i]['name'], True, np.eye(len(P.n))[i]
    out = against_heat(P, p)
    T = np.array(out['T'])
    _, which = lowest(W, P.G(T, p))
    error = np.array([c.error(t, W[i]) for t, i in zip(T, which, strict=True)])
    total = np.array(out['above'])
    if forms:
        rival, other_form = np.array(out['forms']), np.eye(len(P.n))[forms[0]]
        error = np.where((rival > total)[:, None], [c.error(t, other_form) for t in T], error)
        total = np.maximum(total, rival)
    return {
        **out,
        'total': total.tolist(),
        'higher': (1000 * error[:, 0]).round(2).tolist(),
        'lower': (1000 * error[:, 1]).round(2).tolist(),
        'cold': cold,
        'cold_way': way,
        'cold_form': form,
        'cold_error': c.error(0.0, w),
    }


def report(job, r, q=None):
    """Everything the page draws. q: {T: K, p: {element: bar}}."""
    c = Case(job, r)
    P = c.P
    T, p = conditions(c, q or {})
    heat = balance(c, p)
    where = span(heat)
    L = evidence(c, heat, where)
    solids = [i for i, y in enumerate(P.L) if not y['gas'] and len(y['n']) > 1]
    routes = ways(P, T, p)
    return {
        'formula': formula(P.target),
        'name': job['name'],
        'elements': P.elements,
        'gases': P.open,
        'T': T,
        'p': p,
        'verdict': verdict(c, L, heat['cold']),
        'evidence': L,
        'heat': heat,
        'where': where,
        'maps': [m for e in P.open if (m := gas_map(P, e))],
        'window': window(P, T, p),
        'routes': routes,
        'phases': [name(P, i) for i in range(len(P.n))],
        'computed': [name(P, i) for i in solids if i in P.vibrations],
        'estimated': [name(P, i) for i in solids if i not in P.vibrations],
        'corrected': P.corrected,
        'functional': job['params']['functional'],
        'left': c.x['left'],
        'runs': c.runs,
        'first': first_crystals(c, T, routes),
    }


def path(job, r, q):
    """How a powder of the chosen starting materials reacts. q: {T, p, start: [indices of phases]}."""
    c = Case(job, r)
    start = [int(i) for i in q['start']]
    if not 1 < len(start) < 6 or not all(0 < i < len(c.P.n) for i in start):
        raise ValueError('Choose two to five starting materials.')
    T, p = conditions(c, q)
    return steps(c.P, T, start, p)


def first_crystals(c, T, routes):
    """The hill for the first small crystals against the drive, for the shape that a run on the faces found; None without such a run."""
    if 'facets' not in c.runs:
        return None
    i = c.runs['facets']
    x = facets.summary(read_json(os.path.join(runner.folder(i), 'job.json')) or {}, results(i))
    if not x:
        return None
    out = {'run': i}
    flat = next((f for f in x['faces'] if tuple(f['hkl']) == (0, 0, 1)), None)
    if flat and character(c.at)[0] == 'layered':
        out['peel'] = 2000 * float(flat['gamma'])  # meV per A^2: a layer that comes off leaves two new faces
    if x['body']:
        volume, atom = grown(x['body']), c.P.volume[0]
        drive = np.geomspace(5, 1000, 60)  # meV per atom
        curve = [nucleation(d / 1000 / atom, T, volume) for d in drive]
        out.update(
            mean=float(x['body']['mean']),
            drive=drive.round(3).tolist(),
            kT=[float(f'{y["kT"]:.4g}') for y in curve],
            across=[float(f'{y["across"]:.4g}') for y in curve],
            most=math.log(TRIES / 1e6),  # one crystal per cm^3 and second
        )
        best = next((y for y in routes if y['drive'] > 0), None)
        if best:
            hill = nucleation(best['drive'] / 1000 / atom, T, volume)
            out['route'] = {**hill, 'text': best['text'], 'drive': best['drive']}
    return out
