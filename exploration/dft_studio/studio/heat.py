"""What heat does to a crystal: how it grows, how much heat it stores, which vibrations do it, and its free energy.

The energy of the resting crystal is known at several sizes, its vibrations at three or five of them. At every temperature the crystal takes the size
with the lowest free energy (the quasi-harmonic approximation: at each size the vibrations are those of springs, but the springs change with the size).
The size is a factor x on the length of every edge that repeats. A crystal has three such directions, a single layer two."""

import math
import os

import numpy as np
from scipy.integrate import trapezoid

from . import structures as S
from .analysis import usual_constants
from .files import fingerprint, stored
from .items import item
from .symmetries import spglib

KB = 8.617333262e-5  # eV / K
HBAR = 6.582119569e-16  # eV s
THZ = 4.135667696e-3  # eV
GPA = 160.21766  # eV / A^3 -> GPa
JOULE = 96485.33212  # eV per particle -> J / mol
# Each starts from the atoms of a neighbour that has settled
SIZES = (1.0, 1.01, 1.02, 1.03, 0.99, 0.98, 0.97)
# Sizes with vibrations, from the best size of the resting crystal: {how many: factors}. A single layer that is squeezed buckles, so it is only stretched.
SHAKEN = {3: (1.0, 0.99, 1.015), 5: (1.0, 0.99, 1.01, 1.02, 1.03)}
STRETCHED = {3: (1.0, 1.007, 1.015), 5: (1.0, 1.005, 1.01, 1.015, 1.02)}
STILL = 5e-5  # eV: slower vibrations count as this slow


# ---------------------------------------------------------------- before the run
def along(at):
    """1 for every edge of the cell along which the crystal repeats, 0 for empty space."""
    empty = S.empty_axes(at)
    return [int(i not in empty) for i in range(3)]


def free(at):
    """What symmetry leaves open at a given size: (places of the atoms, shape of the cell)."""
    d = spglib and spglib.get_symmetry((at.cell[:], at.get_scaled_positions(), S.kinds(at)), symprec=1e-3)
    if d is None:
        return True, True
    rng, cell = np.random.default_rng(1), at.cell[:].T
    push, bend = rng.normal(size=(len(at), 3)), rng.normal(size=(3, 3))
    f, pushed, bent = at.get_scaled_positions(), np.zeros((len(at), 3)), np.zeros((3, 3))
    for R, t in zip(d['rotations'], d['translations']):
        C = cell @ R @ np.linalg.inv(cell)
        away = (f @ R.T + t)[:, None] - f[None]
        to = np.linalg.norm((away - np.round(away)) @ at.cell[:], axis=2).argmin(axis=1)
        pushed[to] += push @ C.T
        bent += C @ (bend + bend.T) @ C.T
    n = len(d['rotations'])
    pushed, bent = pushed / n - pushed.mean(axis=0) / n, bent / n
    return bool(np.abs(pushed).max() > 1e-6), bool(np.abs(bent - np.trace(bent) / 3 * np.eye(3)).max() > 1e-6)


# ---------------------------------------------------------------- vibrations in equilibrium
def free_energy(e, T):
    """Per mode, eV; e: energies in eV."""
    if T <= 0:
        return e / 2
    return e / 2 + KB * T * np.log(-np.expm1(-e / (KB * T)))


def entropy(e, T):
    """Per mode, eV / K."""
    if T <= 0:
        return np.zeros_like(e)
    x = np.minimum(e / (KB * T), 700)
    return KB * (x / np.expm1(x) - np.log(-np.expm1(-x)))


def capacity(e, T):
    """Per mode at fixed size, eV / K."""
    if T <= 0:
        return np.zeros_like(e)
    x = np.minimum(e / (2 * KB * T), 350)
    return KB * (x / np.sinh(x)) ** 2


def grid(at, n=3e6):
    """Even momenta over half of the zone, half a step away from zero, as fractions. The other half has the same vibrations."""
    b = 2 * np.pi * np.linalg.norm(np.linalg.inv(at.cell[:]).T, axis=1)
    m, keep = 3 * len(at), [i for i, x in enumerate(along(at)) if x]
    step = max(0.07, (math.prod(b[i] for i in keep) * m**3 / n) ** (1 / len(keep)))
    k = [2 * max(2, math.ceil(b[i] / step / 2)) if i in keep else 1 for i in range(3)]
    q = np.stack(np.meshgrid(*[(np.arange(x) + 0.5) / x for x in k], indexing='ij'), -1).reshape(-1, 3)
    q[:, [i for i in range(3) if i not in keep]] = 0
    return q[: len(q) // 2]  # turned round, the rows run backwards


class Springs:
    """The vibrations of one crystal at several sizes x: phonopy objects with force constants."""

    def __init__(self, phonons, sizes, dimensions=3):
        self.ph, self.y, self.d = phonons, np.log(np.asarray(sizes, float)), dimensions
        self.at = S.Atoms(
            phonons[0].unitcell.symbols,
            scaled_positions=phonons[0].unitcell.scaled_positions,
            cell=phonons[0].unitcell.cell,
            pbc=True,
        )

    def energies(self, q):
        """[size, momentum, mode] in eV, negative for vibrations that run away."""
        out = []
        for ph in self.ph:
            ph.run_qpoints(q)
            out.append(np.array(ph.qpoints.frequencies) * THZ)
        return np.array(out)

    def fit(self, values):
        """Coefficients of the parabola in ln x through values [size, ...], highest power first."""
        n = min(3, len(self.y))
        flat = np.asarray(values).reshape(len(self.y), -1)
        return np.linalg.lstsq(np.vander(self.y, n), flat, rcond=None)[0].reshape(n, *np.shape(values)[1:])

    def grueneisen(self, q, y=0.0):
        """Energies (eV) and Grueneisen parameters -d ln(energy) / d ln(volume) [momentum, mode] at the size exp(y): how much slower a vibration
        gets when the crystal grows. From first-order perturbation theory, so that crossing branches do not mix."""
        E, G = [], []
        for one in q:
            D = []
            for ph in self.ph:
                ph.dynamical_matrix.run(one)
                D.append(np.array(ph.dynamical_matrix.dynamical_matrix))
            c = self.fit(D)
            here = sum(a * y ** (len(c) - 1 - i) for i, a in enumerate(c))
            slope = sum(a * (len(c) - 1 - i) * y ** (len(c) - 2 - i) for i, a in enumerate(c[:-1]))
            w2, v = np.linalg.eigh(here)
            # within a set of equal energies the vectors are those that keep apart when the size changes
            start = 0
            size = np.abs(w2).max()
            for i in range(1, len(w2) + 1):
                if i == len(w2) or w2[i] - w2[i - 1] > 1e-6 * size:
                    u = v[:, start:i]
                    v[:, start:i] = u @ np.linalg.eigh(u.conj().T @ slope @ u)[1]
                    start = i
            change = np.einsum('im,ij,jm->m', v.conj(), slope, v).real
            E.append(np.sign(w2) * np.sqrt(np.abs(w2)))
            G.append(-change / (2 * self.d * np.where(np.abs(w2) > 1e-9 * size, w2, np.inf)))
        factor = getattr(self.ph[0], 'unit_conversion_factor', None) or 15.633302
        return np.array(E) * factor * THZ, np.array(G)


class Rest:
    """The energy of the resting crystal at size x: a cubic polynomial in x^-2, which is the curve of Birch and Murnaghan."""

    def __init__(self, sizes, energies):
        x, e = np.asarray(sizes, float), np.asarray(energies, float)
        self.low, self.high, self.e0 = x.min(), x.max(), e.min()
        self.p = np.polynomial.Polynomial.fit(x**-2, e - self.e0, min(3, len(x) - 1))
        self.dp, self.ddp = self.p.deriv(), self.p.deriv(2)
        self.miss = float(np.sqrt(np.mean((self(x) - e) ** 2)))

    def __call__(self, x):
        return self.p(x**-2.0) + self.e0

    def slope(self, x):
        return self.dp(x**-2.0) * -2 * x**-3.0

    def bend(self, x):
        return self.ddp(x**-2.0) * 4 * x**-6.0 + self.dp(x**-2.0) * 6 * x**-4.0

    def best(self):
        x = np.linspace(self.low, self.high, 2001)
        i = int(np.argmin(self(x)))
        x = x[i]
        for _ in range(20):
            x = float(np.clip(x - self.slope(x) / self.bend(x), self.low, self.high))
        return x


U = np.linspace(-30, 30, 1201)  # energies of electrons from the Fermi level, in units of kT
WARM = 0.25 / np.cosh(U / 2) ** 2  # how fast the filling changes there
# Entropy of a state that is filled now and then, in units of k
MIXED = np.logaddexp(0, U) - U / (1 + np.exp(-U))


class Electrons:
    """The heat of the electrons in a metal at several sizes x. curves: for every size the energies e from the Fermi level at absolute zero (eV,
    evenly spaced) and the states per eV and cell. They do not feel the vibrations here."""

    def __init__(self, sizes, curves):
        self.y = np.log(np.asarray(sizes, float))
        self.curves = [(np.array(c['e']), np.maximum(c['states'], 0)) for c in curves]

    @staticmethod
    def below(e, n, at):
        """The integrals of n and n e from the start of the curve to the energies `at`; n runs straight between its points."""
        h, slope = np.diff(e), np.diff(n) / np.diff(e)

        def piece(i, u):
            return (
                n[i] * u + slope[i] * u**2 / 2,
                n[i] * (e[i] * u + u**2 / 2) + slope[i] * (e[i] * u**2 / 2 + u**3 / 3),
            )

        i = np.clip(np.searchsorted(e, at) - 1, 0, len(e) - 2)
        whole = piece(np.arange(len(h)), h)
        return [
            np.concatenate(([0], np.cumsum(w)))[i] + p
            for w, p in zip(whole, piece(i, at - e[i]), strict=True)
        ]

    def sums(self, T):
        """Free energy (eV, from absolute zero), entropy and heat capacity at fixed size (eV / K), each [size]."""
        out = np.zeros((3, len(self.y)))
        for i, (e, n) in enumerate(self.curves if T > 0 else ()):
            t, mu = KB * T, 0.0
            start = self.below(e, n, np.zeros(1))
            for _ in range(30):  # the number of electrons stays
                at = mu + t * U
                more = trapezoid((self.below(e, n, at)[0] - start[0]) * WARM, U)
                step = float(np.clip(more / max(trapezoid(np.interp(at, e, n) * WARM, U), 1e-9), -0.1, 0.1))
                mu -= step
                if abs(step) < 1e-11:
                    break
            at = mu + t * U
            here = np.interp(at, e, n)
            s = KB * t * trapezoid(here * MIXED, U)
            k0, k1, k2 = (trapezoid(here * WARM * U**k, U) for k in range(3))
            out[:, i] = (
                trapezoid((self.below(e, n, at)[1] - start[1]) * WARM, U) - T * s,
                s,
                KB * t * (k2 - k1**2 / max(k0, 1e-9)),
            )
        return out

    def at(self, T):
        """The same as parabolas in ln x."""
        return [np.polynomial.Polynomial(np.polyfit(self.y, v, 2)[::-1]) for v in self.sums(T)]

    def linear(self):
        """gamma in C = gamma T in the cold, eV / K^2 for each size."""
        return np.array([np.pi**2 / 3 * KB**2 * np.interp(0, *c) for c in self.curves])


def expand(rest, springs, q, T, volume, pressure=0.0, electrons=None):
    """The crystal at every temperature T (K): {x, alpha (1/K, of every length), B (GPa; N/m for a layer), Cv, Cp, S (eV/K), F, G (eV), gamma, inside}.
    volume: of the cell at size 1 (A^3; A^2 for a layer). pressure in eV/A^3."""
    d, E = springs.d, np.maximum(springs.energies(q), STILL)
    out = {k: [] for k in ('x', 'alpha', 'B', 'Cv', 'Cp', 'S', 'F', 'G', 'gamma', 'inside')}
    x = rest.best()
    for t in T:
        f, s, c = (springs.fit(g(E, t).sum(axis=2).mean(axis=1)) for g in (free_energy, entropy, capacity))
        value = [np.polynomial.Polynomial(a[::-1]) for a in (f, s, c)]
        if electrons:
            value = [a + b for a, b in zip(value, electrons.at(t), strict=True)]
        df, ddf = value[0].deriv(), value[0].deriv(2)
        for _ in range(60):
            y = math.log(x)
            slope = rest.slope(x) + df(y) / x + pressure * volume * d * x ** (d - 1)
            bend = rest.bend(x) + (ddf(y) - df(y)) / x**2 + pressure * volume * d * (d - 1) * x ** (d - 2)
            step = -slope / bend if bend > 0 else -math.copysign(0.002, slope)
            x = float(np.clip(x + np.clip(step, -0.01, 0.01), rest.low, rest.high))
            if abs(step) < 1e-12:
                break
        y, V = math.log(x), volume * x**d
        inside = rest.low < x < rest.high and bend > 0
        ds = value[1].deriv()(y) / x
        alpha = ds / bend / x if inside else math.nan
        # second derivative of F by the volume, from that by x: V = V1 x^d, and the slope of F is minus the pressure
        curve = rest.bend(x) + (ddf(y) - df(y)) / x**2
        B = (curve - (d - 1) / x * (rest.slope(x) + df(y) / x)) * x**2 / (d * d * V)
        cv = float(value[2](y))
        out['x'].append(x)
        out['alpha'].append(alpha)
        out['B'].append(B * (GPA if d == 3 else 16.021766))
        out['Cv'].append(cv)
        out['Cp'].append(cv + t * V * (d * alpha) ** 2 * B)
        out['S'].append(float(value[1](y)))
        out['F'].append(float(rest(x) + value[0](y)))
        out['G'].append(out['F'][-1] + pressure * V)
        out['gamma'].append(d * alpha * B * V / cv if cv > 1e-12 else math.nan)
        out['inside'].append(bool(inside))
    return {k: np.array(v) for k, v in out.items()}


# ---------------------------------------------------------------- a finished run
VERSION = 3
MARKED = range(0, 1001, 50)  # K: temperatures whose free energy is drawn against the size
STEEP = -3e-4  # eV: vibrations below this are not rounding errors, the crystal falls out of its shape


def summary(job, r, folder):
    """The numbers of the page; kept in heat.json."""
    x = r['heat']
    files = [os.path.join(folder, f) for f in x['files']]
    return stored(
        folder, 'heat.json', [VERSION, len(files), *map(fingerprint, files)], lambda: _summary(x, files)
    )


def _springs(x, files):
    """The vibrations at all sizes where the crystal holds together, and what was left out: ([Springs, energies], [size, ...])."""
    import phonopy

    ph = [phonopy.load(f, log_level=0, primitive_matrix='P', symmetrize_fc=False) for f in files]
    one = Springs(ph, x['shaken'], sum(x['along']))
    e = one.energies(grid(one.at, 2e6))
    good = [i for i in range(len(ph)) if (e[i] < STEEP).mean() < 1e-3]
    lost = [x['shaken'][i] for i in range(len(ph)) if i not in good]
    if len(good) < 2:
        return None, lost
    return Springs([ph[i] for i in good], [x['shaken'][i] for i in good], sum(x['along'])), lost


def _summary(x, files):
    n, d = x['natoms'], sum(x['along'])
    rest = Rest(x['sizes'], x['energies'])
    springs, lost = _springs(x, files)
    out = {
        'natoms': n,
        'dimensions': d,
        'lost': lost,
        'miss_meV': 1000 * rest.miss / n,
        'shaken': x['shaken'],
    }
    if springs is None:
        return out
    start = np.array(x['cell'])
    size = (
        abs(np.linalg.det(start))
        if d == 3
        else np.linalg.norm(np.cross(*start[[i for i in range(3) if x['along'][i]]]))
    )
    T = np.arange(0, 1001, 10.0)
    q = grid(springs.at)
    curves = x.get('states') or [None]
    # Not for a crystal that is a metal at some sizes only
    electrons = Electrons(x['sizes'], curves) if all(curves) else None
    X = expand(rest, springs, q, T, size, electrons=electrons)
    good = len(T) if X['inside'].all() else int(np.argmin(X['inside']))
    if good < 5:
        return dict(out, lost=x['shaken'])
    T, X = T[:good], {k: v[:good] for k, v in X.items()}

    # the shape at every size as the resting crystal has it
    order = np.argsort(x['sizes'])
    sizes, cells = np.array(x['sizes'])[order], np.array(x['cells'])[order]

    def crystal(s):
        at = springs.at.copy()
        at.set_cell([np.interp(s, sizes, c) for c in cells.T], scale_atoms=True)
        return at

    if d == 3:
        names = [name for name, _ in usual_constants(crystal(X['x'][0]))]
        each = [S.conventional(crystal(s)).cell.lengths() for s in (rest.best(), *X['x'])]
        lengths = {k: [float(e['abc'.index(k)]) for e in each] for k in names}
    else:
        i = x['along'].index(1)
        lengths = {'a': [crystal(s).cell.lengths()[i] for s in (rest.best(), *X['x'])]}
    room = int(np.argmin(np.abs(T - 300)))
    y = math.log(X['x'][room])
    few = grid(springs.at, 5e4 * (3 * n) ** 2)
    e, g = springs.grueneisen(few, y)
    c = capacity(np.maximum(e, STILL), T[room])
    return dict(
        out,
        T=T.tolist(),
        lengths={k: v[1:] for k, v in lengths.items()},
        resting={k: v[0] for k, v in lengths.items()},
        alpha={k: np.gradient(np.log(v[1:]), T).tolist() for k, v in lengths.items()},
        mean_alpha=X['alpha'].tolist(),
        **{k: X[k].tolist() for k in ('x', 'B')},
        gamma=[None if math.isnan(g) else g for g in X['gamma'].tolist()],
        Cv=(X['Cv'] * JOULE / n).tolist(),
        Cp=(X['Cp'] * JOULE / n).tolist(),
        S=(X['S'] * JOULE / n).tolist(),
        G=(X['G'] / n).tolist(),
        E0=rest.e0 / n,
        B_rest=float(
            rest.bend(rest.best())
            * rest.best() ** 2
            / (d * d * size * rest.best() ** d)
            * (GPA if d == 3 else 16.021766)
        ),
        curves=_curves(rest, springs, q, [t for t in MARKED if t <= T[-1]], n, electrons),
        electrons=electrons and _electrons(electrons, X['x'], T, rest.best(), n),
        path=_path(springs, y),
        spectrum=_spectrum(e, g, c),
        mean_gamma=float((c * g).sum() / c.sum()),
    )


def _electrons(electrons, sizes, T, rest, n):
    """What the electrons add at the sizes that the crystal takes: heat capacity and entropy, J/(K mol atoms), free energy, eV/atom, and gamma of
    the resting crystal, mJ/(K^2 mol atoms)."""
    F, s, C = np.array([[p(math.log(x)) for p in electrons.at(t)] for t, x in zip(T, sizes, strict=True)]).T
    return {
        'F': (F / n).tolist(),
        'S': (s * JOULE / n).tolist(),
        'C': (C * JOULE / n).tolist(),
        'gamma': float(
            1000 * JOULE / n * np.polyval(np.polyfit(electrons.y, electrons.linear(), 2), math.log(rest))
        ),
    }


def _curves(rest, springs, q, T, n, electrons=None):
    """The free energy against the size at some temperatures, meV per atom above the lowest: why the crystal grows."""
    E = np.maximum(springs.energies(q), STILL)
    x = np.linspace(rest.low, rest.high, 81)
    y = np.log(x)
    out = {
        'x': x.tolist(),
        'rest': (1000 * (rest(x) - rest(rest.best())) / n).tolist(),
        'T': list(T),
        'F': [],
    }
    for t in T:
        a = springs.fit(free_energy(E, t).sum(axis=2).mean(axis=1))
        F = rest(x) + np.polyval(a, y) + (electrons.at(t)[0](y) if electrons else 0)
        out['F'].append((1000 * (F - F.min()) / n).round(4).tolist())
    return out


def _path(springs, y, points=120):
    """Energies (meV) and Grueneisen parameters of all vibrations along the usual lines of the zone, at the size exp(y)."""
    at = springs.at
    bp = at.cell.bandpath(**S.path_options(at), npoints=points)
    x, X, L = bp.get_linear_kpoint_axis()
    # at zero momentum three vibrations are shifts of the whole crystal: their neighbours say what they tend to
    k = np.array(bp.kpts)
    zero = np.abs(k - np.round(k)).max(axis=1) < 1e-6
    for i in np.flatnonzero(zero):
        near = k[i + 1] if i + 1 < len(k) and not zero[i + 1] else k[i - 1]
        k[i] = k[i] + 0.02 * (near - k[i])
    e, g = springs.grueneisen(k, y)
    return {
        'x': x.tolist(),
        'ticks': [[float(a), str(b)] for a, b in zip(X, L)],
        'e': (1000 * e).round(4).tolist(),
        'g': np.clip(g, -99, 99).round(3).tolist(),
    }


def _spectrum(e, g, c, bins=90):
    """How much of the expansion at room temperature comes from vibrations of each energy, in per cent per meV: below zero they pull the crystal together."""
    from scipy.ndimage import gaussian_filter1d

    top = 1.05e3 * e.max()
    pull, at = np.histogram(1000 * e, bins=6 * bins, range=(0, top), weights=100 * c * g / abs((c * g).sum()))
    width = at[1] - at[0]
    return {
        'e': ((at[1:] + at[:-1]) / 2).round(4).tolist(),
        'share': (gaussian_filter1d(pull / width, 8)).round(5).tolist(),
        'pulls': float(100 * -(c * g)[g < 0].sum() / np.abs(c * g).sum()),
    }


def at(x, key, T=300):
    """A number of the summary at one temperature, None where the run ends earlier."""
    L = x['T']
    return x[key][L.index(T)] if T in L else None


def headline(x):
    """What the card of the run says."""
    if 'T' not in x:
        return 'falls out of its shape'
    # some crystals have no best size any more at 300 K: then the warmest temperature that has one
    i = min(30, len(x['T']) - 1)
    a = x['mean_alpha'][i]
    size = f'a = {x["lengths"]["a"][i]:.3f} A at {x["T"][i]:.0f} K'
    return size if a is None else f'{size}, {1e6 * a:+.1f} ppm/K'


def sections(job, r, folder, extra):
    if len((r.get('heat') or {}).get('files') or []) < 3:  # still running
        return []
    x = extra['heat'] = summary(job, r, folder)
    if 'T' not in x:
        return []
    layer = x['dimensions'] == 2
    ends = [(n, v) for n, v in x['lengths'].items()]
    I = [
        item(
            f'Lattice constant {n} at 300 K',
            v[30],
            'A',
            f'{x["resting"][n]:.4f} Å with atoms at rest, {v[0]:.4f} Å at absolute zero, where they still swing',
        )
        for n, v in ends
        if len(v) > 30
    ]
    I += [
        item(
            f'Thermal expansion{" along " + n if len(ends) > 1 else ""} at 300 K',
            1e6 * x['alpha'][n][30],
            'ppm/K',
            'Millionths of its length for every degree' + (', in the plane' if layer else '')
            if not i
            else '',
        )
        for i, (n, v) in enumerate(ends)
        if len(v) > 30
    ]
    if at(x, 'Cp') is not None:
        I += [
            item(
                'Stiffness at 300 K' if layer else 'Bulk modulus at 300 K',
                at(x, 'B'),
                'N/m' if layer else 'GPa',
                f'{x["B_rest"]:.1f} with atoms at rest',
            ),
            item(
                'Heat capacity at 300 K',
                at(x, 'Cp'),
                'J/(K mol atoms)',
                f'At constant pressure. At constant size {at(x, "Cv"):.2f}',
            ),
            item('Entropy at 300 K', at(x, 'S'), 'J/(K mol atoms)'),
            item(
                'Grüneisen parameter',
                at(x, 'gamma'),
                '',
                'How many per cent slower the atoms vibrate when the '
                + ('area' if layer else 'volume')
                + ' grows by one',
            ),
        ]
        if x['electrons']:
            I.append(
                item(
                    'Heat of the electrons',
                    x['electrons']['gamma'],
                    'mJ/(K² mol atoms)',
                    'γ in C = γT in the cold. Measured values are larger, because electrons drag vibrations along',
                )
            )
    pick = [t for t in (0, 100, 200, 300, 400, 600, 800, 1000) if t in x['T']]
    rows = [
        [
            f'{t}',
            *[f'{v[x["T"].index(t)]:.4f}' for _, v in ends],
            f'{1e6 * at(x, "mean_alpha", t):.2f}',
            f'{at(x, "B", t):.1f}',
            f'{at(x, "Cp", t):.2f}',
            f'{at(x, "S", t):.2f}',
            f'{at(x, "G", t) - x["E0"]:.4f}',
        ]
        for t in pick
    ]
    return [
        {
            'id': 'heat',
            'title': 'Heat and expansion',
            'items': I,
            'table': {
                'cols': [
                    'T (K)',
                    *[f'{n} (Å)' for n, _ in ends],
                    'Expansion (ppm/K)',
                    'Stiffness (N/m)' if layer else 'Bulk modulus (GPa)',
                    'Heat capacity (J/(K mol))',
                    'Entropy (J/(K mol))',
                    'Free energy (eV/atom)',
                ],
                'rows': rows,
            },
            'folded': 'Every temperature',
            'note': 'Per mole of atoms, without pressure. The free energy counts from the crystal at rest and holds the vibrations'
            + (' and the electrons.' if x['electrons'] else ' only.'),
        }
    ]


def trust(job, r, extra, add):
    x = extra.get('heat')
    if not x:
        return
    if x['lost']:
        add(
            'warn',
            'Vibrations that run away',
            f'At {", ".join(f"{s:.3f}" for s in x["lost"])} times the starting size the crystal does not hold its shape'
            + (', so there is no expansion to compute.' if 'T' not in x else '; those sizes were left out.')
            + ' Either it prefers another structure, or the larger crystal of the calculation is too small.',
        )
    if 'T' not in x:
        return
    if not all(r['heat'].get('rested') or [True]):
        add('warn', 'Atoms at rest', 'At some sizes the atoms had not come to rest when the steps ran out.')
    if x['T'][-1] < 1000:
        add(
            'warn',
            'Stops early',
            f'Above {x["T"][-1]:.0f} K no size has the lowest free energy: the crystal would grow without end. Real crystals melt before that.',
        )
    top = max(x['x'])
    if top > max(x['shaken']) * 1.004:
        t = next(t for t, s in zip(x['T'], x['x'], strict=True) if s > max(x['shaken']) * 1.004)
        add(
            'info',
            'Beyond the computed sizes',
            f'Above {t:.0f} K the crystal is larger than the largest one whose vibrations were computed. The curves go on from the trend.',
            {'label': 'Compute five sizes', 'params': {'options': {'volumes': 5}}},
        )
    add(
        'ok' if x['miss_meV'] < 0.5 else 'warn',
        'Energy against size',
        f'The energies lie {x["miss_meV"]:.2f} meV per atom from a smooth curve.',
    )
    if r.get('metal') and not x['electrons']:
        add(
            'warn',
            'Electrons left out',
            'This run did not count the heat that the electrons of a metal take up. In aluminium it lowers the free energy by 2 meV per atom at 600 K, more where many states lie at the Fermi level.',
        )
    if job['params'].get('spin'):
        add(
            'info',
            'Moments that lose their order',
            'They take up heat as well, most near the ordering temperature, and can change the size. That is not included.',
        )
    add(
        'info',
        'Springs that change with the size only',
        'At high temperature vibrations also disturb each other at fixed size. Above about two thirds of the melting point the true expansion is usually larger.',
    )


def tables(row, T, extra):
    x = extra.get('heat')
    if x and 'T' in x:
        T['heat'] = '\n'.join(
            [
                ','.join(
                    [
                        'T_K',
                        *[f'{n}_A' for n in x['lengths']],
                        *[f'expansion_{n}_per_K' for n in x['alpha']],
                        'stiffness_N_per_m' if x['dimensions'] == 2 else 'bulk_modulus_GPa',
                        'Cp_J_per_K_mol_atoms',
                        'Cv_J_per_K_mol_atoms',
                        'S_J_per_K_mol_atoms',
                        'free_energy_eV_per_atom',
                        'grueneisen',
                        *(
                            ['electrons_Cv_J_per_K_mol_atoms', 'electrons_free_energy_eV_per_atom']
                            if x['electrons']
                            else []
                        ),
                    ]
                )
            ]
            + [
                row(*v)
                for v in zip(
                    x['T'],
                    *x['lengths'].values(),
                    *x['alpha'].values(),
                    x['B'],
                    x['Cp'],
                    x['Cv'],
                    x['S'],
                    x['G'],
                    x['gamma'],
                    *([x['electrons']['C'], x['electrons']['F']] if x['electrons'] else []),
                    strict=True,
                )
            ]
        )
