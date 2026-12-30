"""How charge and heat move: conductivity, Seebeck coefficient, mobility and carrier plasma from the bands of a finished run.

Boltzmann's equation with a lifetime tau(E). With the velocity spectrum of the run, Sigma_ab(E) = (1/V) sum v_a v_b delta(E - e), everything follows
from three integrals over the states near the chemical potential mu:

    L_n = int Sigma(E) tau(E) (E - mu)^n (-df/dE) dE
    sigma = e^2 L_0,    S = -(1/eT) L_1 / L_0,    kappa_e = (L_2 - L_1^2 / L_0) / T,    (hbar omega_p)^2 = 4 pi e^2 int Sigma (-df/dE)

The bands fix Sigma. The lifetime they do not fix: it is either one number that the user gives, or an estimate from three mechanisms with textbook
formulas (acoustic and polar optical vibrations, charged impurities). Energies in eV, densities in 1/cm^3.
A single layer counts per area: densities in 1/cm^2, and the conductance of a square sheet in siemens in place of the conductivity."""

import math

import numpy as np
from scipy.optimize import brentq

from . import methods as M
from .items import item

HARTREE, BOHR = 27.211386245988, 0.529177210903
E, HBAR, KB, ME, EPS0 = 1.602176634e-19, 1.054571817e-34, 1.380649e-23, 9.1093837015e-31, 8.8541878128e-12
K_EV = KB / E
LORENZ = (math.pi * K_EV) ** 2 / 3  # W Ohm / K^2
FS = 10.0  # lifetime when nothing is known, fs
AXES = ('xx', 'yy', 'zz')
NONPOLAR = 9.0  # deformation potential in eV when nothing is known; 5 to 15 in most semiconductors
ROOM = 300.0  # K: the temperature of the numbers on the page


class Bands:
    """The spectra of a run in units of the laboratory."""

    def __init__(self, x, gap=None):
        """x: 'transport' of the results. gap: use this gap (eV) in place of the computed one; the bands keep their shapes."""
        self.metal, self.x = x['metal'], x
        self.height = x.get('height')  # A, of the cell of a single layer; None for a crystal
        self.cell = x['volume'] * BOHR**3 * 1e-24 / ((self.height or 1e8) * 1e-8)  # cm^3, or cm^2 for a layer
        self.gap = 0.0 if self.metal else (x['gap'] if gap is None else gap)
        self.parts = []
        for i, p in enumerate(x['parts']):
            zero = self.gap if i else 0.0  # energies count from the top of the filled bands
            e = zero + p['start'] + x['step'] * np.arange(len(p['dos']))
            dos = np.array(p['dos']) / HARTREE / self.cell  # states / eV cm^3, both spins
            # velocity squared times density of states: hartree atomic units -> 1/(ohm m s eV) after multiplication with e^2
            v2 = np.array(p['v2'][:3]) / x['volume'] * SIEMENS * (self.height or 1e10) * 1e-10
            self.parts.append((e, dos, v2))
        self.step = x['step']
        self.top = min(p[0][-1] for p in self.parts[-1:])
        self.bottom = self.parts[0][0][0]

    def count(self, mu, T):
        """(electrons above the gap, holes below it), 1/cm^3. For a metal: electrons in the window, and None."""
        x = [(e - mu) / (K_EV * T) for e, _, _ in self.parts]
        if self.metal:
            return float((self.parts[0][1] * fermi(x[0])).sum() * self.step), None
        n = float((self.parts[1][1] * fermi(x[1])).sum() * self.step)
        # 1 - fermi(x) would round to 0 in a wide gap
        return n, float((self.parts[0][1] * fermi(-x[0])).sum() * self.step)

    def level(self, T, doping=0.0):
        """Chemical potential for `doping` = ionised donors minus acceptors (1/cm^3); None beyond the energies that were kept."""
        if self.metal:
            wanted = (self.x['electrons'] - self.x['below']) / self.cell + doping

            def excess(mu):
                return self.count(mu, T)[0] - wanted
        else:

            def excess(mu):
                """The logarithm of negative over positive charge: nearly a straight line over all orders of magnitude, which takes few steps."""
                n, p = self.count(mu, T)
                return math.log(n + max(-doping, 0)) - math.log(p + max(doping, 0))

        if excess(self.bottom) > 0 or excess(self.top) < 0:
            return None
        mu = brentq(excess, self.bottom, self.top, xtol=1e-13, rtol=1e-14)
        room = 6 * K_EV * T  # the states that carry the current must be inside the window
        return mu if self.bottom + room < mu < self.top - room else None

    def moments(self, mu, T, tau=None):
        """L_0, L_1, L_2 for each part and direction: [part, order, direction]; tau: list of lifetimes in s for each part, or None for 1 s."""
        out = []
        for i, (e, _, v2) in enumerate(self.parts):
            x = e - mu
            w = slope(x / (K_EV * T)) / (K_EV * T) * self.step * (1.0 if tau is None else tau[i])
            out.append([(v2 * w * x**n).sum(axis=1) for n in range(3)])
        return np.array(out)

    def mass(self, i, T):
        """Mass of the density of states in one band edge: the one that gives the right number of carriers at T."""
        e, dos, _ = self.parts[i]
        edge = self.gap if i else 0.0
        n = float((dos * np.exp(-np.abs(e - edge) / (K_EV * T))).sum() * self.step)
        if self.height:
            return n * 1e4 * math.pi * HBAR**2 / (KB * T) / ME
        n *= 1e6
        return (n / 2) ** (2 / 3) * 2 * math.pi * HBAR**2 / (KB * T) / ME


# One atomic unit of n/m, times e^2: S / (m s)
SIEMENS = E**2 / ((HBAR / (HARTREE * E)) ** 2 * BOHR * 1e-10 * HARTREE * E)


def fermi(x):
    return 1 / (np.exp(np.clip(x, -300, 300)) + 1)


def slope(x):
    """-df/dx."""
    return 0.25 / np.cosh(np.clip(x, -300, 300) / 2) ** 2


# ---------------------------------------------------------------- lifetimes
def acoustic(e, dos, T, potential, stiffness):
    """1/tau (1/s) from acoustic vibrations. potential: shift of the band edge per strain (eV); stiffness: elastic constant (GPa).
    dos: of the valley (or the bands around one point) that a carrier stays in, both spins, 1/(eV cm^3)."""
    g = dos / 2 * 1e6 / E  # one spin, 1/(J m^3)
    return 2 * math.pi / HBAR * (potential * E) ** 2 * KB * T / (stiffness * 1e9) * g


def polar(energy, T, mass, eps_inf, eps_0, phonon):
    """1/tau for momentum from polar optical vibrations (Frohlich), parabolic band: M. Lundstrom, Fundamentals of Carrier Transport, ch. 2.
    energy: from the band edge (eV); phonon: longitudinal optical energy (eV)."""
    x = np.maximum(energy, 1e-4) / phonon
    n = 1 / (math.exp(phonon / (K_EV * T)) - 1)
    with np.errstate(invalid='ignore', divide='ignore'):
        emit = np.where(
            x > 1, np.sqrt(np.maximum(1 - 1 / x, 0)) + np.arcsinh(np.sqrt(np.maximum(x - 1, 0))) / x, 0
        )
        absorb = np.sqrt(1 + 1 / x) - np.arcsinh(np.sqrt(x)) / x
    front = E**2 * (phonon * E / HBAR) * (1 / eps_inf - 1 / eps_0) / (4 * math.pi * EPS0 * HBAR)
    return front / np.sqrt(2 * np.maximum(energy, 1e-4) * E / (mass * ME)) * (n * absorb + (n + 1) * emit)


def impurities(energy, mass, eps_0, density, screening):
    """1/tau for momentum from charged impurities (Brooks and Herring). density: impurities per cm^3; screening: dn/dmu in 1/(cm^3 eV)."""
    if density <= 0 or screening <= 0:
        return 0 * energy
    k2 = 2 * mass * ME * np.maximum(energy, 1e-4) * E / HBAR**2
    q2 = E**2 * screening * 1e6 / E / (eps_0 * EPS0)  # inverse screening length squared
    g = 4 * k2 / q2
    shape = np.log1p(g) - g / (1 + g)
    speed = HBAR * np.sqrt(k2) / (mass * ME)
    return (
        2
        * math.pi
        * density
        * 1e6
        * (E**2 / (4 * math.pi * eps_0 * EPS0)) ** 2
        / (mass * ME) ** 2
        / speed**3
        * shape
    )


def mechanisms(b, T, mu, m, density):
    """{name: [1/tau of the filled bands, 1/tau of the empty bands]}. m: constants of the material, see view()."""
    out = {}
    n, p = b.count(mu, T)
    h = 1e-3
    above, under = b.count(mu + h, T), b.count(mu - h, T)
    screening = (above[0] - under[0] - above[1] + under[1]) / (2 * h)
    for i, (e, dos, _) in enumerate(b.parts):
        side = b.x['conduction' if i else 'valence']
        away = np.abs(e - (b.gap if i else 0.0))
        mass = b.mass(i, T) / side['valleys'] ** (2 / 3)
        if m.get('stiffness'):
            d = float(m.get('potential_n' if i else 'potential_p') or NONPOLAR)
            out.setdefault('acoustic', []).append(acoustic(e, dos / side['valleys'], T, d, m['stiffness']))
        if m.get('phonon') and m.get('eps_inf') and m.get('eps_0', 0) > m['eps_inf'] * 1.001:
            out.setdefault('polar', []).append(
                polar(away, T, mass, m['eps_inf'], m['eps_0'], m['phonon'] / 1000)
            )
        if m.get('eps_0') or m.get('eps_inf'):
            out.setdefault('impurities', []).append(
                impurities(away, mass, m.get('eps_0') or m['eps_inf'], density, screening)
            )
    return out


# ---------------------------------------------------------------- numbers
def numbers(b, T, doping, how, direction=None):
    """Everything at one temperature and doping (donors minus acceptors, 1/cm^3). how: {'tau': fs} or the constants of the material.
    direction: 0, 1, 2 for x, y, z; None for the average. None when the state lies beyond the energies of the run."""
    mu = b.level(T, doping)
    if mu is None:
        return None
    pick = (lambda L: L.mean(axis=-1)) if direction is None else (lambda L: L[..., direction])
    estimate = 'tau' not in how
    if estimate:
        rates = mechanisms(b, T, mu, how, abs(doping) * float(how.get('compensation') or 1))
        each = {k: [1 / np.maximum(r, 1e8) for r in v] for k, v in rates.items()}
        tau = [1 / np.maximum(sum(r), 1e8) for r in zip(*rates.values())]
    else:
        tau = [how['tau'] * 1e-15] * len(b.parts)
    parts, plain = pick(b.moments(mu, T, tau)), pick(b.moments(mu, T))
    L = parts.sum(axis=0)
    n, p = b.count(mu, T)
    seebeck = -L[1] / L[0] / T * 1e6
    out = {
        'mu': mu,
        'n': n,
        'p': p,
        'sigma': L[0] if b.height else L[0] / 100,  # S/cm; S for a sheet
        'seebeck': seebeck,  # uV/K
        'kappa': (L[2] - L[1] ** 2 / L[0]) / T,  # W/mK
        'power': seebeck**2 * L[0] * 1e-9,  # mW/mK^2
        'plasma': None if b.height else HARTREE * math.sqrt(4 * math.pi * plain[:, 0].sum() / SIEMENS),
    }
    if b.metal:
        out['tau'] = how.get('tau')
        return out
    carriers, scale = (p, n), 1e4 if b.height else 1e6
    major = 1 if doping > 0 or (doping == 0 and n >= p) else 0
    # cm^2/Vs
    out['mobility'] = {
        s: float(parts[i, 0] / (E * carriers[i] * scale) * 1e4) for i, s in enumerate('pn') if carriers[i] > 0
    }
    out['mass'] = {
        s: float(E * carriers[i] * scale * E / plain[i, 0] / ME)
        for i, s in enumerate('pn')
        if carriers[i] > 0
    }
    out['tau'] = float(parts[major, 0] / plain[major, 0] * 1e15)
    if estimate:
        out['limits'] = {
            k: float(pick(b.moments(mu, T, t))[major, 0] / (E * carriers[major] * 1e6) * 1e4)
            for k, t in each.items()
            if np.any(rates[k][major] > 0)
        }
    return out


KEEP = ('seebeck', 'sigma', 'kappa', 'power', 'plasma', 'mobility', 'mass', 'tau', 'mu')


def curves(rows, kind):
    """[numbers or None] -> {quantity: [values]}; mobility and mass are those of the carriers in the majority."""
    out = {}
    for k in KEEP:
        y = [
            None if r is None else (r.get(k) or {}).get(kind) if k in ('mobility', 'mass') else r[k]
            for r in rows
        ]
        if any(v is not None for v in y):
            out[k] = [None if v is None or not math.isfinite(v) else float(f'{v:.5g}') for v in y]
    return out


def directions(x):
    """Which directions differ: {label: index}. One entry None for a crystal that conducts the same way in all of them."""
    y = np.array([[sum(v) for v in p['v2'][:3]] for p in x['parts']])
    if x.get('height'):
        y = y[:, :2]
        same = np.abs(y[:, 0] / y[:, 1] - 1).max() < 0.02
        return {'in the plane': 0} if same else {'along x': 0, 'along y': 1}
    d = y / np.maximum(y.mean(axis=1, keepdims=True), 1e-30)
    if np.abs(d - 1).max() < 0.02:
        return {'': None}
    if np.abs(d[:, 0] - d[:, 1]).max() < 0.02:
        return {'in the plane': 0, 'along z': 2}
    return {'along x': 0, 'along y': 1, 'along z': 2}


def view(x, q):
    """The answer to the page of a run. q: {'T', 'N', 'kind': 'n' | 'p', 'gap', 'tau' (fs) or 'material': {...}, 'direction'}"""
    b = Bands(x, float(q['gap']) if q.get('gap') and not x['metal'] else None)
    flat = b.height is not None
    T, N = float(q.get('T') or ROOM), float(q.get('N') or (1e13 if flat else 1e18))
    if not 10 <= T <= 1500:
        raise ValueError('Give a temperature between 10 and 1500 K.')
    low, high = (1e6, 1e16) if flat else (1e8, 1e23)
    if not low <= N <= high:
        raise ValueError(
            f'Give a carrier density between {low:.0e} and {high:.0e} per {"square" if flat else "cubic"} centimetre.'
        )
    how = {'tau': float(q.get('tau') or FS)}
    if q.get('material') is not None:
        how = {k: float(v) for k, v in q['material'].items() if v}
        if b.metal or flat:
            raise ValueError(
                f'The formulas for the lifetime hold for semiconductors in three dimensions, not for {"a metal" if b.metal else "a single layer"}. Give a lifetime instead.'
            )
        if not any(how.get(k) for k in ('stiffness', 'eps_0', 'eps_inf')):
            raise ValueError('The estimate needs at least the stiffness or a dielectric constant.')
    elif how['tau'] <= 0:
        raise ValueError('The lifetime must be positive.')
    where = directions(x)
    name = q.get('direction') or next(iter(where))
    if name not in where:
        raise ValueError(f'No such direction: {name}.')
    d, kind = where[name], 'p' if q.get('kind') == 'p' else 'n'
    sign = -1 if kind == 'p' else 1
    temperatures = np.unique(np.round(np.geomspace(max(30, T / 6), min(1200, max(600, 1.5 * T)), 30)))
    doping = 0.0 if b.metal else sign * N
    out = {
        'T': T,
        'N': N,
        'kind': kind,
        'metal': b.metal,
        'sheet': flat,
        'gap': b.gap,
        'directions': list(where),
        'here': numbers(b, T, doping, how, d),
        'temperature': {
            'x': temperatures.tolist(),
            **curves([numbers(b, t, doping, how, d) for t in temperatures], kind),
        },
    }
    if not b.metal:
        densities = np.geomspace(1e10, 1e15, 31) if flat else np.geomspace(1e14, 1e21, 36)
        out['density'] = {
            'x': densities.tolist(),
            **curves([numbers(b, T, sign * v, how, d) for v in densities], kind),
        }
        level = b.level(T)
        out['intrinsic'] = None if level is None else b.count(level, T)[0]
        out['dos_mass'] = {'n': b.mass(1, T), 'p': b.mass(0, T)}
    return out


# ---------------------------------------------------------------- the page of a run
def true_gap(job, x):
    """(gap, where from): the measured one where the library knows it."""
    g = job.get('gap_exp')
    return (float(g), 'measured') if g and not x['metal'] else (None, 'of this run')


def sections(job, r, extra):
    x = r.get('transport')
    if not x:
        return []
    gap, origin = true_gap(job, x)
    b = Bands(x, gap)
    where = directions(x)
    out = extra['transport'] = {
        'metal': b.metal,
        'sheet': b.height is not None,
        'gap': b.gap,
        'gap_of_run': None if b.metal else x['gap'],
        'gap_origin': origin,
        'directions': list(where),
        'room': ROOM,
    }
    area = 'cm^-2' if b.height else 'cm^-3'
    here = {k: numbers(b, ROOM, 0.0, {'tau': FS}, d) for k, d in where.items()}
    if any(v is None for v in here.values()):
        return []
    main = next(iter(here.values()))
    each = lambda f: {k: f(v) for k, v in here.items()}  # noqa: E731
    tail = lambda v: ', '.join(f'{_two(y)} {k}' for k, y in v.items()) if len(v) > 1 else ''  # noqa: E731
    if b.metal:
        e, dos, _ = b.parts[0]
        near = np.abs(e) < 2 * K_EV * ROOM
        out['dos'] = float(dos[near].mean() * b.cell)
        out['wiedemann'] = main['kappa'] / (main['sigma'] * (1 if b.height else 100) * ROOM) / LORENZ
        I = []
        if not b.height:
            out['plasma'] = each(lambda v: v['plasma'])
            out['resistivity'] = each(lambda v: 1e6 / v['sigma'])
            I = [
                item(
                    'Plasma energy of the free electrons',
                    main['plasma'],
                    'eV',
                    tail(out['plasma']) or 'How many electrons are free to move, and how fast',
                    'transport',
                ),
                item(
                    f'Resistivity, if a collision happens every {FS:g} fs',
                    out['resistivity'][next(iter(here))],
                    'uOhm cm',
                    tail(out['resistivity']) or 'Falls in proportion to the time between collisions',
                    'transport',
                ),
            ]
        out['seebeck'] = each(lambda v: v['seebeck'])
        I += [
            item(
                'Seebeck coefficient at 300 K',
                main['seebeck'],
                'uV/K',
                tail(out['seebeck']) or 'With the same time between collisions for all electrons',
                'transport',
            ),
            item(
                'States at the Fermi level',
                out['dos'],
                '1/eV',
                'per cell, both spins; decides the heat capacity',
            ),
        ]
        out['view'] = view(x, {})
        return [{'id': 'transport', 'title': 'Conductivity and Seebeck coefficient', 'items': I}]
    pairs = {k: {s: v['mass'][s] for s in 'np'} for k, v in here.items()}
    out['mass'] = pairs
    out['dos_mass'] = {s: b.mass(i, ROOM) for i, s in enumerate('pn')}
    out['intrinsic'] = main['n']
    out['view'] = view(x, {'gap': b.gap})
    I = []
    for i, s, name in ((1, 'n', 'Electrons'), (0, 'p', 'Holes')):
        side = x['conduction' if i else 'valence']
        text = tail({k: v[s] for k, v in pairs.items()})
        if side.get('masses') and max(side['masses']) > 1.02 * min(side['masses']):
            text += ('; ' if text else '') + 'at the edge ' + ', '.join(_two(m) for m in side['masses'])
        if side['valleys'] > 1:
            text += ('; ' if text else '') + f'{side["valleys"]} equal valleys'
        I.append(
            item(
                f'{name}: mass that sets the mobility',
                float(f'{pairs[next(iter(here))][s]:.2g}'),
                'm_e',
                (text or 'Lighter carriers move faster') + ', at 300 K',
                'transport',
            )
        )
    I.append(
        item(
            'Carriers without doping, 300 K',
            float(f'{out["intrinsic"]:.2g}'),
            area,
            f'with the {"measured gap" if gap else "gap of this run"}, {b.gap:.2f} eV',
        )
    )
    note = ''
    if not b.height:
        m = main['mobility']
        note = f'For every {FS:g} fs between two collisions an electron gets a mobility of {_two(m["n"])} cm²/Vs and a hole {_two(m["p"])}.'
    return [{'id': 'transport', 'title': 'How electrons and holes move', 'items': I, 'note': note}]


def _two(v):
    """Short numbers for sentences: 0.189 -> '0.19', 62.4 -> '62', 1240 -> '1240'."""
    return f'{v:.0f}' if abs(v) >= 20 else f'{v:.2g}'


def headline(x):
    """The answer in a few words, for lists."""
    first = next(iter(x['directions']))
    if x['metal']:
        return (
            f'plasma energy {x["plasma"][first]:.1f} eV'
            if x.get('plasma')
            else f'Seebeck {x["seebeck"][first]:.0f} uV/K'
        )
    m = x['mass'][first]
    return f'mass of electrons {_two(m["n"])}, of holes {_two(m["p"])}'


def trust(job, r, extra, add):
    x, y = r.get('transport'), extra.get('transport')
    if not (x and y):
        return
    miss, fitted = 1000 * x['miss'], 1000 * x.get('fitted', 0)
    if job['engine'] != 'builtin':  # that engine has a line of its own on how it finds the bands
        add(
            'ok' if miss < 150 and fitted < 10 else 'warn',
            'Bands between the k-points',
            f'Computed from the states at the nearest k-point, not interpolated. Carried a whole step further, to a k-point whose energies are known, they are off by {miss:.0f} meV at most. '
            'The results never go farther than half a step, where the error is about ten times smaller.'
            + (f' Another {fitted:.0f} meV come from a fit of the projectors.' if fitted >= 10 else ''),
        )
    f = M.functional_of(job['params'])
    kept = sum(sum(p['dos']) for p in x['parts'][:1]) * x['step'] / HARTREE
    if not x['metal']:
        lost = x['electrons'] - x['below'] - kept
        add(
            'ok' if abs(lost) < 0.01 else 'warn',
            'Number of electrons',
            f'The filled bands add up to {x["electrons"] - lost:.3f} electrons; the cell has {x["electrons"]:g}.',
        )
        if x['gap'] < 0.4 and not (f.get('hybrid') or f['id'] == 'TB09'):
            add(
                'warn',
                'Small gap',
                f'{job["params"]["functional"]} gives a gap of {x["gap"]:.2f} eV. Bands on both sides of a small gap repel each other and become light, so a gap that is too small also makes the masses too small. TB09 gives better gaps and somewhat too large masses: run both and take them as limits.',
            )
        if y['gap_origin'] == 'measured' and abs(y['gap'] - x['gap']) > 0.05:
            add(
                'info',
                'Corrected gap',
                f'The number of carriers uses the measured gap of {y["gap"]:.2f} eV in place of {x["gap"]:.2f} eV. The bands keep the shapes of {job["params"]["functional"]}.',
            )
    elif not y['sheet']:
        w = y['wiedemann']
        add(
            'ok' if abs(w - 1) < 0.1 else 'info',
            'Heat and charge (Wiedemann-Franz)',
            f'The electrons carry {w:.2f} times the heat that the law of Wiedemann and Franz expects. Metals stay close to 1 when the bands are smooth near the Fermi level.',
        )
    add(
        'info',
        'What the bands do not tell',
        'The time between collisions. The page takes one number for it, or estimates it from textbook formulas for semiconductors. Masses, plasma energy and carrier numbers do not depend on it; '
        + (
            'the Seebeck coefficient of a metal does, and in some metals (copper, lithium) even its sign.'
            if x['metal']
            else 'conductivity and mobility are proportional to it, and the Seebeck coefficient depends on it weakly.'
        ),
    )


def tables(r, row, T, extra):
    x = r.get('transport')
    if not x or 'transport' not in extra:
        return
    b = Bands(x, extra['transport']['gap'])
    unit = 'cm2' if b.height else 'cm3'
    text = [f'energy_eV,states_per_eV_{unit},v2_dos_xx_S_per_s_eV,v2_dos_yy,v2_dos_zz']
    for e, dos, v2 in b.parts:
        n = 10  # 5 meV
        m = len(e) // n * n
        mean = lambda y: y[..., :m].reshape(*y.shape[:-1], -1, n).mean(axis=-1)  # noqa: B023, E731
        text += [row(*v) for v in zip(mean(e), mean(dos), *mean(v2))]
    T['transport_spectrum'] = '\n'.join(text)
    text = [
        f'direction,temperature_K,doping_{unit},level_eV,electrons_{unit},holes_{unit},seebeck_uV_K,sigma_over_tau_{"S" if b.height else "S_cm"}_per_fs,mass_n,mass_p'
    ]
    signs = (
        [0.0]
        if b.metal
        else [s * n for s in (1, -1) for n in ((1e12, 1e13) if b.height else (1e16, 1e18, 1e20))]
    )
    for k, d in directions(x).items():
        for t in (100, 200, 300, 400, 600, 800):
            for doping in signs:
                v = numbers(b, t, doping, {'tau': 1.0}, d)
                if v:
                    m = v.get('mass') or {}
                    text.append(
                        row(
                            k or 'all',
                            t,
                            doping,
                            v['mu'],
                            v['n'],
                            v['p'],
                            v['seebeck'],
                            v['sigma'],
                            m.get('n'),
                            m.get('p'),
                        )
                    )
    T['transport'] = '\n'.join(text)


def constants(extra):
    """What the lifetime estimate can take from another run of the same material."""
    out = {}
    ir, el, o = extra.get('infrared'), extra.get('elastic'), extra.get('optics')
    if ir:
        out['eps_0'] = float(np.trace(np.array(ir['eps0'])) / 3)
        out['eps_inf'] = float(np.trace(np.array(ir['eps_inf'])) / 3)
        lo = max(max(v) for v in ir['LO_meV'])
        if out['eps_0'] > 1.005 * out['eps_inf']:
            out['phonon'] = float(lo)
    elif o:
        out['eps_inf'] = float(np.mean([d['eps_inf'] for d in o['dirs'].values()]))
    if el and el.get('K'):
        out['stiffness'] = float(el['K'] + 4 / 3 * el['G'])
    elif el and el.get('longitudinal_GPa'):
        # a layer: of its cell, empty space included, like the density of states
        out['stiffness'] = el['longitudinal_GPa']
    return out
