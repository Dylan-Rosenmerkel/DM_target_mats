"""Plasmons: the electrons of a solid swinging together against the ions.

A peak of the energy loss Im(-1/eps) is a plasmon only where the real part of eps passes through zero from below: there the electrons keep their
own field going without help from outside. Peaks without such a zero are electrons lifted one by one. This module decides which of the two a peak is,
follows the plasmon to larger momenta until it breaks up into single electron-hole pairs, and derives from the same eps

    the surface plasmon       Im[-2 / (eps + m)]                   flat surface next to a medium with dielectric constant m
    a small sphere            Im[(eps - m) / (eps + 2 m)]          dipole resonance of a particle much smaller than the wavelength of light
    a single layer            Im[-1 / (1 + 2 pi q F(q d) a(w))]    a: polarisability of the layer per area, d: thickness, F: spread()

and it tells whether dark matter of the halo can excite the plasmon: to give up the energy E, a particle of speed v must also hand over a
momentum of at least E / v.

Energies in eV, momenta in 1/A."""

import math

import numpy as np

from . import structures as S

COULOMB = 14.3996448  # e^2 / (4 pi eps0), eV A
H2_M = 7.61996424  # hbar^2 / m_e, eV A^2
HBARC = 1973.269804  # eV A
HBAR = 0.6582119569  # eV fs
C_CM = 2.99792458e10  # cm/s
CLEAR = 2.0  # energy over width of a peak that stands out
STEEP = 40.0  # eV A
WALL = 3.3  # A: how far the electrons of a layer reach beyond its outermost nuclei, both sides together; graphite, BN and MoS2 are stacked so
SMOOTH = 0.3  # eV: total broadening of the lines, so that single transitions of a coarse grid do not pass for peaks; at most 3 % of the energy


# ---------------------------------------------------------------- the dielectric function behind a loss function
def inverse(w, loss, broaden=0.0):
    """1/eps from Im(-1/eps) with the relation of Kramers and Kronig. loss: [..., energy], linear between the energies w and zero above the last.
    broaden (eV): evaluate this far above the real axis, which adds a Lorentzian of that half width to every line; one number, or one per energy."""
    w, loss = np.asarray(w, float), np.asarray(loss, float)
    broaden = np.broadcast_to(broaden, w.shape)
    any_ = bool(broaden.any())
    above = np.maximum(broaden, 1e-9) if any_ else np.zeros(len(w))
    step, out = np.diff(w), np.empty(loss.shape, complex)
    for i in range(0, len(w), 256):  # in blocks: energies times energies would fill the memory on a fine grid
        c = (w + 1j * above)[i : i + 256, None]
        weight = np.zeros((len(c), len(w)), complex)  # the integral is a weighted sum over the loss
        for z in (c, -c):  # the resonant and the anti-resonant half
            d = w[None] - z
            d = np.where(np.abs(d) < 1e-12, 1.0, d)  # the logarithms of the two sides of a point cancel
            log = np.diff(np.log(d) if any_ else np.log(np.abs(d)), axis=1)
            right = 1 + (z - w[None, :-1]) / step * log  # weight of the upper end of every interval
            weight[:, 1:] += right
            weight[:, :-1] += log - right
        out[..., i : i + 256] = 1 - loss @ (weight if any_ else weight.real).T / math.pi
    return out if any_ else out.real - 1j * loss


def zeros(w, eps):
    """Energies at which the real part of eps passes through zero from below."""
    x = np.asarray(eps).real
    i = np.flatnonzero((x[:-1] < 0) & (x[1:] >= 0))
    return w[i] - x[i] * (w[i + 1] - w[i]) / (x[i + 1] - x[i])


# ---------------------------------------------------------------- peaks
def summit(w, y, i):
    """Energy and height of the peak near grid point i, from the parabola through three points."""
    if not 0 < i < len(w) - 1:
        return float(w[i]), float(y[i])
    a, b, c = np.polyfit(w[i - 1 : i + 2] - w[i], y[i - 1 : i + 2], 2)
    x = -b / (2 * a) if a < 0 else 0.0
    if not w[i - 1] - w[i] <= x <= w[i + 1] - w[i]:
        x = 0.0
    return float(w[i] + x), float(a * x * x + b * x + c)


def width(w, y, i):
    """Full width at half height of the peak at grid point i. A side that rises again before it has fallen to one half does not count: twice the
    other side stands for both. None when neither side falls to one half."""
    _, top = summit(w, y, i)
    peak = summit(w, y, i)[0]
    sides = []
    for d in (-1, 1):
        j, low = i, y[i]
        while 0 <= j + d < len(w) and y[j + d] > top / 2 and y[j + d] <= 1.1 * low:
            j += d
            low = min(low, y[j])
        k = j + d
        if 0 <= k < len(w) and y[k] <= top / 2:
            x = w[j] + (top / 2 - y[j]) * (w[k] - w[j]) / (y[k] - y[j])
            sides.append(abs(x - peak))
    return sum(sides) * (2 / len(sides)) if sides else None


def peaks(w, y, least=0.05):
    """Grid points of the local maxima above 1 meV that rise at least `least` of the highest one above their surroundings."""
    from .response import _peaks

    return [i for i, _, _ in _peaks(w, y, least) if w[i] > 1e-3]


def judge(w, inv, i, eta):
    """The loss peak at grid point i: {E, height, width, zero, eps2, plasmon}. eta: broadening of the lines (one number, or one per
    energy), which adds twice itself to the width."""
    loss, eps = -np.imag(inv), 1 / np.asarray(inv)
    E, height = summit(w, loss, i)
    eta = float(np.interp(E, w, np.broadcast_to(eta, len(w))))
    G = width(w, loss, i)
    G = None if G is None else max(G - 2 * eta, 0.0)
    near = zeros(w, eps)
    near = near[np.abs(near - E) < max(G or 0.25 * E, min(4 * eta, 0.5 * E))]
    zero = float(near[np.argmin(np.abs(near - E))]) if len(near) else None
    return {
        'E': E,
        'height': height,
        'width': G,
        'zero': zero,
        'eps2': float(np.interp(E, w, eps.imag)),
        'plasmon': zero is not None,
    }


# ---------------------------------------------------------------- the plasmon at growing momentum
def follow(w, q, inv, eta, slope=0.0):
    """The main peak at each momentum. q ascending, 1/A; inv: 1/eps [momentum, energy]. slope: eV A by which the peak of a layer may climb with the
    momentum, faster than in a crystal. -> [judge() with 'q'], ends where the peak is lost."""
    out, last = [], None
    for x, y in zip(q, inv):
        loss = -np.imag(y)
        found = peaks(w, loss, 0.03)
        if not found:
            break
        if last is None:
            i = max(found, key=lambda i: loss[i])
        else:
            room = max(
                3.0 * H2_M * abs(x**2 - last['q'] ** 2),
                0.1 * last['E'],
                8 * float(np.mean(eta)),
                slope * (x - last['q']),
            )
            near = [i for i in found if abs(w[i] - last['E']) < room]
            if not near:
                break
            i = max(near, key=lambda i: loss[i])
        last = dict(judge(w, y, i, eta), q=float(x))
        out.append(last)
    return out


def dispersion(rows):
    """E(q) = E0 + A (hbar q)^2 / m through the momenta at which the plasmon exists: (E0, A), or None with fewer than three of them. Without the
    one at rest, which in a metal is an integral over the Fermi surface of its own and the last to settle with the k-points."""
    x = [(r['q'], r['E']) for r in rows if r['plasmon'] and r['q'] > 0]
    if len(x) < 3:
        return None
    q, E = np.array(x).T
    A, E0 = np.polyfit(H2_M * q**2, E, 1)
    return float(E0), float(A)


def end(rows):
    """Where the plasmon breaks up: (last momentum at which eps still passes through zero, first one at which it does not); the second is None if
    it never ended. In an electron gas that is about a tenth beyond the point where it can decay into a single pair of electron and hole."""
    alive = [r['q'] for r in rows if r['plasmon']]
    if not alive:
        return None
    gone = [r['q'] for r in rows if not r['plasmon'] and r['q'] > alive[0]]
    first = min(gone) if gone else None
    return max(a for a in alive if first is None or a < first), first


# ---------------------------------------------------------------- other shapes
def surface(eps, medium=1.0, along=None):
    """Loss at a flat surface next to a medium; the peak lies where eps = -medium. eps: for the field across the surface, along: within it."""
    e = eps if along is None else np.sqrt(eps * along)
    e = np.where(np.imag(e) < 0, -e, e)  # the root that absorbs
    return np.imag(-2 / (e + medium))


def sphere(eps, medium=1.0):
    """Polarisability of a small sphere over its volume (times 4 pi / 3), imaginary part; the peak lies where eps = -2 medium."""
    return np.imag((eps - medium) / (eps + 2 * medium))


def spread(x):
    """How much weaker the charge of a layer acts on itself because it is spread over the thickness d. x = q d. It is 1 for waves much longer than d;
    for much shorter ones it falls as 2 / x, and the layer answers like a piece of a crystal."""
    x = np.asarray(x, float)
    u = np.where(x > 1e-4, x, 1.0)
    return np.where(x > 1e-4, 2 / u * (1 - (1 - np.exp(-u)) / u), 1 - x / 3)


def sheet(q, alpha, d=0.0):
    """1/eps of a single layer of thickness d (A) at momentum q [n] (1/A). alpha: polarisability per area (A) at every energy, complex.
    -> [q, energy]"""
    q = np.asarray(q, float)
    return 1 / (1 + 2 * math.pi * (q * spread(q * d))[:, None] * np.asarray(alpha)[None])


# ---------------------------------------------------------------- dark matter
def fastest():
    """Highest speed of halo dark matter in the laboratory, over the speed of light."""
    from dmtargets import constants as C

    return C.vE + C.vesc


def reach(E, last):
    """What it takes to excite a plasmon of energy E (eV) that exists up to the momentum `last` (1/A)."""
    v = fastest()
    return {
        'needs_keV': E / v / 1000,  # momentum that the fastest particle must hand over
        'lives_keV': last * HBARC / 1000,
        'speed': E / (last * HBARC),  # slowest particle that can excite it, over the speed of light
        'fastest': v,
        'possible': last * HBARC > E / v,
    }


def meets(E, k, mass=1.0):
    """Momentum (1/A) at which the plasmon of free carriers reaches the fastest single pair and starts to decay into it: E(q)^2 = E^2 + 3/5 (v q)^2
    against v q + q^2 / 2m. E: energy at rest, k: Fermi momentum. An electron gas like aluminium: 1.11, with the full response 1.29."""
    v, a = H2_M * k / mass, H2_M / (2 * mass)
    # (a^2) q^4 + (2 a v) q^3 + (2/5 v^2) q^2 - E^2 = 0 has one positive root
    q = np.roots([a * a, 2 * a * v, 0.4 * v * v, 0.0, -E * E])
    return float(max(x.real for x in q if abs(x.imag) < 1e-9 * abs(x)))


def free_end(E):
    """The same for free electrons as dense as their plasmon energy (eV) tells."""
    n = E**2 / (4 * math.pi * COULOMB * H2_M)
    return meets(E, (3 * math.pi**2 * n) ** (1 / 3))


# ---------------------------------------------------------------- a few free carriers: doped semiconductors
def doped(density, mass, eps_inf, transverse=None, longitudinal=None, mobility=None, valleys=1, sheet_q=None):
    """The plasmon of the free carriers in a doped semiconductor.

    density: 1/cm^3, or 1/cm^2 with sheet_q (momentum in 1/A) for a layer inside a crystal. mass: over the electron mass. transverse, longitudinal:
    energies of the polar vibration (meV); the plasmon and the vibration mix. mobility: cm^2/Vs, for the damping. valleys: equal pockets that share
    the carriers."""
    for name, v in (
        ('density', density),
        ('mass', mass),
        ('dielectric constant', eps_inf),
        ('number of valleys', valleys),
    ):
        if not v or v <= 0:
            raise ValueError(f'The {name} must be positive.')
    if sheet_q:
        n = density * 1e-16  # 1/A^2
        k = math.sqrt(2 * math.pi * n / valleys)
        bare = math.sqrt(2 * math.pi * COULOMB * H2_M * n * sheet_q / mass)
    else:
        n = density * 1e-24  # 1/A^3
        k = (3 * math.pi**2 * n / valleys) ** (1 / 3)
        bare = math.sqrt(4 * math.pi * COULOMB * H2_M * n / mass)
    screened = bare / math.sqrt(eps_inf)
    out = {
        'energy': 1000 * screened,
        'fermi': 1000 * H2_M * k**2 / (2 * mass),
        'speed': H2_M * k / mass / HBARC,
        'k': k,
    }
    if transverse or longitudinal:
        if not (transverse and longitudinal and longitudinal > transverse):
            raise ValueError(
                'Give both energies of the vibration, the longitudinal one larger than the transverse one.'
            )
        t, l, p = transverse / 1000, longitudinal / 1000, screened
        # zeros of eps(w) / eps_inf = (l^2 - w^2) / (t^2 - w^2) - p^2 / w^2
        half = (l * l + p * p) / 2
        root = math.sqrt(max(half * half - p * p * t * t, 0.0))
        out['mixed'] = [1000 * math.sqrt(max(half - root, 0.0)), 1000 * math.sqrt(half + root)]
    if mobility:
        out['width'] = 1000 * HBAR * 1e-15 / (mobility * 1e-4 * mass * 9.1093837015e-31 / 1.602176634e-19)
        out['clear'] = out['energy'] / out['width'] > CLEAR
    if not sheet_q:
        out['end'] = meets(screened, k, mass)
        out['reach'] = reach(screened, out['end'])
    return out


# ---------------------------------------------------------------- directions
def directions(at, most=2):
    """The shortest different directions in the crystal of momenta, all of them with most=None: [(steps along the reciprocal cell vectors, name)].
    A layer has those in its plane."""
    b = 2 * math.pi * np.linalg.inv(at.cell[:]).T
    flat = S.vacuum_axis(at)
    R = [np.linalg.inv(r).T for r in S.rotations(at)]  # how the symmetries act on reciprocal coordinates
    todo = [np.array(d) for d in np.ndindex(3, 3, 3)]
    todo = [d - 1 for d in todo if (d - 1).any() and (flat is None or d[flat] == 1)]
    todo.sort(key=lambda d: (round(float(np.linalg.norm(d @ b)), 5), -d.sum(), tuple(-d)))
    axes = conventional(at)
    found = []
    for d in todo:
        lines = {tuple(np.rint(r @ d).astype(int)) for r in R}
        if any(tuple(e) in lines for e, _ in found):
            continue
        # of the directions that symmetry makes equal, the one a crystallographer would write: 100 and not 001 or 0-10
        same = [(np.array(e), miller(axes, e)) for e in lines if flat is None or e[flat] == 0]
        e, v = max(same, key=lambda x: (min(x[1]) >= 0, tuple(x[1])))
        found.append((e, ''.join(f'{x}' if x >= 0 else f'{-x}\u0305' for x in v)))
        if len(found) == most:
            break
    return found


def conventional(at):
    """The vectors of the conventional cell over those of the given one: integers or simple fractions [3, 3]. A Hamiltonian that a person wrote keeps
    the cell it was written for."""
    if S.spglib is not None and 'axes' not in at.info:
        x = S.spglib.get_symmetry_dataset((at.cell[:], at.get_scaled_positions(), at.numbers), symprec=1e-3)
        if x is not None:
            return np.linalg.inv(x.transformation_matrix).T
    return np.eye(3)


def miller(axes, d):
    """Miller indices, in the conventional cell, of a direction given in steps along the reciprocal vectors of the cell."""
    v = axes @ np.asarray(d, float)
    v = v / np.abs(v[np.abs(v) > 1e-6]).min()
    return np.rint(v).astype(int) if np.abs(v - np.rint(v)).max() < 1e-3 else np.asarray(d)


# ---------------------------------------------------------------- what a run holds
def lines(job, r, folder):
    """Loss functions along straight lines of momentum: [{name, q [n] (1/A, ascending, from 0), w, loss {theory: [q, w]}}]. From a run made for
    plasmons, or from one that computed every momentum."""
    p = r.get('plasmon')
    if p and p.get('lines'):
        w = np.array(r['tddft']['w'])
        out = []
        for x in p['lines']:
            order = np.argsort(x['q'])
            loss = {k: np.array(v)[order] for k, v in x['loss'].items()}
            out.append(
                {'name': x['name'], 'step': x['step'], 'q': np.array(x['q'])[order], 'w': w, 'loss': loss}
            )
        return out
    from . import response

    if not response.tabled(r):
        return []
    t = response.table(folder)
    at = S.from_dict(job['structure'])
    b = 2 * math.pi * np.linalg.inv(at.cell[:]).T
    size, out = np.linalg.norm(t['q'], axis=1), []
    for d, label in directions(at):
        u = d @ b / np.linalg.norm(d @ b)
        along = np.abs(np.einsum('mab,nb,a->nm', t['ops'], t['q'], u)).max(
            axis=1
        )  # W(R q) = W(q) for every symmetry R
        k = np.flatnonzero((along > size * (1 - 1e-6)) & (size > 1e-6))
        k = k[np.argsort(size[k], kind='stable')]
        k = k[np.r_[True, np.diff(size[k]) > 1e-4]]
        if len(k) > 2:
            out.append(
                {
                    'name': label,
                    'step': d.tolist(),
                    'q': size[k],
                    'w': t['w'],
                    'loss': {n: v[k] for n, v in t['kernels'].items()},
                }
            )
    return out


def theory(names):
    """The kernel shown first: the local one is better than RPA at finite momentum."""
    return next((k for k in ('ALDA', 'RPA') if k in names), None)


def spectra(o):
    """1/eps at long wavelength for each direction of the field: (w, {direction: 1/eps})."""
    w = np.array(o['w'])
    return w, {a: 1 / (np.array(d['eps1']) + 1j * np.array(d['eps2'])) for a, d in o['directions'].items()}


def at_rest(at, X, step):
    """1/eps at long wavelength for a field along a direction (steps along the reciprocal cell vectors)."""
    u = np.linalg.solve(at.cell[:], np.asarray(step, float))
    u = u / np.linalg.norm(u)
    first = next(iter(X.values()))
    return 1 / sum(u[i] ** 2 / X.get(a, first) for i, a in enumerate('xyz'))


def smoothing(E, eta):
    """Broadening to add to a run (eV) at the energies E: a low peak keeps its shape next to a high one."""
    return np.maximum(0.0, np.minimum(SMOOTH, 0.03 * np.asarray(E)) - eta)


def analyse(job, r, folder, o):
    """Everything about the main loss peak of a run. o: the long-wavelength response, response.optics_of(r)."""
    at = S.from_dict(job['structure'])
    flat = S.vacuum_axis(at)
    eta = float((r.get('tddft') or {}).get('eta') or (job['params'].get('options') or {}).get('eta') or 0.1)
    w, X = spectra(o)
    if flat is not None:
        return layer(job, r, folder, w, X, flat, eta)
    more = smoothing(w, eta)
    out = {'directions': {}, 'lines': [], 'layer': False}
    for a, y in X.items():
        loss = np.maximum(-y.imag, 0)
        if not peaks(w, loss):
            continue
        z = inverse(w, loss, more) if more.any() else y
        found = peaks(w, -z.imag, 0.03)
        i = max(found, key=lambda i: -z.imag[i])
        main = judge(w, z, i, eta + more)
        apart = max(main['width'] or 0, 4 * eta)  # ripples of a coarse grid on the same peak do not count
        others = [judge(w, z, j, eta + more) for j in found if abs(w[j] - main['E']) > apart]
        out['directions'][a] = dict(main, others=others)
    if not out['directions']:
        return None
    main = max(out['directions'].values(), key=lambda x: x['height'])
    out.update(E=main['E'], plasmon=main['plasmon'], broadening=eta + float(smoothing(main['E'], eta)))
    for x in lines(job, r, folder):
        k, more = theory(x['loss']), smoothing(x['w'], eta)
        still = np.interp(x['w'], w, np.maximum(-at_rest(at, X, x['step']).imag, 0))
        table = np.concatenate([still[None], np.maximum(x['loss'][k], 0)])
        rows = follow(x['w'], np.r_[0.0, x['q']], inverse(x['w'], table, more), eta + more)
        fit = dispersion(rows)
        out['lines'].append(
            {
                'name': x['name'],
                'theory': k,
                'rows': rows,
                'fit': fit and {'E0': fit[0], 'A': fit[1]},
                'end': end(rows),
                'map': picture(x['w'], np.r_[0.0, x['q']], table, out['E']),
            }
        )
    ends = [x['end'] for x in out['lines'] if x['end'] and x['end'][1]]
    fits = [x['fit']['E0'] for x in out['lines'] if x['fit']]
    if fits and main['plasmon'] and (r.get('gap') or {}).get('metal'):
        # at rest the free electrons of a metal enter through an integral over the Fermi surface that needs far more k-points than the finite momenta
        out.update(E=float(np.mean(fits)), at_rest=main['E'])
    if main['plasmon']:
        # the first momentum at which it is gone: the most that the grid of the run allows
        last = max(e[1] for e in ends) if ends else free_end(out['E'])
        out['halo'] = dict(reach(out['E'], last), estimate=not ends)
    return out


def picture(w, q, loss, E):
    """The loss function over momentum and energy, thinned out for a drawing."""
    use = np.flatnonzero(w <= 3 * E)
    use = use[:: max(1, len(use) // 200)]
    high = np.sort(loss.max(axis=1))
    return {
        'q': np.round(q, 5).tolist(),
        'w': np.round(w[use], 4).tolist(),
        'z': np.round(loss[:, use], 4).tolist(),
        'max': float(1.3 * high[len(high) // 2]),  # sharp peaks at small momentum would leave the rest dark
    }


def layer(job, r, folder, w, X, flat, eta):
    """The same for a single layer, whose cell is mostly empty: its loss function depends on the momentum already at long wavelength."""
    at = S.from_dict(job['structure'])
    height = at.get_volume() / np.linalg.norm(np.cross(at.cell[flat - 1], at.cell[flat - 2]))
    inside = [a for i, a in enumerate('xyz') if a in X and abs(at.cell[flat][i]) < 1e-3 * height]
    if not inside:
        return None
    alpha = np.mean([height * (1 / X[a] - 1) / (4 * math.pi) for a in inside], axis=0)
    q = np.linspace(0.01, 0.1, 10)
    z = np.sort(at.get_scaled_positions(wrap=True)[:, flat])
    d = float(height * (1 - np.diff(np.r_[z, z[0] + 1]).max())) + WALL  # the cell without its empty part
    small = sheet(q, alpha, d)
    more = smoothing(w, eta)
    small = inverse(w, np.maximum(-small.imag, 0), more) if more.any() else small
    out = {
        'layer': True,
        'polarisability': float(alpha[0].real),
        'thickness': d,
        'lines': [],
        'directions': {},
    }
    start = follow(w, q, small, eta + more, STEEP)
    if not start:
        return None
    found = lines(job, r, folder) or [
        {'name': '', 'q': np.array([]), 'w': w, 'loss': {'RPA': np.zeros((0, len(w)))}}
    ]
    for x in found:
        k, own = theory(x['loss']), x['w']
        more, still = smoothing(own, eta), np.array([np.interp(own, w, y) for y in small])
        keep = x['q'] > q[-1]
        loss = np.maximum(x['loss'][k][keep], 0) * spread(x['q'][keep] * d)[:, None]
        y = inverse(own, loss, more) if keep.any() else np.zeros((0, len(own)))
        q_all, all_ = np.r_[q, x['q'][keep]], np.concatenate([still, y])
        rows = follow(own, q_all, all_, eta + more, STEEP)
        image = (
            picture(own, np.r_[0.0, q_all], np.concatenate([0 * all_[:1], all_]).imag * -1, start[-1]['E'])
            if keep.any()
            else None
        )
        out['lines'].append(
            {'name': x['name'], 'theory': k, 'rows': rows, 'fit': None, 'end': end(rows), 'map': image}
        )
    main, more = start[-1], smoothing(w, eta)
    others = [
        judge(w, small[-1], j, eta + more)
        for j in peaks(w, -small[-1].imag, 0.03)
        if abs(w[j] - main['E']) > max(main['width'] or 0, 4 * eta)
    ]
    out['directions'][''] = dict(main, others=others)
    out.update(E=main['E'], plasmon=main['plasmon'], small=float(q[-1]))
    out['broadening'] = eta + float(smoothing(main['E'], eta))
    return out


# ---------------------------------------------------------------- the page of a run
def highest(w, y):
    """Energy of the highest peak, or None."""
    found = peaks(w, y)
    return summit(w, y, max(found, key=lambda i: y[i]))[0] if found else None


def shapes(o, medium=1.0):
    """Loss spectra of the same material in other shapes: {w, medium, curves: [{shape, direction, y, peak}]}. The surface is perpendicular to z; its
    wave runs along x and has fields in both directions."""
    if not 1 <= medium <= 100:
        raise ValueError('The dielectric constant of the surroundings must lie between 1 (vacuum) and 100.')
    w, X = spectra(o)
    eps = {a: 1 / x for a, x in X.items()}
    # directions that answer alike are drawn once
    different = [
        a
        for i, a in enumerate(eps)
        if not any(np.allclose(X[a], X[b], rtol=0.02, atol=0.02) for b in list(eps)[:i])
    ]
    where = lambda a: a if len(different) > 1 else ''  # noqa: E731
    curves = [('crystal', where(a), -X[a].imag) for a in different]
    curves.append(('surface', '', surface(eps.get('z', eps[different[0]]), medium, eps.get('x'))))
    curves += [('sphere', where(a), sphere(eps[a], medium)) for a in different]
    return {
        'w': w.tolist(),
        'medium': medium,
        'curves': [
            {'shape': k, 'direction': a, 'y': np.round(y, 5).tolist(), 'peak': highest(w, y)}
            for k, a, y in curves
        ],
    }


def view(job, r, q):
    from . import response

    o = response.optics_of(r)
    if not o:
        raise ValueError('This run has no response yet.')
    return shapes(o, float(q.get('medium') or 1))


def _last(line):
    """Why nothing is said about the plasmon at larger momenta."""
    if line['map'] and line['rows'][-1]['q'] < line['map']['q'][-1] - 1e-6:
        return 'After that the peak is lost among others'
    return 'The last momentum computed'


def _name(x):
    return f'[{x["name"]}]' if x['name'] else 'in the plane'


def sections(job, r, folder, o, extra):
    from .analysis import item

    x = analyse(job, r, folder, o)
    if not x:
        return []
    extra['plasmon'] = x
    if x['layer']:
        return _layer(job, r, x, item)
    main = max(x['directions'].values(), key=lambda v: v['height'])
    x['shapes'] = shapes(o)
    each = {a: v['E'] for a, v in x['directions'].items()}
    varied = max(each.values()) - min(each.values()) > 0.02 * main['E']
    by = '. By direction: ' + ', '.join(f'{a} {v:.1f}' for a, v in each.items()) if varied else ''
    G = main['width']
    if not main['plasmon']:
        I = [
            item(
                'Highest loss peak',
                main['E'],
                'eV',
                'Not a plasmon: the real part of the dielectric function does not pass through zero there. These are electrons lifted one by one'
                + by,
                'plasmon',
            )
        ]
        return [{'id': 'plasmon', 'title': 'No plasmon at the main loss peak', 'items': I}]
    I = [
        item(
            'Plasmon energy',
            x['E'],
            'eV',
            f'Long waves. From the finite momenta, followed back to rest; computed directly at rest: {x["at_rest"]:.1f} eV'
            if 'at_rest' in x
            else f'The dielectric function passes through zero at {main["zero"]:.1f} eV, so the electrons swing on their own{by}',
            'plasmon',
        )
    ]
    if G:
        swings = main['E'] / G / (2 * math.pi)
        I.append(
            item(
                'Lives for',
                HBAR / G,
                'fs',
                f'{swings:.1f} swings; the line is {G:.2g} eV wide'
                + ('' if swings >= 1 else '. It dies away before it has swung once'),
            )
        )
    for a in x['lines']:
        if not a['end']:
            continue
        low, high = a['end']
        where = f'along {_name(a)}'
        if high:
            I.append(
                item(
                    f'Breaks up {where}',
                    (low + high) / 2,
                    '1/A',
                    f'Between {low * HBARC / 1000:.1f} and {high * HBARC / 1000:.1f} keV the zero of the dielectric function disappears: from there on the electrons are lifted one by one',
                    error=(high - low) / 2,
                )
            )
        elif low > 0:
            I.append(
                item(f'Lives {where} at least up to', low, '1/A', f'{low * HBARC / 1000:.1f} keV. {_last(a)}')
            )
    h = x['halo']
    lives = f'{h["lives_keV"]:.2g} keV'
    if h['estimate']:
        lives = f'about {lives} (estimate for free electrons; the question "Plasmons" computes it)'
    I.append(
        item(
            'Dark matter of the halo',
            'can excite it' if h['possible'] else 'cannot excite it',
            '',
            f'The fastest halo particles must hand over at least {h["needs_keV"]:.2g} keV of momentum for this energy; the plasmon exists up to {lives}. '
            f'It takes a speed of {h["speed"]:.2g} c, and the halo reaches {h["fastest"]:.2g} c',
        )
    )
    for c in x['shapes']['curves']:
        if c['shape'] != 'crystal' and c['peak']:
            label = 'At a flat surface' if c['shape'] == 'surface' else 'In a small sphere'
            note = (
                'Surface plasmon next to vacuum, long wavelength'
                if c['shape'] == 'surface'
                else 'Much smaller than the wavelength of light, in vacuum'
            )
            I.append(
                item(
                    label + (f', field along {c["direction"]}' if c['direction'] else ''),
                    c['peak'],
                    'eV',
                    note,
                )
            )
    out = {'id': 'plasmon', 'title': 'The plasmon: all outer electrons swinging together', 'items': I}
    rows = [[_name(a), a['fit']['E0'], a['fit']['A']] for a in x['lines'] if a['fit']]
    if rows:
        out['table'] = {
            'cols': ['Direction', 'Energy at rest (eV)', 'Dispersion A'],
            'rows': [[n, round(e, 2), round(a, 3)] for n, e, a in rows],
        }
        out['note'] = 'Dispersion: E(q) = E(0) + A (hbar q)^2 / m, fitted where the plasmon exists.'
    return [out]


def _layer(job, r, x, item):
    line = max(x['lines'], key=lambda a: len(a['rows']))
    at = [v for v in line['rows'] if v['q'] <= x['small'] + 1e-6]
    first, last = at[0], at[-1]
    title = 'The plasmon of a single layer' if x['plasmon'] else 'The main loss peak of a single layer'
    I = [
        item(
            'Plasmon energy at 0.1 per Angstrom' if x['plasmon'] else 'Loss peak at 0.1 per Angstrom',
            last['E'],
            'eV',
            f'It depends on the momentum: {first["E"]:.2f} eV at {first["q"]:.2g} per Angstrom. '
            + (
                'The field lines leave the layer, so long waves are held together only weakly'
                if x['plasmon']
                else 'Not a plasmon at small momentum: the dielectric function does not pass through zero, as in most layers that insulate'
            ),
            'plasmon',
        ),
    ]
    if not (r.get('gap') or {}).get('metal'):  # that of free electrons has no limit at rest
        I.append(
            item(
                'Polarisability of the layer',
                x['polarisability'],
                'A',
                'Per area. Up to about 0.1 per Angstrom it fixes the whole spectrum',
            )
        )
    for a in x['lines']:
        if a['end'] and a['name']:
            low, high = a['end']
            begins = min(v['q'] for v in a['rows'] if v['plasmon'])
            if not x['plasmon']:  # weak on long waves, strong enough for a plasmon only on shorter ones
                I.append(
                    item(
                        f'A plasmon along {_name(a)} from',
                        begins,
                        '1/A',
                        f'Up to {low:.2f} per Angstrom: there the dielectric function does pass through zero',
                    )
                )
                continue
            I.append(
                item(f'Breaks up along {_name(a)}', (low + high) / 2, '1/A', '', error=(high - low) / 2)
                if high
                else item(f'Lives along {_name(a)} at least up to', low, '1/A', _last(a))
            )
    return [{'id': 'plasmon', 'title': title, 'items': I}]


def headline(x):
    """The answer in a few words, for lists."""
    if not x['plasmon']:
        return f'loss peak {x["E"]:.1f} eV, not a plasmon'
    e = next((a['end'] for a in x['lines'] if a['end'] and a['end'][1]), None)
    return f'plasmon at {x["E"]:.1f} eV' + (f', breaks up near {sum(e) / 2:.1f} per Angstrom' if e else '')


def trust(job, r, extra, add):
    x = extra.get('plasmon')
    if not x or job['goal'] != 'plasmon':
        return
    if x['layer']:
        add(
            'info',
            'Two sources in one curve',
            'Below 0.1 per Angstrom the curve comes from the polarisability of the layer, above from the response at each momentum with the copies of the layer switched off. The layer counts as '
            f'{x["thickness"]:.1f} A thick; this matters for waves shorter than about {2 * math.pi * x["thickness"]:.0f} A.',
        )
        return
    k = min(job['params']['kpts'])
    steps = [len([v for v in a['rows'] if v['plasmon']]) for a in x['lines']]
    if steps:
        add(
            'ok' if min(steps) >= 4 else 'warn',
            'Momenta along the line',
            f'The plasmon was seen at {min(steps)} or more momenta in each direction.'
            + ('' if min(steps) >= 4 else ' That is few for a dispersion: use more k-points.'),
        )
    g = [a['fit']['E0'] for a in x['lines'] if a['fit']]
    if g:
        rest = x.get('at_rest', x['E'])
        d = max(abs(e - rest) for e in g)
        add(
            'ok' if d < 0.05 * x['E'] else 'warn',
            'Long and short waves agree',
            f'The curve through the finite momenta meets the plasmon at rest within {d:.2f} eV.'
            + (
                ''
                if d < 0.05 * x['E']
                else ' The one at rest hangs on an integral over the Fermi surface that this grid does not resolve. The surface and the sphere are '
                'made from it, so their energies are off by a similar share: use more k-points, or a smearing of 0.2 eV.'
                if 'at_rest' in x
                else f' With {k} k-points along a direction single transitions still show: use more of them.'
            ),
        )
    add(
        'info',
        'Width of the line',
        'Computed from the decay into single electron-hole pairs. Vibrations and collisions between electrons add to it in a real crystal, so measured lines are wider, most of all in simple metals.',
    )


def tables(row, T, extra):
    x = extra.get('plasmon')
    if not x:
        return
    text = [
        row(
            'direction',
            'momentum_1_A',
            'momentum_keV',
            'energy_eV',
            'width_eV',
            'height',
            'eps2_there',
            'is_plasmon',
        )
    ]
    for a in x['lines']:
        for v in a['rows']:
            text.append(
                row(
                    a['name'] or 'plane',
                    v['q'],
                    v['q'] * HBARC / 1000,
                    v['E'],
                    v['width'],
                    v['height'],
                    v['eps2'],
                    int(v['plasmon']),
                )
            )
    if len(text) > 1:
        T['plasmon_dispersion'] = '\n'.join(text)
    p = x.get('shapes')
    if p:
        text = [
            row('energy_eV', *['_'.join(filter(None, (c['shape'], c['direction']))) for c in p['curves']])
        ]
        T['plasmon_shapes'] = '\n'.join(text + [row(*v) for v in zip(p['w'], *[c['y'] for c in p['curves']])])
