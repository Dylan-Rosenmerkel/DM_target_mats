"""What neutrons see of a crystal: Bragg peaks, vibrations and spin waves, as a spectrometer measures them.

Everything follows from a finished run: the vibrations of a phonon run, or the moments and couplings of a run on magnetic order. The result is
the double differential cross section per cell, d2sigma / dOmega dE in barn / (sr meV), of

- one vibration, all nuclei together (coherent): |sum_d b_d exp(-W_d) Q.e_d / sqrt(M_d)|^2 hbar^2 / 2E (n + 1);
- each nucleus for itself (incoherent), and several vibrations at once, for which neighbours no longer interfere (incoherent approximation);
- one spin wave, from linear spin-wave theory of moments along one line, with the dipole factor and the form factor of the ion.

Energies are in meV, momenta in 1/A with the 2 pi, E > 0 means that the neutron loses energy. Not included: absorption, scattering twice in the
sample, and the shape of the instrument beyond an energy width."""

import base64
import itertools
import math
import os
import re
import threading

import numpy as np

from . import magnetic_order, magnetism, own_calculations
from . import structures as S
from .files import data
from .symmetries import spglib

NEUTRON = 2.072125  # hbar^2 / 2 m_n in meV A^2: E = NEUTRON k^2
RECOIL = 2.090080  # hbar^2 / 2 u in meV A^2
MAGNETIC = 2.695408  # gamma r_e / 2: fm for one Bohr magneton
BARN = 0.01  # barn in one fm^2
KB = 0.08617333262  # meV / K
SLOW = 0.02  # meV: slower vibrations are the crystal moving as a whole
FWHM = 2 * math.sqrt(2 * math.log(2))


# ---------------------------------------------------------------- nuclei and ions
def nuclei(symbols, isotopes=None):
    """b (complex, fm), incoherent and total cross section (barn) and mass (u) of every atom. isotopes: {symbol: mass number}."""
    table, rows = data('neutrons')['elements'], []
    for s in symbols:
        if s not in table:
            raise ValueError(f'The scattering length of {s} for neutrons is not known.')
        x, a = table[s], str((isotopes or {}).get(s) or '')
        if a:
            if a not in x['isotopes']:
                raise ValueError(
                    f'No scattering length for {s} with mass number {a}. Known: {", ".join(x["isotopes"])}.'
                )
            x = x['isotopes'][a]
        rows.append((x['b'] + 1j * x['bi'], x['inc'], x['coh'] + x['inc'], x['mass']))
    b, inc, total, mass = zip(*rows)
    return np.array(b), np.array(inc), np.array(total), np.array(mass)


def form_factor(symbol, charge, Q):
    """<j0>(Q) of a magnetic ion, and the charge that was used: the nearest one in the tables."""
    ions = data('neutrons')['ions'].get(symbol)
    if not ions:
        raise ValueError(f'No magnetic form factor for {symbol} in the tables.')
    c = min(ions, key=lambda k: (abs(int(k) - charge), int(k)))
    A, a, B, b, C, g, D = ions[c]
    s2 = (np.asarray(Q) / (4 * np.pi)) ** 2
    return A * np.exp(-a * s2) + B * np.exp(-b * s2) + C * np.exp(-g * s2) + D, int(c)


# ---------------------------------------------------------------- the crystal and its Bragg peaks
def usual_cell(at):
    """Vectors of the conventional cell in the orientation of this crystal, so that h k l mean what they mean in a paper."""
    if spglib is None:
        return np.array(at.cell[:])
    found = spglib.get_symmetry_dataset((at.cell[:], at.get_scaled_positions(), at.numbers), symprec=1e-3)
    if found is None:
        return np.array(at.cell[:])
    P = (
        found.transformation_matrix
        if hasattr(found, 'transformation_matrix')
        else found['transformation_matrix']
    )
    return np.linalg.inv(P).T @ at.cell[:]


def reciprocal(cell):
    return 2 * np.pi * np.linalg.inv(np.asarray(cell)).T


def lattice_points(rec, reach):
    """All G of a reciprocal lattice with 0 < |G| <= reach: indices and vectors."""
    n = [int(reach * np.linalg.norm(a) / (2 * np.pi)) + 1 for a in 2 * np.pi * np.linalg.inv(rec).T]
    H = np.stack(np.meshgrid(*[np.arange(-k, k + 1) for k in n], indexing='ij'), -1).reshape(-1, 3)
    G = H @ rec
    size = np.linalg.norm(G, axis=1)
    keep = (size > 1e-6) & (size <= reach)
    return H[keep], G[keep]


def name_of(h):
    return ' '.join(f'{round(float(x), 3) + 0.0:g}' for x in h)


def peaks(at, reach, b, swing=None, moments=None, axis=None, charge=2):
    """Bragg peaks up to |Q| = reach, those of equal |Q| together: [{Q, hkl, many, nuclear, magnetic}] in barn per cell, summed over the peaks.

    swing: mean square displacements [atom, 3, 3] in A^2. moments: Bohr magnetons, signed, along one line; axis: that line, or None if it is not
    known: then the average over all directions counts, as in a crystal with many domains."""
    rec = reciprocal(at.cell[:])
    H, G = lattice_points(rec, reach)
    if not len(H):
        return []
    wave = np.exp(1j * G @ at.positions.T)
    if swing is not None:
        wave = wave * np.exp(-0.5 * np.einsum('gi,aij,gj->ga', G, swing, G))
    nuclear = BARN * np.abs(wave @ b) ** 2
    size = np.linalg.norm(G, axis=1)
    magnetic = np.zeros(len(G))
    if moments is not None:
        f = np.zeros((len(G), len(at)))
        for s in {s for s, m in zip(at.symbols, moments) if m}:
            f[:, [i for i, x in enumerate(at.symbols) if x == s]] = form_factor(s, charge, size)[0][:, None]
        across = 2 / 3
        if axis is not None:
            u = np.asarray(axis, float) / np.linalg.norm(axis)
            across = 1 - (G @ u / size) ** 2
        magnetic = BARN * MAGNETIC**2 * np.abs((wave * f) @ np.asarray(moments, float)) ** 2 * across
    index = G @ np.linalg.inv(reciprocal(usual_cell(at)))
    out, order = [], np.argsort(size, kind='stable')
    for i in order:
        if not out or size[i] - out[-1]['Q'] > 1e-4 * size[i]:
            out.append({'Q': float(size[i]), 'nuclear': 0.0, 'magnetic': 0.0, 'members': []})
        out[-1]['nuclear'] += float(nuclear[i])
        out[-1]['magnetic'] += float(magnetic[i])
        out[-1]['members'].append((float(nuclear[i] + magnetic[i]), *np.round(index[i], 3) + 0.0))
    for (
        p
    ) in out:  # named after its strongest member, and among equals after the one with the fewest minus signs
        members = p.pop('members')
        p['many'] = len(members)
        top = max(x[0] for x in members)
        best = max(
            (x for x in members if x[0] >= top - 1e-6 * abs(top) - 1e-12), key=lambda x: (sum(x[1:]), *x[1:])
        )
        p['hkl'] = [float(x) for x in best[1:]]
    return out


# ---------------------------------------------------------------- vibrations
def first_zone(Q, rec):
    """Q = q + G with q the shortest choice; [n, 3] each."""
    f = Q @ np.linalg.inv(rec)
    near = np.round(f)[:, None, :] + np.array(list(itertools.product((-1, 0, 1), repeat=3)))
    rest = (f[:, None, :] - near) @ rec
    pick = np.linalg.norm(rest, axis=2).round(9).argmin(axis=1)
    at = np.arange(len(Q))
    return rest[at, pick], near[at, pick]


def symmetrised(at, U):
    """The average of a tensor on every atom [atom, 3, 3] over the symmetries of the crystal."""
    found = spglib and spglib.get_symmetry((at.cell[:], at.get_scaled_positions(), at.numbers), symprec=1e-3)
    if not found:
        return U
    cell, f, out = at.cell[:].T, at.get_scaled_positions(), np.zeros_like(U)
    for R, t in zip(found['rotations'], found['translations']):
        away = (f @ R.T + t)[:, None] - f[None]
        to = np.linalg.norm((away - np.round(away)) @ at.cell[:], axis=2).argmin(axis=1)
        C = cell @ R @ np.linalg.inv(cell)
        out[to] += C @ U @ C.T
    return out / len(found['rotations'])


class Vibrations:
    """The vibrations of a crystal, from phonopy, for given isotopes and a temperature (K)."""

    def __init__(self, phonon, temperature, isotopes=None):
        cell = phonon.primitive
        self.phonon, self.T = phonon, max(float(temperature), 1e-3)
        self.at = S.Atoms(cell.symbols, positions=cell.positions, cell=cell.cell, pbc=True)
        self.rec = reciprocal(cell.cell)
        self.b, self.inc, self.total, self.mass = nuclei(cell.symbols, isotopes)
        old = np.array(phonon.masses)
        for s in isotopes or {}:
            old[[x == s for x in cell.symbols]] = data('neutrons')['elements'][s]['isotopes'][
                str(isotopes[s])
            ]['mass']
        phonon.masses = old  # the strengths above are for the masses that move
        self.mass = old
        self.lock = threading.Lock()  # phonopy keeps the last answer inside
        self.swing, self.states = self._swing()

    def modes(self, q):
        """Energies [n, mode] and vectors [n, atom, 3, mode] at momenta q in the first zone; the phase of a vector refers to its atom."""
        ph = self.phonon
        with self.lock:
            ph.run_qpoints(q @ np.linalg.inv(self.rec), with_eigenvectors=True)
            e = np.array(ph.qpoints.frequencies) * 4.135667696
            v = np.array(ph.qpoints.eigenvectors)
        return e, v.reshape(len(q), len(self.at), 3, -1)

    def _swing(self):
        """Mean square displacements [atom, 3, 3] in A^2, and for the density of states (energies, share of every atom in every mode)."""
        n = 3 * len(self.at)
        size = np.linalg.norm(self.rec, axis=1)
        step = max(0.08, (size.prod() * n**3 / 2e9) ** (1 / 3))
        grid = [max(2, math.ceil(x / step)) for x in size]
        # half a step away from zero momentum, where the energies vanish
        f = np.stack(np.meshgrid(*[(np.arange(k) + 0.5) / k for k in grid], indexing='ij'), -1)
        E, V = self.modes(f.reshape(-1, 3) @ self.rec)
        if E.min() < -0.5:
            raise ValueError(
                'Some vibrations of this crystal have no real energy: the structure is not at a minimum. Relax it, or follow the soft vibration, before asking what neutrons see.'
            )
        E = np.maximum(E, SLOW)
        height = 1 / np.tanh(E / (2 * KB * self.T)) / E
        U = np.einsum('qaim,qajm,qm->aij', V, V.conj(), height).real / len(E)
        U = symmetrised(
            self.at, RECOIL / self.mass[:, None, None] * U
        )  # the shifted grid is not as symmetric
        return U, (E, (np.abs(V) ** 2).sum(axis=2))

    def one(self, Q):
        """Coherent scattering by one vibration: energies [n, mode] and strengths [n, mode] in barn / sr without the number of quanta."""
        q, G = first_zone(Q, self.rec)
        E, V = self.modes(q)
        damp = np.exp(-0.5 * np.einsum('qi,aij,qj->qa', Q, self.swing, Q))
        turn = np.exp(-1j * (G @ self.rec) @ self.at.positions.T)
        F = np.einsum('qa,qi,qaim->qm', self.b / np.sqrt(self.mass) * damp * turn, Q, V, optimize=True)
        still = E < SLOW
        E = np.where(still, SLOW, E)
        return E, np.where(still, 0, BARN * RECOIL * np.abs(F) ** 2 / E)

    def density(self, E, width):
        """Density of states of every atom [atom, len(E)] in 1/meV, each with the integral one, as wide as the instrument sees it."""
        e, share = self.states
        w = share.transpose(1, 0, 2).reshape(share.shape[1], -1) / (3 * len(e))
        step = E[1] - E[0]
        edges = np.append(E - step / 2, E[-1] + step / 2)
        g = np.array([np.histogram(e.ravel(), edges, weights=x)[0] for x in w]) / step
        return widened(g, step, width)


# ---------------------------------------------------------------- energies
def widened(z, step, width):
    """Along the last axis: a Gaussian of this full width at half maximum. What leaves the range is lost, as in a measurement."""
    s = width / FWHM / step
    if s < 0.3:
        return z
    n = int(4 * s) + 1
    g = np.exp(-0.5 * (np.arange(-n, n + 1) / s) ** 2)
    size = z.shape[-1] + 2 * n
    out = np.fft.irfft(np.fft.rfft(z, size) * np.fft.rfft(g / g.sum(), size), size)
    return out[..., n : n + z.shape[-1]]


def quanta(E, T):
    """n + 1 for losing the energy E > 0; for E < 0 the same expression gives -n, so that E (n + 1) is right on both sides."""
    x = np.clip(E / (KB * T), -700, 700)
    return 1 / -np.expm1(-x)


def spectrum(e, strength, T, E, width):
    """Lines at energies e > 0 [n, mode] on the energy axis E, on both sides of zero -> [n, len(E)] per meV."""
    step = E[1] - E[0]
    out = np.zeros((len(e), len(E) + 1))
    row = np.broadcast_to(np.arange(len(e))[:, None], e.shape)
    for sign in (1, -1):
        w = strength * quanta(e, T) if sign > 0 else strength * (quanta(e, T) - 1)
        x = (sign * e - E[0]) / step
        i = np.floor(x).astype(int)
        inside = (i >= 0) & (i < len(E))
        part = (x - i)[inside]  # shared by the two neighbours, so that a line does not jump with its energy
        np.add.at(out, (row[inside], i[inside]), w[inside] * (1 - part))
        np.add.at(out, (row[inside], i[inside] + 1), w[inside] * part)
    return widened(out[:, :-1] / step, step, width)


def own_scattering(vibrations, Q, E, width):
    """What nuclei scatter each for itself, for a powder: (one vibration at a time, several at once), [len(Q), len(E)].

    The cubic and incoherent approximations: every atom swings equally far in all directions, with the density of states of its own. The sum
    over any number of vibrations is exact within them: exp(R f(t)) with the recoil energy R = hbar^2 Q^2 / 2M."""
    v, T = vibrations, vibrations.T
    recoil = RECOIL * np.max(Q) ** 2 / v.mass.min()
    top = v.states[0].max()
    step = min(E[1] - E[0], top / 60)
    reach = max(6 * top, 3 * recoil + 12 * math.sqrt(recoil * max(top, 2 * KB * T)), 1.5 * np.abs(E).max())
    n = 2 ** math.ceil(math.log2(2 * reach / step))
    e = (np.arange(n) - n // 2) * step
    half = e[n // 2 :] + step / 2  # not at zero, where 1 / E has no value
    g = v.density(half, 0)
    single, several = np.zeros((len(Q), n)), np.zeros((len(Q), n))
    for a in range(len(v.at)):
        f = np.zeros(n)
        f[n // 2 :] = g[a] / half * quanta(half, T)
        f[: n // 2] = (g[a] / half * (quanta(half, T) - 1))[::-1]
        wave = np.fft.fft(np.fft.ifftshift(f)) * step * np.exp(-1j * np.pi * np.fft.fftfreq(n))
        for i, q in enumerate(Q):
            R = RECOIL * q**2 / v.mass[a]
            damp = np.exp(-R * wave[0].real)
            if v.inc[a]:
                single[i] += v.inc[a] / (4 * np.pi) * damp * R * f
            more = damp * (np.expm1(R * wave) - R * wave)
            several[i] += (
                v.total[a] / (4 * np.pi) * np.fft.fftshift(np.fft.ifft(more)).real.clip(min=0) / step
            )
    # bins of f lie half a step above e; those of the several are exact at e
    out = [
        np.array([np.interp(E, x, row) for row in widened(z, step, width)])
        for x, z in ((e + step / 2, single), (e, several))
    ]
    return out[0], out[1]


# ---------------------------------------------------------------- spin waves
class SpinWaves:
    """Spin waves of moments along one line, from the couplings of magnetism.Heisenberg.

    Small tilts x, y of the moments obey [x_a, y_a] = i s_a / S_a and cost the energy xi K xi / 2. With K = L L*, the waves are the eigenvectors of
    the Hermitian matrix i L* Omega L, and a mode v (v* K v = 1) of energy E adds E v v* (n + 1) to the correlations, for both signs of E."""

    def __init__(self, model, temperature, frame=None, charge=2):
        """frame: rows are the axis of the moments and the two directions across it to which model.pull belongs, or None: then the average
        over all directions counts, as in a crystal with many domains."""
        self.model, self.T, self.charge = model, max(float(temperature), 1e-3), charge
        self.rec = reciprocal(model.at.cell[:])
        self.frame = None if frame is None else np.asarray(frame, float)

    def one(self, Q):
        """Energies [n, mode] and strengths [n, mode] in barn / sr without the number of quanta, as Vibrations.one."""
        H, n = self.model, len(self.model.m)
        J = H.field(Q)
        base = np.diag(H.field(np.zeros(3)).real @ H.up * H.up) - J
        K = np.zeros((len(Q), 2 * n, 2 * n), complex)
        # a moment that may point anywhere costs nothing to turn: a hair of stiffness keeps that wave at a real energy
        soft = 1e-7 * max(1e-3, np.abs(J).max())
        for k, pull in enumerate(H.pull):
            K[:, k * n : (k + 1) * n, k * n : (k + 1) * n] = base + (2 * pull + soft) * np.eye(n)
        try:
            L = np.linalg.cholesky(K)
        except np.linalg.LinAlgError:
            raise ValueError(
                'With these couplings the arrangement of the moments is not the one of lowest energy, so it has no spin waves.'
            ) from None
        turn = np.zeros((2 * n, 2 * n))
        turn[:n, n:], turn[n:, :n] = np.diag(H.up / H.S), -np.diag(H.up / H.S)
        up = L.conj().transpose(0, 2, 1)
        E, u = np.linalg.eigh(1j * up @ turn @ L)
        v = np.linalg.solve(up, u)[:, :, n:]  # the upper half: energies above zero
        E = E[:, n:]
        size = np.linalg.norm(Q, axis=1)
        ions = {s: form_factor(s, self.charge, size)[0] for s in set(H.at.symbols)}
        weight = np.array([ions[s] * abs(m) for s, m in zip(H.at.symbols, H.m)]).T
        x = np.einsum('qa,qam->qm', weight, v[:, :n])
        y = np.einsum('qa,qam->qm', weight, v[:, n:])
        if self.frame is None:  # each transverse component counts by 1 - 1/3
            seen = 2 / 3 * (np.abs(x) ** 2 + np.abs(y) ** 2)
        else:
            _, a, b = self.frame
            hat = Q / np.maximum(size, 1e-9)[:, None]
            seen = (
                np.abs(x) ** 2 + np.abs(y) ** 2 - np.abs((hat @ a)[:, None] * x + (hat @ b)[:, None] * y) ** 2
            )
        E = E * 1000
        still = E < SLOW
        E = np.where(still, SLOW, E)
        return E, np.where(still, 0, BARN * MAGNETIC**2 * E / 1000 * seen)


# ---------------------------------------------------------------- what a spectrometer records
def directions(n, which=0):
    """n directions spread evenly over the sphere: a golden spiral around an axis that is different for every `which`, and along no axis of a
    crystal, where the spiral would show as rings."""
    i = np.arange(n) + 0.5
    z, phi = 1 - 2 * i / n, np.pi * (1 + 5**0.5) * i
    r = np.sqrt(1 - z**2)
    turn = np.linalg.qr(np.random.default_rng(which).normal(size=(3, 3)))[0]
    return np.stack([r * np.cos(phi), r * np.sin(phi), z], axis=1) @ turn


def powder(waves, Q, E, width, points=30000, slot=0.0):
    """The average over all orientations of the crystal, [len(Q), len(E)], with `points` momenta in all. Small |Q| need fewer of them.
    slot: every row is the average over |Q| within this width, as in a detector (1/A)."""
    share = np.asarray(Q, float)
    many = np.maximum(12, points * share / share.sum()).astype(int)
    out = []
    for i, (q, n) in enumerate(zip(Q, many)):
        # the same line falls on other places in the next row, so that the directions do not show as a pattern
        sizes = q + slot * ((np.arange(n) * 0.7548776662466927) % 1 - 0.5)
        e, s = waves.one(sizes[:, None] * directions(n, i))
        out.append(spectrum(e.reshape(1, -1), s.reshape(1, -1) / n, waves.T, E, width)[0])
    return np.array(out)


def reachable(Q, E, incoming, angles=(3, 140)):
    """k_f / k_i where a detector between these scattering angles (degrees) sees the pair (Q, E), else 0: [len(Q), len(E)]."""
    Q, E = np.asarray(Q)[:, None], np.asarray(E)[None, :]
    ki = math.sqrt(incoming / NEUTRON)
    kf = np.sqrt(np.maximum(incoming - E, 0) / NEUTRON)
    low, high = (
        np.sqrt(np.maximum(ki**2 + kf**2 - 2 * ki * kf * math.cos(math.radians(t)), 0)) for t in angles
    )
    return np.where((incoming > E) & (low <= Q) & (high >= Q), kf / ki, 0.0)


# ---------------------------------------------------------------- a finished run
_KEPT = {}  # what the last few pages asked for; working it out again takes longer than drawing it
_LOCK = threading.Lock()


def kept(folder, name, more, make):
    """The answer of make(), from memory if the file of the run is still the same."""
    key = (folder, name, os.path.getmtime(os.path.join(folder, name)), *more)
    with _LOCK:
        if key in _KEPT:
            return _KEPT[key]
    x = make()
    with _LOCK:
        while len(_KEPT) > 7:
            del _KEPT[next(iter(_KEPT))]
        _KEPT[key] = x
    return x


def magnet(r, folder):
    """(the arrangement of moments that came out lowest, all that the run computed) of a run of Magnetic order."""
    m = r.get('magnetic')
    if m:
        a, L = kept(
            folder,
            'results.json',
            ('order',),
            lambda: (magnetic_order.arrangement(m), magnetic_order.arrangements(m)),
        )
    if not m or not a:
        raise ValueError('No arrangement of moments was found in this run.')
    return a, L


def subject(job, r, folder, q=None):
    """The object with one(Q) that the run gives, at the temperature and for the isotopes of the request, and the crystal it belongs to."""
    q = q or {}
    T = float(q.get('T') or 0) or (300.0 if job['goal'] != 'magnetic' else 5.0)
    if job['goal'] == 'magnetic':
        a, _ = magnet(r, folder)
        if not a['model']:
            raise ValueError(
                'This run gives no spin waves: it needs at least two arrangements that kept their moments, and couplings that make the best one stable.'
            )
        frame = None if q.get('domains') else a['frame']
        return SpinWaves(a['model'], T, frame, int(q.get('charge') or 2)), a['atoms']
    path = os.path.join(folder, 'phonopy.yaml')
    if not os.path.exists(path):
        raise ValueError('This run has no vibrations.')
    isotopes = {k: int(v) for k, v in (q.get('isotopes') or {}).items() if v}

    def make():
        import phonopy

        ph = phonopy.load(path, log_level=0, primitive_matrix='P', symmetrize_fc=False)
        return Vibrations(ph, T, isotopes)

    x = kept(folder, 'phonopy.yaml', (T, *sorted(isotopes.items())), make)
    return x, x.at


def top_of(waves):
    """The highest energy of the waves, meV."""
    n = directions(200) * 0.5 * np.linalg.norm(waves.rec, axis=1).max()
    return float(max(waves.one(n * s)[0].max() for s in (0.3, 0.7, 1.0)))


def zones(waves, at, moments=None, reach=6.0, most=12):
    """Bragg peaks around which waves are bright: strongest |F|^2 Q^2 for vibrations, strongest magnetic peak for spin waves."""
    if moments is None:
        L = peaks(at, reach, waves.b, waves.swing)
        for p in L:
            p['weight'] = p['nuclear'] * p['Q'] ** 2
    else:
        L = peaks(
            at,
            reach,
            np.zeros(len(at)),
            None,
            moments,
            None if waves.frame is None else waves.frame[0],
            waves.charge,
        )
        for p in L:
            p['weight'] = p['magnetic']
    best = max((p['weight'] for p in L), default=0)
    L = sorted((p for p in L if p['weight'] > 0.02 * best), key=lambda p: -p['weight'])[:most]
    return [{'hkl': name_of(p['hkl']), 'Q': p['Q'], 'share': p['weight'] / best} for p in L]


def way(waves, at, q, points=320):
    """The momenta of a map: {Q, x, ticks}. Either the usual path of the band structure, moved to a Bragg peak (q['zone'], as h k l), or through
    points that the user gave (q['path'], such as "2 0 0, 3 0 0, 3 1 0")."""
    rec = reciprocal(usual_cell(at))

    def read(text):
        v = [float(x) for x in re.findall(r'-?\d+(?:\.\d+)?', text)]
        if len(v) != 3:
            raise ValueError(
                f'"{text.strip()}" is not a point: three numbers h k l are needed, such as 2 0 0.'
            )
        return np.array(v)

    if (q.get('path') or '').strip():
        P = [read(t) for t in re.split(r'[,;\n]', q['path']) if t.strip()]
        if len(P) < 2:
            raise ValueError('A path needs two points or more, separated by commas.')
        C = np.array(P) @ rec
        long = np.linalg.norm(np.diff(C, axis=0), axis=1)
        if long.min() < 1e-6:
            raise ValueError('Two points of the path that follow each other are the same.')
        x = np.concatenate([[0], np.cumsum(long)])
        s = np.linspace(0, x[-1], points)
        Q = np.array([np.interp(s, x, C[:, k]) for k in range(3)]).T
        return {'Q': Q, 'x': s, 'ticks': [[float(a), name_of(p)] for a, p in zip(x, P)]}
    crystal = at if isinstance(waves, Vibrations) else magnetism.smallest(at, np.zeros(len(at)))[0]
    path = crystal.cell.bandpath(**S.path_options(crystal), npoints=points)
    x, X, names = path.get_linear_kpoint_axis()
    centre = read(q.get('zone') or '0 0 0') @ rec
    return {
        'Q': 2 * np.pi * path.cartesian_kpts() + centre,
        'x': 2 * np.pi * x,
        'ticks': [[float(2 * np.pi * v), n] for v, n in zip(X, names)],
    }


def packed(z):
    """Numbers z >= 0 as 65534 sqrt(z / max), None as 65535: two bytes each, base64. Faint waves next to a Bragg peak keep their digits."""
    top = float(np.nanmax(z)) if np.isfinite(z).any() else 0.0
    n = np.where(
        np.isfinite(z), np.rint(65534 * np.sqrt(np.maximum(np.nan_to_num(z), 0) / (top or 1))), 65535
    ).astype('<u2')
    return {'max': top, 'shape': list(z.shape), 'data': base64.b64encode(n.tobytes()).decode()}


def energies(waves, q):
    """The energy axis (meV) and the energy width of the instrument."""
    top = float(q.get('top') or 0) or 1.08 * top_of(waves)
    incoming = float(q.get('incoming') or 0)
    width = float(q.get('width') or 0) or 0.03 * (incoming or 1.5 * top)
    low = -min(top, 5 * KB * waves.T) if q.get('gain') else 0.0
    step = max(width / 8, (top - low) / 700)
    return np.arange(math.floor(low / step), math.ceil(top / step) + 1) * step, width


def angles_of(q):
    """The smallest and the largest scattering angle that has a detector, in degrees."""
    low, high = (float(x) for x in q.get('angles') or (3, 140))
    if not 0 <= low < high <= 180:
        raise ValueError('The angles of the detectors lie between 0 and 180 degrees, the smallest first.')
    return low, high


def measured(z, Q, E, q):
    """With an incoming energy: times k_f / k_i, and None where no detector looks."""
    if not q.get('incoming'):
        return z
    share = reachable(Q, E, float(q['incoming']), angles_of(q))
    return np.where(share > 0, z * share, np.nan)


def crystal_map(waves, at, q):
    """The intensity of a single crystal along a path through momentum space."""
    p = way(waves, at, q)
    E, width = energies(waves, q)
    e, s = waves.one(p['Q'])
    z = spectrum(e, s, waves.T, E, width)
    size = np.linalg.norm(p['Q'], axis=1)
    if q.get('own') and isinstance(waves, Vibrations):
        few = np.linspace(size.min(), size.max(), 40)
        both = sum(own_scattering(waves, few, E, width))
        i = np.clip(np.searchsorted(few, size) - 1, 0, 38)
        u = ((size - few[i]) / max(few[1] - few[0], 1e-9))[:, None]
        z = z + (1 - u) * both[i] + u * both[i + 1]
    return {
        'x': np.round(p['x'], 5).tolist(),
        'ticks': p['ticks'],
        'Q': np.round(size, 4).tolist(),
        'hkl': np.round(p['Q'] @ np.linalg.inv(reciprocal(usual_cell(at))), 4).tolist(),
        'lines': np.round(e, 3).tolist() if e.shape[1] <= 60 else None,
        'E': {'from': float(E[0]), 'step': float(E[1] - E[0]), 'n': len(E)},
        'width': width,
        'z': packed(measured(z, size, E, q)),
    }


def powder_map(waves, at, q):
    """The intensity of a powder over |Q| and energy."""
    E, width = energies(waves, q)
    far = 10.0 if isinstance(waves, Vibrations) else 5.0
    if q.get('incoming'):  # as far as the last detector sees
        k = math.sqrt(float(q['incoming']) / NEUTRON)
        far = min(1.5 * far, 2.1 * k * math.sin(math.radians(angles_of(q)[1] / 2)))
    far = float(q.get('reach') or 0) or far
    n = waves.one(np.zeros((1, 3)) + 0.1)[0].shape[1]
    points = int(min(200000, 6e9 / (n + 3) ** 3, 8e5 / n))  # a few seconds at most
    rows = min(110, max(40, points // 60))
    Q = (np.arange(rows) + 0.5) * far / rows
    z = powder(waves, Q, E, width, points, far / rows)
    if q.get('own') and isinstance(waves, Vibrations):
        z = z + sum(own_scattering(waves, Q, E, width))
    return {
        'x': np.round(Q, 5).tolist(),
        'Q': np.round(Q, 5).tolist(),
        'E': {'from': float(E[0]), 'step': float(E[1] - E[0]), 'n': len(E)},
        'width': width,
        'directions': points,
        'z': packed(measured(z, Q, E, q)),
    }


def pattern(at, wavelength=1.5406, tmax=120.0, swing=None, moments=None, axis=None, charge=2, isotopes=None):
    """A powder pattern with neutrons of this wavelength (A): [{tt, d, Q, hkl, nuclear, magnetic}], the strongest peak 100. tt: the angle 2 theta.
    Peaks are |F|^2 / (sin^2 theta cos theta), summed over the planes of the same spacing."""
    b = nuclei(at.get_chemical_symbols(), isotopes)[0]
    L = peaks(at, 4 * np.pi / wavelength * math.sin(math.radians(tmax / 2)), b, swing, moments, axis, charge)
    for p in L:
        s = p['Q'] * wavelength / (4 * np.pi)
        p.update(
            tt=2 * math.degrees(math.asin(s)), d=2 * np.pi / p['Q'], hkl=name_of(p['hkl']), mult=p.pop('many')
        )
        for k in ('nuclear', 'magnetic'):
            p[k] /= s**2 * math.sqrt(1 - s**2)
    top = max((p['nuclear'] + p['magnetic'] for p in L), default=0) or 1
    for p in L:
        p['nuclear'], p['magnetic'] = 100 * p['nuclear'] / top, 100 * p['magnetic'] / top
    return [p for p in L if p['nuclear'] + p['magnetic'] > 0.02]


def diffraction(job, r, folder, q):
    """The powder pattern of a finished run, with the swing of its atoms or the arrangement of its moments. For a magnet also what the other
    arrangements that were computed would add, so that one can see which peaks tell them apart."""
    how = {'wavelength': float(q.get('wavelength') or 1.5406), 'tmax': float(q.get('tmax') or 120)}
    if not 0.2 <= how['wavelength'] <= 20:
        raise ValueError('Wavelengths between 0.2 and 20 Å make sense here.')
    how['isotopes'] = {k: int(v) for k, v in (q.get('isotopes') or {}).items() if v}
    if job['goal'] != 'magnetic':
        waves, at = subject(job, r, folder, q)
        return {'peaks': pattern(at, swing=waves.swing, **how)}
    how['charge'] = int(q.get('charge') or 2)
    a, others = magnet(r, folder)
    axis = a['frame'][0] if a['frame'] and not q.get('domains') else None
    others = [
        {'name': name, 'peaks': pattern(at, moments=moments, axis=None, **how)}
        for name, at, moments in others
    ]
    return {'peaks': pattern(a['atoms'], moments=a['moments'], axis=axis, **how), 'others': others}


def offer(job, r, folder):
    """What the page needs to know before anything is asked."""
    waves = at = a = None
    if job['goal'] == 'magnetic':
        a, _ = magnet(r, folder)
        at = a['atoms']
    try:
        waves, at = subject(job, r, folder)
    except ValueError as e:
        if not a:
            raise
        why = str(e)
    table = data('neutrons')
    kinds = list(dict.fromkeys(at.get_chemical_symbols()))
    nuclei(kinds)  # says which one is not known
    return {
        'waves': bool(waves),
        'why': None if waves else why,
        'magnetic': bool(a),
        'T': waves.T if waves else 5.0,
        'order_T': (a['T'] or {}).get('spherical') if a else None,
        'axis': bool(a and a['frame']),
        'ions': {s: sorted(map(int, table['ions'][s])) for s in kinds if a and s in table['ions']},
        'top': top_of(waves) if waves else None,
        'zones': zones(waves, at, a['moments'] if a else None) if waves else [],
        'nuclei': [{'symbol': s, **table['elements'][s]} for s in kinds],
        'swing': {
            s: float(np.mean([np.trace(u) / 3 for u, x in zip(waves.swing, at.symbols) if x == s]))
            for s in kinds
        }
        if waves and not a
        else None,
    }


def runs():
    """The finished runs that neutrons can look at, newest first."""
    return sorted(
        (x for what in ('phonons', 'magnetic') for x in own_calculations.fitting([what])),
        key=lambda x: -x['created'],
    )


KINDS = {'crystal': crystal_map, 'powder': powder_map}


def ask(job, r, folder, q):
    """{kind: 'crystal', 'powder' or 'diffraction', T (K), isotopes {symbol: A}, incoming, width, top (meV), angles [low, high], gain, own,
    zone, path, reach (1/A), charge, domains, wavelength (A), tmax} -> what the page draws."""
    if q['kind'] == 'diffraction':
        return diffraction(job, r, folder, q)
    if q['kind'] not in KINDS:
        raise ValueError(f'"{q["kind"]}" is not one of {", ".join(KINDS)}, diffraction.')
    return KINDS[q['kind']](*subject(job, r, folder, q), q)
