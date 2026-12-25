"""Norm-conserving pseudopotentials from UPF files, version 2, transformed to momentum space the way Quantum ESPRESSO does it.

A pseudopotential replaces the nucleus and the inner electrons of an atom. It has a local part V(r) that every electron feels, and a few projectors
beta_i(r) Y_lm that act on s, p, d and f electrons separately. A fully relativistic file has projectors of its own for the total angular momenta
j = l + 1/2 and j = l - 1/2: that is the spin-orbit coupling. Everything here is in Hartree and bohr; the files use Rydberg."""

import re

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.spatial.transform import Rotation
from scipy.special import erf, spherical_jn

REACH = 10.0  # bohr: beyond this the local part is a pure Coulomb tail (the value of Quantum ESPRESSO)
FINE = 0.02  # 1/bohr: spacing of the tables in momentum space


def simpson(weights):
    """Simpson weights on a mesh whose steps are `weights`. With an even number of points the last interval gets the rule of Quantum ESPRESSO 7.6."""
    n = len(weights)
    w = np.full(n, 2 / 3)
    w[1::2] = 4 / 3
    w[0] = 1 / 3
    if n % 2:
        w[-1] = 1 / 3
    else:
        w[-3:] = 5 / 4, 1, 5 / 12
    return w * weights


class Pseudo:
    """One file: charge `z`, projectors with their angular momenta `l` (and `j`, if the file is fully relativistic), strengths `D`, and tables of all
    parts in momentum space."""

    def __init__(self, path):
        with open(path, encoding='utf-8', errors='replace') as f:
            text = f.read()
        head = dict(re.findall(r'(\w+)\s*=\s*"([^"]*)"', re.search(r'<PP_HEADER(.*?)>', text, re.S)[1]))
        yes = lambda k: head.get(k, 'F').strip().lower().strip('.') in ('t', 'true')  # noqa: E731
        if head.get('pseudo_type', '').strip() not in ('NC', 'SL') or yes('is_ultrasoft') or yes('is_paw'):
            raise ValueError(f'{path} is not a norm-conserving pseudopotential')
        self.path, self.element = path, head['element'].strip()
        self.functional = ' '.join(head.get('functional', '').split()).upper()
        self.z, self.spin_orbit = float(head['z_valence']), yes('has_so')
        self.r, self.dr = self._numbers(text, 'PP_R'), self._numbers(text, 'PP_RAB')
        self.local = self._numbers(text, 'PP_LOCAL') / 2
        self.rho = self._numbers(text, 'PP_RHOATOM')
        self.core = self._numbers(text, 'PP_NLCC') if yes('core_correction') else None
        self.beta, self.l, cut = [], [], 0
        for _, head_, body in re.findall(r'<PP_BETA\.(\d+)\s(.*?)>(.*?)</PP_BETA\.\1>', text, re.S):
            a = dict(re.findall(r'(\w+)\s*=\s*"([^"]*)"', head_))
            self.beta.append(np.array(body.split(), float))
            self.l.append(int(a['angular_momentum']))
            cut = max(cut, int(a.get('cutoff_radius_index') or len(self.r)))
        total = dict(re.findall(r'<PP_RELBETA\.(\d+)[^>]*?jjj="\s*([\d.]+)', text))
        self.j = [float(total[str(i + 1)]) for i in range(len(self.beta))] if self.spin_orbit else None
        n = len(self.beta)
        self.D = self._numbers(text, 'PP_DIJ').reshape(n, n) / 2 if n else np.zeros((0, 0))
        self.cut = cut
        far = np.flatnonzero(self.r > REACH)
        self.mesh = far[0] + 1 if len(far) else len(self.r)
        self.mesh -= (self.mesh + 1) % 2
        self.tables = {}
        self.orbitals = self._orbitals(text)

    def _orbitals(self, text):
        """[(name such as '3D', l, electrons, r R(r))] of the states of the free atom. Those with j = l + 1/2 and j = l - 1/2 become one, their average."""
        found = {}
        for number, head, body in re.findall(r'<PP_CHI\.(\d+)\s(.*?)>(.*?)</PP_CHI\.\1>', text, re.S):
            a = dict(re.findall(r'(\w+)\s*=\s*"([^"]*)"', head))
            l, count, name = int(a['l']), float(a['occupation']), a['label'].strip().upper()
            if count < 0:  # not a bound state
                continue
            share = 1.0
            if self.spin_orbit:
                j = float(re.search(rf'<PP_RELWFC\.{number}\s[^>]*?jchi="\s*([\d.]+)', text)[1])
                share = (l + 1 if j > l else l) / (2 * l + 1)
            _, _, n, f = found.get(name, (name, l, 0.0, 0.0))
            found[name] = name, l, n + count, f + share * np.array(body.split(), float)
        return list(found.values())

    def orbital(self, i, q):
        """int r^2 R(r) j_l(qr) dr of a state of the free atom."""
        _, l, _, f = self.orbitals[i]
        return self._table(f'orbital{i}', lambda x: self._transform(f * self.r, l, x, self.mesh), q)

    @staticmethod
    def _numbers(text, tag):
        return np.array(re.search(rf'<{tag}[\s>][^>]*?>?([^<>]*)</{tag}>', text, re.S)[1].split(), float)

    def _transform(self, f, l, q, n):
        """int f(r) j_l(qr) dr over the first n points of the mesh."""
        w = f[:n] * simpson(self.dr[:n])
        out = np.empty(len(q))
        for i in range(0, len(q), 512):
            out[i : i + 512] = spherical_jn(l, q[i : i + 512, None] * self.r[:n]) @ w
        return out

    def _table(self, name, f, q):
        """f(q) from a cubic spline through exact values, made once and extended when larger momenta are asked for. Several threads may ask at once:
        each one uses the table that it has checked or made itself."""
        top = float(np.max(q, initial=0))
        table = self.tables.get(name)
        if table is None or table.x[-1] < top + 2 * FINE:
            x = np.arange(0, top * 1.05 + 5 * FINE, FINE)
            table = self.tables[name] = CubicSpline(x, f(x))
        return table(q)

    def projector(self, i, q):
        """int r^2 beta_i(r) j_l(qr) dr."""
        return self._table(
            f'beta{i}', lambda x: self._transform(self.beta[i] * self.r, self.l[i], x, self.cut), q
        )

    def strengths(self, l, spinor=False):
        """The matrix between the projectors of angular momentum l of one atom, in the order [m, projector], or [spin, m, projector] for spinors.

        A state with j = l + 1/2 is picked out by (l + 1 + L.s) / (2l + 1), one with j = l - 1/2 by (l - L.s) / (2l + 1), s being the Pauli
        matrices. Without spinors L.s averages to nothing, and what is left is the potential without spin-orbit coupling."""
        mine = [i for i, x in enumerate(self.l) if x == l]
        D = self.D[np.ix_(mine, mine)]
        if self.j is None:
            return np.kron(np.eye((2 if spinor else 1) * (2 * l + 1)), D)
        upper = np.array([self.j[i] > l for i in mine])
        both = [(D * np.outer(upper, upper), l + 1, 1), (D * np.outer(~upper, ~upper), l, -1)]
        if not spinor:
            return np.kron(np.eye(2 * l + 1), sum(w * d for d, w, _ in both) / (2 * l + 1))
        one, turn = np.eye(2 * (2 * l + 1)), spin_orbit(l)
        return sum(np.kron(w * one + sign * turn, d) for d, w, sign in both) / (2 * l + 1)

    def local_at(self, q):
        """4 pi int r^2 V(r) j_0(qr) dr for the momenta q (1/bohr). At q = 0 the part that the Coulomb tail -z/r leaves."""
        n, r, z = self.mesh, self.r, self.z
        zero = q < 1e-8
        k = np.where(zero, 1.0, q)
        short = (r * self.local + z * erf(r)) * r
        out = self._table('local', lambda x: self._transform(short, 0, x, n), k)
        out -= z * np.exp(-(k**2) / 4) / k**2
        if zero.any():
            out[zero] = ((r * self.local + z) * r)[:n] @ simpson(self.dr[:n])
        return 4 * np.pi * out

    def density_at(self, q):
        """Charge of the free atom."""
        return self._table('density', lambda x: self._transform(self.rho, 0, x, self.mesh), q)

    def core_at(self, q):
        """Charge of the inner electrons that the exchange-correlation energy still sees."""
        f = 4 * np.pi * self.core * self.r**2
        return self._table('core', lambda x: self._transform(f, 0, x, self.mesh), q)

    def core_kinetic_at(self, q):
        """Kinetic energy of the inner electrons at each point, for functionals that depend on it. The files do not hold it. Its lower bound
        |grad n|^2 / 8n takes the place: then the sum over all electrons obeys the same bound, on which these functionals rely."""
        n = np.maximum(self.core, 1e-30)
        bound = np.gradient(self.core, self.r) ** 2 / (8 * n)
        f = 4 * np.pi * np.where(self.core > 1e-12, bound, 0) * self.r**2
        return self._table('kinetic', lambda x: self._transform(f, 0, x, self.mesh), q)


def spin_orbit(l):
    """L.s between the real spherical harmonics of harmonics() with spin up and down, in the order [spin, m]; s are the Pauli matrices."""
    m = np.arange(-l, l + 1)
    up = np.diag(np.sqrt(l * (l + 1) - m[:-1] * (m[:-1] + 1)), -1)  # raises m by one
    L = np.array([(up + up.T) / 2, (up - up.T) / 2j, np.diag(m)])
    real = np.zeros(
        (2 * l + 1, 2 * l + 1), complex
    )  # the real functions out of those with the phase exp(i m phi)
    real[0, l] = 1
    for n in range(1, l + 1):
        real[2 * n - 1, [l + n, l - n]] = np.array([(-1) ** n, 1]) / np.sqrt(2)
        real[2 * n, [l + n, l - n]] = np.array([(-1) ** n, -1]) / (1j * np.sqrt(2))
    pauli = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
    return sum(np.kron(s, real.conj() @ x @ real.T) for s, x in zip(pauli, L))


def spin_turn(R):
    """What a rotation or a rotation with inversion [3, 3] (Cartesian) does to a spinor: exp(-i angle axis.sigma / 2), [2, 2]."""
    R = R * np.sign(np.linalg.det(R))
    turn = Rotation.from_matrix(R).as_rotvec()
    angle = np.linalg.norm(turn)
    x, y, z = turn / angle if angle > 1e-9 else np.zeros(3)
    sigma = np.array([[z, x - 1j * y], [x + 1j * y, -z]])
    return np.cos(angle / 2) * np.eye(2) - 1j * np.sin(angle / 2) * sigma


def harmonics(l, v):
    """Real spherical harmonics [m, vector] of the vectors v (any length; the zero vector counts as pointing along z)."""
    r = np.linalg.norm(v, axis=1)
    x, y, z = np.divide(v, r[:, None], out=np.tile([0.0, 0.0, 1.0], (len(v), 1)), where=r[:, None] > 1e-10).T
    c = 1 / np.sqrt(4 * np.pi)
    if l == 0:
        return np.full((1, len(v)), c)
    if l == 1:
        return np.sqrt(3) * c * np.array([z, x, y])
    if l == 2:
        s = np.sqrt(15) * c
        return np.array(
            [s / np.sqrt(12) * (3 * z * z - 1), s * z * x, s * z * y, s / 2 * (x * x - y * y), s * x * y]
        )
    if l == 3:
        a, b, d, e = np.sqrt([7 / 4, 21 / 8, 105 / 4, 35 / 8]) * c
        return np.array(
            [
                a * z * (5 * z * z - 3),
                b * x * (5 * z * z - 1),
                b * y * (5 * z * z - 1),
                d * z * (x * x - y * y),
                2 * d * x * y * z,
                e * x * (x * x - 3 * y * y),
                e * y * (3 * x * x - y * y),
            ]
        )
    raise ValueError(f'angular momentum {l}')
