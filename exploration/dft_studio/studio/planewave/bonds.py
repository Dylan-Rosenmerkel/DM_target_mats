"""How stiff a crystal or a molecule is, guessed from its bonds, and a way to rest that starts from this guess.

A relaxation follows the forces, but how far to go depends on how the forces change along the way. BFGS finds that out step by step. ASE lets it start
with the same stiffness, 70 eV/A^2, in every direction. A bond between two carbon atoms is about that stiff; turning a molecule or shifting a layer costs
almost nothing, and most of the steps go into learning so. Here the search starts from a guess for every bond:

    k = 28 eV/A^2 (1.54 A / r)^2.5 s        r: length of the bond, s: electron pairs in it

28 eV/A^2 and 1.54 A belong to the C-C bond of diamond and ethane; the power is that from C-C to Si-Si. s is Pauling's rule: an atom shares its valence
among its neighbours, and the atom with less to give decides. C has 4 electrons, so s = 1 in diamond, 4/3 in graphene, 2 in CO2; Na in rock salt gives
each of its six bonds 1/6. Bonds of hydrogen are softer by 0.45. Compared with textbook force constants (eV/A^2; crystals: from C11):
N2 195 (143), CO2 114 (97), C=C 53 (60), C-C 28 (28), O-H 41 (48), C-H 30 (31), Si-O 25 (37), Si-Si 9.7 (9.5), MgO 4.3 (3.9), Cu 2.0 (1.8), Al 1.5 (1.3),
NaCl 1.0 (0.9), KCl 0.8 (0.8). Bulk moduli that follow, measured ones in brackets, GPa: diamond 434 (442), Ni 180 (180), Fe 162 (170), Cu 126 (140),
MgO 120 (160), Si 101 (98), Al 85 (76), LiF 76 (67), GaAs 67 (75), NaCl 24 (24); less good: W 116 (310), Na 13 (6).

The guess only sets the length of the first steps: the end is where the forces vanish. Model stiffnesses for relaxations go back to
Lindh et al., Chem. Phys. Lett. 241, 423 (1995).

Needs numpy and scipy only. The built-in engine uses it directly, the jobs of GPAW through engines/downhill.py."""

import numpy as np
from scipy import sparse
from scipy.linalg import cho_factor, cho_solve, expm, expm_frechet

STIFF, LENGTH, POWER = 28.0, 1.54, 2.5  # eV/A^2, A
HYDROGEN = 0.45  # for every hydrogen atom of a bond
ANGLE = 0.1  # stiffness of the angles between bonds, compared with the bonds; an atom with more than six angles, as in diamond, shares it among them
FLAT = 0.2  # the same for an atom that leaves the plane or line of its neighbours
BOUND = 1.25  # sums of the covalent radii: the longest bonds
VALENCE = {  # electrons for bonds; all others have 3
    0: 'He Ne Ar Kr Xe Rn',
    1: 'H Li Na K Rb Cs Fr F Cl Br I At',
    2: 'Be Mg Ca Sr Ba Ra Zn Cd Hg O S Se Te Po',
    4: 'C Si Ge Sn Pb Ti Zr Hf V Nb Ta Cr Mo W Mn Tc Re Fe Ru Os Co Rh Ir Ni Pd Pt',
}
VALENCE = {name: n for n, names in VALENCE.items() for name in names.split()}
OUTER = {
    'N': 5,
    'P': 5,
    'As': 5,
    'Sb': 5,
    'S': 6,
    'Se': 6,
    'Te': 6,
    'Cl': 7,
    'Br': 7,
    'I': 7,
}  # with oxygen or fluorine all of them bond
# covalent radii, A (Cordero et al., Dalton Trans. 2832 (2008))
RADIUS = """
H 0.31 He 0.28 Li 1.28 Be 0.96 B 0.84 C 0.76 N 0.71 O 0.66 F 0.57 Ne 0.58 Na 1.66 Mg 1.41 Al 1.21 Si 1.11 P 1.07 S 1.05 Cl 1.02 Ar 1.06 K
2.03 Ca 1.76 Sc 1.70 Ti 1.60 V 1.53 Cr 1.39 Mn 1.39 Fe 1.32 Co 1.26 Ni 1.24 Cu 1.32 Zn 1.22 Ga 1.22 Ge 1.20 As 1.19 Se 1.20 Br 1.20 Kr 1.16
Rb 2.20 Sr 1.95 Y 1.90 Zr 1.75 Nb 1.64 Mo 1.54 Tc 1.47 Ru 1.46 Rh 1.42 Pd 1.39 Ag 1.45 Cd 1.44 In 1.42 Sn 1.39 Sb 1.39 Te 1.38 I 1.39 Xe
1.40 Cs 2.44 Ba 2.15 La 2.07 Ce 2.04 Pr 2.03 Nd 2.01 Pm 1.99 Sm 1.98 Eu 1.98 Gd 1.96 Tb 1.94 Dy 1.92 Ho 1.92 Er 1.89 Tm 1.90 Yb 1.87 Lu 1.87
Hf 1.75 Ta 1.70 W 1.62 Re 1.51 Os 1.44 Ir 1.41 Pt 1.36 Au 1.36 Hg 1.32 Tl 1.45 Pb 1.46 Bi 1.48 Po 1.40 At 1.50 Rn 1.50 Fr 2.60 Ra 2.21 Ac
2.15 Th 2.06 Pa 2.00 U 1.96 Np 1.90 Pu 1.87 Am 1.80 Cm 1.69"""
RADIUS = dict(zip(RADIUS.split()[::2], map(float, RADIUS.split()[1::2])))
NONMETAL = set('H He B C N O F Ne Si P S Cl Ar Ge As Se Br Kr Te I Xe At Rn'.split())
LEAST = 0.5  # eV/A^2, for what no bond holds
SLACK = 0.05  # eV/A^2, how firmly a curved step keeps to the straight one
CELL = 2.0  # eV, the same for the shape of the cell, for each atom: about 30 GPa
START, FARTHEST = 0.2, 0.4  # A: how far an atom may go in the first step, and ever
ACROSS = 5.0  # A: a strain of the cell counts as the way of an atom this far out
SOFTEST = 0.1  # below this part of the expected stiffness, a direction may turn out to curve down
MEMORY = 60  # steps whose corrections are kept


class Bonds:
    """The springs of a crystal or molecule. Each has a coordinate and a stiffness (eV/A^2). There are three kinds:
    lengths of the bonds;
    angles between two bonds of an atom: the cosine times the mean length of the two;
    heights of an atom above its neighbours where these lie in a plane or on a line with it. Neither lengths nor angles feel such a move (graphene, CO2).
    None of them changes when a part of the crystal turns as a whole.

    With `cell`, nine more directions stand for the strain of the cell times that length, in the order of ASE's FrechetCellFilter. learn() corrects the
    springs by what a step has shown."""

    def __init__(self, atoms, cell=None):
        self.atoms, self.cell = atoms, cell  # an ASE Atoms, or a Places
        self.steps = []  # what learn() was told
        self.free = np.ones(3 * len(atoms))
        for fixed in getattr(atoms, 'constraints', ()):
            if type(fixed).__name__ == 'FixAtoms':
                self.free.reshape(-1, 3)[fixed.index] = 0
        self.i, self.j, self.copy = bonds = found(atoms)  # every bond twice, from each of its atoms
        d = self.vectors()
        r = np.linalg.norm(d, axis=1)
        share = shares(atoms, *bonds[:2])
        soft = np.where(np.array(list(atoms.symbols)) == 'H', HYDROGEN, 1.0)
        k = (
            STIFF
            * (LENGTH / r) ** POWER
            * np.minimum(share[self.i], share[self.j])
            * soft[self.i]
            * soft[self.j]
        )
        p, q, hold, flat = [], [], [], []
        for centre in range(len(atoms)):
            own = np.flatnonzero(self.i == centre)
            a, b = np.triu_indices(len(own), 1)
            p.append(own[a])
            q.append(own[b])
            hold.append(ANGLE * np.sqrt(k[own[a]] * k[own[b]]) * min(1, 6 / max(1, len(a))))
            if (part := middle(d[own])) is not None:
                flat.append((own, part, FLAT * k[own].mean()))
        self.p, self.q = np.concatenate(p), np.concatenate(q)
        self.mean = np.sqrt(r[self.p] * r[self.q])
        heights = sparse.lil_matrix((len(flat), len(r)))
        for row, (own, part, _) in enumerate(flat):
            heights[row, own] = part
        self.heights = heights.tocsr()
        self.k = np.concatenate([k / 2, *hold, np.repeat([x[2] for x in flat], 3)])

    def vectors(self):
        """From i to j, as the atoms are now, [bond, 3]."""
        at = self.atoms
        return at.positions[self.j] - at.positions[self.i] + self.copy @ at.cell[:]

    def values(self, d):
        """The coordinates of the springs for these vectors, A."""
        r = np.linalg.norm(d, axis=1)
        n = d / r[:, None]
        angles = self.mean * (n[self.p] * n[self.q]).sum(axis=1)
        return np.concatenate([r, angles, (self.heights @ d).ravel()])

    def slopes(self, d):
        """How the coordinates change with the vectors, [spring, 3 bonds]."""
        r, m, a = np.linalg.norm(d, axis=1), len(d), len(self.p)
        n = d / r[:, None]
        lengths = sparse.csr_matrix((n.ravel(), np.arange(3 * m), 3 * np.arange(m + 1)), (m, 3 * m))
        first, second = n[self.p], n[self.q]
        cosine = (first * second).sum(axis=1)[:, None]
        by = np.hstack(
            [
                self.mean[:, None] * (second - cosine * first) / r[self.p, None],
                self.mean[:, None] * (first - cosine * second) / r[self.q, None],
            ]
        )
        where = np.hstack([3 * self.p[:, None] + np.arange(3), 3 * self.q[:, None] + np.arange(3)])
        angles = sparse.csr_matrix((by.ravel(), where.ravel(), 6 * np.arange(a + 1)), (a, 3 * m))
        return sparse.vstack([lengths, angles, sparse.kron(self.heights, np.eye(3))]).tocsr()

    def moves(self, d):
        """How the vectors change with the positions (and the strain), [3 bonds, 3 N (+ 9)]. Turning the whole crystal does nothing."""
        m, N, one = len(d), len(self.atoms), np.ones(len(d))
        pair = np.arange(m)
        ends = sparse.csr_matrix((one, (pair, self.j)), (m, N)) - sparse.csr_matrix(
            (one, (pair, self.i)), (m, N)
        )
        out = sparse.kron(ends, np.eye(3)) @ sparse.diags(self.free)
        if self.cell is None:
            return out.tocsr()
        unit = np.eye(3)
        strain = np.einsum('ac,pd->pacd', unit, d) + np.einsum('ad,pc->pacd', unit, d)
        return sparse.hstack([out, sparse.csr_matrix(strain.reshape(3 * m, 9) / (2 * self.cell))]).tocsr()

    def least(self):
        """The stiffness of every direction without any spring."""
        N = len(self.atoms)
        return np.concatenate(
            [np.full(3 * N, LEAST), [] if self.cell is None else np.full(9, CELL * N / self.cell**2)]
        )

    def guess(self, d):
        """The springs with the vectors d: how the coordinates change with the directions, and the second derivatives of the energy, eV/A^2."""
        G = self.slopes(d) @ self.moves(d)
        return G, (G.T @ sparse.diags(self.k) @ G).toarray() + np.diag(self.least())

    def learn(self, start, move, before, after):
        """A step `move` from the vectors `start` to the present ones changed the slope of the energy (eV/A) from `before` to `after`. The springs explain a
        part of that: the pull that a bond had at the start turned with the bond, and grew with its length. The rest is kept, together with what the move
        and the rest mean for the springs. Returned: by how much stiffness(), as it was last asked for, had missed `after`."""
        d = self.vectors()
        G, S = self.guess(start)
        strain = np.linalg.solve(S, before)
        pull = self.k * (G @ strain + self.values(d) - self.values(start))
        rest = after - (self.slopes(d) @ self.moves(d)).T @ pull - self.least() * (strain + move)
        half = (start + d) / 2
        G = self.slopes(half) @ self.moves(half)
        self.steps = [*self.steps, (move, rest, G @ move, G @ rest)][-MEMORY:]
        return rest - self.learned @ move

    def stiffness(self):
        """Second derivatives of the energy, eV/A^2, corrected by the steps so far. What was learned turns with the bonds: a move that only turned a bond
        still does so."""
        G, springs = self.guess(self.vectors())
        H, solve, pull = springs, cho_factor(springs), G.T @ sparse.diags(self.k)
        for move, rest, *meant in self.steps:
            now, left = (v - cho_solve(solve, pull @ (G @ v - m)) for v, m in zip((move, rest), meant))
            if now @ now > 0.25 * move @ move:
                H = corrected(H, now, left + springs @ now)
        self.learned = H - springs
        return H

    def straighten(self, start, turns=6, held=()):
        """Move the atoms until every spring has the value that a step, which began with the vectors `start`, meant to first order. Straight steps along
        a turn stretch the bonds; this takes the stretch out, by a fit that needs no DFT. held: atoms that stay where they are."""
        at = self.atoms
        meant = self.values(start) + self.slopes(start) @ (self.vectors() - start).ravel()
        goal = at.positions.copy()
        for _ in range(turns):
            d = self.vectors()
            off = meant - self.values(d)
            if not len(off) or abs(off).max() < 1e-4:
                return
            G = (self.slopes(d) @ self.moves(d)[:, : at.positions.size]).tolil()
            G[:, coordinates(held)] = 0
            G = G.tocsr()
            force = G.T @ (self.k * off) + SLACK * self.free * (goal - at.positions).ravel()
            hold = (G.T @ sparse.diags(self.k) @ G).toarray() + SLACK * np.eye(force.size)
            at.set_positions(at.positions + np.linalg.solve(hold, force).reshape(-1, 3))


def close(places, cell, periodic, reach):
    """All pairs of atoms nearer than `reach`: atom i, atom j, the repetition of the cell in which j lies, and the distance, A."""
    cell = np.array(cell, float)
    for a in range(3):  # a direction without a period needs a vector all the same
        if not cell[a].any():
            others = [cell[b] for b in range(3) if b != a and cell[b].any()]
            cell[a] = np.linalg.svd(np.array(others))[2][-1] if others else np.eye(3)[a]
    apart = 1 / np.linalg.norm(np.linalg.inv(cell), axis=0)  # distances of the faces of the cell
    span = np.ptp(places @ np.linalg.inv(cell), axis=0)  # atoms may lie in different cells
    most = [int(np.ceil(reach / apart[a] + span[a])) if periodic[a] else 0 for a in range(3)]
    out = []
    for copy in np.ndindex(*(2 * n + 1 for n in most)):
        copy = np.array(copy) - most
        r = np.linalg.norm(places[None] + copy @ cell - places[:, None], axis=2)
        i, j = np.nonzero((r < reach) & (r > 1e-6))
        out.append((i, j, np.tile(copy, (len(i), 1)), r[i, j]))
    return [np.concatenate(x) for x in zip(*out)]


def found(atoms):
    """The bonds: atom i, atom j, and in which repetition of the cell j lies. Metal atoms that sit among non-metals, as in an oxide, are ions. Their radii
    as metals would bind them to each other, so such pairs do not count."""
    symbols = list(atoms.symbols)
    radius = np.array([RADIUS.get(s, 1.7) for s in symbols])
    i, j, copy, r = close(atoms.positions, atoms.cell[:], atoms.pbc, 2 * BOUND * radius.max())
    long = r / (radius[i] + radius[j])
    bound = (long < BOUND) & (long > 0.4)
    metal = np.array([s not in NONMETAL for s in symbols])
    ion = metal & (np.bincount(i, bound & ~metal[j], len(symbols)) >= 3)
    bound &= ~(ion[i] & ion[j])
    return i[bound], j[bound], copy[bound]


def shares(atoms, i, j):
    """The electrons that each atom has for each of its bonds i - j."""
    neighbours = np.bincount(i, minlength=len(atoms))
    oxygen = np.bincount(i, np.isin(np.array(list(atoms.symbols))[j], ('O', 'F')), len(atoms))
    valence = np.array([VALENCE.get(s, 3) for s in atoms.symbols], float)
    for n, s in enumerate(atoms.symbols):
        if oxygen[n] and neighbours[n] > valence[n]:
            valence[n] = OUTER.get(s, valence[n])
    return valence / np.maximum(1, neighbours)


def middle(d):
    """The weights with which the neighbours at the vectors d add up to the atom itself, when all of them lie in a plane or on a line with it. Or None."""
    if len(d) < 2:
        return None
    r = np.linalg.norm(d, axis=1)
    n = d / r[:, None]
    if np.linalg.eigvalsh(n.T @ n)[0] > 0.1 * len(d):
        return None
    heavy = 100 * r.mean()  # the weights add up to one
    part = np.linalg.lstsq(np.vstack([d.T, np.full(len(d), heavy)]), [0, 0, 0, heavy], rcond=None)[0]
    return part if np.linalg.norm(part @ d) < 0.25 * r.mean() else None


def corrected(H, move, change):
    """The stiffness after the slopes changed by `change` along `move`: BFGS, or where the energy curves down the symmetric correction of rank one, which can
    turn a stiffness negative."""
    foreseen = H @ move
    stiff, found = move @ foreseen, move @ change
    if stiff > 0 and found > SOFTEST * stiff:
        return H + np.outer(change, change) / found - np.outer(foreseen, foreseen) / stiff
    off = change - foreseen
    if abs(off @ move) < 1e-6 * np.linalg.norm(off) * np.linalg.norm(move):
        return H
    return H + np.outer(off, off) / (off @ move)


def coordinates(atoms):
    """The places of these atoms in a list of all coordinates x1, y1, z1, x2, ..."""
    return (3 * np.array(atoms, int)[:, None] + np.arange(3)).ravel()


def longest(move):
    """The longest way of an atom, A."""
    return float(np.linalg.norm(np.reshape(move, (-1, 3)), axis=1).max())


def best_step(H, uphill, radius, scale=1.0):
    """The move to the bottom, or when that takes an atom further than the radius (A), the shorter one that lowers the energy more than any other of its
    length. Soft directions, and those in which the energy curves down, are held back first; stiff ones still get their full step. scale: what a unit of each direction counts, for the strain of a cell."""
    scale = np.broadcast_to(scale, len(H))
    w, V = np.linalg.eigh(H / scale[:, None] / scale)
    slope = V.T @ (uphill / scale)

    def way(hold):
        return -V @ (slope / (w + hold))

    low = max(0.0, 1e-6 - w[0])
    if longest(way(low)) > radius:
        high = low + 1.0
        while longest(way(high)) > radius:
            high = low + 4 * (high - low)
        for _ in range(60):
            half = (low + high) / 2
            low, high = (half, high) if longest(way(half)) > radius else (low, half)
        low = high
    return way(low) / scale


class Places:
    """Atoms for programs without ASE. positions, cell: A."""

    def __init__(self, symbols, positions, cell, pbc=(True, True, True)):
        self.symbols, self.positions, self.cell, self.pbc = (
            list(symbols),
            np.array(positions, float),
            np.array(cell, float),
            pbc,
        )

    def __len__(self):
        return len(self.symbols)

    def set_positions(self, positions):
        self.positions = np.array(positions, float)


class Flexible(Places):
    """Places in a cell that moves as well. Both have coordinates of one kind, [atom + 3, 3] in A: where the atoms would be in the first cell, and the
    logarithm of the strain of the cell times `length`. ASE's FrechetCellFilter uses the same ones.

    empty: rows of the cell along which there is empty space. It has no size of its own, so these directions stay as they are."""

    def __init__(self, symbols, positions, cell, empty=()):
        super().__init__(symbols, positions, cell)
        self.first, self.log, self.length = self.cell.copy(), np.zeros((3, 3)), float(len(symbols))
        own = np.linalg.svd(self.cell[[i for i in range(3) if i not in empty]], full_matrices=False)[2]
        self.inside = own.T @ own

    def coordinates(self):
        return np.vstack([np.linalg.solve(expm(self.log), self.positions.T).T, self.log * self.length])

    def put(self, x):
        self.log = self.inside @ (x[-3:] + x[-3:].T) @ self.inside / (2 * self.length)
        strain = expm(self.log)
        self.cell, self.positions = self.first @ strain, x[:-3] @ strain

    def forces(self, on_atoms, stress):
        """Minus the slope of the energy by the coordinates, eV/A. on_atoms: eV/A. stress: eV/A^3, positive when the cell wants to shrink."""
        strain = expm(self.log)
        slope = abs(np.linalg.det(self.cell)) * self.inside @ stress @ self.inside @ np.linalg.inv(strain)
        slope = expm_frechet(self.log, slope, compute_expm=False)
        return np.vstack([on_atoms @ strain, -self.inside @ slope @ self.inside / self.length])


class Walk:
    """The way of atoms, and with `cell` of their cell, to rest. After every calculation next() says where to go.

    The springs say how the forces will change, and the walk learns from every step what they get wrong. Four things make that work far from rest:
    Turning: a stiff bond that turns keeps its length, not its direction. The springs therefore follow the bonds, only the part of a change that they do not
    explain is learned, and steps are curved (Bonds.straighten). Quartz, with its stiff tetrahedra on soft hinges, needs this.
    Trust: no atom goes further than a radius, and best_step() makes the best of it. The radius shrinks when a step gains less energy than foreseen, and when
    the energy rose, the next step starts from the place before.
    Humps: many crystals start where the energy curves down in some direction, such as an oxide in its most symmetric form. That is learned as it is.
    Smooth energies: they come from the forces along the step, because the energy itself jumps when a cell changes its number of plane waves."""

    def __init__(self, atoms, put=None, cell=None, held=()):
        """put(x) places the atoms, and the cell when x has three more rows. held: atoms that never move."""
        self.held = held
        self.bonds, self.put = Bonds(atoms, cell), put or atoms.set_positions
        self.radius, self.last = START, None
        self.scale = np.ones(3 * len(atoms) + (0 if cell is None else 9))
        if cell is not None:
            self.scale[-9:] = ACROSS / cell
        self.moving = np.setdiff1d(np.arange(len(self.scale)), coordinates(held))

    def next(self, x, forces):
        """x: where the atoms are (and the strain), as put() takes it. forces: those of the calculation there, eV/A, on the
        atoms that are held too: what happens to them tells about the springs."""
        uphill = -np.ravel(forces)
        if self.last is not None:
            before, uphill_before, start, hoped = self.last
            move = (x - before).ravel()
            far = longest(move * self.scale)
            gain = -move @ (uphill + uphill_before) / 2
            self.bonds.learn(start, move, uphill_before, uphill)
            if gain < 0.25 * hoped:
                self.radius = far / 2
            elif gain > 0.75 * hoped:
                self.radius = max(self.radius, min(FARTHEST, 2 * far))
            if gain <= 0:
                x, uphill = before, uphill_before
                self.put(x)
        H, start = self.bonds.stiffness(), self.bonds.vectors()
        move, way = np.zeros(len(H)), self.moving
        move[way] = best_step(H[np.ix_(way, way)], uphill[way], self.radius, self.scale[way])
        self.last = x, uphill, start, -move @ uphill - move @ H @ move / 2
        self.put(x + move.reshape(-1, 3))
        self.bonds.straighten(start, held=self.held)
