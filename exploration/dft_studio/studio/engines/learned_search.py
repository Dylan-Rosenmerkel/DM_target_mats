"""Atoms at rest, and the lowest way between two places, found with forces that are learned while the search runs.

Every step of a search needs the forces of DFT, although one arrangement hardly differs from the next. Here a model learns from each answer (learned.py),
the search goes on with the model until it leaves what the model knows or arrives, and only then DFT is asked again. DFT has the last word: atoms are
at rest, and a pass is found, when the forces of DFT say so.

The model describes surroundings and carries over from one atom to its equals, but it cannot repeat every answer exactly. Correction does that: it
interpolates the remaining errors between the arrangements that DFT has seen (a Gaussian process on the positions; compare Koistinen et al., J. Chem.
Phys. 147, 152720 (2017) and Garrido Torres et al., Phys. Rev. Lett. 122, 156001 (2019)).

Needs numpy, scipy and ASE only; a job gets a copy of this file."""

import numpy as np
from ase.calculators.calculator import Calculator, all_changes
from ase.mep import NEB
from ase.optimize import BFGS, FIRE
from scipy.linalg import cho_factor, cho_solve

from ..planewave.bonds import Bonds, best_step
from .downhill import Downhill
from .learned import Model

KNOWN = 0.02  # an atom that is new by less than this counts as known (see Model.novelty)
ALLOWED = 0.1  # the search goes on by itself until an atom is newer than this
PATIENCE = 20  # questions on the way to rest, before DFT takes every step itself
QUESTIONS = 40  # along a path, before the search gives up
BACK = (
    -0.5
)  # cosine of the angle between two steps along a path: below this, a picture has gone past the next one
NEAR = 0.1  # a pass is no closer to an end than this share of the distance between the ends
RIGHT = 0.02  # eV: how well the model must foresee the energy of a picture that DFT has not been near


def largest(forces):
    """The largest force on an atom (or the longest step)."""
    return float(np.linalg.norm(forces, axis=1).max())


def without_shift(positions, forces):  # noqa: ARG001
    """Forces without what moves all atoms together."""
    return forces - forces.mean(axis=0)


def without_turn(positions, forces):
    """Forces without what moves or turns all atoms together. Nothing pulls at a lone molecule in this way. What a calculation finds comes from its grid
    and is small, but nothing resists it either: a search for rest would follow it for a long time."""
    x = positions - positions.mean(axis=0)
    ways = np.array(
        [np.broadcast_to(e, x.shape).ravel() for e in np.eye(3)] + [np.cross(e, x).ravel() for e in np.eye(3)]
    )
    _, s, ways = np.linalg.svd(ways, full_matrices=False)
    ways = ways[s > 1e-6 * s[0]]  # a molecule in a line has only two turns
    f = forces.ravel()
    return (f - (ways @ f) @ ways).reshape(-1, 3)


class Chain(NEB):
    """The chain of ASE, whose pictures do not shift or turn as a whole. free: without_shift or without_turn."""

    def __init__(self, images, free, climb):
        super().__init__(images, method='improvedtangent', climb=climb, k=0.1)
        self.free = free

    def get_forces(self):
        forces = super().get_forces().reshape(self.nimages - 2, -1, 3)
        return np.concatenate([self.free(at.positions, f) for at, f in zip(self.images[1:-1], forces)])


class Correction:
    """What the model gets wrong, as a smooth function of all positions. Exact at the arrangements it was given, up to `noise` (forces, eV/A) and
    `energy_noise` (eV)."""

    def __init__(self, noise, energy_noise=3e-4, reach=0.5):
        """reach: how far an answer of DFT counts, in A over all atoms together."""
        self.noise, self.energy_noise, self.reach, self.X = noise, energy_noise, reach, None

    def fit(self, X, dE, dF):
        """X: arrangements [n, atoms, 3]; dE, dF: energy and forces of DFT minus those of the model."""
        n, D = len(X), X[0].size
        self.X = np.reshape(X, (n, D))
        dE, dF = np.array(dE, float), np.reshape(dF, (n, D))
        self.mean = float(dE.mean())
        # Of the error in energy
        size = max(float(np.sqrt(np.mean(dF**2))) * self.reach, float(dE.std()), 1e-6)
        d = self.X[:, None] - self.X[None]
        k = np.exp(-(d**2).sum(axis=2) / 2 / self.reach**2)
        d /= self.reach**2
        K = np.empty((n * (1 + D), n * (1 + D)))  # values first, then slopes
        K[:n, :n] = k
        K[:n, n:] = (k[:, :, None] * d).reshape(n, n * D)
        K[n:, :n] = K[:n, n:].T
        slopes = -np.einsum('ab,abi,abj->aibj', k, d, d, optimize=True)
        slopes[:, np.arange(D), :, np.arange(D)] += k / self.reach**2
        K[n:, n:] = slopes.reshape(n * D, n * D)
        K[np.diag_indices_from(K)] += (
            np.r_[np.full(n, self.energy_noise), np.full(n * D, self.noise)] / size
        ) ** 2 + 1e-10
        w = cho_solve(cho_factor(K, lower=True), np.r_[dE - self.mean, -dF.ravel()])
        self.a, self.b = w[:n], w[n:].reshape(n, D)

    def __call__(self, positions):
        """(energy, forces) to add to those of the model."""
        d = positions.ravel() - self.X
        k = np.exp(-(d**2).sum(axis=1) / 2 / self.reach**2)
        d /= self.reach**2
        along = k * (d * self.b).sum(axis=1)
        slope = -(k * self.a + along) @ d + (k @ self.b) / self.reach**2
        return self.mean + float(k @ self.a + along.sum()), -slope.reshape(-1, 3)


class Learned(Calculator):
    """An ASE calculator: the model with its correction. tidy(forces) removes what symmetry forbids, free(positions, forces) what moves all atoms."""

    implemented_properties = ('energy', 'forces')

    def __init__(self, model, correction, tidy, free):
        super().__init__()
        self.model, self.correction, self.tidy, self.free = model, correction, tidy or (lambda F: F), free

    def calculate(self, atoms=None, properties=('energy',), system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        self.seen = self.model.look(self.atoms)
        energy, forces, _ = self.model.predict(self.seen)
        if self.correction.X is not None:
            more = self.correction(self.atoms.positions)
            energy, forces = energy + more[0], forces + more[1]
        self.results = {
            'energy': energy,
            'free_energy': energy,
            'forces': self.tidy(self.free(self.atoms.positions, forces)),
        }

    def new(self):
        """How unfamiliar the newest atom of the last arrangement is."""
        return float(self.model.novelty(self.seen).max())


class Direct(Calculator):
    """An ASE calculator that asks DFT every time."""

    implemented_properties = ('energy', 'forces')

    def __init__(self, ask, free):
        super().__init__()
        self.ask, self.free = ask, free

    def calculate(self, atoms=None, properties=('energy',), system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        energy, forces = self.ask(self.atoms)
        forces = self.free(self.atoms.positions, forces)
        self.results = {'energy': energy, 'free_energy': energy, 'forces': forces}


class Search:
    """Asks DFT and learns from it. All arrangements have the same atoms in the same order and the same cell.

    ask(atoms) -> (energy, forces) runs DFT, on all processes together. first(f) -> f() computed by the first process and handed to all: only that
    one has the model. report(text) is told what happens. loose: the atoms are a lone molecule, which may turn as it likes."""

    def __init__(self, ask, elements, fmax, first=lambda f: f(), report=lambda text: None, *, loose=False):
        self.ask, self.first, self.report, self.calls = ask, first, report, 0
        self.free = without_turn if loose else without_shift
        self.elements, self.fmax = elements, fmax
        self.errors = []  # of each guess before the answer came: (energy, largest force)
        self.forget()

    def forget(self):
        """For electrons that have changed, say because moments came back: what was learned about the forces is wrong then."""
        self.model = Model(self.elements, noise=self.fmax / 10, energy_noise=self.fmax / 100)
        self.correction = Correction(self.fmax / 25)
        self.answers = []  # (positions, energy, forces)

    # ---- asking and learning
    def calculator(self, tidy):
        return Learned(self.model, self.correction, tidy, self.free)

    def question(self, atoms, tidy=None, around=None):
        """Energy and forces of DFT. The model learns them, and its correction is fitted to the answers nearest to `around`."""
        energy, forces = self.ask(atoms)
        forces = self.free(atoms.positions, forces)
        self.calls += 1
        self.errors.append(self.first(lambda: self._learn(atoms.copy(), energy, forces, tidy)))
        self.answers.append((atoms.copy(), energy, forces))
        self.first(lambda: self._correct([a.positions for a in around or [atoms]]))
        return energy, forces

    def _learn(self, atoms, energy, forces, tidy):
        error = None
        if self.model.data:
            atoms.calc = self.calculator(tidy)
            error = [float(atoms.get_potential_energy() - energy), largest(atoms.get_forces() - forces)]
            atoms.calc = None
        self.model.learn(atoms, energy, forces)
        return error

    def _correct(self, around, most=10):
        far = [min(np.linalg.norm(x - at.positions) for x in around) for at, _, _ in self.answers]
        X, dE, dF = [], [], []
        for n in sorted(np.argsort(far)[:most]):
            at, energy, forces = self.answers[n]
            guess = self.model.predict(self.model.look(at))
            X.append(at.positions)
            dE.append(energy - guess[0])
            dF.append(forces - guess[1])
        self.correction.fit(X, dE, dF)

    # ---- atoms at rest
    def rest(self, atoms, fmax, tidy=None, steps=60, each=None):
        """Move the atoms until the largest force of DFT is below fmax. (energy, forces, True when that worked)
        Two advisers forecast how the forces change along a step: the model, and the stiffness of the bonds, which is corrected after every answer (BFGS).
        The one whose last forecast was closer to DFT proposes the next step, from the best place so far. No atom moves by more than `reach`, which grows
        while the steps lead down. If that does not end after PATIENCE questions, plain steps with DFT go on from there. each(energy, forces) is called
        after every question."""
        bonds, reach = Bonds(atoms), 0.2
        best = start = None
        for _ in range(min(steps, PATIENCE)):
            energy, forces = self.question(atoms, tidy)
            size = largest(forces)
            if each:
                each(energy, forces)
            self.report(f'largest force {size:.3f} eV/A')
            if size < fmax:
                return energy, forces, True
            trust_bonds = True
            if best is not None:
                step = atoms.positions - best[0]
                missed = bonds.learn(start, step.ravel(), -best[3].ravel(), -forces.ravel())
                trust_bonds = largest(missed.reshape(-1, 3)) < self.errors[-1][1]
                worse = energy > best[1] + 1e-6 and size > 0.5 * best[2]
                reach = max(0.02, 0.5 * largest(step)) if worse else min(0.4, max(0.04, 2 * largest(step)))
            if best is None or energy < best[1]:
                best = (atoms.positions.copy(), energy, size, forces)
            atoms.positions = best[0]
            start, H = bonds.vectors(), bonds.stiffness()
            if trust_bonds:
                atoms.positions += best_step(H, -best[3].ravel(), reach).reshape(-1, 3)
                bonds.straighten(start)
                atoms.positions = self.first(lambda: atoms.positions)
            else:
                atoms.positions = self.first(lambda: self._down(atoms, best[0], reach, 0.2 * fmax, tidy))  # noqa: B023
        atoms.positions = best[0]
        return (
            self._plain(atoms, fmax, steps - PATIENCE, each)
            if steps > PATIENCE
            else (best[1], best[3], False)
        )

    def _plain(self, atoms, fmax, steps, each):
        """The rest of the way without the model."""

        def ask(at):
            self.calls += 1
            return self.ask(at)

        def show():
            atoms.positions = at.positions
            forces = at.get_forces()
            self.report(f'largest force {largest(forces):.3f} eV/A')
            if each:
                each(at.get_potential_energy(), forces)

        at = atoms.copy()
        at.calc = Direct(ask, self.free)
        mover = Downhill(at, logfile=None)
        mover.attach(show)
        done = bool(mover.run(fmax=fmax, steps=steps))
        atoms.positions = at.positions
        return at.get_potential_energy(), at.get_forces(), done

    def _down(self, atoms, start, reach, fmax, tidy):
        at = atoms.copy()
        at.positions = start
        at.calc = self.calculator(tidy)
        for _ in BFGS(at, logfile=None, maxstep=0.1).irun(fmax=fmax, steps=100):
            step = at.positions - start
            far = np.linalg.norm(step, axis=1).max()
            if far > reach:
                return start + step * reach / far
        return at.positions

    # ---- the way between two places
    def way(self, images, limit, tidy=None, each=None):
        """Lead the pictures between images[0] and images[-1], both at rest and with their energies, into the valley over the lowest pass.
        True when that worked: the highest picture is above both ends and the largest force of DFT on it below `limit`, no atom of any picture is
        unfamiliar, and the energy of the picture farthest from all that DFT has seen was foreseen correctly. each(top) is called after every
        question."""
        before = self.calls
        self.line = [at.positions.copy() for at in images]
        ends = max(images[i].get_potential_energy() for i in (0, -1))
        self.question(images[len(images) // 2], tidy, images)
        while self.calls < before + QUESTIONS:
            X, pick, top, new = self.first(lambda: self._over(images, limit, tidy))
            for at, x in zip(images, X):
                at.positions = x
            energy, forces = self.question(images[pick], tidy, images)
            size = largest(forces)
            self.report(
                f'largest force on the {"highest" if pick == top else "newest"} picture {size:.2f} eV/A'
            )
            if each:
                each(top)
            if pick == top and size < limit and new <= KNOWN and energy > ends:
                self.question(images[self.first(lambda: self._lonely(images))], tidy, images)[0]
                self.report(
                    f'the pass is found. Elsewhere on the way the energy was foreseen to {1000 * abs(self.errors[-1][0]):.0f} meV'
                )
                if each:
                    each(top)
                if abs(self.errors[-1][0]) < RIGHT:
                    return True
        return False

    def _lonely(self, images):
        """The picture that is farthest from everything DFT has answered."""
        far = [
            min(np.linalg.norm(at.positions - seen.positions) for seen, _, _ in self.answers)
            for at in images[1:-1]
        ]
        return 1 + int(np.argmax(far))

    def _over(self, images, limit, tidy):
        """One search with the model: where the pictures are then, the one to ask DFT about, the highest one, and how new the newest one is."""
        images = [at.copy() for at in images]
        for at in images:
            at.calc = self.calculator(tidy)
        if not self._lead(
            images, limit
        ):  # a wrong turn: once more from the line, with all that is known by now
            for at, x in zip(images, self.line):
                at.positions = x
            self._lead(images, limit)
        inner = images[1:-1]
        E = [at.get_potential_energy() for at in inner]
        new = [at.calc.new() for at in inner]
        top = 1 + int(np.argmax(E))
        pick = 1 + int(np.argmax(new)) if max(new) > KNOWN else top
        return [at.positions for at in images], pick, top, max(new)

    def _lead(self, images, limit):
        """Moves the pictures with the model until they rest or leave what it knows. False if the way got lost: a picture turned back behind one of its
        neighbours, and then all stand where they were just before, or the highest one ended up at one of the ends. The highest picture climbs
        away from its neighbours. Between them that leads to the pass, but behind one of the ends it would lead up without end."""
        home = np.array([at.positions for at in images])
        inner = images[1:-1]
        for climb, fmax, steps in ((False, 2 * limit, 60), (True, 0.3 * limit, 200)):
            chain, last = Chain(images, self.free, climb), home
            for _ in FIRE(chain, logfile=None, maxstep=0.1).irun(fmax=fmax, steps=steps):
                X = np.array([at.positions for at in images])
                step = np.diff(X, axis=0).reshape(len(X) - 1, -1)
                size = np.linalg.norm(step, axis=1)
                if ((step[1:] * step[:-1]).sum(axis=1) < BACK * size[1:] * size[:-1]).any():
                    for at, x in zip(images, last):
                        at.positions = x
                    return False
                last = X
                if np.abs(X - home).max() > 0.5 or max(at.calc.new() for at in inner) > ALLOWED:
                    return True
        E = [at.get_potential_energy() for at in images]
        top, ends = 1 + int(np.argmax(E[1:-1])), (images[0].positions, images[-1].positions)
        near = min(np.linalg.norm(images[top].positions - x) for x in ends)
        return E[top] > max(E[0], E[-1]) and near > NEAR * np.linalg.norm(ends[1] - ends[0])

    # ---- afterwards
    def guess(self, atoms, tidy=None):
        """Energy and forces from the model. For all processes."""

        def f():
            at = atoms.copy()
            at.calc = self.calculator(tidy)
            return at.get_potential_energy(), at.get_forces()

        return self.first(f)

    def value(self, atoms):
        """(energy, forces, True) if DFT has answered for this very arrangement, else (energy, forces, False) from the model."""
        for at, energy, forces in reversed(self.answers):
            if np.abs(at.positions - atoms.positions).max() < 1e-6:
                return energy, forces, True
        return *self.guess(atoms), False

    def springs(self, atoms, mover, swing=0.03):
        """How the energy curves when one atom moves and all others are held, 3 x 3, eV/A^2. DFT answers for one push in a direction that favours no
        axis, the model does the rest."""
        at = atoms.copy()
        at.positions[mover] += 2 * swing * np.array([0.48, 0.6, 0.64])
        self.question(at, around=[atoms])
        H = np.zeros((3, 3))
        for i in range(3):
            for sign in (1, -1):
                at = atoms.copy()
                at.positions[mover, i] += sign * swing
                H[i] -= sign * self.guess(at)[1][mover] / (2 * swing)
        return (H + H.T) / 2


def even(cell, rotations, maps):
    """A function that averages forces over the symmetries of a crystal, for `tidy`: without it rounding errors would slowly break them.
    rotations: whole numbers that act on fractional coordinates; maps: for each, the atom to which every atom is taken (both as GPAW gives them)."""
    turns = [np.linalg.inv(cell) @ np.asarray(u) @ cell for u in rotations]
    maps = [np.asarray(m) for m in maps]

    def tidy(forces):
        out = np.zeros_like(forces)
        for u, m in zip(turns, maps):
            np.add.at(out, m, forces @ u)
        return out / len(maps)

    return tidy
