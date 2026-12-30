"""The program as a calculator of ASE: energy, forces and stress for scripts that move atoms (motion, barriers, heat).

    atoms.calc = Engine({'Si': 'pseudo/Si.upf'}, 'PBE', cutoff=500, kpts=(4, 4, 4), smearing=0.05)
    atoms.get_forces()

It also answers the questions about the bands that GPAW answers under the same names, so that one script serves both programs. Atoms with starting moments
(atoms.set_initial_magnetic_moments) are computed as a magnet."""

import functools
import math

import numpy as np
from ase.calculators.calculator import Calculator, all_changes

from .calculation import FIRST, LITTLE, Calculation, moments
from .crystal import BOHR, HARTREE, symmetry_of
from .forces import forces
from .projectors import halves
from .scf import fill

STRAIN = 0.3  # a cell deformed by more than this counts as another crystal


class Program:
    """One Calculation that several calculators use in turn. It keeps the states of the arrangement it has solved last, and what all have taught it."""

    def __init__(self, settings):
        self.settings, self.turn = settings, 0
        self.rest()

    def rest(self):
        """Frees the memory and ends the processes that help. The next question starts afresh."""
        self.run = self.last = None

    def solve(self, symbols, cell, places, symmetry, start, force=None):
        """start: the moments that the atoms start with, or None. force: see Calculation.enough(); None for full accuracy."""
        run = self.run
        known = run and run.symbols == symbols and np.array_equal(run.moments, start)
        # an arrangement in quite another cell has nothing to teach
        if not known or abs(np.linalg.solve(run.cell, cell) - np.eye(3)).max() > STRAIN:
            self.rest()
            atoms, settings = [(e, *x) for e, x in zip(symbols, places)], dict(self.settings)
            fixed = settings.pop('unpaired', False) and start is not None
            settings['unpaired'] = round(sum(start)) if fixed else None
            self.run = Calculation(cell, atoms, moments=start, **settings)
        crystal = self.run.crystal(cell, places, like=symmetry)
        accuracy = self.run.accuracy if force is None else self.run.enough(force)
        self.last = crystal, self.run.solve(crystal, accuracy=accuracy)
        self.turn += 1
        return accuracy == self.run.accuracy


class Engine(Calculator):
    """settings: those of Calculation, apart from the crystal, but unpaired is True or False: whether the sum of the moments that the atoms start with stays
    as it is. The same calculator may serve many arrangements of the same atoms, one after the other.
    Each starts from what the ones before have taught. symmetry: True to look for it in every arrangement, False to do without, or a Symmetry that all
    of them have (see shared())."""

    implemented_properties = ('energy', 'free_energy', 'forces', 'stress')

    def __init__(self, pseudos, functional, cutoff, kpts, symmetry=True, **settings):
        super().__init__()
        settings.update(pseudos=pseudos, functional=functional, cutoff=cutoff, kpts=kpts)
        self.program, self.symmetry = Program(settings), symmetry
        self.turn, self.found = None, {}
        self.goal = self.force = None  # see towards()

    def towards(self, fmax):
        """The atoms are on their way to rest, where no force is larger than fmax (eV/Angstrom). Until then every answer is only as exact as the next step
        needs it, which takes about two thirds of the time. fmax=None: the way has ended, and all answers are exact again."""
        if self.goal and not self.exact:
            self.reset()
        self.goal, self.force, self.exact = fmax, fmax and FIRST * fmax, True

    def twin(self):
        """Another calculator with the same settings, for other atoms. It uses the same program, so that each arrangement helps with the others and only
        the states of the last one take up memory; the numbers of its own atoms it keeps."""
        other = Engine(**self.program.settings, symmetry=self.symmetry)
        other.program = self.program
        return other

    def rest(self):
        """Frees the memory of this calculator and all its twins. Numbers that are known stay."""
        self.program.rest()

    def create_new_calculation(self, atoms):
        """The next answer about `atoms` starts from the densities of free atoms, and not from what is known (GPAW's name for it)."""
        self.rest()
        self.reset()

    def calculate(self, atoms=None, properties=('energy',), system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        program = self.program
        if system_changes or self.turn != program.turn or program.last is None:
            cell, places = self.atoms.cell[:], self.atoms.get_scaled_positions(wrap=False)
            start = self.atoms.get_initial_magnetic_moments()
            question = (
                self.atoms.get_chemical_symbols(),
                cell,
                places,
                self.symmetry,
                start if start.any() else None,
            )
            self.exact, self.results = program.solve(*question, force=self.force), {}
            if self.goal:
                self.force = self._largest()
                if self.force < self.goal and not self.exact:  # is it really the end?
                    self.exact = program.solve(*question)
                    self.force = self._largest()
            self.turn = program.turn
            c, r = program.last
            grid, _, partner = c.grid_of(program.run.kpts, program.run.shift)
            n = len(r['k']) // c.spins  # the momenta of a magnet stand there twice
            self.found = {'k': r['k'][:n], 'weights': r['weights'][:n], 'fermi': r['fermi']}
            self.found.update({name: np.split(r[name], c.spins) for name in ('bands', 'occupations')})
            if c.spins == 2:
                self.found.update(moments(c, r))
            self.found.update(
                metal=bool(program.run.metal),
                electrons=program.run.electrons,
                holds=c.holds,
                grid=grid,
                partner=partner,
            )
            energy = r['energy'] * HARTREE
            self.results.update(energy=energy, free_energy=energy)
        c, r = program.last
        if 'forces' in properties and 'forces' not in self.results:
            self.results['forces'] = forces(c, r, program.run.each) * HARTREE / BOHR
        if 'stress' in properties:  # with the part that a finite cutoff would hide
            s = program.run.stress(c, r)[0]
            self.results['stress'] = s[[0, 1, 2, 1, 0, 0], [0, 1, 2, 2, 2, 1]]

    def _largest(self):
        """The largest force on an atom that is free to move, eV/Angstrom."""
        c, r = self.program.last
        self.results['forces'] = forces(c, r, self.program.run.each) * HARTREE / BOHR
        free = self.results['forces'].copy()
        for constraint in self.atoms.constraints:
            constraint.adjust_forces(self.atoms, free)
        return float(np.linalg.norm(free, axis=1).max())

    # ---- the electrons
    @property
    def holds(self):
        """Electrons in a full state: two, or one with spin-orbit coupling and in a magnet."""
        return self.found['holds']

    @property
    def metal(self):
        """Whether there was no gap on the grid. Without one, the states above the filled ones are known as well."""
        return self.found['metal']

    def get_ibz_k_points(self):
        """The momenta that were computed, in fractions of the reciprocal vectors."""
        return self.found['k']

    def get_bz_k_points(self):
        """All momenta of the grid."""
        return self.found['grid']

    def get_bz_to_ibz_map(self):
        """For each of them, the number of the one that was computed in its place."""
        return self.found['partner']

    def get_k_point_weights(self):
        return self.found['weights']

    def get_eigenvalues(self, kpt=0, spin=0):
        """Energies of the states (eV)."""
        return self.found['bands'][spin][kpt] * HARTREE

    def get_occupation_numbers(self, kpt=0, spin=0, raw=False):
        """Electrons in each state, times the weight of the momentum. raw: the part of each state that is filled, between 0 and 1."""
        f = np.zeros(len(self.found['bands'][spin][kpt]))
        known = self.found['occupations'][spin][kpt]
        f[: len(known)] = known  # those of find_empty() hold none
        return f / self.holds if raw else self.found['weights'][kpt] * f

    def find_empty(self, count):
        """Where there is a gap, only filled states were computed. This adds the lowest empty ones, so that there are `count` at every momentum. Those of a
        magnet are there already."""
        wanted = math.ceil(self.found['electrons'] / self.holds - 1e-9) + count
        if self.get_number_of_spins() == 1 and len(self.found['bands'][0][0]) < wanted:
            self._again()
            c, r = self.program.last
            if (known := r['bands'].shape[1]) < wanted:  # not after a cycle with a smearing
                more = self.program.run.empty(c, r, wanted - known)
                self.found['bands'] = [np.hstack([r['bands'], more])]

    def get_electrostatic_potential(self):
        """Energy (eV) of an electron in the field of the ions and of all electrons, without exchange and correlation, on a regular grid over the cell.
        The zero is arbitrary, but the same as that of the band energies."""
        self._again()
        r = self.program.last[1]
        return self._picture(r['energy_of'].electrostatic(r['density'])) * HARTREE

    def get_pseudo_density(self):
        """The density of the electrons (1/Angstrom^3) on the same grid."""
        self._again()
        return self._picture(self.program.last[1]['density']) / BOHR**3

    def _picture(self, f):
        """A function given by its plane waves, on the grid of the cell, with the origin where the atoms have it."""
        c = self.program.last[0]
        return c.real(f * np.exp(2j * np.pi * c.m @ c.moved))

    def states(self, kpts, empty):
        """The States of these atoms on another grid of momenta: the filled ones and `empty` more levels, in the potential of the last cycle."""
        self._again()
        return States(self.program.run, *self.program.last, self.atoms, kpts, empty)

    def _again(self):
        """The program may have gone on to other atoms."""
        if self.turn != self.program.turn or self.program.last is None:
            self.calculate(self.atoms, ('energy',), [])

    def get_number_of_spins(self):
        return len(self.found['bands'])

    def get_number_of_electrons(self):
        return self.found['electrons']

    def get_fermi_level(self):
        return self.found['fermi'] * HARTREE

    def get_magnetic_moment(self, atoms=None):
        """Of the cell, Bohr magnetons."""
        return self.found.get('total_moment', 0.0)

    def get_magnetic_moments(self, atoms=None):
        """Of every atom."""
        return np.array(self.found.get('moments', np.zeros(len(self.atoms))))


class States:
    """The states of a ground state on another grid of momenta, from a reduced basis of its own states.

    cell, positions: Angstrom. k: one of each set of momenta that symmetry makes equal (fractions). weight: electrons that a full state of each stands for. e[momentum, spin,
    band]: energies, and the Fermi level (eV)."""

    def __init__(self, run, c, r, atoms, kpts, empty):
        self.cell, self.positions = atoms.cell[:], atoms.positions
        parts, twice = run.everywhere(c, r, empty * 2 if c.spinor else empty)
        self.parts = parts * twice
        k, w = c.kpoints(kpts)
        self.k = parts[0].wedge(k)  # the basis is good there only
        self.weight = w / w.sum() * c.holds
        found = [list(run.each(functools.partial(self._at, b), self.k)) for b in parts] * twice
        e = np.array([[x for x, _ in own] for own in found])
        self.found, self.e = found, e.swapaxes(0, 1) * HARTREE
        width, both = run.smearing or LITTLE, np.concatenate(e)
        weights = np.tile(w / w.sum(), len(found))
        level = fill(both, weights, run.electrons, width, 'cold', c.holds, c.spins, run.unpaired)[1]
        self.fermi = level * HARTREE

    @staticmethod
    def _at(b, k):
        energies, _, y, _ = next(b.states(k, slopes=False))
        return energies, y

    def waves(self, k, spin):
        """(plane waves [wave, 3], coefficients [band, component, wave]) at the momentum number k. The squares of the coefficients of a state add up to one."""
        b, y = self.parts[spin], self.found[spin][k][1]
        x = halves(b.basis @ y, len(b.m)) * np.exp(2j * np.pi * b.m @ b.crystal.moved)[:, None]
        return b.m, x.T.reshape(y.shape[1], -1, len(b.m))


def kinds(atoms):
    """A number for each atom: the same for atoms that symmetry may exchange, which have the same element and the same starting moment."""
    return 1000 * atoms.numbers + np.rint(10 * atoms.get_initial_magnetic_moments()).astype(int)


def found(atoms):
    """The Symmetry of an arrangement."""
    return symmetry_of(atoms.cell[:], atoms.get_scaled_positions(wrap=False), kinds(atoms))


def shared(pictures):
    """The symmetry that several arrangements of the same atoms have in common, atom by atom: a Symmetry for an Engine."""
    first, *others = pictures
    s = found(first)
    known = maps(first, s)
    keep = [
        i
        for i in range(len(s.rotations))
        if all(np.array_equal(m := maps(at, s, [i])[0], known[i]) and (m >= 0).all() for at in others)
    ]
    return s._replace(rotations=s.rotations[keep], shifts=s.shifts[keep])


def maps(atoms, symmetry, some=None, tolerance=1e-4):
    """For each operation (or some of them) the atom to which it takes every atom, or -1 where there is none within the tolerance (Angstrom)."""
    x, each = atoms.get_scaled_positions(wrap=False) + symmetry.moved, kinds(atoms)
    out = []
    for i in range(len(symmetry.rotations)) if some is None else some:
        way = (x @ symmetry.rotations[i].T + symmetry.shifts[i])[:, None] - x
        far = np.linalg.norm((way - np.rint(way)) @ atoms.cell[:], axis=2)
        far[each[:, None] != each] = np.inf
        to = far.argmin(axis=1)
        out.append(np.where(far[np.arange(len(x)), to] < tolerance, to, -1))
    return np.array(out)
