"""What a run does, in the units of its script: Angstrom and eV. Every result goes to planewave.json as soon as it is known."""

import functools
import json
import math
import os
import threading
import time

import numpy as np

from . import functionals
from .bonds import Flexible, Places, Walk
from .crystal import BOHR, HARTREE, Crystal
from .dielectric import Sea, Transitions, local_kernel, symmetric, turns
from .dispersion import attraction
from .exchange import ground_state_with_exchange, states_at
from .forces import forces
from .helpers import Helpers
from .history import ROOM, History, Rooms
from .lapack import lowest_eigenpairs
from .momenta import Momenta
from .nearby import movement
from .patches import WINDOW, patches_of
from .products import GOAL
from .pseudo import Pseudo
from .reduced import Reduced, Wedge, rim
from .scf import (
    FULL,
    INSULATOR,
    Momentum,
    Points,
    ground_state,
    guess,
    localisation,
    lowest,
    lowest_empty,
    solved,
    whole_bands,
)
from .stress import VOIGT, missing, stress
from .team import Team, together
from .topology import exact, opposite, parities
from .topology import wind as wind_of
from .winding import planes_of

BIN = 0.01  # eV: steps of the density of states
PARTS = 6  # each cell of the mesh is divided this often along every direction for the density of states
HEAD_START = 1e-5  # Hartree: how well a cycle is converged that only gives another one its start
SHARE = 0.05  # of the largest force: how wrong the forces may be that only tell the atoms where to go next
BLUR = 4.0  # eV^(1/2)/Angstrom: a force is about so wrong, times the root of the error of the density (eV)
FIRST = 10  # times the force that counts as rest: the guess for the largest one before any is known
SLIT = 4e-4  # Hartree: a smaller gap on the mesh (10 meV) can close between its momenta
FILLED = 12.0  # eV: width of the filled bands, where the number of empty ones is taken from free electrons
LOCAL, WAVES = 8.0, 150  # Hartree: |G|^2 / 2 of the local fields; and the largest number of waves G
STENCIL = 0.004  # 1/Angstrom: distance of the momenta that give the masses
GPA = 160.2176634  # one eV/Angstrom^3
REST = 0.05  # GPa: stress that may be left in a relaxed cell. In a small cell the limit on the forces alone allows more
UNEVEN = 1.5  # the exchange lowers no empty state by more than this multiple of what it does to others
MISS = 1e-3 / HARTREE  # error of the bands by the exact exchange above which it is computed once more, better
SAME = 1e-4  # singular values below this are not a new direction of the basis
FINE = 4e-6  # Hartree: error of the bands whose curvature matters
# Hartree: bands of the two directions of the spin that differ by less are the same, if symmetry says so, too
ALIKE = 1e-5
# smearing of a magnet that was given none, until it is known how it divides its electrons
LITTLE = 0.05 / HARTREE
# the first cycle of a magnet with a narrower smearing than this comes by way of it: from the start the moment can wander among states with nearly the
# same energy, and end in a wrong one
EASY = 0.1 / HARTREE
# a magnet whose largest moment is below GONE (Bohr magnetons) has none; LESS: energy by which a state with moments must be lower
GONE, LESS = 0.05, 0.001 / HARTREE
ONE_BY_ONE = threading.Lock()  # for the files: threads that share the work report how far they are


def moments(c, r):
    """The moment of a magnet and those of its atoms, Bohr magnetons. What is between the atoms is divided among them as the density of the free atoms would
    be there (Hirshfeld)."""
    more, shares = c.real(r['rho'][0] - r['rho'][1]), {}
    shapes = {p: p.density_at(c.lengths)[c.shell] / c.volume for p in c.species}
    total = 0.0
    for i, (p, x) in enumerate(zip(c.kinds, c.places)):
        shares[i] = np.maximum(c.real(shapes[p] * c.phases(x)), 1e-9)
        total = total + shares[i]
    each = [float((more * share / total).mean() * c.volume) for share in shares.values()]
    return {'total_moment': float(more.mean() * c.volume), 'moments': each}


def _named(found):
    """{name: eV or momentum} from {name: (height in Hartree, momentum)}, see Calculation._extremes()."""
    signs = {'vbm': ('vbm', -1), 'cbm': ('cbm', 1), 'direct': ('direct_gap', 1)}
    out = {name: sign * found[x][0] * HARTREE for x, (name, sign) in signs.items() if x in found}
    return out | {'k_' + x: np.round(k - np.rint(k), 5).tolist() for x, (_, k) in found.items()}


class NotConverged(RuntimeError):
    """The cycle did not reach a state of rest."""


class Calculation:
    """One material with one set of settings.

    cell: rows, Angstrom. atoms: [(element, x, y, z)] in fractions of it. pseudos: {element: file}. cutoff, smearing: eV. kpts: grid of momenta.
    functional: a name in functionals.FUNCTIONALS or parts of libxc, 'GGA_X_WC+GGA_C_PBE'. accuracy: electrostatic energy of the last change of the
    density, eV per cell. cores: processors to use. spin_orbit: with spin-orbit coupling; the files of the heavy atoms must then be fully
    relativistic. dispersion: ('d3bj' or 'd3zero', functional that it corrects) adds the attraction between distant atoms. hubbard: {element: (shell
    such as '3d', U in eV)}, see hubbard.py. charge: of the cell, in units of the elementary charge. shift: 1 along a direction puts the grid of momenta
    half a step away from zero (not with exact exchange). layer: for a slab with two different sides, where its dipole layer is, see layer.py. moments: for a
    magnet, the moment that each atom starts with, in Bohr magnetons, positive or negative. unpaired: electrons, if their number is to stay as it is."""

    def __init__(
        self,
        cell,
        atoms,
        pseudos,
        functional,
        cutoff,
        kpts,
        smearing=0.0,
        *,
        accuracy=1e-7,
        cores=1,
        spin_orbit=False,
        dispersion=None,
        hubbard=None,
        charge=0,
        shift=(0, 0, 0),
        layer=None,
        moments=None,
        unpaired=None,
    ):
        self.cell, self.symbols = np.array(cell, float), [a[0] for a in atoms]
        self.places = np.array([a[1:4] for a in atoms], float)
        files = {e: Pseudo(f) for e, f in pseudos.items()}
        self.spin_orbit = spin_orbit
        if spin_orbit and not any(p.spin_orbit for p in files.values()):
            raise ValueError(
                'Spin-orbit coupling needs fully relativistic pseudopotentials, and none of these is one.'
            )
        self.kinds = [files[e] for e in self.symbols]
        self.unpaired = unpaired
        self.moments, self.spins = (
            None if moments is None else np.array(moments, float),
            1 + (moments is not None),
        )
        self.functional, self.cutoff = functionals.functional(functional, self.spins == 2), cutoff / HARTREE
        self.kpts, self.shift = tuple(kpts), tuple(shift)
        self.hybrid = self.functional.share is not None  # with exact exchange
        if self.hybrid and any(shift):
            raise ValueError('With exact exchange the momenta must include zero.')
        self.smearing, self.accuracy, self.dispersion = smearing / HARTREE, accuracy / HARTREE, dispersion
        self.hubbard = {e: (shell, U / HARTREE) for e, (shell, U) in (hubbard or {}).items() if U}
        self.charge, self.layer = charge, layer
        self.electrons = sum(p.z for p in self.kinds) - charge
        self.holds = 1 if spin_orbit or self.spins == 2 else 2  # electrons in a state
        self.fits = 1 if spin_orbit else 2  # electrons in a band, with both directions of the spin
        self.filled = math.ceil(self.electrons / self.fits - 1e-9)
        self.full = [self.filled] * self.spins  # bands with electrons in each direction of the spin
        # without a magnetic moment states come in pairs, so that an odd number of electrons always leaves one half full
        pair = 1 if self.spins == 2 else 2
        self.odd = abs(self.electrons / pair - round(self.electrons / pair)) > 1e-9
        self.metal = self.odd  # what the last cycle found; a gap is what is tried first
        self.room = 0  # electrons for which the last cycle of a metal had bands
        self.cores = cores
        self.each = Team(cores)
        self.helpers = None  # processes that share the momenta, see _share()
        self.started, self.results, self.cycles = time.time(), {}, 0
        self.past = History(1 if self.hybrid else ROOM)
        # From the filled levels to the empty ones; from the Fermi level to the highest that is known
        self.rooms, self.tops = (Rooms(), Rooms())
        self.save(electrons=self.electrons)

    # ---- files that Studio reads while the program runs
    def save(self, **parts):
        self.results.update(parts)
        self._write('planewave.json', self.results)

    def progress(self, done, total, label):
        self._write('progress.json', {'done': done, 'total': total, 'label': label, 'time': time.time()})
        self.say(f'{done}/{total} {label}')

    def say(self, text):
        print(f'[{time.time() - self.started:7.1f} s] {text}', flush=True)

    @staticmethod
    def _write(name, content):
        with ONE_BY_ONE:
            with open(name + '.tmp', 'w', encoding='utf-8') as f:
                json.dump(content, f)
            os.replace(name + '.tmp', name)

    # ---- the ground state
    def crystal(self, cell=None, places=None, cutoff=None, like=True, spinor=None):
        return Crystal(
            np.array(self.cell if cell is None else cell) / BOHR,
            self.places if places is None else places,
            self.kinds,
            cutoff or self.cutoff,
            symmetry=like,
            spinor=self.spin_orbit if spinor is None else spinor,
            U=self.hubbard,
            charge=self.charge,
            layer=self.layer,
            moments=self.moments,
            unpaired=self.unpaired,
        )

    def enough(self, force):
        """How well a cycle has to converge (Hartree) when its forces only decide the next step of the atoms, and the largest one was `force` (eV/Angstrom)
        before: the step throws finer digits away. One more round makes a cycle about ten times as exact, so less than that is not worth a stop."""
        need = min(HEAD_START, (SHARE * force / BLUR) ** 2 / HARTREE)
        return need if need > 10 * self.accuracy else self.accuracy

    def solve(self, crystal, kpts=None, accuracy=None):
        """The self-consistent cycle, as far as `accuracy` (Hartree) or that of all calculations. Without a gap the occupations are smeared; with one,
        only the filled bands are computed. Which of the two it is is decided anew every time, because a gap can open or close when atoms move or the
        cell changes; the last answer is what is tried first. Every cycle starts from the density and the states of the one before. The first one with
        spin-orbit coupling starts from one without it, which costs a small part of the time and leaves little to do."""
        if crystal.spinor and not self.past.last:
            c = crystal
            plain = Crystal(
                c.cell,
                c.places - c.moved,
                c.kinds,
                c.cutoff,
                symmetry=c,
                U=c.U,
                charge=self.charge,
                layer=c.layer,
            )
            self.say('first without spin-orbit coupling')
            self._solve(plain, kpts, max(self.accuracy, HEAD_START))
        return self._solve(crystal, kpts, accuracy or self.accuracy)

    def _nearing(self, crystal, force, look):
        """(ground state, look(ground state)) for atoms on their way to rest. force: the largest one of the step before, see enough(); None at the last
        step. look() tells first whether the way ends here. Only then the cycle goes on to its full accuracy."""
        loose = self.accuracy if force is None else self.enough(force)
        r = self.solve(crystal, accuracy=loose)
        seen = look(r)
        if seen[0] and loose > self.accuracy:
            r = self.solve(crystal)
            seen = look(r)
        return r, seen

    def _solve(self, crystal, kpts, accuracy):
        self.cycles += 1
        self.say(f'cycle {self.cycles}, goal {accuracy * HARTREE:.2e} eV')
        magnet = crystal.spins == 2
        # filled states, empty ones for a metal
        more = abs(crystal.moments.sum()) if magnet else 0
        n, spare = math.ceil((self.electrons + more) / crystal.room - 1e-9), 8 // crystal.room
        pull = self.attraction(crystal) if self.dispersion else (0.0, 0.0)

        def log(step, energy, change, products):
            self.say(f'step {step:3d}  energy {energy * HARTREE:.6f} eV  change {change * HARTREE:.2e} eV')

        def cycle(before, last, look=True, tol=accuracy, patient=False, **more):
            """last: there is no other way, so a cycle that does not settle is an error. patient: one that gets nowhere goes on nevertheless."""
            if self.hybrid:
                more['tell'] = self.say
            else:
                more |= {
                    'look': look,
                    'share': self._share(crystal, kpts or self.kpts),
                    'shift': self.shift,
                    'patient': last or patient,
                }
            r = (ground_state_with_exchange if self.hybrid else ground_state)(
                crystal,
                kpts or self.kpts,
                functional=self.functional,
                tol=tol,
                log=log,
                before=before,
                each=self.each,
                pull=pull,
                **more,
            )
            torn = 'torn' in r
            ends = 'no gap: a level is half full' if torn else f'not converged after {r["steps"]} steps'
            self.say('converged' if r['converged'] else ends)
            if last and not r['converged'] and not torn:
                took = (
                    f'{r["rounds"]} rounds of the exact exchange' if 'rounds' in r else f'{r["steps"]} steps'
                )
                raise NotConverged(f'convergence NOT achieved after {took}')
            return r

        least = max(INSULATOR * self.smearing, 1e-3)
        before = self.past.last if self.hybrid else self.past if self.past.last else None
        if not self.metal and not magnet:  # nobody knows how a magnet will divide its electrons
            # from a second start on a state is missing only if a level has crossed the gap, and that _gap() finds out
            known = len(self.past) > 1
            r = cycle(before, last=not self.smearing, look=not known)
            sure = [self.rooms.left(crystal, k) > least for k in r['k']]
            word = 'at least ' if all(sure) or (any(sure) and not self.hybrid) else 'at most ' * self.hybrid
            gap = self._gap(r, 5e-3, least) if r['converged'] else 0.0
            if gap < 0 and known and not self.hybrid:
                self.say('an empty level has come down: once more')
                r = cycle(before, last=not self.smearing)
                gap = self._gap(r, 5e-3, least) if r['converged'] else 0.0
            if r['converged']:
                self.metal = gap < least
                self.say(
                    f'gap on the grid {word}{gap * HARTREE:.3f} eV: '
                    + ('the occupations need a smearing' if self.metal else 'an insulator')
                )
                self.past.keep(r)
                if not self.metal:
                    return r
                # A good start for the cycle with smearing. But with exact exchange or a Hubbard U a wrong filling keeps itself alive: InSb with
                # HSE06 stays 0.1 eV above its ground state
                if not (self.hybrid or self.hubbard):
                    before = self.past
            if not self.smearing:
                raise ValueError('This material has no gap. It needs a smearing.')
        width = self.smearing or LITTLE  # it does nothing where there is a gap of some widths
        more = {'smearing': 'cold', 'bands': max(n + spare, int(1.2 * n), self.room // crystal.room)}
        sure = min(self.tops.left(crystal, k) for k in crystal.kpoints(kpts or self.kpts, self.shift)[0]) > 0
        r = None  # what the cycle without smearing left behind: its projectors would take up as much memory again
        if magnet and before is None and width < EASY and not self.hybrid:
            self.say(f'first with a smearing of {EASY * HARTREE:g} eV')
            r = cycle(None, last=False, look=not sure, tol=max(accuracy, HEAD_START), width=EASY, **more)
            before = r if r['converged'] else None
        r = cycle(before, last=False, look=not sure, width=width, **more)
        if not r['converged']:
            # a level that flips between full and empty. A wide smearing holds it still; from there it is a small step back
            self.say(f'once more by way of a smearing of {10 * width * HARTREE:g} eV')
            r = None
            r = cycle(None, last=True, width=10 * width, **more)
            r = cycle(r, last=False, patient=True, width=width, **more)
            if not r['converged']:
                a, b = width * HARTREE, 10 * width * HARTREE
                raise NotConverged(
                    f'convergence NOT achieved with a smearing of {a:g} eV, but with one of {b:g} eV'
                )
        if (count := r['bands'].shape[1]) > more['bands']:
            self.say(f'the highest band held electrons: {count} bands instead of {more["bands"]}')
        self.room = count * crystal.room
        self.past.keep(r)
        if not sure:
            tops = r['bands'].max(axis=1).reshape(crystal.spins, -1).min(axis=0)
            for k, top in zip(r['k'], tops):  # what is higher than these may be missing
                self.tops.note(crystal, k, top - r['fermi'] - 5 * width)
        counts, top, bottom = whole_bands(
            r['bands'], round(self.electrons / crystal.holds), crystal.spins, self.unpaired
        )
        self.metal = self.odd or bottom - top < least
        if magnet:
            held = (r['weights'][:, None] * r['occupations']).reshape(2, -1).sum(axis=1)
            self.full = [math.ceil(x - 1e-6) for x in held] if self.metal else list(counts)
            self.say(f'{held[0]:.4f} electrons with spin up, {held[1]:.4f} with spin down')
            if self.metal and not self.smearing:
                raise ValueError('This magnet has no gap. It needs a smearing.')
        return r

    def _share(self, crystal, kpts):
        """What makes the Points of a cycle: helpers that divide the momenta among each other, unless a few large ones are better divided themselves."""
        if together(crystal.spins * len(crystal.kpoints(kpts, self.shift)[0]), self.cores, crystal.size):
            return Points
        self.helpers = self.helpers or Helpers(self.cores)
        return self.helpers.points

    def revived(self, c, r, kpts=None):
        """The ground state r of c, or a lower one with moments. Every cycle starts from the electrons of the ones before, so moments that vanish once stay
        away. Where all have, this starts once more from the moments that were given."""
        if c.spins == 1 or np.abs(moments(c, r)['moments']).max() > GONE:
            return r
        self.say('the moments have vanished: once more from the start')
        known = self.past, self.metal, self.full, self.room
        self.past = History(1 if self.hybrid else ROOM)
        new = self.solve(c, kpts)
        if new['energy'] < r['energy'] - LESS:
            return new
        self.past, self.metal, self.full, self.room = known
        return r

    def attraction(self, crystal):
        """Energy and forces of the attraction between distant atoms."""
        return attraction(*self.dispersion, crystal, self.symbols)

    def _gap(self, r, tol=1e-3, enough=np.inf):
        """From the highest filled to the lowest empty state on the grid (Hartree); below zero if a lower state was missing among the filled ones. tol:
        residual of the empty states. enough: nobody looks where the gap must be larger than this, because it was wide the last time and the atoms
        have hardly moved. The answer is then the least that it can be. With exact exchange the search ends as soon as this is certain."""
        c, momenta = r['crystal'], range(len(r['points']))
        rooms = np.array([self.rooms.left(c, k) for k in r['k']])
        look = [i for i in momenta if rooms[i] <= enough]
        if self.hybrid and look:
            look = list(momenta)
        if not look:
            return rooms.min()
        filled = math.ceil(self.electrons / c.holds - 1e-9)
        top = r['bands'][:, filled - 1].max()
        count = filled + 2 // c.holds  # with spin-orbit coupling two states often have one energy

        def starts(p, x):
            return np.hstack([p.own(x), guess(p, count)]) if p.dimension > FULL else None

        fock = r['fock'] or [None] * len(momenta)

        some = [r['starts'][i] if i in look else None for i in momenta]
        settings = {'V': r['V'], 'W': r['W'], 'U': r['U'], 'filled': filled, 'n': count - filled, 'tol': tol}
        found = r['points'].every(lowest_empty, some, fock, **settings)
        level = np.array([found[i][0][0] for i in look])
        for i in look:  # good for the next search, too
            r['starts'][i] = np.hstack([r['starts'][i][:, :filled], found[i][1]])
        if self.hybrid:
            # That was in the exchange between the filled states alone. The rest of it lowers the empty ones, by about as much at every momentum
            best, shift = np.inf, None
            for i in np.argsort(level):
                metal = best < top + enough < np.inf
                if metal or (shift is not None and level[i] - UNEVEN * shift > min(best, top + enough)):
                    break
                p, F = r['points'][i], fock[i]
                p.set(r['V'], r['W'], F, r['U'])
                known = r['states'][i][:, :filled], F
                found = states_at(r['exchange'], p, count, starts(p, r['starts'][i]), tol, known=known)[0]
                p.forget()
                best = min(best, found[filled])
                shift = max(shift or 0, level[i] - found[filled])
            level = np.full(len(level), best)
        rooms[look] = level - top
        for i in look:
            self.rooms.note(c, r['k'][i], rooms[i])
        return rooms.min()

    def _gap_of_magnet(self, r, tol=1e-3):
        """The same for a magnet, whose states just above the gap are known, but not well."""
        felt = {name: r[name] for name in 'VWU'}
        nothing = [None] * len(r['k'])
        found = r['points'].every(
            solved,
            r['starts'],
            r['fock'] or nothing,
            nothing,
            bands=max(self.full) + 1,
            limit=tol,
            look=True,
            **felt,
        )
        _, top, bottom = whole_bands(np.array([e for e, _ in found]), round(self.electrons), 2, self.unpaired)
        return bottom - top

    def empty(self, c, r, count, tol=1e-4):
        """The lowest empty states of an insulator, `count` at every momentum of the grid: energies [momentum, state]."""
        filled, points = r['bands'].shape[1], r['points']
        fock = r['fock'] or [None] * len(points)
        settings = {'V': r['V'], 'W': r['W'], 'U': r['U'], 'filled': filled, 'n': count, 'tol': tol}
        found = points.every(lowest_empty, r['starts'], fock, **settings)
        if not self.hybrid:
            return np.array([e for e, _ in found])
        out = []  # that was in the exchange between the filled states alone
        for p, F, x, (_, y) in zip(points, fock, r['states'], found):
            p.set(r['V'], r['W'], F, r['U'])
            start = np.hstack([p.own(x[:, :filled]), p.own(y)])
            e = states_at(r['exchange'], p, filled + count, start, tol, known=(x[:, :filled], F))[0]
            p.forget()
            out.append(e[filled : filled + count])
        return np.array(out)

    def _alone(self, *work):
        """Like self.each, for work that may contain an exact exchange. That one shares itself out among the workers, and a worker that waited for
        other workers would wait for ever."""
        return (map if self.hybrid else self.each)(*work)

    def ground_state(self, with_forces=True):
        """Total energy, energies of the states on the grid, and forces."""
        c = self.crystal()
        r = self.solve(c)
        self.save(energy_eV=r['energy'] * HARTREE, **self._levels(c, r))
        if with_forces:
            self.save(forces=(forces(c, r, self.each) * HARTREE / BOHR).tolist())
        return c, r

    def _levels(self, c, r):
        """What planewave.json tells about the electrons of a ground state. In a magnet the energies are [spin, momentum, band]."""
        E, k = r['bands'] * HARTREE, r['k'][: len(r['k']) // c.spins]
        out = {'metal': bool(self.metal), 'fermi': r['fermi'] * HARTREE, 'kpts': k.tolist()}
        out['eigenvalues'] = (E if c.spins == 1 else E.reshape(2, len(k), -1)).tolist()
        return out if c.spins == 1 else out | moments(c, r)

    @staticmethod
    def _directions(r):
        """A ground state as the electrons with each direction of the spin have it. Without magnetism it is the same for both."""
        c, n = r['crystal'], len(r['k']) // r['crystal'].spins
        if c.spins == 1:
            return [r]
        out = []
        for spin in range(2):
            some = slice(spin * n, (spin + 1) * n)
            mine = {
                x: r[x][some] for x in ('k', 'weights', 'bands', 'occupations', 'states', 'starts', 'waves')
            }
            mine |= zip('VWU', c.felt(spin, r['V'], r['W'], r['U']))
            if r['fock']:
                mine |= {'fock': r['fock'][some], 'exchange': r['exchange'].alone[spin]}
            out.append({**r, **mine, 'points': [r['points'][i] for i in range(len(r['k']))[some]]})
        return out

    def _only_without_spin(self, what):
        if self.spins == 2:
            raise ValueError(f'{what} of a magnet is more than this program can do.')

    def density(self, c, r):
        """density.npz: valence density n, electron localisation, and the densities r_X, n_X of the free atoms that the pseudopotentials describe."""
        # The crystal had been moved to have its inversion centre in the origin
        back = np.exp(2j * np.pi * c.m @ c.moved)
        n, elf = c.real(r['density'] * back), c.real(c.waves(localisation(r)) * back)
        found = {'n': n / BOHR**3, 'elf': np.clip(elf, 0, 1)}
        if c.spins == 2:
            found['spin'] = c.real((r['rho'][0] - r['rho'][1]) * back) / BOHR**3
        for e, p in zip(self.symbols, self.kinds):
            use = p.r > 1e-3
            found['r_' + e] = p.r[use] * BOHR
            found['n_' + e] = p.rho[use] / (4 * np.pi * found['r_' + e] ** 2 * BOHR)
        np.savez_compressed('density.npz', **{k: v.astype(np.float32) for k, v in found.items()})

    def stress(self, c, r):
        """(stress, the part of it that the finite cutoff would hide), eV/Angstrom^3, positive when the cell wants to shrink. With that part the cell is
        at rest where its energy at this cutoff is lowest."""
        more = missing(c, r)
        more_energies = [lambda x: self.attraction(x)[0]] if self.dispersion else []
        if self.hybrid:
            weights = r['weights'][:, None] * r['occupations']
            more_energies.append(r['exchange'].held(r['points'], r['states'], weights))
        unit = HARTREE / BOHR**3
        return (stress(c, r, more_energies, self.each) + more) * unit, more * unit

    def relax(self, largest_force, steps=60, cell=False, empty=()):
        """Moves the atoms until no force is larger than largest_force (eV/Angstrom). The steps start from the stiffness of the bonds (bonds.py).
        cell: the cell moves too, until the stress is below REST as well, but not along its rows in `empty`, where empty space surrounds a layer or a chain."""
        start = self.symbols, self.places @ self.cell, self.cell
        atoms = Flexible(*start, empty) if cell else Places(*start)
        begin = functools.partial(Walk, atoms, *((atoms.put, atoms.length) if cell else ()))
        walk, frames, revived, top = begin(), [], False, FIRST * largest_force
        for step in range(steps + 1):
            places = atoms.positions @ np.linalg.inv(atoms.cell)
            c = self.crystal(atoms.cell, places)
            look = functools.partial(self._at_work, atoms, c, largest_force, cell)
            r, (rest, top, F, all_forces, S) = self._nearing(c, top if step < steps else None, look)
            x, more = atoms.positions, {}
            if cell:
                x, more = atoms.coordinates(), {'pressure_GPa': -np.trace(S[0]) / 3 * GPA}
                self.save(stress_GPa=(S[0] * GPA).tolist(), basis_stress_GPa=(S[1] * GPA).tolist())
            frames.append(
                {
                    'cell': atoms.cell.tolist(),
                    'pos': places.tolist(),
                    'e': r['energy'] * HARTREE,
                    'fmax': top,
                    **more,
                }
            )
            self.save(
                frames=frames,
                energy_eV=frames[-1]['e'],
                forces=F.tolist(),
                relaxed=bool(rest),
                **self._levels(c, r),
            )
            self.progress(step, steps, f'relaxation step {step}: largest force {top:.3f} eV/A')
            if rest and step < steps and not revived and self.revived(c, r) is not r:
                walk, revived = begin(), True  # with moments the forces are others
                continue
            if rest or step == steps:
                return
            walk.next(x, all_forces)

    def _at_work(self, atoms, c, largest_force, cell, r):
        """What moves the atoms, and with `cell` the cell: (whether they are at rest, the largest force, those on the atoms, those and the ones on the
        cell, the stress as from stress())."""
        F, S = forces(c, r, self.each) * HARTREE / BOHR, None
        rest, all_forces = True, F
        if cell:
            S = self.stress(c, r)
            all_forces = atoms.forces(F, S[0])
            rest = np.abs(atoms.inside @ S[0] @ atoms.inside).max() * GPA < REST
        top = float(np.linalg.norm(all_forces, axis=1).max())
        return bool(rest and top < largest_force), top, F, all_forces, S

    def _at_rest(self, cell, places, largest_force, steps=20):
        """Moves the atoms in a cell that stays as it is: (crystal, its ground state, places, whether they are at rest)."""
        atoms = Places(self.symbols, places @ cell, cell)
        walk, top = Walk(atoms), FIRST * largest_force
        for step in range(steps + 1):
            places = atoms.positions @ np.linalg.inv(cell)
            c = self.crystal(cell, places)
            look = functools.partial(self._at_work, atoms, c, largest_force, False)
            r, (rest, top, F, *_) = self._nearing(c, top if step < steps else None, look)
            if rest or step == steps:
                break
            walk.next(atoms.positions, F)
        return c, r, places, rest

    def elastic(self, strains, amplitude, largest_force):
        """The stress in a cell that is strained a little up and down in each of the ways `strains`, numbers in the order xx yy zz yz xz xy. The atoms
        follow the strain until no force is larger than largest_force (eV/Angstrom). The stiffness is the slope of the stress."""
        found, relaxed = {}, True
        for i, way in enumerate(strains):
            a, b = VOIGT[way]
            places = self.places
            for j, sign in enumerate((1, -1)):
                self.progress(
                    2 * i + j, 2 * len(strains), f'strain {"xyz"[a]}{"xyz"[b]} {sign * amplitude:+.3f}'
                )
                e = np.zeros((3, 3))
                e[a, b] += sign * amplitude / 2
                # A stretch by the amplitude, or a shear of the usual (engineering) size
                e[b, a] += sign * amplitude / 2
                # the second time the atoms start where they went before, seen in a mirror: they follow a small strain in proportion
                c, r, places, rest = self._at_rest(
                    self.cell @ (np.eye(3) + e), 2 * self.places - places, largest_force
                )
                relaxed &= rest
                S = self.stress(c, r)[0] * GPA
                found[f'{way}{"+" if sign > 0 else "-"}'] = [S[m, n] for m, n in VOIGT]
                self.save(elastic=found, relaxed=relaxed, metal=bool(self.metal))

    def displacements(self, moves):
        """The forces (eV/Angstrom) on all atoms when one of them has moved. moves: [(number of the atom, (x, y, z) in Angstrom)]."""
        found = []
        for i, (atom, by) in enumerate(moves):
            self.progress(i, len(moves), f'displacement {i + 1} of {len(moves)} ({len(self.symbols)} atoms)')
            places = self.places.copy()
            places[atom] += np.array(by) @ np.linalg.inv(self.cell)
            c = self.crystal(places=places)
            r = self.solve(c)
            found.append((forces(c, r, self.each) * HARTREE / BOHR).tolist())
            self.save(phonon_forces=found, metal=bool(self.metal))

    def equation_of_state(self, scales):
        """Total energy against the volume. scales: factors on the lattice constants."""
        V, E, m = [], [], []
        for i, s in enumerate(scales):
            self.progress(i, len(scales), f'volume {i + 1} of {len(scales)}')
            c = self.crystal(self.cell * s)
            r = self.revived(c, self.solve(c))
            E.append(r['energy'] * HARTREE)
            V.append(abs(np.linalg.det(self.cell * s)))
            self.save(volumes=V, energies=E)
            if self.spins == 2:
                m.append(float(np.abs(moments(c, r)['moments']).sum()))
                self.save(volume_moments=m)

    def converge(self, cutoffs, grids):
        """Total energy and gap against the cutoff (eV) and the grid of momenta."""
        out, total = {'ecut': [], 'kpts': []}, len(cutoffs) + len(grids)
        for name, values in (('ecut', cutoffs), ('kpts', grids)):
            for v in values:
                done = len(out['ecut']) + len(out['kpts'])
                self.progress(
                    done, total, f'cutoff {v} eV' if name == 'ecut' else f'grid {" x ".join(map(str, v))}'
                )
                c = self.crystal(cutoff=v / HARTREE if name == 'ecut' else None)
                kpts = None if name == 'ecut' else tuple(v)
                r = self.revived(c, self.solve(c, kpts), kpts)
                look = self._gap if self.spins == 1 else self._gap_of_magnet
                gap = 0.0 if self.metal else look(r) * HARTREE
                momenta = len(r['k']) // self.spins
                out[name].append([v, r['energy'] * HARTREE / len(self.symbols), max(gap, 0.0), momenta])
                self.save(converge=out)

    # ---- the bands everywhere, from the reduced basis
    def bands(self, path, empty=8, spacing=0.06, dos=True, masses=True, density=False, compare=False):
        """The ground state, then energies on the path (fractions), on a mesh through the whole zone (spacing: 1/Angstrom) and around the edges.
        density: also keep where the electrons are. compare: with spin-orbit coupling, also the bands on the path without it."""
        n = 4
        if compare and self.spin_orbit:
            self.progress(0, n, 'Without spin-orbit coupling')
            self._without(path, (empty + 1) // 2, spacing)
        self.progress(0, n, 'Self-consistent ground state')
        c, r = self.ground_state(with_forces=False)
        if density:
            self.density(c, r)
        self.progress(1, n, 'Exact solutions for the reduced basis')
        parts, twice = self.everywhere(c, r, empty)
        self._describe(*parts)
        self.progress(2, n, 'Bands on the path')
        along = [self._along(b, path) for b in parts] * twice
        self.save(path=along if self.spins == 2 else along[0])
        size = self._size(c, spacing)
        found = [self._on_mesh(b, size, lambda text: self.progress(3, n, text)) for b in parts] * twice
        parts = parts * twice
        (k, w, *_), E, v = found[0], *(np.array([x[i] for x in found]) for i in (2, 3))
        self._gap_of_mesh(E)
        e = np.round((E if self.spins == 2 else E[0]) * HARTREE, 5)
        self.save(mesh={'grid': size.tolist(), 'k': np.round(k, 6).tolist(), 'e': e.tolist()})
        if not self.metal:
            self._edges(parts, k, E, size, masses)
        if dos:
            self._density_of_states(c, size, w, E, v)

    def everywhere(self, c, r, empty):
        """(bases, how many directions of the spin each stands for): the Hamiltonian of a ground state at every momentum of the zone, for its filled bands
        and `empty` more. A magnet has one basis for each direction, unless both have the same bands."""
        parts, each = [], self._directions(r)
        same = c.balanced and np.abs(np.subtract(*(x['bands'] for x in each))).max() < ALIKE
        for x in each[: 1 if same else None]:
            parts.append(self._basis(c, x, max(self.full) + empty))
            if self.hybrid:
                self._exchange(parts[-1], x)
        return parts, 1 + same

    def _basis(self, c, r, bands, seeds=(), **more):
        """The Hamiltonian of a ground state in a basis of its own states, for all momenta, but without the exact exchange."""
        more['seeds'] = [
            *seeds,
            *(r['exchange'].inside(Wedge(c), r['points'], r['states']) if self.hybrid else ()),
        ]
        return Reduced(
            c, r['V'], bands, r['W'], r['U'], log=self.say, each=self.each, cores=self.cores, **more
        )

    def _exchange(self, b, r):
        """Adds the exact exchange to it. Its energies are known for the filled states at the momenta of the grid and show the error."""
        states = r['exchange'].inside(b.wedge, r['points'], r['states'])
        true = [-(np.abs(F.conj().T @ x) ** 2).sum(axis=0) for F, x in zip(r['fock'], r['states'])]
        filled = r['occupations'] > 0.01
        if not filled.any():  # nothing to exchange with
            return
        for goal in (GOAL, GOAL / 10):
            b.exchange(r['exchange'], goal=goal)
            found = [b.exchange_of(b.wedge(p.k)[0], *x) for p, x in zip(r['points'], states)]
            b.fock_miss = float(np.abs(np.array(found) - true)[filled].max())
            if b.fock_miss < MISS:
                break
        self.say(f'exact exchange for all momenta, error {b.fock_miss * HARTREE * 1e3:.2f} meV')

    def _along(self, b, path):
        """Bands on the path, eV."""
        parts = np.array_split(np.array(path), max(1, min(self.cores, len(path) // 8)))
        return (np.concatenate(list(self.each(b.solve, parts))) * HARTREE).tolist()

    def _mesh(self, b, spacing, tell):
        """Energies and slopes of the bands on an even mesh through the zone: (its size, momenta, weights, energies, slopes)."""
        size = self._size(b.crystal, spacing)
        return size, *self._on_mesh(b, size, tell)

    @staticmethod
    def _size(c, spacing):
        """The even mesh through the zone whose momenta are no farther apart than this (1/Angstrom)."""
        return np.maximum(np.ceil(np.linalg.norm(c.reciprocal, axis=1) / BOHR / spacing).astype(int), 1)

    def _on_mesh(self, b, size, tell):
        """(momenta, weights, energies, slopes) of the bands on a mesh of this size."""
        k, w = b.crystal.kpoints(size)
        tell(f'Bands on a mesh of {" x ".join(map(str, size))}: {len(k)} momenta')
        parts = np.array_split(k, max(1, min(self.cores, len(k) // 64)))
        found = list(self.each(lambda q: b.solve(q, slopes=True), parts))
        return k, w, *(np.concatenate([x[i] for x in found]) for i in (0, 1))

    def _gap_of_mesh(self, E):
        """Whether it is a metal, from the energies on a mesh that is finer than the grid of the ground state. E: [momentum, band], in a magnet
        [spin, momentum, band]."""
        E = E.reshape(-1, E.shape[-1])
        counts, top, bottom = whole_bands(E, round(self.electrons / self.holds), self.spins, self.unpaired)
        if not self.metal and bottom <= top:
            self.metal = True
            self.say('the bands overlap between the momenta of the grid: a metal')
            self.save(metal=True)
        elif self.metal and not self.odd and bottom - top > SLIT:
            self.metal, self.full = False, list(counts)
            self.say('the occupations were smeared, but there is a gap: a semiconductor')
            self.save(metal=False)

    def _without(self, path, empty, spacing):
        """The bands and the gap without spin-orbit coupling, to compare with. The cycle with it starts from here."""
        c, filled = self.crystal(spinor=False), math.ceil(self.electrons / 2 - 1e-9)
        r = self._solve(c, None, self.accuracy)
        b = self._basis(c, r, filled + empty)
        if self.hybrid:
            self._exchange(b, r)
        self.save(path_without=self._along(b, path))
        size, k, _, E, _ = self._mesh(b, spacing, self.say)
        if not self.odd and E[:, filled - 1].max() < E[:, filled].min():
            self.save(edges_without=self._extremes(b, k, E, size, filled)[0])

    @staticmethod
    def _inside(c, size):
        """Points spread evenly through one cell of the mesh, from its centre (1/bohr). The cell is the one with the full symmetry (Wigner and Seitz),
        because the slopes of the bands belong to one of several equivalent momenta."""
        t = (np.arange(PARTS) + 0.5) / PARTS - 0.5
        inside = np.stack(np.meshgrid(t, t, t, indexing='ij'), -1).reshape(-1, 1, 3)
        near = np.stack(np.meshgrid(*[(-1, 0, 1)] * 3, indexing='ij'), -1).reshape(1, -1, 3)
        images = (inside + near) @ (c.reciprocal / size[:, None])
        return images[np.arange(len(images)), (images**2).sum(axis=-1).argmin(axis=1)]

    def _density_of_states(self, c, size, w, E, v):
        """Inside each cell of the mesh the bands go on linearly with their slopes, so the mesh can be coarse compared with the steps of the curve.
        E: as in _gap_of_mesh(), v: their slopes."""
        E, v = E.reshape(self.spins, *E.shape[-2:]), v.reshape(self.spins, *v.shape[-3:])
        inside = self._inside(c, size)
        low, high = E.min() * HARTREE - 1, E[:, :, -1].min() * HARTREE  # above that, bands are missing
        edges, weights = np.arange(low, high, BIN), np.broadcast_to(w[:, None], E.shape[1:])
        least, most = np.full((self.spins, E.shape[2]), -np.inf), np.full((self.spins, E.shape[2]), np.inf)
        if not self.metal:  # no state lies in the gap, whatever the slope says
            for spin, n in enumerate(self.full):
                most[spin, :n], least[spin, n:] = (self.results['edges'][x] for x in ('vbm', 'cbm'))

        def states(d):
            shifted = [np.clip((e + u @ d) * HARTREE, a, b) for e, u, a, b in zip(E, v, least, most)]
            return np.array([np.histogram(x, bins=edges, weights=weights)[0] for x in shifted])

        each = sum(self.each(states, inside)) * self.holds / len(inside) / BIN  # states per eV
        count = each.sum(axis=0)
        out = {
            'e': np.round((edges[1:] + edges[:-1]) / 2, 5).tolist(),
            'total': np.round(count, 5).tolist(),
            'mesh': size.tolist(),
            'momenta': E.shape[1],
        }
        if self.spins == 2:
            out['spins'] = np.round(each, 5).tolist()
        if self.metal:  # the level up to which this curve holds all electrons
            i = int(np.searchsorted(filled := np.cumsum(count) * BIN, self.electrons))
            out['fermi'] = float(
                edges[i] + BIN * (self.electrons - (filled[i - 1] if i else 0)) / max(count[i] * BIN, 1e-12)
            )
        self.save(dos=out)

    def _describe(self, *parts):
        """parts: the basis, or those for both directions of the spin."""
        self.save(
            basis={
                'momenta': sum(len(b.chosen) for b in parts),
                'functions': max(b.basis.shape[1] for b in parts),
                'waves': len(parts[0].m),
                'error_meV': max(b.error + b.fock_miss for b in parts) * HARTREE * 1000,
            }
        )

    def _extremes(self, b, k, E, size, n, flat=None):
        """The top of the n filled and the bottom of the empty bands in the whole zone, and the smallest direct gap: from the best momenta of the mesh
        in ever smaller steps, with the help of a parabola through the momenta around the best one. flat: the direction across a layer, in which nothing
        moves. ({name: eV or momentum}, {name: (height in Hartree, momentum)})"""
        look = {'cbm': lambda e: e[:, n]}
        if n:  # one direction of the spin of a magnet may have no electrons at all
            look |= {'vbm': lambda e: -e[:, n - 1], 'direct': lambda e: e[:, n] - e[:, n - 1]}
        free = np.arange(3) != flat
        ways = [(-1, 0, 1) if x else (0,) for x in free]
        steps = np.stack(np.meshgrid(*ways, indexing='ij'), -1).reshape(-1, 3)
        i, j = np.triu_indices(3)
        fit = np.linalg.pinv(np.hstack([np.ones((len(steps), 1)), steps, steps[:, i] * steps[:, j]]))
        out, known = {}, {}

        def bottom(y):
            """Where the parabola through these values has its lowest point, in steps, or the centre if there is none close by."""
            _, *slope, xx, xy, xz, yy, yz, zz = fit @ y
            bend = np.array([[2 * xx, xy, xz], [xy, 2 * yy, yz], [xz, yz, 2 * zz]]) + np.diag(1.0 - free)
            if np.linalg.eigvalsh(bend)[0] <= 1e-9:
                return np.zeros(3)
            return np.clip(-np.linalg.solve(bend, slope), -1, 1)

        def bands_at(q):
            """Each momentum once: symmetry makes most of the 27 around a corner of the zone equal, and the searches cross each other."""
            names = [tuple(x) for x in np.round(b.wedge(q), 9) + 0.0]
            new = [x for x in dict.fromkeys(names) if x not in known]
            if new:
                parts = np.array_split(np.array(new), min(self.cores, len(new)))
                found = self.each(lambda x: b.solve(x, fold=False, n=n + 1), parts)
                known.update(zip(new, np.concatenate(list(found))))
            return np.array([known[x] for x in names])

        for name, height in look.items():
            best = (np.inf, None)
            for i in np.argsort(height(E), kind='stable')[:3]:
                x, h, step = k[i], height(E[i : i + 1])[0], 0.5 / size * free
                while step.max() > 2e-5:
                    y = height(bands_at(x + steps * step))
                    j = int(y.argmin())
                    if y[j] < h - 1e-9:
                        x, h = x + steps[j] * step, y[j]
                        continue
                    there = x + bottom(y) * step
                    low = height(bands_at(there[None]))[0]
                    if low < h:
                        x, h = there, low
                    step = step / 8
                if h < best[0] - 1e-8:
                    best = h, x
            out[name] = best
        return _named(out), out

    def _edges(self, parts, k, E, size, masses, flat=None):
        """The gap, and the energies close to its edges, whose curvature gives the masses. parts: the basis for each direction of the spin,
        E: [spin, momentum, band]."""
        found = [self._extremes(b, k, e, size, n, flat)[1] for b, e, n in zip(parts, E, self.full)]
        # the direction of the spin that each edge belongs to
        out, at = {}, {}
        for x in ('vbm', 'cbm', 'direct'):
            out[x], at[x] = min(((y[x], s) for s, y in enumerate(found) if x in y), key=lambda z: z[0][0])
        more = {} if self.spins == 1 else {'spins': at, 'each': [_named(x) for x in found]}
        self.save(edges={**_named(out), **more})
        if not masses:
            return
        X, Y, Z = np.eye(3)
        ways = [X, Y, Z, X + Y, X + Z, Y + Z]
        offsets = np.array([0 * X] + [s * d for d in ways for s in (1, -1)]) * STENCIL * BOHR
        stencil = {'h': STENCIL, 'order': 'centre, then +/- x, y, z, xy, xz, yz'}
        for edge in ('vbm', 'cbm'):
            b, n = parts[at[edge]], self.full[at[edge]]
            x, turn = b.wedge(out[edge][1], turns=True)
            around = x + offsets @ np.linalg.inv(b.crystal.reciprocal) @ turn[0]
            e = b.solve(around, common=True, fold=False) * HARTREE
            stencil[edge] = (e[:, max(0, n - 6) : n] if edge == 'vbm' else e[:, n : n + 4]).tolist()
        self.save(mass_stencil=stencil)

    # ---- how charge moves
    def transport(self, window=1.0, reach=0.1, spacing=0.04, finer=(0.25, 0.08), flat=None):
        """How many states there are close to the band edges, or to the Fermi level of a metal, and how fast they are.

        window: energies that are kept beyond an edge, eV. reach: so far a momentum may speak for its surroundings. spacing: of the first mesh, 1/bohr.
        finer: this close to an edge (eV) the mesh becomes 3 and then 6 times finer. flat: the direction across the vacuum of a single layer."""
        self._only_without_spin('Transport')
        n = 4
        self.progress(0, n, 'Self-consistent ground state')
        c, r = self.ground_state(with_forces=False)
        self.progress(1, n, 'Exact solutions for the reduced basis')
        b, near = self._as_far_as(c, r, window / HARTREE, flat)
        self._describe(b)
        self.progress(3, n, 'How fast the states are')
        found = movement(
            b,
            near,
            window / HARTREE,
            None if self.metal else self.filled,
            reach=reach,
            spacing=spacing,
            finer=np.array(finer) / HARTREE,
            flat=flat,
            each=self.each,
            cores=self.cores,
            tell=lambda share: self.progress(3 + share, n, 'How fast the states are'),
        )
        area = None if flat is None else np.linalg.norm(np.cross(*np.delete(c.cell, flat, axis=0)))
        self.save(
            transport={
                'electrons': float(self.electrons),
                'volume': float(c.volume),
                'height': None if area is None else float(c.volume / area * BOHR),
                'soc': self.spin_orbit,
                'bands': b.basis.shape[1],
                'miss': (b.error + b.fock_miss) * HARTREE,
                **found,
            }
        )

    def _as_far_as(self, c, r, beyond, flat=None, steps=4):
        """A reduced basis whose bands go this far (Hartree) above the gap or the Fermi level, and these levels: [Fermi level] or [top of the filled
        bands, bottom of the empty ones]. How many bands that takes is known only when it is there. flat: the direction across a single layer. steps: of the
        calculation, of which this is the third."""
        count, known = self.filled + 8 // c.holds, ()
        while True:
            b = self._basis(c, r, count, known, tol=FINE)
            if self.hybrid:
                self._exchange(b, r)
            size = self._size(c, 0.06)
            if flat is not None:
                size[flat] = 1
            k, w, E, v = self._on_mesh(b, size, lambda text: self.progress(2, steps, text))
            self._gap_of_mesh(E)
            if self.metal:
                self._density_of_states(c, size, w, E, v)
                near = [self.results['dos']['fermi'] / HARTREE]
            else:
                near = [E[:, self.filled - 1].max(), E[:, self.filled].min()]
            top, bottom = E[:, -1].min(), E.min()
            if top > near[-1] + beyond:
                break
            self.say(f'{count} bands do not reach far enough')
            # the number of bands grows with energy as for free electrons
            count = 1 + math.ceil(count * ((near[-1] + beyond - bottom) / (top - bottom)) ** 1.5)
            known = [(b.m, b.basis)]
        if not self.metal:
            self._edges([b], k, E[None], size, masses=False, flat=flat)
            near = [self.results['edges'][x] / HARTREE for x in ('vbm', 'cbm')]
        return b, near

    # ---- order of the bands
    def topology(self, spacing=0.15, layer=None, wind=False):
        """The topological class of the filled bands, with spin-orbit coupling.

        spacing: the first step along the lines on which the centres of the Wannier functions are followed, 1/Angstrom. layer: the direction across the
        vacuum of a single layer. wind: follow them also where the parities already tell the class."""
        if not self.spin_orbit:
            raise ValueError('The topological class needs spin-orbit coupling.')
        if self.odd:
            raise ValueError(
                'An odd number of electrons per cell: this is a metal, and the invariants are not defined.'
            )
        self.progress(0, 4, 'Self-consistent ground state')
        c, r = self.ground_state(with_forces=False)
        parity = c.inversion
        wind = wind or not parity
        n = 3 + parity + wind * len(planes_of(layer))
        self.progress(1, n, 'Exact solutions for the reduced basis')
        own = np.unique(np.round(Wedge(c)(opposite(layer)), 9), axis=0)
        b = self._basis(c, r, self.filled + 4, exact(c, r, own, self.filled + 4, self.each))
        if self.hybrid:
            self._exchange(b, r)
        self._describe(b)
        size = self._size(c, 0.12)  # the edges are then looked for around its best momenta
        if layer is not None:
            size[layer] = 1
        k, _, E, _ = self._on_mesh(b, size, lambda text: self.progress(2, n, text))
        self._gap_of_mesh(E)
        gap = self._extremes(b, k, E, size, self.filled, layer)[0]
        if not self.metal:
            self.save(edges=gap)
        found = {
            'layer': layer,
            'inversion': parity,
            'direct_gap': gap['direct_gap'],
            'k_direct_gap': gap['k_direct'],
            'gap': gap['cbm'] - gap['vbm'],
        }
        if parity:
            self.progress(3, n, 'Parities of the filled states')
            found |= parities(b, self.filled, layer, self.each)
            least = min(found['points'], key=lambda p: p['gap'])
            if least['gap'] < found['direct_gap']:  # levels that touch by symmetry do so exactly there
                found |= {'direct_gap': least['gap'], 'k_direct_gap': least['k']}
            self.save(topology=found)
        if wind:

            def tell(i, planes):
                self.save(topology={**found, 'planes': planes})
                self.progress(3 + parity + i, n, f'Following the Wannier centres, plane {i + 1}')

            found |= wind_of(b, self.filled, layer=layer, spacing=spacing * BOHR, each=self.each, tell=tell)
            found.setdefault('nu', found['nu_flow'])
            self.save(topology=found)

    # ---- how the bands turn electrons
    def berry(self, path, reach=0.1, spacing=0.01, layer=None):
        """The bands of the whole zone with their Berry curvature and their spin, as patches.Patches in the file patches.npz, and with spin-orbit coupling the
        current of the spin across an electric field.

        path: momenta (fractions) for the bands. reach: distance between the patches, spacing: of the mesh for the current of the spin, 1/bohr. layer: the
        direction across the vacuum of a single layer."""
        self._only_without_spin('The Berry curvature')
        n = 5
        self.progress(0, n, 'Self-consistent ground state')
        c, r = self.ground_state(with_forces=False)
        self.progress(1, n, 'Exact solutions for the reduced basis')
        b, near = self._as_far_as(c, r, WINDOW / HARTREE, layer, n)
        self._describe(b)
        self.progress(3, n, 'Bands on the path')
        self.save(path=self._along(b, path))
        label = 'Curvature and spin around single momenta'
        found, current = patches_of(
            b,
            near,
            self.electrons / self.holds,
            reach=reach,
            flat=layer,
            spacing=spacing,
            each=self.each,
            tell=lambda share: self.progress(4 + share, n, label),
        )
        found.save('patches.npz')
        # how good the bands are between the momenta of the patches
        k = np.random.default_rng(0).random((60, 3)) * [i != layer for i in range(3)]
        e = b.solve(k, common=True, n=found.first + found.n)[:, found.first :]
        close = (e > near[0] - WINDOW / HARTREE) & (e < near[-1] + WINDOW / HARTREE)
        self.save(
            patches={
                'grid': found.grid.tolist(),
                'momenta': len(found.start),
                'states': [found.first, found.n],
                'miss': float(np.abs(found.energies(k) - e * HARTREE)[close].max(initial=0)),
                'spin_current': current,
            }
        )

    # ---- light
    def optics(
        self,
        directions='xyz',
        highest=60.0,
        broadening=0.1,
        *,
        empty=None,
        shift=None,
        gap=None,
        spacing=None,
        reach=None,
        between=None,
    ):
        """The dielectric function for light with its field along each of the directions, up to the energy `highest` (eV).

        In the random-phase approximation with local fields, see dielectric.py. empty: number of empty bands, by default all that light of that energy
        can reach. shift: of all empty bands (eV); without it, whatever makes the gap equal to `gap`. spacing: of the momenta, 1/Angstrom;
        by default finer for a metal, whose Fermi surface needs it.

        reach: also the loss function of charges that pass on a momentum, up to this one (1/Angstrom), see momenta.py. It goes to loss_q.npz. between:
        distance of the momenta (1/Angstrom) for that."""
        self._only_without_spin('The answer to light')
        steps, tenth = 13, -1  # ten of them for the transitions
        self.progress(0, steps, 'Self-consistent ground state')
        c, r = self.ground_state(with_forces=False)
        if reach:
            far = self._size(c, between or (0.18 if self.metal else 0.26))
            momenta = c.kpoints(far)
            steps += len(momenta[0])
        # As many as free electrons would have in this volume, counted from the top of the filled ones
        if empty is None:
            low, high = ((2 * x / HARTREE) ** 1.5 for x in (FILLED, FILLED + highest))
            empty = 2 / c.holds * c.volume * (high - low) / (6 * np.pi**2)
        self.progress(1, steps, 'Exact solutions for the reduced basis')
        b = self._basis(c, r, self.filled + max(4, math.ceil(empty)))
        if self.hybrid:
            self._exchange(b, r)
        self._describe(b)
        size, E = self._size(c, spacing or (0.05 if self.metal else 0.07)), None
        if self.metal:
            k, w, E, v = self._on_mesh(b, size, lambda text: self.progress(2, steps, text))
            self._gap_of_mesh(E)
        eta, grid = broadening / HARTREE, [0.0]
        some = b.solve(np.array(b.chosen)) if E is None else E
        # finer than the broadening where the spectrum has its details
        while grid[-1] < 1.1 * np.ptp(some):
            grid.append(grid[-1] + eta / 2 * (1 + grid[-1] * HARTREE / 15))
        near = np.sort(c.g2[c.g2 / 2 <= LOCAL])[:WAVES]  # the longest waves

        def transitions(filled, drude=None):
            text = f'Transitions on a mesh of {" x ".join(map(str, size))} into {b.bands - self.filled} empty bands'

            def tell(share):
                nonlocal tenth
                if int(10 * share) > tenth:
                    tenth = int(10 * share)
                    self.progress(3 + tenth, steps, text)

            return Transitions(b, filled, size, grid, near[-1] / 2 + 1e-9, drude, each=self.each, tell=tell)

        drude, found = None, 0.0
        if not self.metal:
            T = transitions(self.filled)
            self._gap_of_mesh(T.levels)
        if self.metal:
            if E is None:
                k, w, E, v = self._on_mesh(b, size, self.say)
            sea, drude = self._sea(c, size, w, E, v)
            T = transitions(sea.filled, drude)
        else:
            edges = self._extremes(b, T.k, T.levels, size, self.filled)[0]
            self.save(edges=edges)
            found = edges['cbm'] - edges['vbm']
        if shift is None:
            shift = max(0.0, gap - found) if gap and not self.metal else 0.0
        grid = np.array(grid)
        light = grid[(grid <= highest / HARTREE) & (grid > 0 if self.metal else True)]
        full, head = T.dielectric(
            light, eta, np.eye(3)[['xyz'.index(d) for d in directions]], shift / HARTREE
        )
        optics = {
            'w': np.round(light * HARTREE, 5).tolist(),
            'eta': broadening,
            'scissor': shift,
            'directions': {
                d: {
                    'eps1': e.real.tolist(),
                    'eps2': e.imag.tolist(),
                    'elf': (-1 / e).imag.tolist(),
                    'eps0_nolf': float(h[0].real),
                }
                for d, e, h in zip(directions, full, head)
            },
            'mesh': size.tolist(),
            'momenta': len(T.k),
            'bands': b.bands,
            'waves': len(T.m),
        }
        if drude is not None:
            optics['free_electrons_eV'] = (np.sqrt(np.diag(drude)) * HARTREE).tolist()
        self.save(optics=optics)
        if reach:
            added = local_kernel(c, r['density'] + c.from_atoms('core'))
            local = T.dielectric(
                light, eta, np.eye(3)[['xyz'.index(d) for d in directions]], shift / HARTREE, added
            )[0]
            still = {name: (-1 / e).imag.mean(axis=0) for name, e in (('RPA', full), ('ALDA', local))}
            del T
            more = {'eta': eta, 'shift': shift, 'steps': steps, 'optics': optics}
            self._passing(b, added, far, momenta, reach, grid=grid, light=light, still=still, **more)

    def _sea(self, c, size, w, E, v):
        """The filled states of a metal on a mesh, and the squares of the plasma frequencies of its free electrons."""
        sea = Sea(E, v, w, self.electrons / c.holds, self._inside(c, size))
        drude = 4 * np.pi * c.holds / c.volume * np.einsum('k,kn,kna,knb->ab', w, sea.edge(E, v), v, v)
        return sea, symmetric(c, drude)

    def _passing(self, b, added, size, momenta, reach, *, grid, light, still, eta, shift, steps, optics):
        """The loss function at the momenta q + G up to `reach` (1/Angstrom), for all q of a mesh, as a table that other programs can read:

            w (eV), RPA and ALDA [momentum, w], q [momentum, 3] (1/Angstrom, Cartesian), weight: share of the mesh that q stands for, ops: W(R q) = W(q) for these R.

        still: for q -> 0, from the finer mesh that light needs. added: see local_kernel()."""
        c, filled, drude = b.crystal, self.filled, None
        if self.metal:
            _, w, E, v = self._on_mesh(b, size, self.say)
            sea, drude = self._sea(c, size, w, E, v)
            filled = sea.filled
        light = light[::2]  # the steps were half the broadening
        states = Momenta(b, filled, size, grid, reach * BOHR, drude, added, each=self.each)
        table = {'q': [], 'weight': [], 'RPA': [], 'ALDA': []}
        for i, (q, weight) in enumerate(zip(*momenta)):
            text = f'Loss function at momentum {i + 1} of {len(momenta[0])}'
            self.progress(steps - len(momenta[0]) + i, steps, text)
            vectors, loss = states.loss(q, light, eta, shift / HARTREE)
            table['q'].append(vectors / BOHR)
            table['weight'].append(np.full(len(vectors), weight))
            for name, x in loss.items():
                if np.allclose(q, 0):
                    x[0] = still[name][::2]
                table[name].append(x)
        table = {name: np.concatenate(x).astype(np.float32) for name, x in table.items()}
        with open('loss_q.tmp', 'wb') as f:
            np.savez_compressed(f, w=light * HARTREE, ops=turns(c), **table)
        os.replace('loss_q.tmp', 'loss_q.npz')
        # the f-sum rule: int W(q, w) w dw = pi / 2 (plasma frequency)^2 = 2 pi^2 (electrons / volume), here up to the highest energy
        far = np.linalg.norm(table['q'], axis=1)
        some = [
            (x, near) for x in np.arange(0.5, reach + 0.01, 0.5) if (near := np.abs(far - x) <= 0.25).any()
        ]
        counted = {}
        for name in ('RPA', 'ALDA'):
            sums = np.trapezoid(table[name] * light, light, axis=1) * c.volume / (2 * np.pi**2)
            counted[name] = [
                [float(x), float(np.average(sums[near], weights=table['weight'][near]))] for x, near in some
            ]
        done = {
            'qmax': float(far.max()),
            'n': len(far),
            'mesh': size.tolist(),
            'f_sum': counted,
            'done': True,
        }
        self.save(optics=dict(optics, table=done))

    # ---- the bands while the crystal changes its shape
    def film(self, pattern, reach, path, empty=6, nodes=5, frames=41):
        """The bands while the crystal is squeezed and stretched.

        pattern: 3 x 3 matrix; the cell becomes cell (1 + s pattern). reach: largest |s|. The ground state is computed at a few strains (nodes). In a
        basis that holds the states of all of them, the Hamiltonian at any strain between is a polynomial through the ones at the nodes. One more
        full calculation, where that polynomial is weakest, measures the error."""
        if self.odd or self.spins == 2:
            self.say(
                'no film: '
                + ('an odd number of electrons leaves no gap to follow' if self.odd else 'it is a magnet')
            )
            return
        pattern, path = np.array(pattern, float), np.array(path, float)
        s = -reach * np.cos(np.pi * (np.arange(nodes) + 0.5) / nodes) / np.cos(np.pi / 2 / nodes)
        total, n = nodes + 3, self.filled + empty
        cells = [self.cell @ (np.eye(3) + x * pattern) for x in s]
        lender = self.crystal(cells[-1])  # any strain but 0: the symmetry that all of them have
        self.progress(0, total, 'Preparing')
        wedge = Wedge(lender)
        size = np.maximum(self.kpts, 6)
        grid = np.stack(np.meshgrid(*[np.arange(x) / x for x in size], indexing='ij'), -1).reshape(-1, 3)
        edges = self.results.get('edges') or {}  # where bands() found them
        edges = [edges[x] for x in ('k_vbm', 'k_cbm', 'k_direct') if x in edges]
        # all of them in the wedge, because only there the exact exchange is known for all momenta
        points = np.vstack([wedge(np.vstack([path, *edges])), np.unique(np.round(wedge(grid), 9), axis=0)])
        crystals = [self.crystal(x, like=lender) for x in cells]
        waves = set()
        for c in crystals:
            for k in points:
                waves |= {
                    tuple(x)
                    for x in c.m[(((c.m + k) @ c.reciprocal) ** 2).sum(axis=1) <= 2 * c.cutoff].tolist()
                }
        waves = np.array(sorted(waves))
        basis, parts, energies = None, [], []
        for i in sorted(range(nodes), key=lambda i: abs(s[i])):
            self.progress(len(parts), total, f'Ground state and basis at {s[i] * 100:+.1f} %')
            r = self.solve(crystals[i])
            energies.append((float(s[i]), r['energy'] * HARTREE))
            b = self._basis(crystals[i], r, n, points=points, waves=waves, start=basis)
            basis = b.basis
            parts.append((s[i], b, r.get('exchange')))
        parts.sort(key=lambda x: x[0])
        self.progress(
            nodes,
            total,
            f'The Hamiltonian at {len(points)} momenta and {nodes} strains: {basis.shape[1]} functions',
        )
        for _, b, exchange in parts:
            b.express(basis)
            if exchange:
                b.exchange(exchange)
        shapes = [b for _, b, _ in parts]
        outer = np.any([b.outer for b in shapes], axis=0)
        thin, waves = basis[outer], np.tile(shapes[0].m, (c.spinor + 1, 1))[outer]
        more = min(n + 2, basis.shape[1])
        stiff = np.mean([b.stiff for b in shapes])

        def bands(strains, some):
            """[strain, momentum, band] (eV)."""
            weights = [[np.prod([(x - q) / (p - q) for q in s if q != p]) for p in s] for x in strains]
            back = [
                2 * np.pi * np.linalg.inv(self.cell @ (np.eye(3) + x * pattern) / BOHR).T for x in strains
            ]

            def at(i):
                small, out = [b.matrix(points[i]) for b in shapes], []
                for w, turn in zip(weights, back):
                    e, y = lowest_eigenpairs(sum(a * h for a, h in zip(w, small)), more)
                    kinetic = (((waves + points[i]) @ turn) ** 2).sum(axis=1) / 2
                    out.append(rim(thin, kinetic, self.cutoff, e, y, stiff)[:n])
                return out

            return np.array(list(self.each(at, some))).transpose(1, 0, 2) * HARTREE

        v = self.filled
        out = {x: [] for x in ('s', 'bands', 'gap', 'direct', 'top', 'k_top', 'k_bottom')}
        self.progress(nodes + 1, total, f'Bands at {frames} strains')
        strains = np.linspace(-reach, reach, frames)
        for x, e in zip(strains, bands(strains, np.arange(len(points)))):
            top, bottom = e[:, v - 1], e[:, v]
            out['s'].append(float(x))
            out['bands'].append(np.round(e[: len(path)] - top.max(), 4).tolist())
            out['gap'].append(float(bottom.min() - top.max()))
            out['direct'].append(float((bottom - top).min()))
            out['top'].append(float(top.max()))
            out['k_top'].append(np.round(points[top.argmax()], 5).tolist())
            out['k_bottom'].append(np.round(points[bottom.argmin()], 5).tolist())
        out.update(
            pattern=pattern.tolist(),
            energies=sorted(energies),
            functions=basis.shape[1],
            waves=len(basis),
            momenta=len(points),
        )
        self.save(film=out)
        x = float((s[-1] + s[-2]) / 2)
        self.progress(nodes + 2, total, f'A full calculation at {x * 100:+.1f} % as a test')
        c = self.crystal(self.cell @ (np.eye(3) + x * pattern), like=lender)
        r = self.solve(c)
        some = np.unique(np.linspace(0, len(points) - 1, 8).astype(int))

        def exact(i):
            p = Momentum(c, points[i])
            p.set(r['V'], r['W'], shells=r['U'])
            e, y, _ = lowest(p, n, None, 1e-5)
            if self.hybrid:
                e = states_at(r['exchange'], p, n, y, 1e-5)[0]
            return e * HARTREE

        true, mine = np.array(list(self._alone(exact, some))), bands([x], some)[0]
        keep = min(v + 4, n)
        shift = (true - mine)[:, :v].mean()
        out['test'] = {
            'strain': x,
            'momenta': len(some),
            'error_meV': float(np.abs(true - mine - shift)[:, :keep].max() * 1000),
            'shift_meV': float(shift * 1000),
            'energy_eV': r['energy'] * HARTREE,
        }
        self.save(film=out)
