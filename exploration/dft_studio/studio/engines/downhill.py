"""A way to rest for ASE that starts from the stiffness of the bonds (bonds.py). A job of GPAW gets a copy of both files. Needs ASE 3.23 or later."""

from ase.constraints import FixAtoms
from ase.optimize.optimize import Optimizer
from ase.parallel import world

from ..planewave.bonds import Walk


class Downhill(Optimizer):
    """For atoms, or for a FrechetCellFilter when the cell moves too: Downhill(atoms).run(fmax=0.02)."""

    def initialize(self):
        self.crystal = getattr(self.atoms, 'atoms', self.atoms)
        self.held = sorted(
            {int(i) for c in self.crystal.constraints if isinstance(c, FixAtoms) for i in c.get_indices()}
        )
        self.walk = Walk(self.crystal, self.put, getattr(self.atoms, 'exp_cell_factor', None), self.held)

    def run(self, fmax=0.05, **more):
        # only our own engine can work less exactly on the way
        towards = getattr(self.crystal.calc, 'towards', None)
        if towards is None:
            return super().run(fmax, **more)
        towards(fmax)
        try:
            return super().run(fmax, **more)
        finally:
            towards(None)

    def put(self, x):
        world.broadcast(x, 0)  # in a parallel run all processes must place the atoms alike, to the last digit
        self.atoms.set_positions(x)

    def step(self, forces=None):
        forces = self.atoms.get_forces(apply_constraint=False) if self.held else self.atoms.get_forces()
        self.walk.next(self.atoms.get_positions(), forces)
        x = self.crystal.get_positions()
        world.broadcast(x, 0)
        self.crystal.set_positions(x)
