"""GPAW job script for the goal "What does a tunnelling microscope see?": the slab at rest, its states on a dense grid, and what they add up to above
the surface (tunnel.py). stm.py turns that into pictures.

stm() returns the part of calc.py that follows the shared header (see gpaw.py)."""

from .. import methods as M
from .. import stm as T
from .gpaw_pieces import DOWNHILL, atoms_text

SLAB = """
# ---- the slab, in the middle of a cell with empty space above and below
{atoms}progress(0, 3, 'Self-consistent ground state')
calc = attach(atoms{more})
energy = float(atoms.get_potential_energy())
{relax}e, k = eigenvalues(calc)
nspin = calc.get_number_of_spins()
nel = calc.get_number_of_electrons()
gap = edges(e, k, nel, fermi_level(calc), 3 - nspin)
save(energy_eV=energy, gap=gap, relaxed={moved}, fmax=float(np.linalg.norm(atoms.get_forces(), axis=1).max()),
     symbols=atoms.get_chemical_symbols(), positions=atoms.positions.tolist(), cell=atoms.cell[:].tolist())

{settings}
"""

STATES = """
# ---- the states around the Fermi energy in the same potential, on a dense grid
progress(1, 3, 'States on a dense grid')
most = nel + (abs(calc.get_magnetic_moment()) if nspin == 2 else 0)      # electrons if both spin directions held as many as the fuller one
nshow = int(np.ceil(most / 2)) + {empty}
calc = calc.fixed_density(kpts={{'size': DENSE, 'gamma': True}}, nbands=nshow + 6, convergence={{'bands': nshow}}, update_fermi_level=True, txt='states.txt')
e, k = eigenvalues(calc)
gap = edges(e, k, nel, fermi_level(calc), 3 - nspin)
levels = (gap['fermi'],) * 2 if gap['metal'] else (gap['vbm'], gap['cbm'])
reach = float(e[:, :, min(nshow, e.shape[2]) - 1].min())      # above this some k-points have no more bands
save(gap=gap)

# ---- the states at the place of the tip (tunnel.py)
progress(2, 3, 'The states at the tip')
grid = calc.get_pseudo_wave_function(band=0, kpt=0, spin=0, periodic=True).shape
z = atoms.positions[:, 2]
electric, density = (x.mean(axis=(0, 1)) for x in (calc.get_electrostatic_potential(), calc.get_pseudo_density()))
density = np.interp(np.arange(len(electric)) / len(electric), np.arange(len(density)) / len(density), density, period=1)
how = {{'voltages': VOLTAGES, 'heights': HEIGHTS, 'tip': TIP, 'ways': WAYS}}
scope = Microscope(atoms.cell[:], z.min(), z.max(), levels, points=grid[:2], potential=average(electric, density), **how)
to_tip = kernel(grid[2], atoms.cell[2, 2], scope.z)
weight, points = calc.get_k_point_weights() * (3 - nspin), calc.get_ibz_k_points()
wide = [spreads(points, e[s], DENSE, WAYS, atoms.cell[:]) for s in range(nspin)]
for s in range(nspin):
    for q in range(len(weight)):
        for n in range(e.shape[2]):
            if scope.wanted(e[s, q, n], wide[s][q, n]):
                wave = calc.get_pseudo_wave_function(band=n, kpt=q, spin=s, periodic=True)     # 1/A^(3/2); the true one outside the atoms
                if world.rank == 0:
                    scope.add(e[s, q, n], weight[q], points[q], wave @ to_tip, wide[s][q, n])
if world.rank == 0:
    scope.save()
save(stm={{'levels': [float(x) for x in levels], 'reach': reach, 'states': int(scope.states)}})
"""

RELAX = """downhill(atoms, {fmax:g}, {steps}, 'relax.log', at=(0, 3, 'Slab'))
energy = float(atoms.get_potential_energy())
"""


def stm(p, s, o, f, c):
    return compose(p, s, o, STATES)


def compose(p, s, o, states):
    """The script. states: the part that adds up the states, once the slab is at rest."""
    x, relax = T.plan(s, p), bool(o.get('relax', True))
    atoms = atoms_text('atoms', x['slab'], M.initial_moments(x['slab'], p))
    more = ''
    if not x['even']:
        atoms += 'atoms.pbc = (True, True, False)                               # two different sides: a dipole layer keeps them from feeling each other\n'
        more = ", poissonsolver={'dipolelayer': 'xy'}"
    return (DOWNHILL.strip('\n') + '\n\n' if relax else '') + (SLAB + states).format(
        atoms=atoms,
        more=more,
        moved=relax,
        relax=RELAX.format(fmax=float(p['fmax']), steps=int(o.get('max_steps') or 60)) if relax else '',
        empty=x['empty'],
        settings=T.settings(x),
    )
