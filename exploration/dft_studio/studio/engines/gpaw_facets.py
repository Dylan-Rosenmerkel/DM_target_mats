"""GPAW job script for the goal "Which faces does it grow?": for every face a bulk cell cut that way and a slab. facets.py chooses the faces and turns
the energies into a shape.

facets() returns the part of calc.py that follows the shared header (see gpaw.py)."""

from .. import facets as F
from .. import methods as M
from .gpaw_pieces import DOWNHILL, atoms_text

CELLS = """
# ---- for every face: the crystal cut parallel to it, and a slab made of whole cells of that crystal with empty space on both sides
{cells}
FACES = [                                                      # name, bulk, slab, their k-points, what else is known
{rows}
]


def outside(at, calc):
    \"\"\"Energy (eV) of an electron at rest in the empty space below and above the slab.\"\"\"
    v = calc.get_electrostatic_potential().mean(axis=(0, 1))
    height, low, high = at.cell[2, 2], at.positions[:, 2].min(), at.positions[:, 2].max()
    # past the middle of the empty space on each side the slab ends of the next cell begin, or the dipole layer sits
    return [float(v[int(z / height * len(v)) % len(v)]) for z in (low - 0.8 * low, high + 0.8 * (height - high))]


# ---- two self-consistent calculations for each face
found = []
for i, (name, bulk, slab, kbulk, kslab, facts) in enumerate(FACES):
    x = dict(facts, name=name)
    found.append(x)
    try:
        progress(2 * i, 2 * len(FACES), f'{{name}}: the crystal')
        attach(bulk, kpts={{'size': kbulk, 'gamma': True}})
        x['bulk_energy'] = float(bulk.get_potential_energy())
        label = f'{{name}}: slab of {{len(slab)}} atoms'
        progress(2 * i + 1, 2 * len(FACES), label)
        more = {{}}
        if not facts['even']:                                  # two different sides: a dipole layer in the empty space keeps them from feeling each other
            slab.pbc = (True, True, False)
            more['poissonsolver'] = {{'dipolelayer': 'xy'}}
        calc = attach(slab, kpts={{'size': kslab, 'gamma': True}}, **more)
        energy = float(slab.get_potential_energy())
{relax}        e, k = eigenvalues(calc)
        gap = edges(e, k, calc.get_number_of_electrons(), fermi_level(calc), 3 - calc.get_number_of_spins())
        level = gap['fermi'] if gap['metal'] else gap['vbm']
        x.update(energy=energy, gap=gap, takes=min(outside(slab, calc)) - level, sides=[v - level for v in outside(slab, calc)], fmax=float(np.linalg.norm(slab.get_forces(), axis=1).max()),
                 symbols=slab.get_chemical_symbols(), positions=slab.positions.tolist(), cell=slab.cell[:].tolist())
    except KohnShamConvergenceError:
        x['failed'] = 'The self-consistency loop did not converge.'
    save(faces=found)
if all('failed' in x for x in found):
    raise ValueError('none of the slabs reached self-consistency: try a larger smearing')
"""

RELAX = """        x['unrelaxed'] = energy
        downhill(slab, {fmax:g}, {steps}, f'relax_{{i + 1}}.log', at=(2 * i + 1, 2 * len(FACES), label))
        energy = float(slab.get_potential_energy())
"""


def facets(p, s, o, f, c):
    cells, rows = [], []
    for i, x in enumerate(F.plan(s, p), 1):
        for kind in ('bulk', 'slab'):
            cells.append(atoms_text(f'{kind}_{i}', x[kind], M.initial_moments(x[kind], p)).rstrip())
        facts = {k: x[k] for k in F.FACTS}
        rows.append(
            f'    ({x["name"]!r}, bulk_{i}, slab_{i}, {tuple(x["kbulk"])}, {tuple(x["kslab"])},\n     {facts!r}),'
        )
    relax = o.get('relax', True)
    return (DOWNHILL.strip('\n') + '\n\n' if relax else '') + CELLS.format(
        cells='\n'.join(cells),
        rows='\n'.join(rows),
        relax=RELAX.format(fmax=float(p['fmax']), steps=int(o.get('max_steps') or 60)) if relax else '',
    )
