"""GPAW job script for magnetic order: the energy of several collinear arrangements of the moments, and the axis they prefer.

Every arrangement is calculated in its own smallest cell, and so is the ferromagnet that it is measured against: the same cell, cutoff
and k-points. This matters more than any other setting. For KMnF3 at 350 eV the same ferromagnet differs by 99 meV per Mn between two
cells, three times the energy in question; within one cell that error is the same for every arrangement and cancels.
magnetism.py turns the differences into exchange constants. The preferred axis comes from the band energy with spin-orbit coupling for
several directions of the moments at a fixed density (the magnetic force theorem).

magnetic() returns the part of calc.py that follows the shared header (see gpaw.py)."""

import numpy as np

from .. import magnetism
from .. import structures as S
from ..grids import kgrid
from .gpaw_pieces import atoms_text

CASES = """
# ---- the arrangements: name, crystal, starting moments (Bohr magnetons), k-points
# Each cell holds the ferromagnet too: only energies from the same cell are compared, so that the errors of cutoff and k-points cancel.
# The moments start large on purpose: the iteration can lower a moment, but it hardly ever creates one.
{cells}
CASES = [
{rows}
]
"""

RUN = """
# ---- one self-consistent calculation for each
STEPS = len(CASES){extra}
runs, best, reference = [], None, {{}}
for i, (name, atoms, start, kpts) in enumerate(CASES):
    progress(i, STEPS, name)
    atoms = atoms.copy()
    atoms.set_initial_magnetic_moments(start)
    run = {{'name': name, 'kpts': list(kpts), 'start': [float(m) for m in start], 'cell': atoms.cell[:].tolist(),
           'atoms': [[a.symbol, *a.scaled_position.tolist()] for a in atoms]}}
    calc = attach(atoms, kpts={{'size': kpts, 'gamma': True}})
    try:
        run['energy'] = float(atoms.get_potential_energy())
    except KohnShamConvergenceError:                         # an arrangement can be so unfavourable that no solution is found
        run['failed'] = 'The self-consistency loop did not converge.'
    else:
        e, k = eigenvalues(calc)
        run.update(moments=[float(m) for m in calc.get_magnetic_moments()], total=float(calc.get_magnetic_moment()), nk_ibz=len(k),
                   gap=edges(e, k, calc.get_number_of_electrons(), fermi_level(calc), 1))
        if min(start) >= 0:
            reference[str(run['cell'])] = run['energy']
        # without the ferromagnet of its cell an energy cannot be compared
        above = (run['energy'] - reference.get(str(run['cell']), -np.inf)) / len(atoms)
        if best is None or above < best[0] - 1e-7:
            best = (above, i, calc)
    runs.append(run)
    save(magnetic={{'runs': runs}})
if best is None:
    raise ValueError('none of the arrangements reached self-consistency: try another functional or a larger smearing')
ground = runs[best[1]]
save(energy_eV=ground['energy'], gap=ground['gap'], magnetic_moments=ground['moments'], total_moment=ground['total'])
"""

AXIS = """
# ---- which axis do the moments prefer? Band energy with spin-orbit coupling for each direction, at the density of the lowest arrangement
DIRECTIONS = [                                                # for each arrangement those that its symmetry does not make equal
{directions}
]
calc = best[2]
axis = []
for name, (x, y, z) in DIRECTIONS[best[1]]:
    progress(len(CASES), STEPS, f'Moments along {{name}}')
    states = soc_eigenstates(calc, theta=float(np.degrees(np.arccos(np.clip(z, -1, 1)))), phi=float(np.degrees(np.arctan2(y, x))), zora=True)
    axis.append([name, [x, y, z], float(states.calculate_band_energy())])
    save(magnetic={{'runs': runs, 'axis': axis}})
"""


def spacing(s, kpts):
    """The distance between k-points (1/Angstrom) that a grid has in the cell of a structure, along its most widely spaced direction."""
    b = 2 * np.pi * np.linalg.norm(np.linalg.inv(np.array(s['cell'], float)), axis=0)
    flat = S.vacuum_axis(S.from_dict(s))
    return max(x / int(n) for i, (x, n) in enumerate(zip(b, kpts)) if i != flat)


def cases(s, p):
    """The arrangements of a job, grouped by cell: [(crystal, k-points, [arrangement as from magnetism.orders(), ...])].
    The first of every group is the ferromagnet."""

    o = p.get('options') or {}
    dk = spacing(s, p['kpts'])
    L = magnetism.orders(S.from_dict(s), most=int(o.get('most') or 4), atoms=int(o.get('atoms') or 16))
    groups = []
    for x in L[1:]:
        at = x['atoms']
        same = next(
            (g for g in groups if np.allclose(g[0].cell[:], at.cell[:], atol=1e-6) and len(g[0]) == len(at)),
            None,
        )
        if same is None:
            ferro = dict(L[0], atoms=at, spins=np.abs(x['spins']).tolist())
            same = (at, kgrid(at, dk, S.vacuum_axis(at)), [ferro])
            groups.append(same)
        same[2].append(x)
    return groups


def magnetic(p, s, o, f, c):
    axis = o.get('axis', True) and not c.hybrid
    cells, rows, ways = [], [], []
    for i, (at, k, L) in enumerate(cases(s, p), 1):
        cells.append(atoms_text(f'cell_{i}', S.to_dict(at)).rstrip())
        large = [magnetism.MOMENT.get(e, 0) for e in at.get_chemical_symbols()]
        for x in L:
            start = ', '.join(f'{np.sign(a) * b + 0.0:g}' for a, b in zip(x['spins'], large))
            rows.append(f'    ({x["name"]!r}, cell_{i}, [{start}], ({", ".join(map(str, k))})),')
            if axis:
                d = magnetism.directions(at, x['spins'])
                ways.append(', '.join(f'({n!r}, ({", ".join(f"{v + 0.0:.6f}" for v in w)}))' for n, w in d))
    text = CASES.format(cells='\n'.join(cells), rows='\n'.join(rows)) + RUN.format(
        extra=' + 1' if axis else ''
    )
    if axis:
        text += AXIS.format(directions='\n'.join(f'    [{w}],' for w in ways))
    return text
