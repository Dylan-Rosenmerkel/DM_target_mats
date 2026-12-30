"""GPAW job script for the goal "Is it stable?": total energies of the material, of its elements and of competing compounds, with one
functional, one cutoff and the same distance between k-points. stability.py chooses the crystals and turns the energies into an answer.

stability() returns the part of calc.py that follows the shared header (see gpaw.py)."""

from .. import stability as phases_of
from .gpaw_pieces import DOWNHILL, atoms_text

CASES = """
# ---- the crystals: name, formula, role, structure, k-points, width of the filling (eV), what else is known
# Metals get a wider filling; the energies are extrapolated to zero width, so that they compare with those of insulators.
# finer: the k-points for a crystal that turns out to be a metal.
{cells}
PHASES = [
{rows}
]
"""

RUN = """
# ---- one self-consistent calculation for each
found = []
for i, (name, formula, role, atoms, kpts, width, facts) in enumerate(PHASES):
    progress(i, len(PHASES), name)
    finer = facts.pop('finer', None)
    x = dict(facts, name=name, formula=formula, role=role, symbols=atoms.get_chemical_symbols(), volume=float(atoms.get_volume()))
    try:
        for kpts, width in [(kpts, width)] + [(finer, 0.1)] * bool(finer):
            filling = FermiDirac(width, fixmagmom=bool(facts.get('unpaired')))   # a molecule keeps its number of unpaired electrons
            calc = attach(atoms, kpts={{'size': kpts, 'gamma': True}}, occupations=filling, nbands=-4 - len(atoms))
            energy = float(atoms.get_potential_energy())
            x['kpts'] = list(kpts)
            if finer and not edges(*eigenvalues(calc), calc.get_number_of_electrons(), fermi_level(calc), 3 - calc.get_number_of_spins())['metal']:
                break{relax}
    except KohnShamConvergenceError:
        x['failed'] = 'The self-consistency loop did not converge.'
    else:
        x.update(energy=energy, fmax=float(np.linalg.norm(atoms.get_forces(), axis=1).max()))
        if calc.get_number_of_spins() == 2:
            x['moment'] = float(calc.get_magnetic_moment())
        if role == 'material':
            e, k = eigenvalues(calc)
            save(energy_eV=energy, nelectrons=float(calc.get_number_of_electrons()), nk_ibz=len(k), forces=atoms.get_forces().tolist(),
                 gap=edges(e, k, calc.get_number_of_electrons(), fermi_level(calc), 3 - calc.get_number_of_spins()))
    if 'failed' in x and role != 'competitor':
        raise ValueError(f'{{name}} did not reach self-consistency, and nothing can be compared without it: try a larger smearing')
    found.append(x)
    save(stability={{'phases': found, 'left': LEFT}})
"""

RELAX = """
        if {when}
            downhill(atoms, {fmax:g}, 40, f'relax_{{i + 1}}.log', at=(i, len(PHASES), name))
            energy = float(atoms.get_potential_energy())"""
WHEN = {
    False: "facts.get('gas'):                            # free molecules always find their own bond lengths",
    True: 'len(atoms) > 1:                              # the atoms move, the cell stays as measured',
}


def stability(p, s, o, f, c):
    P, left = phases_of.phases(s, p, c.job.get('material_id'))
    cells, rows = [], []
    for i, x in enumerate(P, 1):
        cells.append(atoms_text(f'crystal_{i}', x['structure'], x.get('moments')).rstrip())
        width = 0.1 if x['metal'] else min(0.05, float(p['smearing']))
        facts = {k: x[k] for k in ('gas', 'note', 'unpaired', 'id', 'finer') if x.get(k)}
        name = x['name'] if x['role'] != 'material' else 'This material'
        rows.append(
            f'    ({name!r}, {x["formula"]!r}, {x["role"]!r}, crystal_{i}, ({", ".join(map(str, x["kpts"]))}), {width:g}, {facts!r}),'
        )
    relax = bool(o.get('relax'))
    move = relax or any(x['gas'] for x in P)
    return (
        (DOWNHILL.strip('\n') + '\n\n' if move else '')
        + CASES.format(cells='\n'.join(cells), rows='\n'.join(rows))
        + f'LEFT = {left!r}\n'
        + RUN.format(relax=RELAX.format(fmax=float(p.get('fmax') or 0.05), when=WHEN[relax]) if move else '')
    )
