"""GPAW job script for the goal "Something lands on it": the free guest, the clean surface, and the guest at every place. adsorption.py builds the
structures and turns the energies into an answer.

adsorb() returns the part of calc.py that follows the shared header (see gpaw.py)."""

from .. import adsorption as A
from .. import methods as M
from .gpaw_pieces import DOWNHILL, atoms_text

PARTS = """
# ---- the free guest{gas}, the clean surface, and the places where the guest starts
{cells}
clean.pbc = (True, True, False)                               # nothing repeats upwards: a dipole layer in the empty space keeps the two sides apart
HELD = {held}
GUEST = {guest}
PLACES = [                                                     # name, where the atoms of the guest are (A)
{places}
]
STEPS = {steps}
BOX = dict(kpts={{'size': (1, 1, 1), 'gamma': True}})             # one k-point is all that an empty box needs
SURFACE = dict(poissonsolver={{'dipolelayer': 'xy'}})


def settle(at, label, step, **kw):
    \"\"\"The energy (eV) of these atoms{rest}, and the calculator.\"\"\"
    progress(step, STEPS, label)
    calc = attach(at, **kw)
    energy = float(at.get_potential_energy())
{relax}    return energy, calc


def upwards(at, calc):
    \"\"\"What it takes to bring an electron out through the upper side: from the Fermi level of a metal, else from the highest filled state.\"\"\"
    e, k = eigenvalues(calc)
    gap = edges(e, k, calc.get_number_of_electrons(), fermi_level(calc), 3 - calc.get_number_of_spins())
    v = calc.get_electrostatic_potential().mean(axis=(0, 1))
    height, high = at.cell[2, 2], at.positions[:, 2].max()
    out = float(v[int((high + 0.8 * (height - high)) / height * len(v))])
    return dict(gap=gap, takes=out - (gap['fermi'] if gap['metal'] else gap['vbm']), fmax=float(np.linalg.norm(at.get_forces(), axis=1).max()),
                symbols=at.get_chemical_symbols(), positions=at.positions.tolist())


# ---- what everything is compared with
found = {{'relaxed': {moved}, 'places': []}}
for step, (name, at, unpaired) in enumerate(ALONE):
    filling = FermiDirac(0.01, fixmagmom=bool(unpaired))      # a free guest keeps its number of unpaired electrons
    energy, _ = settle(at, 'The free guest' if name == 'free' else 'Two of its atoms as a gas', step, occupations=filling, nbands=-4 - len(at), **BOX)
    found[name] = {{'energy': energy}}
clean.set_constraint(FixAtoms(HELD))
energy, calc = settle(clean, 'The clean surface', STEPS - len(PLACES) - 1, **SURFACE)
found['clean'] = dict(upwards(clean, calc), energy=energy)
save(adsorb=found)

# ---- the guest at every place. The surface starts from its own state of rest
for i, (name, places) in enumerate(PLACES):
    at = clean.copy()
    guest = GUEST.copy()
    guest.positions = places
    at.set_constraint()
{moments}    at += guest
    at.set_constraint(FixAtoms(HELD))
    x = {{}}
    found['places'].append(x)
    try:
        energy, calc = settle(at, name, STEPS - len(PLACES) + i, **SURFACE)
        x.update(upwards(at, calc), energy=energy)
        if calc.get_number_of_spins() == 2:
            x['moment'] = float(calc.get_magnetic_moment())
    except KohnShamConvergenceError:
        x['failed'] = 'The self-consistency loop did not converge.'
    save(adsorb=found)
done = [x for x in found['places'] if 'energy' in x]
if not done:
    raise ValueError('the electrons settled at none of the places: try a larger smearing')
best = min(done, key=lambda x: x['energy'])
save(energy_eV=best['energy'], gap=best['gap'], symbols=best['symbols'], positions=best['positions'], cell=clean.cell[:].tolist())
"""

RELAX = """    if len(at) > 1:
        downhill(at, {fmax:g}, {steps}, f'relax_{{step + 1}}.log', at=(step, STEPS, label))
        energy = float(at.get_potential_energy())
"""


def plain(name):
    """The name of a place without the long dash, which not every program and terminal can show."""
    return name.replace('\u2013', '-')


def adsorb(p, s, o, f, c):
    job = c.job
    x, relax, spin = job['extra']['adsorb'], bool(o.get('relax', True)), bool(p.get('spin'))
    q = A.parts(job)
    n = x['bare']
    unpaired = x['unpaired']
    names = [a[0] for a in q['free']['structure']['atoms']]
    own = A.shares(unpaired, names) if unpaired else None
    cells = [atoms_text('free', q['free']['structure'], own).rstrip()]
    free = [f"('free', free, {unpaired})"]
    if q['pair']:
        e = q['pair']['unpaired']
        cells.append(atoms_text('pair', q['pair']['structure'], [e / 2] * 2 if e else None).rstrip())
        free.append(f"('pair', pair, {e})")
    all_ = M.initial_moments(s, p) or [0.0] * len(s['atoms'])
    cells.append(atoms_text('clean', q['clean'], all_[:n] if spin and x['magnetic'] else None).rstrip())
    cells.append(f'ALONE = [{", ".join(free)}]' + ' ' * 20 + '# with the number of unpaired electrons')
    moments = f', magmoms={[round(float(m), 4) for m in all_[n:]]}' if spin and any(all_[n:]) else ''
    if spin:
        cells.append(f'MOMENTS = {[round(float(m), 4) for m in all_[:n]]}')
    rows = [
        f'    ({plain(y["name"])!r}, {[[round(v, 4) for v in r] for r in y["positions"]]}),'
        for y in x['places']
    ]
    return (DOWNHILL.strip('\n') + '\n\n' if relax else '') + PARTS.format(
        gas=', a pair of its atoms' if q['pair'] else '',
        cells='\n'.join(cells),
        held=f'{x["held"]}'
        + ('                       # the lower half stands for the crystal below' if x['held'] else ''),
        guest=f'Atoms({names}, positions=np.zeros(({len(names)}, 3)){moments})',
        places='\n'.join(rows),
        steps=len(free) + 1 + len(rows),
        rest=' at rest' if relax else '',
        relax=RELAX.format(fmax=float(p['fmax']), steps=int(o.get('max_steps') or 80)) if relax else '',
        moved=relax,
        moments='    at.set_initial_magnetic_moments(MOMENTS)\n' if spin else '',
    )
