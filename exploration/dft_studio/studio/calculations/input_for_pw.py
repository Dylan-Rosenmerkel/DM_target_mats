"""Your own input for Quantum ESPRESSO

Everything pw.x can do, for the crystal of a finished run. The text INPUT holds the whole input; change it here. The crystal, the pseudopotentials and the values of the page are filled in.
"""

import numpy as np
from own_tools import number, program, pseudopotentials

PROGRAMS = ['pw.x']
OPTIONS = {
    'cutoff': {'name': 'Cutoff (Ry)', 'value': 60.0},
    'spacing': {'name': 'Spacing of the k-points (1/Å)', 'value': 0.2},
    'extra': {
        'name': 'More lines for &system',
        'value': '',
        'help': "Such as: input_dft = 'pbesol', nspin = 2, starting_magnetization(1) = 0.5",
    },
}
INPUT = """&control
  calculation = 'scf', prefix = 'own', outdir = './tmp', pseudo_dir = './pseudo', tprnfor = .true., tstress = .true.
/
&system
  ibrav = 0, nat = {atoms}, ntyp = {kinds}, ecutwfc = {cutoff}
  occupations = 'smearing', smearing = 'cold', degauss = 0.005
  {extra}
/
&electrons
  conv_thr = 1e-9
/
ATOMIC_SPECIES
{species}
CELL_PARAMETERS angstrom
{cell}
ATOMIC_POSITIONS angstrom
{places}
K_POINTS automatic
{grid} 0 0 0
"""


def run(earlier, options, progress):
    atoms, files = earlier.atoms, pseudopotentials()
    symbols = atoms.get_chemical_symbols()
    masses = dict(zip(symbols, atoms.get_masses()))
    row = lambda v: ' '.join(f'{x:.9f}' for x in v)  # noqa: E731
    lengths = 2 * np.pi * np.linalg.norm(atoms.cell.reciprocal()[:], axis=1)
    text = INPUT.format(
        atoms=len(atoms),
        kinds=len(masses),
        cutoff=options['cutoff'],
        extra=options['extra'],
        species='\n'.join(f'{e} {m:.4f} {files[e]}' for e, m in masses.items()),
        cell='\n'.join(row(v) for v in atoms.cell[:]),
        places='\n'.join(f'{e} {row(p)}' for e, p in zip(symbols, atoms.positions)),
        grid=' '.join(str(max(1, int(np.ceil(x / options['spacing'])))) for x in lengths),
    )
    with open('own.in', 'w', encoding='utf-8') as f:
        f.write(text)
    progress(0.1, 'pw.x')
    out = program(['pw.x', '-in', 'own.in'], parallel=True, output='own.out')
    return {
        'numbers': [
            ['Total energy', number(out, '!    total energy') * 13.605693, 'eV'],
            ['Pressure', number(out, 'P=') / 10, 'GPa'],
            ['Fermi level', number(out, 'the Fermi energy is'), 'eV'],
            ['Largest total force', number(out, 'Total force') * 13.605693 / 0.529177, 'eV/Å'],
        ],
        'notes': ['The input is in own.in and the full output in own.out, under Files.'],
    }
