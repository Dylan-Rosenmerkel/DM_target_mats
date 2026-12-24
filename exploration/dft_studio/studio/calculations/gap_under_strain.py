"""Gap under strain

How the band gap changes when the crystal is stretched the same amount in every direction.
"""

import numpy as np

# Fields on the page. With 'choices': [...] a field becomes a menu; True or False makes a box to tick.
OPTIONS = {
    'points': {'name': 'Number of points', 'value': 5, 'help': 'More points give a smoother curve.'},
    'largest': {'name': 'Largest strain (%)', 'value': 2.0},
}

RUNS = 5  # about how many ground states are computed; only for the estimate of the time


def run(atoms, attach, options, progress):
    """atoms: the crystal, an Atoms object of ASE.
    attach(atoms): gives a crystal a GPAW calculator with the functional, cutoff and k-points of the page, and returns it.
        attach(atoms, kpts=(8, 8, 8)) changes a setting for this one.
    options: the fields above.
    progress(share, text): moves the bar on the page; share between 0 and 1."""
    strains = np.linspace(-options['largest'], options['largest'], options['points'])
    energies, gaps = [], []
    for i, strain in enumerate(strains):
        progress(i / len(strains), f'Strain {strain:+.2f} %')
        stretched = atoms.copy()
        stretched.set_cell(atoms.cell * (1 + strain / 100), scale_atoms=True)
        calc = attach(stretched)
        energies.append(
            stretched.get_potential_energy()
        )  # this is where the DFT runs; before it calc knows nothing
        homo, lumo = calc.get_homo_lumo()
        gaps.append(lumo - homo)

    slope = np.polyfit(strains, gaps, 1)[0]
    return {
        'numbers': [
            ['Gap without strain', np.interp(0, strains, gaps), 'eV'],
            ['Change of the gap with strain', slope, 'eV per %'],
        ],
        'curves': [
            {
                'title': 'Gap',
                'x': strains,
                'y': gaps,
                'xlabel': 'Change of every length (%)',
                'ylabel': 'Gap (eV)',
            },
        ],
        'tables': [
            {
                'title': 'Every point',
                'columns': ['Strain (%)', 'Energy (eV)', 'Gap (eV)'],
                'rows': list(zip(strains, energies, gaps)),
            },
        ],
        'notes': ['The whole crystal is stretched by the same amount in every direction.'],
    }
