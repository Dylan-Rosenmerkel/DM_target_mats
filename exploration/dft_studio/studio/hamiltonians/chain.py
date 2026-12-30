"""A chain with strong and weak bonds

The simplest crystal with states at its ends (Su, Schrieffer and Heeger; polyacetylene). They appear when the weak bonds are the ones inside the cell.
"""

from hamiltonian import Hamiltonian

OPTIONS = {
    'inside': {'name': 'Bond inside the cell (eV)', 'value': -0.8, 'range': [-3, 0]},
    'between': {'name': 'Bond to the next cell (eV)', 'value': -1.6, 'range': [-3, 0]},
    'mass': {'name': 'Energy of A above B (eV)', 'value': 0.0, 'range': [-1, 1]},
}


def build(options):
    h = Hamiltonian([[2.46]], [('A', 0.0), ('B', 0.5)])
    h.hop(options['inside'], 'A', 'B')
    h.hop(options['between'], 'B', 'A', (1,))
    return h.onsite(options['mass'] / 2, 'A').onsite(-options['mass'] / 2, 'B')
