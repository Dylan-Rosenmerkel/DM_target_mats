"""Hofstadter's butterfly

Electrons on a square lattice in a magnetic field. Let q run from 1 to 40 to see the gaps open and close; each has its own whole number of edge channels.
"""

from hamiltonian import Hamiltonian

OPTIONS = {
    'p': {'name': 'p', 'value': 1, 'range': [0, 20]},
    'q': {
        'name': 'q',
        'value': 5,
        'range': [1, 60],
        'help': 'The field is p / q flux quanta through every cell.',
    },
    'filled': {'name': 'Filled bands, of q', 'value': 1, 'range': [1, 59]},
    'hop': {'name': 'Between neighbours (eV)', 'value': -1.0, 'range': [-2, -0.1]},
}


def build(options):
    h = Hamiltonian([[3.0, 0], [0, 3.0]], [('s', (0, 0))], double=False)
    h.hop(options['hop'], 's', 's', (1, 0)).hop(options['hop'], 's', 's', (0, 1))
    h.flux(options['p'], options['q'])
    h.filled = min(options['filled'], options['q'])
    return h
