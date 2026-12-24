"""A topological insulator in three dimensions

Four orbitals on a cubic lattice, the smallest model with a single cone on every surface. The mass decides: strong between 1 and 3, weak below 1,
ordinary above 3.
"""

import numpy as np
from hamiltonian import SIGMA, Hamiltonian

OPTIONS = {
    'mass': {'name': 'Mass (in units of the width)', 'value': 2.0, 'range': [0, 4]},
    'width': {'name': 'Width of the bands (eV)', 'value': 0.5, 'range': [0.1, 2]},
    'field': {
        'name': 'Field on the spins, along z (eV)',
        'value': 0.0,
        'range': [0, 1],
        'help': 'Opens a gap in the cone, and beyond a certain strength makes a Weyl semimetal.',
    },
}

A = 4.0


def build(options):
    h = Hamiltonian(np.eye(3) * A, [('p', (0, 0, 0)), ('s', (0, 0, 0))], spin=True)
    mix = [np.kron(SIGMA[0], s) for s in SIGMA]  # joins the orbitals and turns the spin
    apart = np.kron(SIGMA[2], np.eye(2))  # tells the orbitals apart

    def matrix(k):
        """k in 1/A. sin and cos of k A repeat with the reciprocal lattice, as they must."""
        x = sum(np.sin(q * A) * m for q, m in zip(k, mix))
        return options['width'] * (x + (options['mass'] - np.cos(k * A).sum()) * apart)

    return h.momentum(matrix, points=4).zeeman((0, 0, options['field']))
