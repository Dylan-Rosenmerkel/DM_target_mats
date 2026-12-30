"""Graphene and its relatives

Two atoms, a honeycomb, and everything that opens its gap: different atoms (boron nitride), a pattern of flux (Haldane), spin-orbit coupling
(Kane and Mele), a neighbouring layer (Rashba) and a magnet.
"""

import numpy as np
from hamiltonian import SIGMA, Hamiltonian

OPTIONS = {
    'hop': {'name': 'Between neighbours (eV)', 'value': -2.7, 'range': [-4, -0.5]},
    'mass': {
        'name': 'Energy of A above B (eV)',
        'value': 0.0,
        'range': [-3, 3],
        'help': 'Different atoms. Boron nitride: about 4.5.',
    },
    'spin_orbit': {
        'name': 'Spin-orbit coupling (eV)',
        'value': 0.06,
        'range': [-0.3, 0.3],
        'help': 'Kane and Mele. Alone it makes a topological insulator. Graphene itself has only some 0.00001.',
    },
    'rashba': {'name': 'Rashba coupling (eV)', 'value': 0.05, 'range': [0, 0.5]},
    'exchange': {'name': 'Field on the spins, along z (eV)', 'value': 0.0, 'range': [0, 0.5]},
    'haldane': {
        'name': 'Haldane flux pattern (eV)',
        'value': 0.0,
        'range': [-0.3, 0.3],
        'help': 'A complex energy between second neighbours. Breaks time reversal: one channel on every edge and for every spin.',
    },
}

A = 2.46


def build(options):
    h = Hamiltonian(
        [[A, 0], [-A / 2, A * 3**0.5 / 2]],
        [('A', (1 / 3, 2 / 3)), ('B', (2 / 3, 1 / 3))],
        spin=True,
        atoms=[('C', (1 / 3, 2 / 3)), ('C', (2 / 3, 1 / 3))],
    )
    h.onsite(options['mass'] / 2, 'A').onsite(-options['mass'] / 2, 'B')

    def first(d, a, b):
        """d: the vector from a to b (A)."""
        if a == b or np.linalg.norm(d) > 1.5:
            return 0
        rashba = 1j * options['rashba'] * (SIGMA[0] * d[1] - SIGMA[1] * d[0]) / np.linalg.norm(d)
        return options['hop'] * np.eye(2) + rashba

    def second(d, a, b):
        if a != b:
            return 0
        turn = np.sign(np.cos(3 * np.arctan2(d[1], d[0])))  # a left turn or a right turn on the way
        sign = turn if a == 'A' else -turn
        return 1j * sign * (options['spin_orbit'] * SIGMA[2] + options['haldane'] * np.eye(2))

    h.pairs(first, reach=1.5)
    h.pairs(second, reach=2.5)
    return h.zeeman((0, 0, options['exchange']))
