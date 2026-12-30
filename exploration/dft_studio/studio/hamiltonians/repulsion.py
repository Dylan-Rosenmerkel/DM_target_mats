"""Electrons that repel each other

The Hubbard model on a honeycomb, each electron in the average field of the others. Above U / t = 2.23 the two sites turn into opposite magnets and a gap
opens. A pattern for every model whose energies depend on its own electrons.
"""

import numpy as np
from hamiltonian import Hamiltonian

OPTIONS = {
    'repulsion': {'name': 'Repulsion U on a site (eV)', 'value': 8.0, 'range': [0, 15]},
    'hop': {'name': 'Between neighbours (eV)', 'value': -2.7, 'range': [-4, -0.5]},
}

A = 2.46


def lattice(options):
    return Hamiltonian(
        [[A, 0], [-A / 2, A * 3**0.5 / 2]],
        [('A', (1 / 3, 2 / 3)), ('B', (2 / 3, 1 / 3))],
        spin=True,
        atoms=[('C', (1 / 3, 2 / 3)), ('C', (2 / 3, 1 / 3))],
    ).pairs(lambda d, a, b: options['hop'] if a != b else 0, reach=1.5)


def build(options):
    n = np.array([0.8, 0.2, 0.2, 0.8])  # electrons in A up, A down, B up, B down: a guess to start from
    for _ in range(300):
        h = lattice(options)
        for i in range(4):
            h.onsite(options['repulsion'] * (n[i ^ 1] - 0.5), i)  # i ^ 1: the other spin on the same site
        rho, level = h.density(points=36)
        new = np.diag(rho).real
        if np.abs(new - n).max() < 1e-7:
            break
        n = (n + new) / 2
    else:
        h.note('The average field still changed after 300 rounds.')
    return h.note(
        f'Moment on each site: {abs(n[0] - n[1]):.3f} Bohr magnetons, up on one kind and down on the other.'
    )
