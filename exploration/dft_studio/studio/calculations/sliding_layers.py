"""Sliding one layer over another

The energy when one layer of a layered crystal slides between its neighbours, at a fixed distance. The valleys of the map are the ways the layers like to stack. Take a functional that knows van der Waals forces, such as PBE+D3.
"""

import numpy as np
from ase.neighborlist import natural_cutoffs, neighbor_list
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

OPTIONS = {
    'points': {
        'name': 'Steps along each direction',
        'value': 6,
        'help': 'Every point is a ground state of its own: 6 make 36. Multiples of 3 meet the symmetric stackings of hexagonal layers.',
    },
    'lift': {'name': 'Move the layers apart by (Å)', 'value': 0.0},
}

RUNS = 36


def waves(n, share):
    """The waves that n equal steps along one direction can tell apart, at any shift, given as a share of the period."""
    k = np.fft.fftfreq(n, 1 / n)
    w = np.exp(2j * np.pi * np.multiply.outer(share, k))
    if n % 2 == 0:
        w[..., n // 2] = np.cos(np.pi * n * np.asarray(share))
    return w


def landscape(z, cell, points=81):
    """The periodic map z[step along b][step along a] in the plane of the layer: coordinates in A with a along x, and the values there."""
    a, b = np.array(cell[0]), np.array(cell[1])
    long = np.linalg.norm(a)
    along = a @ b / long
    plane = np.array([[long, 0], [along, np.sqrt(b @ b - along**2)]])
    reach = max(long, np.linalg.norm(b))
    x = np.linspace(-reach, reach, points)
    at = np.stack(np.meshgrid(x, x), axis=-1) @ np.linalg.inv(plane)  # shares of a and b
    n = len(z)
    c = np.fft.fft2(z) / n**2
    return x, np.einsum('kl,xyk,xyl->xy', c, waves(n, at[..., 1]), waves(n, at[..., 0])).real


def layers(atoms):
    """Two or more layers of the crystal, and which atoms belong to the one that slides. A layer is what bonds hold together."""
    for crystal in (atoms, atoms.repeat((1, 1, 2))):
        a, b = neighbor_list('ij', crystal, natural_cutoffs(crystal, mult=1.15))
        bonds = coo_matrix((np.ones(len(a)), (a, b)), shape=(len(crystal), len(crystal)))
        n, layer = connected_components(bonds)
        if n > 1:
            return crystal, layer == n - 1
    raise ValueError(
        'Bonds connect all of this crystal along its third vector, so nothing can slide. Layers must lie along the first two vectors: take the conventional cell.'
    )


def run(atoms, attach, options, progress):
    crystal, slides = layers(atoms)
    n = options['points']
    shift = np.arange(n) / n
    energy, best = np.full((n, n), np.inf), None
    up = np.cross(crystal.cell[0], crystal.cell[1])
    up = options['lift'] * up / np.linalg.norm(up)
    for i, along_b in enumerate(shift):
        for j, along_a in enumerate(shift):
            progress((i * n + j) / n**2, f'Shift {along_a:.2f}, {along_b:.2f}')
            moved = crystal.copy()
            moved.positions[slides] += along_a * crystal.cell[0] + along_b * crystal.cell[1] + up
            attach(moved)
            energy[i, j] = moved.get_potential_energy()
            if energy[i, j] == energy.min():
                best = moved.copy()

    area = np.linalg.norm(np.cross(crystal.cell[0], crystal.cell[1]))
    relative = 1000 * (energy - energy.min()) / area
    i, j = np.unravel_index(energy.argmin(), energy.shape)
    x, height = landscape(relative, crystal.cell)
    return {
        'numbers': [
            ['Between best and worst stacking', relative.max(), 'meV/Å²'],
            ['Best shift along the first vector', shift[j], 'of its length'],
            ['Best shift along the second vector', shift[i], 'of its length'],
        ],
        'maps': [
            {
                'title': 'Energy of sliding',
                'x': x,
                'y': x,
                'z': height,
                'xlabel': 'Shift along the first vector (Å)',
                'ylabel': 'Shift at a right angle (Å)',
                'zlabel': 'Energy above the best stacking (meV/Å²)',
            }
        ],
        'structures': [{'title': 'Best stacking of these', 'atoms': best}],
        'tables': [
            {
                'title': 'Computed points',
                'columns': ['Along the first vector', 'Along the second', 'Energy (meV/Å²)'],
                'rows': [[a, b, relative[i, j]] for i, b in enumerate(shift) for j, a in enumerate(shift)],
            }
        ],
        'notes': [
            'The middle of the map is the stacking you started with. The layers keep their distance and their shape.',
            'Inside a crystal the layer has a neighbour above and one below, and the energy counts both contacts.',
            f'The map is drawn through {n} × {n} computed points with smooth waves.',
        ],
    }
