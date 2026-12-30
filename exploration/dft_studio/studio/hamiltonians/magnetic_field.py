"""Magnetic field through a layer

The bands of a finished run in a field so strong that p / q flux quanta go through every cell: Landau levels, and their Hall conductivity in whole
numbers.
"""

OPTIONS = {
    'p': {'name': 'p', 'value': 1, 'range': [0, 5]},
    'q': {
        'name': 'q',
        'value': 7,
        'range': [1, 31],
        'help': 'The field is p / q flux quanta per cell. The model grows q times, so stay below some 300 orbitals.',
    },
    'spins': {'name': 'The field acts on the spins too', 'value': False},
}


def change(h, options):
    from numpy import cross, linalg

    area = linalg.norm(cross(*(h.cell[i] for i in h.axes)))
    h.flux(options['p'], options['q'])
    if options['spins']:
        tesla = 4.135667696e5 * options['p'] / options['q'] / area
        h.zeeman((0, 0, 5.7883818e-5 * tesla))
