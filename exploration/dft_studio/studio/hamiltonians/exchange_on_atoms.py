"""Magnetism on one kind of atom

A field on the spins of chosen orbitals only, as from the magnetic moments of dopants or of a neighbouring magnet. Opposite signs make an
antiferromagnet.
"""

OPTIONS = {
    'where': {
        'name': 'Orbitals',
        'value': 'd',
        'help': 'Part of a name is enough: Mo, Mo1, d, Mo d. Several with commas. The page lists the names.',
    },
    'strength': {'name': 'Splitting of the spins (eV)', 'value': 0.2, 'range': [-2, 2]},
    'angle': {'name': 'Angle from z (degrees)', 'value': 0.0, 'range': [0, 180]},
}


def change(h, options):
    from math import cos, radians, sin

    h.with_spin()
    a, half = radians(options['angle']), options['strength'] / 2
    for name in options['where'].split(','):
        h.zeeman((half * sin(a), 0, half * cos(a)), name.strip())
