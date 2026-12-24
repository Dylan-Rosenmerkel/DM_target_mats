"""Where in the zone an orbital sits

How much of a band belongs to chosen orbitals, for every momentum. A band can change its orbitals from one valley to the next, and with them what light and defects do to it.
"""

import numpy as np

NEEDS = 'hamiltonian'
OPTIONS = {
    'orbitals': {
        'name': 'Orbitals',
        'value': 'd',
        'help': 'Part of a name is enough: Mo, d, S p. The page of the Hamiltonian lists the names.',
    },
    'band': {
        'name': 'Band, from the gap',
        'value': 0,
        'help': '0: highest filled, 1: lowest empty, -1: the one below the highest filled',
    },
    'kz': {
        'name': 'Height in the zone',
        'value': 0.0,
        'help': 'Share of the third reciprocal vector; 0 for a layer.',
    },
    'points': {'name': 'Points along each side', 'value': 121},
}


def run(earlier, options, progress):
    h = earlier.hamiltonian()
    if len(h.axes) < 2:
        raise ValueError('This needs a layer or a crystal.')
    chosen = [
        i for i, name in enumerate(h.names) if all(part in name for part in options['orbitals'].split())
    ]
    if not chosen:
        raise ValueError(
            f'No orbital has "{options["orbitals"]}" in its name. There are: {", ".join(h.names[:30])}'
        )
    band = round(h.filled) - 1 + options['band']
    if not 0 <= band < h.n:
        raise ValueError(f'The model has {h.n} bands; {round(h.filled)} of them are filled.')

    reciprocal = 2 * np.pi * np.linalg.inv(h.cell).T
    a, b = h.axes[:2]
    corner = 0.62 * max(np.linalg.norm(reciprocal[a]), np.linalg.norm(reciprocal[b]))
    side = np.linspace(-corner, corner, options['points'])
    x, y = np.meshgrid(side, side)
    k = np.stack([x, y, np.zeros_like(x)], -1).reshape(-1, 3) @ np.linalg.inv(reciprocal)
    if len(h.axes) == 3:
        k[:, h.axes[2]] += options['kz']
    share, energy = np.zeros(len(k)), np.zeros(len(k))
    parts = np.array_split(np.arange(len(k)), max(1, len(k) // 500))
    for i, part in enumerate(parts):
        progress(i / len(parts), 'Going through the zone')
        e, v = np.linalg.eigh(h.matrix(k[part]))
        share[part], energy[part] = (np.abs(v[:, chosen, band]) ** 2).sum(1), e[:, band]
    label = f'Share of {options["orbitals"]} in the band'
    axes = {'x': side, 'y': side, 'xlabel': 'kx (1/Å)', 'ylabel': 'ky (1/Å)'}
    top = energy.argmax() if options['band'] <= 0 else energy.argmin()
    return {
        'numbers': [
            ['Share at the edge of the band', share[top], ''],
            ['Smallest share', share.min(), ''],
            ['Largest share', share.max(), ''],
            ['Width of the band', np.ptp(energy), 'eV'],
        ],
        'maps': [
            {'title': label, 'z': share.reshape(x.shape), 'zlabel': 'Share', **axes},
            {'title': 'Energy of the band', 'z': energy.reshape(x.shape), 'zlabel': 'Energy (eV)', **axes},
        ],
        'tables': [
            {'title': 'Orbitals counted', 'columns': ['Orbital'], 'rows': [[h.names[i]] for i in chosen]}
        ],
    }
