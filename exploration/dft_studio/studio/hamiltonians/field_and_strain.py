"""Field, strain and voltage

Three things one can do to a crystal, applied to the bands of a finished run: a field on the spins, a stretch, and a voltage across a layer.
"""

OPTIONS = {
    'along_z': {
        'name': 'Field on the spins, along z (eV)',
        'value': 0.05,
        'range': [-0.3, 0.3],
        'help': 'Spins along and against it end up twice this far apart. 1 T is 0.00006 eV; next to a magnetic layer some 0.01 to 0.1 eV are usual.',
    },
    'along_x': {'name': 'Field on the spins, along x (eV)', 'value': 0.0, 'range': [-0.3, 0.3]},
    'strain': {
        'name': 'Stretch in every direction (%)',
        'value': 0.0,
        'range': [-5, 5],
        'help': 'Energies between orbitals fall with the square of their distance, a rule of thumb. For numbers to rely on, repeat the run with a strained cell.',
    },
    'voltage': {
        'name': 'Electric field along z (V per Å)',
        'value': 0.0,
        'range': [-0.5, 0.5],
        'help': 'For a layer. The electrons do not shield it here.',
    },
}


def change(h, options):
    # the numbers of the spin are known where the run had spin-orbit coupling; otherwise every orbital becomes two
    h.zeeman((options['along_x'], 0, options['along_z']))
    if options['strain']:
        h.strain(options['strain'] / 100)
    if options['voltage']:
        h.potential(lambda place: options['voltage'] * place[2])
