"""Make it a superconductor

Pairs of opposite spin in every orbital of a finished run, as next to an ordinary superconductor. Shows the energies of electrons and holes.
"""

OPTIONS = {
    'pairing': {
        'name': 'Pairing (eV)',
        'value': 0.05,
        'range': [0, 0.3],
        'help': 'Real ones are near 0.001 eV; a larger one is easier to see.',
    },
    'level': {
        'name': 'Fermi level (eV)',
        'value': -0.3,
        'range': [-3, 3],
        'help': 'From the top of the filled bands, or from the Fermi level of a metal.',
    },
    'field': {'name': 'Field on the spins, along z (eV)', 'value': 0.0, 'range': [0, 0.5]},
}


def change(h, options):
    h.zeeman((0, 0, options['field']))
    h.superconductor(options['pairing'], level=options['level'])
