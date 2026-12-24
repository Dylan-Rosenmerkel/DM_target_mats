"""How far a fast electron gets

The mean way between two losses of energy, and the energy lost per length, for an electron with 50 eV to 10 keV. From the loss function of a finished run.
"""

import numpy as np
from scipy.integrate import trapezoid

NEEDS = 'loss'
OPTIONS = {
    'energy': {'name': 'Energy of the electron (eV)', 'value': 1000.0},
    'direction': {'name': 'Direction', 'value': 'average', 'choices': ['average', 'x', 'y', 'z']},
}
HARTREE, BOHR = 27.211386, 0.529177


def ways(E, w, loss):
    """(1 / mean free path, energy lost per length) in atomic units for the kinetic energies E (hartree).

    Ashley's extension to finite momentum: a loss w at small momentum becomes w + q^2/2, as if the electrons were free once they are hit.
    Then both integrals over the momentum q can be done by hand. Exchange is left out."""
    speed = np.sqrt(2 * E)[:, None]
    root = np.sqrt(np.clip(speed**2 - 4 * w, 0, None))
    small, large = (speed - root) / 2, (speed + root) / 2
    allowed = speed**2 > 4 * w
    log = np.log(large / small)
    paths = log - 0.5 * np.log((w + large**2 / 2) / (w + small**2 / 2))
    each = np.where(allowed, loss * paths, 0), np.where(allowed, loss * w * log, 0)
    return tuple(trapezoid(x, w, axis=1) / (np.pi * E) for x in each)


def run(earlier, options, progress):
    w, loss = earlier.loss(None if options['direction'] == 'average' else options['direction'])
    keep = w > 0.05
    w, loss = w[keep], np.clip(loss[keep], 0, None)
    E = np.geomspace(50, 1e4, 120)
    inverse, stopping = ways(E / HARTREE, w / HARTREE, loss)
    path, lost = BOHR / inverse, stopping * HARTREE / BOHR
    one = np.interp(options['energy'], E, path), np.interp(options['energy'], E, lost)
    volume = earlier.atoms.cell.volume
    # sum rule: the strength of all losses counts the electrons that take part
    electrons = volume / BOHR**3 / (2 * np.pi**2) * trapezoid(w * loss, w) / HARTREE**2
    return {
        'numbers': [
            [f'Mean free path at {options["energy"]:g} eV', one[0], 'Å'],
            ['Energy lost per length', one[1], 'eV/Å'],
            ['Mean loss at a time', one[0] * one[1], 'eV'],
            ['Electrons per cell that take part', electrons, ''],
        ],
        'curves': [
            {
                'title': 'Mean free path',
                'x': E,
                'y': path,
                'xlabel': 'Energy of the electron (eV)',
                'ylabel': 'Mean free path (Å)',
                'logx': True,
            },
            {
                'title': 'Energy lost per length',
                'x': E,
                'y': lost,
                'xlabel': 'Energy of the electron (eV)',
                'ylabel': 'Loss (eV/Å)',
                'logx': True,
            },
        ],
        'notes': [
            f'The loss function of this run ends at {w[-1]:.0f} eV. Losses above, to the inner shells, are missing: they change the path little and the energy lost more.',
            'Below about 100 eV this simple picture of the momentum becomes poor.',
        ],
    }
