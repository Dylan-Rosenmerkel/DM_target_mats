"""Heat capacity of the electrons

How much heat the electrons of a metal take up at each temperature, from its density of states. At a few kelvin they take up more than the vibrations, and a measurement gives their number at the Fermi level.
"""

import numpy as np
from scipy.integrate import cumulative_trapezoid, trapezoid
from scipy.optimize import brentq

# What the finished run must have: anything, gap, bands, dos, loss, density, phonons, hamiltonian or motion. A list for several.
NEEDS = 'dos'
# Fields on the page. With 'choices': [...] a field becomes a menu; True or False makes a box to tick.
OPTIONS = {
    'highest': {'name': 'Highest temperature (K)', 'value': 2000.0},
}
KB = 8.617333262e-5  # eV/K
MOLE = 96485.33  # J/mol in one eV per cell


def run(earlier, options, progress):
    """earlier: the finished run. It has
        .atoms .gap .zero .params .results     the crystal, numbers (eV), settings, and everything the run found
        .bands() .dos() .loss() .epsilon() .density() .phonons() .hamiltonian() .motion()
        .file('name')                          the path of one of its files
    options: the fields above.
    progress(share, text): moves the bar on the page; share between 0 and 1."""
    if earlier.gap:
        raise ValueError(f'{earlier.formula} has a gap: its electrons take up almost no heat.')
    energy, states, orbitals = earlier.dos()  # eV from the Fermi level, states per eV and cell
    below = cumulative_trapezoid(states, energy, initial=0)  # electrons up to each energy

    x = np.linspace(-30, 30, 1201)  # energies in units of kT
    step = 1 / (4 * np.cosh(x / 2) ** 2)  # minus the slope of the Fermi function
    temperatures = np.linspace(0, max(1.0, options['highest']), 101)[1:]
    heat, level = [], 0.0
    for i, T in enumerate(temperatures):
        progress(i / len(temperatures), f'{T:.0f} K')

        # the chemical potential that keeps the number of electrons
        def surplus(m, T=T):
            return trapezoid(np.interp(m + KB * T * x, energy, below) * step, x) - np.interp(0, energy, below)

        level = brentq(surplus, level - 0.5, level + 0.5)
        near = np.interp(level + KB * T * x, energy, states) * step
        parts = [trapezoid(near * x**n, x) for n in range(3)]
        heat.append(KB**2 * T * (parts[2] - parts[1] ** 2 / parts[0]) * MOLE)

    fermi = np.interp(0, energy, states)
    slope = np.pi**2 / 3 * KB**2 * fermi * MOLE  # Sommerfeld
    return {
        'numbers': [
            ['Heat capacity per kelvin at low temperature', 1000 * slope, 'mJ/(mol K²)'],
            ['States at the Fermi level', fermi, '1/eV per cell'],
            ['Heat capacity at 300 K', np.interp(300, temperatures, heat), 'J/(mol K)'],
            ['Move of the Fermi level at the highest temperature', 1000 * level, 'meV'],
        ],
        'curves': [
            {
                'title': 'Heat capacity of the electrons',
                'x': temperatures,
                'y': {'All of the bands': heat, 'Straight line from low temperature': slope * temperatures},
                'xlabel': 'Temperature (K)',
                'ylabel': 'Heat capacity (J/(mol K))',
            }
        ],
        'notes': [
            'A mole here is a mole of cells. Measured values are larger where vibrations slow the electrons down: by the factor 1 + λ, with λ from a run of superconductivity.'
        ],
    }
