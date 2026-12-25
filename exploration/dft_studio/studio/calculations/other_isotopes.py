"""Vibrations with other isotopes

Heavier atoms swing more slowly, while the bonds stay the same. Takes the vibrations of a finished run and changes the masses. Measured shifts between isotopes tell which atoms take part in a vibration.
"""

import numpy as np

NEEDS = 'phonons'
OPTIONS = {
    'masses': {
        'name': 'New masses',
        'value': '',
        'help': 'Elements and masses, such as: Si 30, O 18. Empty: every atom one unit heavier.',
    },
    'temperature': {'name': 'Temperature (K)', 'value': 300.0},
}
MEV = 4.135667696  # THz in meV


def spectrum(vibrations, temperature):
    """(energies, modes per meV, highest energy, energy at rest, heat capacity) for the masses that are set."""
    vibrations.run_mesh([20, 20, 20])
    low, high = vibrations.mesh.frequencies.min(), vibrations.mesh.frequencies.max()
    vibrations.run_total_dos(
        freq_min=min(0, low),
        freq_max=1.05 * high,
        freq_pitch=max(high, -low) / 400,
        use_tetrahedron_method=True,
    )
    vibrations.run_thermal_properties(t_min=temperature, t_max=temperature, t_step=1, cutoff_frequency=0.01)
    f, w = vibrations.mesh.frequencies * MEV, vibrations.mesh.weights
    rest = 0.5 * np.sum(w[:, None] * np.clip(f, 0, None)) / w.sum()
    dos = vibrations.total_dos
    return (
        dos.frequency_points * MEV,
        dos.dos / MEV,
        f.max(),
        rest,
        vibrations.thermal_properties.heat_capacity[0],
    )


def run(earlier, options, progress):
    vibrations = earlier.phonons()
    symbols, old = vibrations.unitcell.symbols, np.array(vibrations.masses)
    words = options['masses'].replace(',', ' ').split()
    given = dict(zip(words[::2], map(float, words[1::2])))
    unknown = [e for e in given if e not in symbols]
    if unknown or len(words) % 2:
        raise ValueError(
            f'Write elements of {earlier.formula} and masses in turn, such as: {symbols[0]} {old[0] + 1:.0f}'
        )
    new = np.array([given.get(e, m) for e, m in zip(symbols, old)]) if given else old + 1

    progress(0.1, 'Masses as they are')
    before = spectrum(vibrations, options['temperature'])
    vibrations.masses = new
    progress(0.5, 'New masses')
    after = spectrum(vibrations, options['temperature'])
    x = np.linspace(0, 1.03 * max(before[2], after[2]), 500)
    return {
        'numbers': [
            ['Highest vibration', after[2], 'meV'],
            ['It was', before[2], 'meV'],
            ['Energy at rest', after[3], 'meV per cell'],
            ['It was before', before[3], 'meV per cell'],
            [f'Heat capacity at {options["temperature"]:g} K', after[4], 'J/(K mol)'],
        ],
        'curves': [
            {
                'title': 'Vibrations per energy',
                'x': x,
                'y': {
                    'New masses': np.interp(x, after[0], after[1]),
                    'Masses as they are': np.interp(x, before[0], before[1]),
                },
                'xlabel': 'Energy (meV)',
                'ylabel': 'Vibrations per meV and cell',
            }
        ],
        'tables': [
            {
                'title': 'Masses',
                'columns': ['Atom', 'Before (u)', 'Now (u)'],
                'rows': list(zip(symbols, old, new)),
            }
        ],
        'notes': [
            'The bonds do not feel the mass of a nucleus, so the forces of the finished run stay valid.'
        ],
    }
