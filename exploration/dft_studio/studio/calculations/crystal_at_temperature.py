"""The crystal at a temperature

A film of the atoms as they swing at a temperature, made from the vibrations of a finished run. Every vibration has the size that quantum mechanics gives it, and starts at a random moment.
"""

import numpy as np

NEEDS = 'phonons'
OPTIONS = {
    'temperature': {'name': 'Temperature (K)', 'value': 300.0},
    'picoseconds': {'name': 'Length of the film (ps)', 'value': 0.6},
    'pictures': {'name': 'Pictures', 'value': 90},
}
HBAR, KB = 6.582119569e-4, 8.617333262e-5  # eV ps, eV/K
UNIT = 1.036426966e-4  # u A^2/ps^2 in eV
LONGEST = 100.0  # A, longest wave


def run(earlier, options, progress):
    vibrations = earlier.phonons()
    cell = vibrations.supercell
    n, mass = len(cell.symbols), np.array(cell.masses)
    if vibrations.force_constants.shape[0] != n:  # stored for the atoms of the small cell only
        from phonopy.harmonic.force_constants import compact_fc_to_full_fc

        forces = compact_fc_to_full_fc(vibrations.primitive, vibrations.force_constants)
    else:
        forces = vibrations.force_constants
    progress(0.1, 'Vibrations of the large cell')
    matrix = forces.transpose(0, 2, 1, 3).reshape(3 * n, 3 * n) / np.sqrt(
        np.outer(np.repeat(mass, 3), np.repeat(mass, 3))
    )
    squares, shape = np.linalg.eigh((matrix + matrix.T) / 2 / UNIT)  # 1/ps^2
    speed = np.sqrt(np.clip(squares, 0, None))
    real = speed > 0.3  # 1/ps: without the three shifts of the whole crystal, and without unstable vibrations
    speed, shape = speed[real], shape[:, real]
    T = max(options['temperature'], 1e-3)
    half = HBAR * speed / (2 * KB * T)
    size = HBAR / (2 * speed) / np.tanh(half) / UNIT  # u A^2: mean of (mass-weighted displacement)^2
    rng = np.random.default_rng(0)
    start = rng.uniform(0, 2 * np.pi, len(speed))
    times = np.linspace(0, options['picoseconds'], options['pictures'])
    from ase import Atoms

    rest = Atoms(cell.symbols, positions=cell.positions, cell=cell.cell, pbc=True)
    frames = []
    for i, t in enumerate(times):
        progress(0.2 + 0.8 * i / len(times), 'Film')
        moved = rest.copy()
        moved.positions += (shape @ (np.sqrt(2 * size) * np.cos(speed * t + start))).reshape(n, 3) / np.sqrt(
            mass
        )[:, None]
        frames.append(moved)
    # how far the atoms get, with the long waves as well: they do not fit into the cell of the film
    progress(0.95, 'Distances')
    vibrations.run_mesh(LONGEST, with_eigenvectors=True, is_mesh_symmetry=False, is_gamma_center=True)
    vibrations.run_thermal_displacements(temperatures=[T], freq_min=0.05)
    square = vibrations.thermal_displacements.thermal_displacements[0].reshape(-1, 3)
    symbols = np.array(vibrations.primitive.symbols)
    left_out = int(np.sum(squares < -0.09))
    return {
        'numbers': [
            [f'{e}: distance from its place, along one direction', np.sqrt(square[symbols == e].mean()), 'Å']
            for e in sorted(set(symbols))
        ],
        'movies': [
            {
                'title': f'{earlier.formula} at {options["temperature"]:g} K',
                'frames': frames,
                'labels': [f'{t:.2f} ps' for t in times],
            }
        ],
        'notes': [
            'The distance is the root of the mean square, as X-ray and neutron diffraction measure it (B = 8π² times its square). '
            f'It counts all waves up to a length of about {LONGEST:.0f} Å.',
            f'The film shows the {n} atoms of the cell in which the forces were computed, with the waves that fit into it.',
            *(
                [
                    f'{left_out} vibrations are unstable and were left out: the atoms would like to sit elsewhere.'
                ]
                if left_out
                else []
            ),
        ],
    }
