"""How a vibration moves the gap

Pushes the atoms along one vibration of a finished run, both ways, and computes the bands with DFT each time. Shows how strongly the electrons at the gap feel this vibration, and how much it moves the gap even at absolute zero.
"""

import numpy as np

NEEDS = 'phonons'
OPTIONS = {
    'mode': {
        'name': 'Vibration, from the top',
        'value': 0,
        'help': '0 is the one with the highest energy at Γ.',
    },
    'points': {'name': 'Steps', 'value': 5},
    'largest': {'name': 'Largest push', 'value': 2.0, 'help': 'In units of the swing at absolute zero.'},
}
RUNS = 40  # in units of one ground state: five steps, and pushed atoms leave little symmetry, so each step needs many more k-points
MEV, UNIT = 4.135667696, 1.036426966e-4  # THz in meV; u A^2/ps^2 in eV
ALIKE = 0.005  # eV: states that belong to the same edge


def push_of(vibrations, mode):
    """(energy in meV, displacement of every atom in A) for one swing at absolute zero."""
    vibrations.run_qpoints([[0, 0, 0]], with_eigenvectors=True)
    energies, shapes = vibrations.qpoints.frequencies[0], vibrations.qpoints.eigenvectors[0]
    pick = len(energies) - 1 - mode
    if not 0 <= pick < len(energies) or energies[pick] < 0.1:
        raise ValueError(
            'This is a shift of the whole crystal, or an unstable vibration. Take a smaller number.'
        )
    shape = shapes[:, pick] * np.exp(-1j * np.angle(shapes[np.abs(shapes[:, pick]).argmax(), pick]))
    quantum = 6.582119569e-4 / (4 * np.pi * energies[pick]) / UNIT  # u A^2: mean square of the swing
    mass = np.array(vibrations.masses)
    return energies[pick] * MEV, np.real(shape).reshape(-1, 3) * np.sqrt(quantum / mass)[:, None]


def run(atoms, attach, options, progress, earlier):
    energy, push = push_of(earlier.phonons(), options['mode'])
    half = max(1, options['points'] // 2)
    steps = options['largest'] * np.arange(-half, half + 1) / half  # the one in the middle is zero
    bands = []
    for i, s in enumerate(steps):
        progress(i / len(steps), f'Push {s:+.2f}')
        moved = atoms.copy()
        moved.positions += s * push
        calc = attach(moved, symmetry={'point_group': False})  # the same k-points at every step
        moved.get_potential_energy()  # this is where the DFT runs
        k, spins = len(calc.get_ibz_k_points()), calc.get_number_of_spins()
        bands.append([[calc.get_eigenvalues(kpt=q, spin=x) for q in range(k)] for x in range(spins)])
        if i == half:
            homo, lumo = calc.get_homo_lumo()
    if lumo - homo < ALIKE:
        raise ValueError('This crystal has no gap.')

    e = np.array(bands)  # [step, spin, k, band]
    rest = e[half]
    top, bottom = np.abs(rest - homo) < ALIKE, np.abs(rest - lumo) < ALIKE
    mean = [x[bottom].mean() - x[top].mean() for x in e]
    split = [x[bottom].min() - x[top].max() for x in e]
    bend = np.polyfit(steps, mean, 2)[0]
    return {
        'numbers': [
            ['Move of the gap by this vibration at absolute zero', 1000 * bend, 'meV'],
            ['Energy of the vibration', energy, 'meV'],
            ['Farthest any atom swings at absolute zero', np.linalg.norm(push, axis=1).max(), 'Å'],
            ['Gap with the atoms in place', lumo - homo, 'eV'],
        ],
        'curves': [
            {
                'title': 'Gap along the vibration',
                'x': steps,
                'y': {'Middle of the split edges': mean, 'Between the closest states': split},
                'xlabel': 'Push, in units of the swing at absolute zero',
                'ylabel': 'Gap (eV)',
                'read': 'The push breaks the symmetry of the crystal, so states of equal energy at the edge split. If they do, the lower line has a tip in the middle. The other line follows their middle: its bend is what moves the gap.',
            }
        ],
        'notes': [
            f'The filled edge consists of {top.sum()} states of the k-point grid, the empty edge of {bottom.sum()}.',
            'This is one vibration at Γ. The full move of the gap adds up all vibrations of the zone, so repeat this in a supercell or with other vibrations before you compare with a measurement.',
        ],
    }
