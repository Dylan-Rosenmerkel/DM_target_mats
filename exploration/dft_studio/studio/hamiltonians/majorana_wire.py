"""Majorana states in a wire

A wire with Rashba coupling next to a superconductor, in a magnetic field. Beyond a certain field, sqrt(pairing^2 + level^2), one state without
energy appears at each end (Lutchyn, Sau and Das Sarma; Oreg, Refael and von Oppen).
"""

import numpy as np
from hamiltonian import SIGMA, Hamiltonian

OPTIONS = {
    'field': {'name': 'Field on the spins (meV)', 'value': 0.6, 'range': [0, 2]},
    'pairing': {'name': 'Pairing (meV)', 'value': 0.25, 'range': [0, 1]},
    'level': {'name': 'Fermi level, from where the two spins meet (meV)', 'value': 0.0, 'range': [-1, 2]},
    'rashba': {'name': 'Rashba strength (eV Å)', 'value': 0.3, 'range': [0, 1]},
    'mass': {'name': 'Mass of the electrons', 'value': 0.03, 'range': [0.01, 0.2]},
}

STEP = 100.0  # A: distance of the points that stand for the wire


def build(options):
    h = Hamiltonian([[STEP]], [('wire', 0.0)], filled=1, spin=True)
    t = 3.80998 / options['mass'] / STEP**2  # hbar^2 / 2 m = 3.81 eV A^2
    h.onsite(2 * t)
    h.hop(-t * np.eye(2) + 1j * options['rashba'] / (2 * STEP) * SIGMA[1], 'wire', 'wire', (1,))
    h.zeeman((options['field'] / 1000, 0, 0))
    return h.superconductor(options['pairing'] / 1000, level=options['level'] / 1000)
