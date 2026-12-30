"""Vibrations by finite displacements, for the programs whose input files Studio writes itself: which atom to move in the supercell, and the force
constants from the forces that come back. phonopy does both; symmetry spares most displacements."""

import functools
import os

import numpy as np

from .. import structures as S


def _crystal(s, repeats):
    import phonopy

    return phonopy.Phonopy(S.for_phonopy(s), np.diag(repeats), primitive_matrix='P', log_level=0)


def displaced(s, repeats, distance):
    """(the supercell as a structure, [(number of the atom, x, y, z)] in A) of the crystal s. repeats: how often along each vector of the cell."""
    ph = _crystal(s, repeats)
    ph.generate_displacements(distance=distance)
    big = ph.supercell
    cell = {
        'cell': np.array(big.cell).tolist(),
        'atoms': [[e, *q] for e, q in zip(big.symbols, big.scaled_positions.tolist())],
    }
    if big.magnetic_moments is not None:
        cell['moments'] = np.ravel(big.magnetic_moments).tolist()
    return cell, [(int(a), *map(float, x)) for a, *x in ph.displacements]


def count(at, repeats):
    """How many crystals with one displaced atom give all vibrations; symmetry spares the others. Up to six for each atom."""
    return _count(S.key(at), tuple(repeats))


@functools.lru_cache(maxsize=512)
def _count(crystal, repeats):
    at = S.of_key(crystal)
    try:
        return len(displaced(S.to_dict(at), repeats, 0.01)[1])
    except ImportError:
        return min(6 * len(at), 2 * len(at) + 4)


def moved(cell, move):
    """The supercell with one atom moved: (its number, x, y, z) in A."""
    atoms, by = [list(a) for a in cell['atoms']], np.array(move[1:]) @ np.linalg.inv(cell['cell'])
    atoms[move[0]][1:4] = (np.array(atoms[move[0]][1:4], float) + by).tolist()
    return {**cell, 'atoms': atoms}


def force_constants(folder, s, repeats, distance, forces):
    """Writes phonopy.yaml in the folder, unless it is there. forces: [displacement, atom, direction], eV/A."""
    path = os.path.join(folder, 'phonopy.yaml')
    if os.path.exists(path):
        return
    ph = _crystal(s, repeats)
    ph.generate_displacements(distance=distance)
    ph.forces = np.array(forces)
    ph.produce_force_constants(calculate_full_force_constants=False)
    ph.symmetrize_force_constants()
    ph.save(path, settings={'force_constants': True})
