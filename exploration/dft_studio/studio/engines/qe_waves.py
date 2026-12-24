"""Reads the states that pw.x leaves in tmp/studio.save. A job gets a copy of this file. Needs numpy, and h5py where pw.x was built with HDF5."""

import os
from xml.etree import ElementTree

import numpy as np

BOHR, HARTREE = 0.529177210903, 27.211386245988


def records(path):
    """The records of a Fortran file: each stands between two copies of its length."""
    with open(path, 'rb') as f:
        while head := f.read(4):
            n = int(np.frombuffer(head, 'i4')[0])
            yield f.read(n)
            f.read(4)


def profile(path):
    """Average over the plane, at every height, of what pp.x wrote as a cube file (in the units of that file)."""
    with open(path, encoding='utf-8') as f:
        lines = f.read().split('\n')
    atoms = abs(int(lines[2].split()[0]))
    shape = [int(q.split()[0]) for q in lines[3:6]]
    return np.array(' '.join(lines[6 + atoms :]).split(), float).reshape(shape).mean(axis=(0, 1))


class States:
    """cell and positions (A), energies e[k, spin, band] and filling f (eV; 0 to 1), k-points in fractions, and weight: electrons that a full state
    of that k-point stands for."""

    def __init__(self, folder='tmp/studio.save'):
        self.folder = folder
        out = ElementTree.parse(os.path.join(folder, 'data-file-schema.xml')).getroot().find('output')

        def numbers(e):
            return np.array(e.text.split(), float)

        def yes(e):
            return e is not None and e.text.strip().lower() == 'true'

        x, b = out.find('atomic_structure'), out.find('band_structure')
        self.cell = np.array([numbers(x.find(f'cell/a{i}')) for i in (1, 2, 3)]) * BOHR
        atoms = x.findall('atomic_positions/atom')
        self.symbols, self.positions = (
            [a.get('name') for a in atoms],
            np.array([numbers(a) for a in atoms]) * BOHR,
        )
        self.spins = 2 if yes(b.find('lsda')) else 1
        points = b.findall('ks_energies')
        self.k = (
            np.array([numbers(q.find('k_point')) for q in points]) / float(x.get('alat')) / BOHR @ self.cell.T
        )
        weight = np.array([float(q.find('k_point').get('weight')) for q in points])
        self.weight = weight / weight.sum() * (1 if self.spins == 2 or yes(b.find('noncolin')) else 2)
        self.e, self.f = (
            np.array([numbers(q.find(n)) for q in points]).reshape(len(points), self.spins, -1)
            for n in ('eigenvalues', 'occupations')
        )
        self.e *= HARTREE
        fermi = b.find('fermi_energy')
        fermi = fermi if fermi is not None else b.find('two_fermi_energies')
        self.fermi = float(numbers(fermi).mean()) * HARTREE if fermi is not None else None

    def levels(self):
        """Highest filled and lowest empty state (eV); both the Fermi energy for a metal."""
        full = self.f > 0.5
        n = full.sum(axis=-1)
        top, bottom = self.e[full].max(), self.e[~full].min() if (~full).any() else np.inf
        if (n == n[0]).all() and bottom - top > 0.02:
            return float(top), float(bottom)
        return (self.fermi if self.fermi is not None else float(top + bottom) / 2,) * 2

    def waves(self, k, spin=0):
        """Miller indices [wave, 3] and coefficients [band, component, wave] of one k-point; two components when spins turn. The squares of the
        coefficients of a state add up to 1 with norm-conserving pseudopotentials."""
        path = os.path.join(
            self.folder, ('wfc' if self.spins == 1 else ('wfcup', 'wfcdw')[spin]) + str(k + 1)
        )
        if os.path.exists(path + '.hdf5'):
            try:
                import h5py
            except ImportError:
                raise SystemExit(
                    'Quantum ESPRESSO wrote its states as HDF5. Reading them needs the Python package h5py: pip install h5py'
                ) from None
            with h5py.File(path + '.hdf5', 'r') as f:
                miller, c, parts, half = (
                    f['MillerIndices'][:],
                    f['evc'][:],
                    int(f.attrs['npol']),
                    f.attrs['gamma_only'],
                )
            half = 'T' in (half.decode() if isinstance(half, bytes) else str(half)).upper()
            c = c[:, ::2] + 1j * c[:, 1::2]
        else:
            r = records(path + '.dat')
            half = bool(
                np.frombuffer(next(r)[32:36], 'i4')[0]
            )  # after: number of the k-point, its three coordinates, spin
            _, _, parts, bands = np.frombuffer(next(r), 'i4')
            next(r)  # reciprocal cell
            miller = np.frombuffer(next(r), 'i4').reshape(-1, 3)
            c = np.array([np.frombuffer(next(r), 'c16') for _ in range(bands)])
        c = c.reshape(len(c), int(parts), -1)
        if half:  # real orbitals: only one of each pair of opposite waves is stored
            other = miller.any(axis=1)
            miller, c = (
                np.concatenate([miller, -miller[other]]),
                np.concatenate([c, c[..., other].conj()], axis=-1),
            )
        return miller, c
