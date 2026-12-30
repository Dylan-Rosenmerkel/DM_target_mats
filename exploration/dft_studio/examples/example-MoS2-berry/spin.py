"""MoS2: curvature, spin and Hall effects: the spin of the orbitals and between them, on the grid of k-points. Written by DFT Studio.

pw2wannier90.x wrote the spin between the Bloch states (wannier.spn), wannier90 how the orbitals are made of these states (wannier.chk).
Run after wannier90.x:   python3 spin.py   (needs numpy and scipy)"""
import os

import numpy as np
from scipy.io import FortranFile


def mixing(path):
    """k [k, 3] and V [k, state, orbital] with orbital_n = sum_m V_mn state_m, from the checkpoint of wannier90."""
    with FortranFile(path) as f:
        whole = lambda: f.read_ints(np.int32)
        f.read_record('S1')                                        # date
        bands = int(whole()[0])
        f.read_record('S1'), f.read_record('S1'), f.read_reals(), f.read_reals()     # bands left out, the cell and its reciprocal
        points = int(whole()[0])
        whole()
        k = f.read_reals().reshape(points, 3)
        whole()
        orbitals = int(whole()[0])
        f.read_record('S1')
        square = lambda rows: f.read_record('c16').reshape(points, orbitals, rows).swapaxes(1, 2)     # Fortran runs over the rows first
        if whole()[0]:                                             # a subspace was chosen among more states
            f.read_reals()
            inside = whole().reshape(points, bands) != 0
            many, best = whole(), square(bands)
            U, V = square(orbitals), np.zeros((points, bands, orbitals), complex)
            for i in range(points):
                V[i, inside[i]] = best[i, :many[i]] @ U[i]
            return k, V
        return k, square(orbitals)


def spins(path):
    """<state m | sigma_x, sigma_y, sigma_z | state n>: [k, 3, m, n]."""
    with open(path) as f:
        f.readline()
        bands, points = (int(x) for x in f.readline().split())
        x = np.array(f.read().split(), float).reshape(points, -1, 3, 2)
    x = x[..., 0] + 1j * x[..., 1]
    S = np.zeros((points, 3, bands, bands), complex)
    n, m = np.tril_indices(bands)                                  # the file runs over n, and over m <= n
    S[:, :, n, m] = x.conj().swapaxes(1, 2)
    S[:, :, m, n] = x.swapaxes(1, 2)
    return S


if __name__ == '__main__':
    k, V = mixing('wannier.chk')
    S = spins('wannier.spn')
    if os.path.exists('order.npy'):                                # window.py moved states behind the others
        order = np.load('order.npy')
        S = np.stack([s[:, o][:, :, o] for s, o in zip(S, order)])
    S = V.conj().swapaxes(1, 2)[:, None] @ S @ V[:, None]
    np.savez_compressed('spin.npz', k=k, S=S.astype(np.complex64))
    print('spin of the orbitals along z:', np.diagonal(S[:, 2].mean(0)).real.round(3))
