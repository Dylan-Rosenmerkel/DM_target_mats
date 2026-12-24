"""MoS2: curvature, spin and Hall effects: are the orbitals as symmetric as the crystal? Written by DFT Studio.

wannier90 first chooses the states that the orbitals are made of, then makes the orbitals smaller, both step by step. On the way they can leave the shapes
of the atoms for others that lean to one side. The bands at two momenta that the symmetry makes alike then differ, and speeds, curvature and spins come out
wrong. If so, wannier90 is asked again: first with the states that the orbitals of the atoms choose, then for these orbitals as they are. The bands are a
little less smooth between the k-points then, but symmetric.
Run after wannier90.x:   python3 symmetry.py wannier90.x   (needs numpy)"""
import json
import os
import re
import subprocess
import sys

import numpy as np

SEED = 'wannier'
ALIKE = [[[-1, 1, 0], [-1, 0, 0], [0, 0, -1]], [[-1, 1, 0], [-1, 0, 0], [0, 0, 1]], [[-1, 1, 0], [0, 1, 0], [0, 0, -1]], [[-1, 1, 0], [0, 1, 0], [0, 0, 1]], [[0, -1, 0], [-1, 0, 0], [0, 0, -1]], [[0, -1, 0], [-1, 0, 0], [0, 0, 1]], [[0, -1, 0], [1, -1, 0], [0, 0, -1]], [[0, -1, 0], [1, -1, 0], [0, 0, 1]], [[1, 0, 0], [0, 1, 0], [0, 0, -1]], [[1, 0, 0], [0, 1, 0], [0, 0, 1]], [[1, 0, 0], [1, -1, 0], [0, 0, -1]], [[1, 0, 0], [1, -1, 0], [0, 0, 1]]]    # the bands at the momenta k and k @ M (fractions, as a row) are the same, and those at -k
LIMIT = 1.0                                                        # meV


class TightBinding:
    """The Hamiltonian between Wannier functions, H_mn(R), and the bands it gives at any k-point."""

    def __init__(self, folder, seed=SEED):
        with open(os.path.join(folder, seed + '_hr.dat')) as f:
            f.readline()
            self.n, nr = int(f.readline()), int(f.readline())
            deg = []
            while len(deg) < nr:
                deg += [int(v) for v in f.readline().split()]
            d = np.loadtxt(f, ndmin=2)
        n = self.n
        d = d.reshape(nr, n, n, 7)  # the first index m runs fastest in the file
        self.R = d[:, 0, 0, :3].astype(int)
        self.H = (d[..., 5] + 1j * d[..., 6]).transpose(0, 2, 1) / np.array(deg)[:, None, None]
        self.shifts = self._shifts(os.path.join(folder, seed + '_wsvec.dat'))

    def _shifts(self, path):
        """Lattice vectors that bring each pair of functions closest together: {(R, m, n): [T, ...]} as flat arrays, or None without the file."""
        if not os.path.exists(path):
            return None
        index = {tuple(r): i for i, r in enumerate(self.R)}
        rows = []
        with open(path) as f:
            f.readline()
            for line in f:
                a = [int(v) for v in line.split()]
                k = int(f.readline())
                for _ in range(k):
                    t = [int(v) for v in f.readline().split()]
                    rows.append((index[tuple(a[:3])], a[3] - 1, a[4] - 1, k, *t))
        return np.array(rows)

    def bands(self, k):
        """Energies (eV), sorted, at the k-points k[:, 3] (fractional)."""
        k = np.atleast_2d(np.asarray(k, float))
        out = np.empty((len(k), self.n))
        if self.shifts is not None:
            s = self.shifts
            t = self.R[s[:, 0]] + s[:, 4:]
            h = self.H[s[:, 0], s[:, 1], s[:, 2]] / s[:, 3]
            flat = s[:, 1] * self.n + s[:, 2]
        for i, q in enumerate(k):
            if self.shifts is not None:
                v = h * np.exp(2j * np.pi * (t @ q))
                m = np.bincount(flat, v.real, self.n**2) + 1j * np.bincount(flat, v.imag, self.n**2)
                m = m.reshape(self.n, self.n)
            else:
                m = np.tensordot(np.exp(2j * np.pi * (self.R @ q)), self.H, 1)
            out[i] = np.linalg.eigvalsh((m + m.conj().T) / 2)
        return out


def uneven():
    """The largest difference (meV) between bands that must be the same, up to the end of the window that is reproduced exactly."""
    with open('wannier.win') as f:
        top = re.search(r'dis_froz_max *= *(\S+)', f.read())
    model, k = TightBinding('.'), np.random.default_rng(0).random((3, 3))
    e = model.bands(k)
    inside = e < float(top[1]) if top else np.ones(e.shape, bool)
    others = [s * k @ np.array(M) for M in ALIKE for s in (1, -1)]
    return 1e3 * max(float(np.abs(model.bands(q) - e)[inside].max(initial=0)) for q in others)


def make(steps, search):
    """wannier90 once more, with other numbers of steps for the size of the orbitals and for the choice of the states they are made of."""
    with open('wannier.win') as f:
        text = f.read()
    text = re.sub(r'(?m)^num_iter .*', f'num_iter  = {steps}', text)
    text = re.sub(r'(?m)^dis_num_iter .*', f'dis_num_iter = {search}', text)
    with open('wannier.win', 'w') as f:
        f.write(text)
    subprocess.run([sys.argv[1], SEED], check=True)


settings, off = [(10, 500), (10, 0), (0, 0)], [uneven()]          # from the smoothest bands to the orbitals as the atoms start them
print(f'Bands that must be the same differ by up to {off[0]:.3g} meV')
while off[-1] > LIMIT and len(off) < len(settings):
    make(*settings[len(off)])
    off.append(uneven())
    print(f'After {settings[len(off) - 1]} steps for size and states: {off[-1]:.3g} meV')
best = off.index(min(off))
if best < len(off) - 1:                                            # none is good enough: the best one
    make(*settings[best])
with open('symmetry.json', 'w') as f:
    json.dump({'tried_meV': off, 'meV': off[best], 'steps': settings[best]}, f)
