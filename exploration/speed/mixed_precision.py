"""Can a plane-wave eigensolver do most of its work in single precision and still return double-precision answers?

    python speed/mixed_precision.py [--atoms 8 64 216] [--repeat 3]

The test problem has the shape of the inner loop of a plane-wave DFT code: the lowest bands of kinetic energy plus a
local potential applied by FFT, found with a block Davidson solver. The crystal is silicon with slightly displaced atoms
(no symmetry), in the screened atomic potential of Wang and Zunger (J. Chem. Phys. 100, 2394 (1994)). There is no
self-consistency and there are no projectors, so the numbers are for the solver alone.

Three ways to reach the same residual:

double   everything in double precision, as Quantum ESPRESSO, ABINIT and GPAW do
mixed    single precision until the residual stops being trustworthy, then double precision from those bands
single   single precision only: shows where it stops

Results: speed/results/mixed_precision.json
"""

import argparse
import json
import pathlib
import time

import numpy as np
import scipy.fft
import scipy.linalg

HERE = pathlib.Path(__file__).resolve().parent
BOHR, HARTREE = 0.529177210903, 27.211386245988
A_SI = 5.431 / BOHR
SWITCH = 1e-3  # hartree: residual at which the mixed solver changes to double precision
TARGET = 1e-6  # hartree: residual norm of every band at the end


def screened_atom(q2):
    """Fourier transform of the potential of one Si atom (hartree), for one atomic volume."""
    return 0.2685 * (q2 - 2.19) / (2.06 * np.exp(0.487 * q2) - 1)


class Crystal:
    """n x n x n cubic cells of Si with every atom moved by about 0.02 A, cutoff in hartree."""

    def __init__(self, n, ecut=6.0, seed=1):
        base = np.array([[0, 0, 0], [0, 2, 2], [2, 0, 2], [2, 2, 0]]) / 4
        base = np.vstack([base, base + 0.25])
        cells = np.stack(np.meshgrid(*[np.arange(n)] * 3, indexing='ij'), -1).reshape(-1, 3)
        x = (base[None] + cells[:, None]).reshape(-1, 3) / n
        self.L = L = n * A_SI
        x = x + np.random.default_rng(seed).normal(0, 0.02 / BOHR / L, x.shape)
        self.natoms = len(x)
        self.nbands = 2 * self.natoms + max(4, self.natoms // 8)
        gmax = np.sqrt(2 * ecut) * L / (2 * np.pi)
        size = scipy.fft.next_fast_len(int(2 * gmax) * 2 // 2 + 2)
        f = np.fft.fftfreq(size, 1 / size)
        g2 = (2 * np.pi / L) ** 2 * (f[:, None, None] ** 2 + f[None, :, None] ** 2 + f[None, None, :] ** 2)
        phase = [np.exp(-2j * np.pi * np.outer(x[:, i], f)) for i in range(3)]
        vg = np.einsum('ax,ay,az->xyz', *phase, optimize=True) / self.natoms * screened_atom(g2)
        self.shape = (size,) * 3
        self.v = (np.fft.ifftn(vg) * size**3).real
        self.index = np.flatnonzero(g2.ravel() / 2 <= ecut)
        self.t = g2.ravel()[self.index] / 2
        self.count = 0

    def apply(self, c):
        """H c for a block of bands, one per row, in the precision of c."""
        self.count += len(c)
        real = c.real.dtype
        box = np.zeros((len(c), self.v.size), c.dtype)
        box[:, self.index] = c
        box = box.reshape(-1, *self.shape)
        psi = scipy.fft.ifftn(box, axes=(1, 2, 3), overwrite_x=True)
        psi *= self.v.astype(real)
        out = scipy.fft.fftn(psi, axes=(1, 2, 3), overwrite_x=True).reshape(len(c), -1)[:, self.index]
        out += self.t.astype(real) * c
        return out


def orthonormal(c):
    """Cholesky orthonormalisation, repeated once; QR when the block is nearly dependent."""
    for _ in range(2):
        try:
            u = scipy.linalg.cholesky(c.conj() @ c.T, lower=True)
        except scipy.linalg.LinAlgError:
            return scipy.linalg.qr(c.T, mode='economic')[0].T.astype(c.dtype)
        c = scipy.linalg.solve_triangular(u.conj(), c, lower=True, overwrite_b=True).astype(c.dtype)
    return c


def davidson(crystal, c, tol, space=4, maxiter=150):
    """Block Davidson with a restart after `space` blocks -> eigenvalues, bands, history of the largest residual.

    Only the occupied bands and the first empty one must converge; the others are there to speed the solver up."""
    n = len(c)
    c = orthonormal(c)
    h = crystal.apply(c)
    must = 2 * crystal.natoms + 1
    history = []
    v, hv = c, h
    for _ in range(maxiter):
        m = v.conj() @ hv.T
        e, u = scipy.linalg.eigh((m + m.conj().T) / 2, subset_by_index=[0, n - 1])
        u = u.astype(v.dtype)
        c, h = u.T @ v, u.T @ hv
        r = h - e[:, None].astype(c.real.dtype) * c
        size = np.linalg.norm(r, axis=1)
        history.append(float(size[:must].max()))
        if history[-1] < tol:
            break
        if history[-1] < 1e-4 and len(history) > 8 and history[-1] > 0.9 * min(history[-8:-4]):
            break  # precision exhausted
        todo = size > tol / 2
        kin = np.maximum((np.abs(c[todo]) ** 2 @ crystal.t.astype(c.real.dtype)), 0.1)[:, None]
        x = crystal.t.astype(c.real.dtype)[None] / (1.5 * kin)
        num = 27 + x * (18 + x * (12 + 8 * x))
        d = r[todo] * (num / (num + 16 * x**4))  # Teter, Payne and Allan, PRB 40, 12255 (1989)
        if len(v) + len(d) > space * n:
            v, hv = c, h
        for _ in range(2):
            d -= (d @ v.conj().T) @ v
        d = orthonormal(d)
        v, hv = np.vstack([v, d]), np.vstack([hv, crystal.apply(d)])
    return e, c, history


def solve(crystal, how, start):
    """-> eigenvalues, seconds, seconds in single precision, iterations, number of H applications"""
    crystal.count = 0
    t = time.perf_counter()
    early = 0.0
    steps = 0
    c = start
    if how in ('mixed', 'single'):
        e, c, hist = davidson(crystal, c.astype(np.complex64), SWITCH if how == 'mixed' else TARGET)
        early, steps = time.perf_counter() - t, len(hist)
    if how != 'single':
        e, c, hist = davidson(crystal, c.astype(np.complex128), TARGET)
        steps += len(hist)
    return {
        'e': np.asarray(e, float),
        'seconds': time.perf_counter() - t,
        'single_seconds': early,
        'iterations': steps,
        'applications': crystal.count,
        'residual': hist[-1],
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--atoms', type=int, nargs='+', default=[8, 64, 216])
    ap.add_argument('--repeat', type=int, default=3)
    a = ap.parse_args()
    out = {'switch_Ha': SWITCH, 'target_Ha': TARGET, 'runs': []}
    for natoms in a.atoms:
        s = Crystal(round((natoms / 8) ** (1 / 3)))
        rng = np.random.default_rng(0)
        shape = (s.nbands, len(s.index))
        start = (rng.normal(size=shape) + 1j * rng.normal(size=shape)) / (1 + s.t) ** 2
        best = {}
        for how in ('double', 'mixed', 'single') * a.repeat:
            r = solve(s, how, start)
            if how not in best or r['seconds'] < best[how]['seconds']:
                best[how] = r
        ref = best['double']['e']
        row = {'atoms': s.natoms, 'bands': s.nbands, 'plane_waves': len(s.index)}
        for how, r in best.items():
            err = float(np.abs(r.pop('e') - ref)[: 2 * s.natoms + 1].max() * HARTREE)
            row[how] = {**{k: round(v, 9) for k, v in r.items()}, 'max_error_eV': err}
        row['speedup'] = round(row['double']['seconds'] / row['mixed']['seconds'], 2)
        row['gap_eV'] = float((ref[2 * s.natoms] - ref[2 * s.natoms - 1]) * HARTREE)
        out['runs'].append(row)
        print(json.dumps(row, indent=1), flush=True)
        path = HERE / 'results' / 'mixed_precision.json'
        path.parent.mkdir(exist_ok=True)
        path.write_text(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()
