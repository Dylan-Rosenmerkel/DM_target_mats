"""Shaking electrons loose with a struck nucleus: do the waves of its field add up in step or one by one?

A nucleus set moving with the speed v drags its field through the electrons of the crystal. To first order in v the chance that they take the
energy w is (atomic units, any crystal, no further assumption)

    dP/dw = v^2 S(w) / (3 pi w^4),     S = pi sum_{i -> f} |<f| grad V_ion + grad V_induced |i>|^2 delta(w - e_f + e_i)

The formula in use since Knapen, Kozaczuk and Lin (PRL 127, 081805) writes the field as a sum of plane waves K and adds the squares:

    S = pi sum_K |K V(K)|^2 sum_{i -> f} |<f| e^{iKr} |i>|^2 delta(...),     V(K) = 4 pi Z / K^2

Dropping the cross terms between K and K' = K + G is the same as averaging over the place of the ion: exact if it sat anywhere in the cell with equal
probability. It does not. The wave functions of the outer electrons are shaped by the ion they belong to, and near it the terms cancel.

This script is the independent check of what DFT Studio does with GPAW (dft_studio/studio/engines/gpaw_migdal.py): a small plane-wave program of its
own, with norm-conserving pseudopotentials. The operator is the gradient of the whole pseudopotential, local and non-local. The two programs share
no code and no atomic data.

    python migdal_coherence.py check Si DIR       DIR: folder with Si.upf (PseudoDojo). 3 minutes on 4 cores; C 2
    python migdal_coherence.py runs FOLDER...     takes the curves from finished "Migdal effect" runs of DFT Studio
    python migdal_coherence.py plot               figures/migdal_coherence.png and the table

Everything goes into results/migdal_coherence.json."""

import json
import os
import re
import sys
from multiprocessing import Pool

import numpy as np
from scipy.special import erf, spherical_jn

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.join(HERE, 'results', 'migdal_coherence.json')
HARTREE, BOHR, ALPHA, AMU = 27.211386245988, 0.529177210903, 1 / 137.035999, 1822.888486
RECOIL = 100.0  # eV
WIDTH = 0.8  # eV, half width of every line: the k-point grids are coarse
ENERGIES = np.array([4.0, 5.0, 7.0, 10.0, 15.0, 20.0, 25.0])
SCREEN = 4.5  # 1/A: plane waves that take part in the screening
OUTER = 4  # charge in the published formula
CRYSTALS = {  # lattice constant (A), k-points per direction, cutoff (hartree), bands, mass
    'Si': {'a': 5.431, 'k': 4, 'cutoff': 12, 'bands': 60, 'mass': 28.085},
    'C': {'a': 3.567, 'k': 4, 'cutoff': 35, 'bands': 16, 'mass': 12.011},
}


# ---------------------------------------------------------------- pseudopotential
def read_upf(path):
    with open(path) as f:
        t = f.read()

    def numbers(tag):
        return np.array(re.search(rf'<{tag}[\s>][^>]*>(.*?)</{tag}>', t, re.S).group(1).split(), float)

    n = int(re.search(r'number_of_proj="\s*(\d+)"', t).group(1))
    return {
        'charge': float(re.search(r'z_valence="\s*([\d.E+-]+)"', t).group(1)),
        'r': numbers('PP_R'),
        'dr': numbers('PP_RAB'),
        'local': numbers('PP_LOCAL') / 2,  # Ry -> hartree
        'l': [
            int(re.search(rf'<PP_BETA\.{i + 1}\b[^>]*angular_momentum="\s*(\d)"', t, re.S).group(1))
            for i in range(n)
        ],
        'beta': [numbers(rf'PP_BETA\.{i + 1}') for i in range(n)],
        'D': numbers('PP_DIJ').reshape(n, n) / 2,
    }


def local_transform(p, q):
    """Fourier transform of the local potential; the Coulomb tail is done by hand."""
    r, z, near = p['r'], p['charge'], p['r'] < 10
    s = p['local'] + z * erf(r) / np.maximum(r, 1e-12)
    s[0] = s[1]
    short = np.array([4 * np.pi * np.sum((r * r * s * np.sinc(x * r / np.pi) * p['dr'])[near]) for x in q])
    return short - np.where(q > 1e-9, 4 * np.pi * z / np.maximum(q, 1e-9) ** 2 * np.exp(-q * q / 4), 0)


def harmonics(l, v):
    """Real spherical harmonics of the directions v, [m, vector]."""
    k = np.linalg.norm(v, axis=1)
    x, y, z = np.where(k[:, None] > 1e-9, v / np.maximum(k, 1e-9)[:, None], 0).T
    if l == 0:
        return np.full((1, len(v)), np.sqrt(1 / 4 / np.pi))
    if l == 1:
        return np.sqrt(3 / 4 / np.pi) * np.array([x, y, z])
    return np.sqrt(15 / 4 / np.pi) * np.array(
        [x * y, y * z, (3 * z * z - 1) / 2 / np.sqrt(3) * (k > 1e-9), z * x, (x * x - y * y) / 2]
    )


# ---------------------------------------------------------------- ground state
class Crystal:
    """Diamond structure in LDA, every state from the full diagonalisation of the plane-wave matrix."""

    def __init__(self, name, folder):
        c = CRYSTALS[name]
        self.upf, self.name = read_upf(os.path.join(folder, name + '.upf')), name
        self.a, self.k, self.cutoff, self.bands = c['a'] / BOHR, c['k'], c['cutoff'], c['bands']
        self.filled = int(round(self.upf['charge']))  # two atoms, two electrons per band
        self.cell = self.a / 2 * np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0.0]])
        self.volume = abs(np.linalg.det(self.cell))
        self.B = 2 * np.pi * np.linalg.inv(self.cell).T
        self.atoms = np.array([[0, 0, 0], [self.a / 4] * 3])
        k = np.stack(np.meshgrid(*[np.arange(self.k)] * 3, indexing='ij'), -1).reshape(-1, 3) / self.k
        self.kpts = (k + 0.5) % 1 - 0.5
        self.kpts[np.isclose(self.kpts, -0.5)] = 0.5
        half = int(np.sqrt(2 * self.cutoff) * 2 / np.linalg.norm(self.B, axis=1).min() * 1.25) + 1
        self.N = N = 2 * half + 2
        f = np.fft.fftfreq(N, 1 / N).astype(int)
        self.H = np.stack(np.meshgrid(f, f, f, indexing='ij'), -1).reshape(-1, 3)
        self.G = self.H @ self.B
        self.g = np.linalg.norm(self.G, axis=1)
        self.table = np.linspace(0, max(9, 2.2 * np.sqrt(2 * self.cutoff)), 700)
        self.v_table = local_transform(self.upf, np.maximum(self.table, 1e-6))
        p = self.upf
        self.b_table = [
            4
            * np.pi
            * np.array([np.sum(p['r'] * b * spherical_jn(l, x * p['r']) * p['dr']) for x in self.table])
            for l, b in zip(p['l'], p['beta'])
        ]
        phase = np.exp(-1j * self.G @ self.atoms.T).sum(1)
        self.v_ions = np.where(self.g > 1e-9, self.v(self.g) * phase / self.volume, 0)
        self.v_ions[0] = 0
        self.basis = []
        for k in self.kpts:
            q = (self.H + k) @ self.B
            inside = (q**2).sum(1) / 2 < self.cutoff
            self.basis.append((np.flatnonzero(inside), q[inside]))
        lm = [(i, m) for i, l in enumerate(p['l']) for m in range(2 * l + 1)]
        self.D = np.array(
            [[p['D'][i, j] * (m == n and p['l'][i] == p['l'][j]) for j, n in lm] for i, m in lm]
        )

    def v(self, q):
        """Local potential of one ion; interpolated as q^2 v, which is smooth."""
        t = self.table[1:]
        return np.interp(q, t, self.v_table[1:] * t**2) / np.maximum(q, t[0]) ** 2

    def projectors(self, q):
        k = np.linalg.norm(q, axis=1)
        return np.concatenate(
            [
                1j**l * np.interp(k, self.table, b) * harmonics(l, q)
                for l, b in zip(self.upf['l'], self.b_table)
            ]
        )

    def solve(self, ik, V):
        import scipy.linalg

        i, q = self.basis[ik]
        d = (self.H[i][:, None] - self.H[i][None]) % self.N
        h = V.reshape((self.N,) * 3)[d[..., 0], d[..., 1], d[..., 2]].copy()
        h[np.diag_indices(len(i))] += (q**2).sum(1) / 2
        b = self.projectors(q).conj()
        for R in self.atoms:
            c = b * np.exp(-1j * q @ R)
            h += c.T @ self.D @ c.conj() / self.volume
        e, c = scipy.linalg.eigh(h, subset_by_index=[0, self.bands - 1])
        return e, c.T

    def ground_state(self, pool):
        grid, points = (self.N,) * 3, self.N**3
        n, old = np.full(points, 2 * self.filled / self.volume), None
        for step in range(50):  # noqa: B007
            hartree = (
                4 * np.pi * np.fft.fftn(n.reshape(grid)).ravel() / points / np.maximum(self.g, 1e-9) ** 2
            )
            hartree[0] = 0
            V = self.v_ions + hartree + np.fft.fftn(lda(n).reshape(grid)).ravel() / points
            change = np.inf if old is None else np.abs(V - old).max()
            V = V if old is None else 0.6 * V + 0.4 * old
            old = V
            if change < 1e-7:
                break
            self.states = pool.starmap(self.solve, [(ik, V) for ik in range(len(self.kpts))])
            n = np.zeros(points)
            for ik, (_, c) in enumerate(self.states):
                for b in range(self.filled):
                    n += 2 * np.abs(self.on_grid(ik, c[b])) ** 2 / self.volume / len(self.kpts)
        else:
            raise RuntimeError('the density did not converge: simple mixing is not enough for this crystal')
        top = max(e[self.filled - 1] for e, _ in self.states)
        self.gap = float((min(e[self.filled] for e, _ in self.states) - top) * HARTREE)
        print(
            f'{self.name}: self-consistent after {step} steps, gap on the grid {self.gap:.3f} eV', flush=True
        )

    def on_grid(self, ik, c):
        w = np.zeros(self.N**3, complex)
        w[self.basis[ik][0]] = c
        return np.fft.ifftn(w.reshape((self.N,) * 3)).ravel() * self.N**3


def lda(n):
    """Exchange and correlation potential, Perdew and Zunger 1981."""
    n = np.maximum(n, 1e-12)
    r = (3 / (4 * np.pi * n)) ** (1 / 3)
    x, root = np.log(r), np.sqrt(r)
    g, b1, b2 = -0.1423, 1.0529, 0.3334
    low = g / (1 + b1 * root + b2 * r) ** 2 * (1 + 7 / 6 * b1 * root + 4 / 3 * b2 * r)
    high = 0.0311 * x - 0.048 - 0.0311 / 3 + 2 / 3 * 0.002 * r * x + (2 * -0.0116 - 0.002) / 3 * r
    return -((3 * n / np.pi) ** (1 / 3)) + np.where(r > 1, low, high)


# ---------------------------------------------------------------- the two sums
def sums(s, q):
    """One momentum q (fractions): {'whole', 'single'}: S(w) summed over directions and both atoms, at ENERGIES."""
    W, eta = ENERGIES / HARTREE, WIDTH / HARTREE
    N, nk, filled = s.N, len(s.kpts), s.filled
    K = (s.H + q) @ s.B
    k = np.linalg.norm(K, axis=1)
    small = (k < SCREEN * BOHR) & (k > 1e-6)
    coulomb = 4 * np.pi / k[small] ** 2
    inside = (k > 1e-6) & (k < 2.05 * np.sqrt(2 * s.cutoff))
    v = np.where(inside, s.v(np.maximum(k, 1e-6)), 0)
    field = [1j * K * (v * np.exp(-1j * K @ R))[:, None] for R in s.atoms]
    # projections of every state, and their derivatives with the place of the ion
    proj = []
    for ik in range(nk):
        p = s.basis[ik][1]
        b = s.projectors(p).T / np.sqrt(s.volume)
        at = [s.states[ik][1] * np.exp(1j * p @ R) for R in s.atoms]
        proj.append([(c @ b, [(c * 1j * p[:, x]) @ b for x in range(3)]) for c in at])
    U = [
        np.array([s.on_grid(ik, c) for c in s.states[ik][1]], np.complex64).reshape(-1, N, N, N)
        for ik in range(nk)
    ]
    nG = small.sum()
    X = np.zeros((len(W), nG + 6, nG + 6), complex)
    for i in range(nk):
        j = int(np.argmin(np.abs((s.kpts - s.kpts[i] - q + 0.5) % 1 - 0.5).sum(1)))
        shift = np.rint(s.kpts[i] + q - s.kpts[j]).astype(int)
        r = np.stack(np.meshgrid(*[np.arange(N) / N] * 3, indexing='ij'), -1)
        phase = np.exp(-2j * np.pi * r @ shift)
        for up in (True, False):
            first, second = (
                (range(filled), slice(filled, None)) if up else (range(filled, s.bands), slice(0, filled))
            )
            for a in first:
                rho = (
                    np.fft.fftn(U[i][a].conj()[None] * (U[j][second] * phase), axes=(1, 2, 3)).reshape(
                        -1, N**3
                    )
                    / N**3
                )
                M = []
                for ion in range(2):
                    m = rho @ field[ion].conj() / s.volume
                    (p1, d1), (p2, d2) = proj[i][ion], proj[j][ion]
                    for x in range(3):  # the non-local part: grad V = -d/dR of |beta> D <beta|
                        m[:, x] -= p2[second] @ (s.D.T @ d1[x][a].conj()) + d2[x][second] @ (
                            s.D.T @ p1[a].conj()
                        )
                    M.append(m)
                vectors = np.concatenate([rho[:, small], *M], axis=1)
                e = (s.states[j][0][second] - s.states[i][0][a]) * (1 if up else -1)
                for n, w in enumerate(W):
                    x = 1 / (w - e + 1j * eta) if up else -1 / (w + e + 1j * eta)
                    X[n] += (vectors * x[:, None]).T @ vectors.conj()
    X *= 2 / nk / s.volume
    out = {'whole': [], 'single': []}
    for x in X:
        both = np.linalg.solve(np.eye(nG) - x[:nG, :nG] * coulomb[None], x[:nG])
        out['whole'].append(
            -np.trace(x[nG:, nG:] + (x[nG:, :nG] * coulomb[None]) @ both[:, nG:]).imag * s.volume
        )
        out['single'].append(
            -np.sum((4 * np.pi * OUTER / k[small]) ** 2 * np.diag(both[:, :nG]).imag) / s.volume * 2
        )
    return {n: np.array(y) for n, y in out.items()}


def chance(S, mass):
    """dP/dw per eV at a recoil of 100 eV, from S(w) of one ion."""
    v2 = 2 * RECOIL / HARTREE / (mass * AMU)
    return v2 * np.asarray(S) / (3 * np.pi * (ENERGIES / HARTREE) ** 4) / HARTREE


def check(name, folder):
    import spglib

    s = Crystal(name, folder)
    with Pool() as pool:
        s.ground_state(pool)
    at = (s.cell, [[0, 0, 0], [0.25] * 3], [1, 1])
    to, mesh = spglib.get_ir_reciprocal_mesh([s.k] * 3, at, is_shift=[0, 0, 0])
    left = np.unique(to)
    with Pool() as pool:  # every worker gets the finished wave functions
        parts = pool.starmap(
            sums, [(s, mesh[i] / s.k - np.floor(mesh[i] / s.k + 1e-9)) for i in left], chunksize=1
        )
    total = {n: sum((to == i).mean() * p[n] for i, p in zip(left, parts)) / 2 for n in ('whole', 'single')}
    mass = CRYSTALS[name]['mass']
    return {'k': s.k, **{n: [float(f'{y:.4g}') for y in chance(S, mass)] for n, S in total.items()}}


# ---------------------------------------------------------------- DFT Studio
def from_run(folder):
    """The same numbers from a run of DFT Studio, with the same line width: {element: {...}}."""
    from ase.data import atomic_masses, atomic_numbers

    with open(os.path.join(folder, 'results.json')) as f:
        x = json.load(f)['migdal']
    with open(os.path.join(folder, 'job.json')) as f:
        job = json.load(f)
    w = np.array(x['w'])

    def line(e):
        return WIDTH / np.pi / (e**2 + WIDTH**2)

    lines = (line(ENERGIES[:, None] - w) - line(ENERGIES[:, None] + w)) * (w[1] - w[0])
    out = {}
    for e in x['S']:
        mass = atomic_masses[atomic_numbers[e]]
        y = {'whole': chance(lines @ x['S'][e], mass), 'single': chance(lines @ x['usual'][e], mass)}
        out[e] = {n: [float(f'{v:.4g}') for v in u] for n, u in y.items()}
    p = job['params']
    return {
        'kpts': p['kpts'],
        'functional': p['functional'],
        'shift_eV': round(x.get('scissor', 0.0), 3),
        'elements': out,
    }


def load():
    if not os.path.exists(RESULTS):
        return {
            'energies_eV': ENERGIES.tolist(),
            'recoil_eV': RECOIL,
            'width_eV': WIDTH,
            'independent': {},
            'studio': {},
        }
    with open(RESULTS) as f:
        return json.load(f)


def save(d):
    with open(RESULTS, 'w') as f:
        json.dump(d, f, indent=1)


def ratio(x):
    return np.array(x['whole']) / np.array(x['single'])


def plot(d):
    import matplotlib

    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    ink, faint = '#0b0b0b', '#52514e'
    plt.rcParams.update(
        {'font.family': 'sans-serif', 'font.size': 9, 'axes.edgecolor': '#c3c2b7', 'text.color': ink}
    )
    fig, ax = plt.subplots(figsize=(6.4, 3.7), dpi=200)
    w = np.array(d['energies_eV'])
    colors = dict(zip(('Si', 'Ge', 'C'), ('#2a78d6', '#1baf7a', '#eda100')))
    names = {'Si': 'Silicon', 'Ge': 'Germanium', 'C': 'Diamond'}
    for e, c in colors.items():
        run = d['studio'][e]
        ax.plot(w, ratio(run['elements'][e]), color=c, lw=2, label=names[e])
        if e in d['independent']:
            ax.plot(w, ratio(d['independent'][e]), 'o', ms=7, mfc=c, mec='white', mew=1.2)
    ax.plot([], [], 'o', ms=7, color=faint, mec='white', label='Independent program')
    ax.axhline(1, color=faint, lw=1)
    ax.text(25, 1.02, 'Published formula', ha='right', va='bottom', fontsize=8, color=faint)
    ax.set(xlim=(3.5, 25.5), ylim=(0, 1.12), xticks=range(5, 26, 5))
    ax.set_xlabel('Energy given to the electrons (eV)', color=faint)
    ax.set_ylabel('Whole field / published formula', color=faint)
    ax.grid(axis='y', color='#e1e0d9', lw=0.6)
    ax.tick_params(length=0, colors=faint)
    ax.spines[['top', 'right', 'left']].set_visible(False)
    ax.legend(frameon=False, fontsize=8, ncol=4, loc='lower center', bbox_to_anchor=(0.5, 1.0))
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, 'figures', 'migdal_coherence.png'))


def table(d):
    print('whole field / published formula at', ', '.join(f'{w:g}' for w in d['energies_eV']), 'eV')
    for label, r in d['studio'].items():
        for e, x in r['elements'].items():
            print(f'{label:8s}{e:3s}DFT Studio   ', ' '.join(f'{v:.2f}' for v in ratio(x)))
    for e, x in d['independent'].items():
        print(f'{e:8s}{e:3s}independent  ', ' '.join(f'{v:.2f}' for v in ratio(x)))


if __name__ == '__main__':
    what, *rest = sys.argv[1:] or ['plot']
    d = load()
    if what == 'check':
        d['independent'][rest[0]] = check(*rest)
        save(d)
    elif what == 'runs':  # NAME=FOLDER ...
        d['studio'].update({n: from_run(f) for n, f in (x.split('=', 1) for x in rest)})
        save(d)
    elif what == 'plot':
        plot(d)
    else:
        sys.exit(__doc__)
    table(d)
