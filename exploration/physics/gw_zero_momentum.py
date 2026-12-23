"""Why the G0W0 answer for SrSn2As2 kept moving with the k-point grid, and what it is without a grid.

    python gw_zero_momentum.py      -> results/gw_zero_momentum.json, figures/gw_zero_momentum.png, .pdf     (half a minute, no DFT code needed)

The question. Whether SrSn2As2 is a topological insulator hangs on two bands at Gamma, 23 and 24 (counted from 0: the highest filled and the lowest
empty one). PBE has them in inverted order. G0W0 shifts band 24 against band 23 by d, and the order becomes normal when d falls below about -0.165 eV.
In dft/SrSn2As2/runs/gw the shift grows from -0.12 to -0.21 eV between the grids 4^3 and 8^3, and a fit in 1/K gives -0.3 eV.

What goes on. In the plane of the layers the two bands exchange their character 0.045 1/A away from Gamma. A grid point stands for a cell of 0.2 to
0.4 1/A, so every grid treats that whole cell as inverted. The self-energy contains, for each state n at Gamma,

    - Int d3Q/(2 pi)^3  4 pi e^2 / (Q^2 eps(Q))  O_n(Q),      O_n(Q) = Sum_{m filled} |<n, Gamma| exp(-iQr) |m, Q>|^2,

which weighs exactly that region most. O_n costs only an ordinary DFT calculation at each Q. This script evaluates the integral once with the points
and weights of each GW run, and once in spherical coordinates, where 1/Q^2 cancels. The difference, times the quasiparticle weight Z, corrects the GW
run. Nothing is fitted to the GW results.

Three treatments of the Coulomb interaction occur.
    consistent   exchange and correlation both with the interaction cut off at the Wigner-Seitz cell of the supercell (GPAW, 'WS')
    sphere       the same for exchange, but the plain interaction, averaged over a sphere at Q = 0, for correlation. The project's GPAW runs.
    cell         the plain interaction averaged over the cell of each grid point in the first zone. The project's Yambo runs (RIM).

The test is that corrected values depend neither on the grid nor on the treatment. Pure exchange (eps = 1) has no input that could be adjusted.

Input: results/gw_zero_momentum_input.json, made by gw_zero_momentum_runs.py."""

import json
import pathlib

import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.spatial import cKDTree
from scipy.special import erf

HERE = pathlib.Path(__file__).resolve().parent
INPUT = HERE / 'results' / 'gw_zero_momentum_input.json'
PROJECT = HERE.parents[1] / 'dft' / 'SrSn2As2' / 'runs'
E2 = 14.399645  # e^2 / (4 pi eps0) in eV A
GRIDS = (2, 3, 4, 5, 6, 8)
QMAX = 1.15  # 1/A; the window below is zero long before
WINDOW = 0.55  # 1/A
PANELS = ((0, 0.03, 3), (0.03, 0.06, 4), (0.06, 0.12, 4), (0.12, 0.3, 5), (0.3, 0.7, 5), (0.7, QMAX, 4))
# static dielectric constant at small Q in the plane and along the axis, and the momenta (1/A) over which it falls off; fitted by eye to the
# computed values listed in the input file
EPS0, KAPPA = (20.0, 22.0), (1.70, 2.10)
EPS0_RANGE = ((15.0, 16.0), (30.0, 32.0))
UNCERTAINTY = 0.03  # eV, on the final value, by judgement: the drift left after the correction, the model of eps(Q), and the cutoff step
CUTOFF_STEP = -0.049  # eV: 100 eV -> extrapolated from 150 eV, at 6^3, from the runs of the project (gw_k6_e150x_ppa against gw_k6_e100_ppa)


# ---------------------------------------------------------------- momenta
def reciprocal(cell):
    return 2 * np.pi * np.linalg.inv(cell).T


def triples(m):
    """All integer triples from -m to m."""
    return np.stack(np.meshgrid(*[np.arange(-m, m + 1)] * 3, indexing='ij'), -1).reshape(-1, 3)


def grid(cell, K):
    """Momenta Q = q + G of a K x K x K grid up to QMAX: (integers, vectors)."""
    b = reciprocal(cell) / K
    m = int(np.ceil(QMAX * K * np.linalg.norm(cell, axis=1).max() / (2 * np.pi))) + 1
    n = triples(m)
    keep = np.linalg.norm(n @ b, axis=1) < QMAX
    return n[keep], n[keep] @ b


def ball():
    """Points and weights for Int d3Q f(Q) / Q^2 over the ball |Q| < QMAX of a crystal with a threefold axis along z and an inversion centre."""
    x, w = np.polynomial.legendre.leggauss(6)
    Q, W = [], []
    for low, high, n in PANELS:
        y, v = np.polynomial.legendre.leggauss(n)
        for q, dq in zip(low + (high - low) * (y + 1) / 2, v * (high - low) / 2):
            for c, dc in zip((x + 1) / 2, w / 2):
                s = np.sqrt(1 - c * c)
                for p in np.radians([10, 30, 50, 70, 90, 110]):
                    Q.append([q * s * np.cos(p), q * s * np.sin(p), q * c])
                    W.append(dq * 4 * np.pi * dc / 6)
    return np.array(Q), np.array(W)


def representative(q, rotations):
    """The same key for all momenta that a symmetry of the crystal turns into each other."""
    return tuple(max(map(tuple, np.round(np.asarray(rotations) @ q, 5) + 0.0)))


# ---------------------------------------------------------------- weights of the interaction
def shortest(cell):
    """Shorter vectors that span the same lattice."""
    A = np.array(cell, float)
    while True:
        done = True
        for i in range(3):
            for j in range(3):
                for s in (1, -1):
                    if i != j and np.linalg.norm(A[i] + s * A[j]) < np.linalg.norm(A[i]) - 1e-9:
                        A[i], done = A[i] + s * A[j], False
        if done:
            return A


def consistent(cell, K, Q, n=40):
    """Weight (eV) of each Q with the interaction cut off at the Wigner-Seitz cell of the K x K x K supercell. Summing a function with these weights
    integrates it exactly once it varies slowly on the scale of the grid."""
    C = shortest(cell) * K
    V = abs(np.linalg.det(C))
    near = np.linalg.norm(triples(1) @ C, axis=1)
    alpha = 8 / near[near > 1e-9].min()
    x = np.arange(n) / n
    r = np.stack(np.meshgrid(x, x, x, indexing='ij'), -1).reshape(-1, 3) @ C
    d = np.min([np.linalg.norm(r - v, axis=1) for v in triples(2) @ C], axis=0)
    far = np.maximum(d, 1e-9)
    smooth = np.where(d > 1e-9, erf(alpha * far) / far, 2 * alpha / np.sqrt(np.pi))
    q2 = (Q**2).sum(1)
    short = np.where(
        q2 < 1e-12, np.pi / alpha**2, 4 * np.pi * -np.expm1(-q2 / 4 / alpha**2) / np.maximum(q2, 1e-12)
    )
    long = np.array([(smooth * np.cos(r @ q)).mean() * V for q in Q])
    return E2 * (short + long) / V


def sphere(cell, K, Q):
    """Weight (eV) of each Q with the plain interaction; at Q = 0 its mean over a sphere as large as one cell of the grid."""
    V = abs(np.linalg.det(cell)) * K**3
    w = (2 * np.pi) ** 3 / V
    q2 = (Q**2).sum(1)
    middle = 16 * np.pi**2 * (3 * w / 4 / np.pi) ** (1 / 3) / w
    return E2 / V * np.where(q2 < 1e-12, middle, 4 * np.pi / np.maximum(q2, 1e-12))


def cell_average(cell, K, Q):
    """Weight (eV) of each Q with the plain interaction averaged over the cell of the grid around it, for all Q in the first zone."""
    step = shortest(reciprocal(cell) / K)
    V = abs(np.linalg.det(cell)) * K**3
    faces = triples(1) @ step
    faces = faces[np.linalg.norm(faces, axis=1) > 1e-9]
    G = triples(1) @ shortest(reciprocal(cell))
    G = G[np.linalg.norm(G, axis=1) > 1e-9]
    q2 = (Q**2).sum(1)
    out = 1 / np.maximum(q2, 1e-12)
    # around Q = 0 the integral of 1/q^2 over the cell is the integral over all directions of the distance to its surface
    n = np.arange(40000) + 0.5
    c, p = 1 - n / 40000, np.pi * (1 + 5**0.5) * n
    s = np.sqrt(1 - c * c)
    along = np.c_[s * np.cos(p), s * np.sin(p), c] @ faces.T
    reach = np.where(along > 1e-9, (faces**2).sum(1) / 2 / np.maximum(along, 1e-9), np.inf).min(1)
    out[q2 < 1e-12] = 4 * np.pi * reach.mean() * V / (2 * np.pi) ** 3
    x = triples(8)[(triples(8) < 8).all(1)] / 16 + 1 / 32
    points = x @ step
    images = triples(1) @ step
    points -= images[
        np.linalg.norm(points[:, None] - images, axis=2).argmin(1)
    ]  # into the Wigner-Seitz cell of the grid
    for i in np.flatnonzero((q2 > 1e-12) & ((G**2).sum(1) / 2 + 1e-9 >= Q @ G.T).all(1)):
        out[i] = (1 / ((Q[i] + points) ** 2).sum(1)).mean()
    return E2 / V * 4 * np.pi * out


def weights(cell, K, Q, treatment):
    """Weights for exchange and for correlation."""
    if treatment == 'cell':
        return (cell_average(cell, K, Q),) * 2
    cut = consistent(cell, K, Q)
    return cut, cut if treatment == 'consistent' else sphere(cell, K, Q)


def window(Q, size=WINDOW):
    return np.exp(-((np.linalg.norm(Q, axis=1) / size) ** 4))


# ---------------------------------------------------------------- screening
def inverse_eps(Q, eps0=EPS0, kappa=KAPPA):
    """1 / eps(Q), static."""
    q2 = (Q**2).sum(1)
    axis = np.where(q2 > 1e-12, Q[:, 2] ** 2 / np.maximum(q2, 1e-12), 0)
    chi = (1 - axis) / (eps0[0] - 1) + axis / (eps0[1] - 1)
    chi += q2 * ((1 - axis) / kappa[0] ** 2 + axis / kappa[1] ** 2)
    return 1 / (1 + 1 / chi)


class Finder:
    """Values at any momentum from a table for one of each set of equivalent momenta. Rows of the table: Qx, Qy, Qz, values."""

    def __init__(self, table, rotations):
        table = np.asarray(table)
        images = np.einsum('rij,qj->rqi', np.asarray(rotations), table[:, :3])
        self.tree = cKDTree(images.reshape(-1, 3))
        self.values = table[:, 3:]

    def missing(self, Q):
        return self.tree.query(Q)[0] > 2e-5

    def __call__(self, Q):
        far, i = self.tree.query(Q)
        if far.max() > 2e-5:
            raise KeyError(f'no value within 2e-5 1/A of {np.asarray(Q)[far.argmax()]}')
        return self.values[i % len(self.values)]


class Crystal:
    def __init__(self, data):
        self.cell = np.array(data['cell'])
        self.overlaps = Finder(data['overlaps'], data['rotations'])
        self.eps = data['eps']
        self.weights = {}

    def swap(self, Q):
        """O_24 - O_23 at each momentum."""
        return np.diff(self.overlaps(Q), axis=1)[:, 0]

    def inverted_part(self):
        """The part of the screened integral from the region around Gamma where band 24 has the character of the filled bands."""
        Q, w = ball()
        s = np.minimum(self.swap(Q), 0)
        return -E2 / (2 * np.pi**2) * (w * window(Q) * inverse_eps(Q)) @ s

    def exact(self, screened=True, size=WINDOW, **kw):
        Q, w = ball()
        e = inverse_eps(Q, **kw) if screened else 1.0
        return -E2 / (2 * np.pi**2) * (w * window(Q, size) * e) @ self.swap(Q)

    def screening(self, K, n, Q, treatment, **kw):
        """1 / eps as the run on this grid has it: the smooth form, and at the smallest momenta, which the grid distorts, the computed values."""
        e = inverse_eps(Q, **kw)
        known = [x for x in self.eps if x['K'] == K]
        for x in known:
            if x['axis'] and x['n'][0]:
                e[(n == x['n'][0]).all(1) | (n == -x['n'][0]).all(1)] = 1 / x['eps']
        plane, axis = ([x['eps'] for x in known if not any(x['n']) and x['axis'] == a] for a in (False, True))
        if plane:  # at Q = 0 GPAW approaches in the plane, the Yambo runs along (1, 1, 1)
            e[~n.any(1)] = 1 / (plane[0] if treatment != 'cell' else (2 * plane[0] + axis[0]) / 3)
        return e

    def on_grid(self, K, treatment='consistent', screened=True, size=WINDOW, **kw):
        n, Q = grid(self.cell, K)
        if (K, treatment) not in self.weights:
            self.weights[K, treatment] = weights(self.cell, K, Q, treatment)
        x, c = self.weights[K, treatment]
        w = x - c * (1 - self.screening(K, n, Q, treatment, **kw)) if screened else x
        return -(w * window(Q, size)) @ self.swap(Q)


# ---------------------------------------------------------------- the GW runs
def project_runs():
    """Shifts d (eV) from dft/SrSn2As2/runs/gw: {(frequencies, K): d}, and the signed gap at Gamma with spin-orbit coupling."""
    out, gaps = {}, []
    for K in (4, 6, 8):
        for kind in ('ppa', 'ff'):
            r = json.loads((PROJECT / 'gw' / f'gw_k{K}_e100_{kind}.json').read_text())
            shift = np.array(r['qp']) - np.array(r['eps_pbe'])
            i = r['nocc'] - r['bands'][0]
            out[kind, K] = float(shift[i] - shift[i - 1])
            g = r['soc']['gw']
            if K > 4:
                gaps.append((out[kind, K], g['gap_Gamma_meV'] / 1000 * (1 if g['inverted'] else -1)))
    return out, gaps


def yambo_runs():
    """The same shift from the project's Yambo runs (plasmon pole, 100 bands, 8 Ry), and its exchange part, which is only on record in the
    logbook entry of 2026-11-30, to two decimals."""
    files = {4: 'k4_nb100_fft80', 6: 'k6_nb100_fft80', 8: 'k8_nb100_fft80_corrected'}
    d = {
        K: json.loads((PROJECT / 'yambo' / f'yambo_{f}.json').read_text())['d_cb_vb']
        for K, f in files.items()
    }
    return d, {4: 0.79, 6: 0.27, 8: -0.12}


def analyse(data):
    X = Crystal(data)
    out = {}
    # pure exchange
    yambo, yambo_exchange = yambo_runs()
    gpaw = {int(k): v for k, v in data['exchange'].items()}
    out['exchange'] = {
        code: {
            str(size): {
                K: [round(v, 4), round(float(v + X.exact(False, size) - X.on_grid(K, how, False, size)), 4)]
                for K, v in raw.items()
            }
            for size in (0.45, WINDOW, 0.65)
        }
        for code, how, raw in (('GPAW', 'consistent', gpaw), ('Yambo', 'cell', yambo_exchange))
    }
    # the full shift
    runs, gaps = project_runs()
    slope, zero = np.polyfit(*np.array(gaps).T, 1)
    out['critical_shift'] = float(-zero / slope)
    out['gap_per_shift'] = float(slope)
    L = [('project, plasmon pole', 'sphere', K, 100, runs['ppa', K]) for K in (4, 6, 8)]
    L += [('project, full frequency', 'sphere', K, 100, runs['ff', K]) for K in (4, 6, 8)]
    L += [('project, Yambo, plasmon pole', 'cell', K, 109, d) for K, d in yambo.items()]
    L += [('new, plasmon pole', r['treatment'], r['K'], r['cutoff'], r['d']) for r in data['gw']]
    out['shift'] = []
    for name, how, K, cutoff, d in L:
        change = lambda **kw: data['Z'] * float(X.exact(**kw) - X.on_grid(K, how, **kw))  # noqa: B023, E731
        spread = [change(eps0=e) for e in EPS0_RANGE] + [change(size=s) for s in (0.45, 0.65)]
        c = change()
        out['shift'].append(
            {
                'run': name,
                'treatment': how,
                'K': K,
                'cutoff': cutoff,
                'raw': round(d, 4),
                'corrected': round(d + c, 4),
                'uncertainty': round(max(abs(x - c) for x in spread), 4),
            }
        )
    best = [x['corrected'] for x in out['shift'] if x['run'] == 'project, full frequency']
    raw = [x['raw'] for x in out['shift'] if x['run'] == 'project, full frequency']
    final = float(np.mean(best) + CUTOFF_STEP)
    out['result'] = {
        'old_fit_in_1_over_K': float(np.polyfit([1 / 4, 1 / 6, 1 / 8], raw, 1)[1]),
        'converged_grid_100_eV': float(np.mean(best)),
        'converged_grid_and_cutoff': final,
        'uncertainty': UNCERTAINTY,
        # G0W0 takes the filled states from PBE, inverted near Gamma. Had they the normal order, this part would change its sign.
        'same_from_a_normal_start': final - 2 * data['Z'] * float(X.inverted_part()),
    }
    return out


def figure(data, out):
    plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False})
    fig, ax = plt.subplots(1, 3, figsize=(11.5, 3.7), constrained_layout=True)
    blue, orange, green, grey, ink = '#2a78d6', '#eb6834', '#1baf7a', '#6b6a65', '#52514e'
    for key, style in (('plane', '-'), ('axis', '--')):
        q, o23, o24 = np.array(data['lines'][key]).T
        word = 'in the plane' if key == 'plane' else 'along the axis'
        ax[0].plot(q, o23, style, color=blue, lw=1.8, label=f'band 23, {word}')
        ax[0].plot(q, o24, style, color=orange, lw=1.8, label=f'band 24, {word}')
    step = np.linalg.norm(reciprocal(np.array(data['cell']))[0]) / 8
    ax[0].axvline(step, ymax=0.72, color=grey, lw=1.2, ls=':')
    ax[0].text(
        step + 0.004, 0.02, 'nearest point\nof the 8³ grid\noff the axis', va='bottom', color=ink, fontsize=8
    )
    ax[0].set(
        xlim=(0, 0.28), ylim=(0, 1.42), xlabel='Distance from Γ (1/Å)', ylabel='Overlap with the filled bands'
    )
    ax[0].set_yticks([0, 0.5, 1])
    ax[0].set_title('The bands swap close to Γ')
    ax[0].legend(frameon=False, fontsize=7.5, loc='upper center', ncols=2, columnspacing=1, handlelength=1.8)

    # colour: before and after the correction; marker: the code
    def pair(axes, x, raw, corrected, code, error=None):
        look = (
            {'marker': 'o', 'ms': 5}
            if code == 'GPAW'
            else {'marker': 's', 'ms': 5, 'mfc': 'white', 'mew': 1.5}
        )
        axes.plot(x, raw, '--', color=grey, lw=1.5, label=f'{code}, as computed', **look)
        axes.errorbar(x, corrected, error, color=blue, lw=1.7, capsize=2, label=f'{code}, corrected', **look)

    for code, by_size in out['exchange'].items():
        e = by_size[str(WINDOW)]
        K = np.array(sorted(e))
        pair(ax[1], 1 / K, [e[k][0] for k in K], [e[k][1] for k in K], code)
    ax[1].set(
        xlim=(0, 0.53),
        ylabel='Exchange: band 24 minus band 23 (eV)',
        title='Exchange alone: nothing to adjust',
    )
    ax[1].legend(frameon=False, fontsize=8, loc='upper left')

    for code, name in (('GPAW', 'project, full frequency'), ('Yambo', 'project, Yambo, plasmon pole')):
        runs = [r for r in out['shift'] if r['run'] == name]
        x = 1 / np.array([r['K'] for r in runs])
        pair(
            ax[2],
            x,
            *([r[k] for r in runs] for k in ('raw', 'corrected')),
            code,
            [r['uncertainty'] for r in runs],
        )
    old = out['result']['old_fit_in_1_over_K']
    raw = [r['raw'] for r in out['shift'] if r['run'] == 'project, full frequency']
    slope = np.polyfit([1 / 4, 1 / 6, 1 / 8], raw, 1)[0]
    ax[2].plot([0, 1 / 8], [old, old + slope / 8], ':', color=grey, lw=1.4)
    ax[2].text(0.034, old + 0.012, 'old extrapolation', color=ink, fontsize=8, va='top')
    ax[2].errorbar(
        [0.006],
        [out['result']['converged_grid_and_cutoff']],
        [UNCERTAINTY],
        fmt='D',
        color=green,
        ms=6,
        capsize=2,
        label='GPAW, infinite cutoff',
    )
    ax[2].axhline(out['critical_shift'], color=ink, lw=1.2, ls=(0, (1, 1.5)))
    for word, up in (('above: inverted', 1), ('below: normal order', -1)):
        ax[2].text(
            0.115,
            out['critical_shift'] + 0.0045 * up,
            word,
            ha='right',
            va='bottom' if up > 0 else 'top',
            color=ink,
            fontsize=8,
        )
    ax[2].set(
        xlim=(0, 0.27),
        ylim=(-0.32, 0.06),
        ylabel='GW shift d of band 24 against 23 (eV)',
        title='G$_0$W$_0$',
    )
    ax[2].legend(frameon=False, fontsize=8, loc='upper left', ncols=2, columnspacing=1)
    for i, ks in ((1, (2, 3, 4, 6, 8)), (2, (4, 6, 8))):
        ax[i].set_xticks([0] + [1 / k for k in ks[::-1]], ['∞'] + [f'{k}³' for k in ks[::-1]])
        ax[i].set_xlabel('k-point grid (even in 1/K)')
    ax[1].axhline(0, color='#c9c8c2', lw=0.8, zorder=0)
    for kind in ('png', 'pdf'):
        fig.savefig(HERE / 'figures' / f'gw_zero_momentum.{kind}', dpi=200)


def main():
    data = json.loads(INPUT.read_text())
    out = analyse(data)
    (HERE / 'results' / 'gw_zero_momentum.json').write_text(json.dumps(out, indent=1))
    figure(data, out)
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()
