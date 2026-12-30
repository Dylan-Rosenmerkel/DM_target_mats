"""Do Ge layers of one, two and four monolayers in silicon behave like one and the same quantum well?

    python thin_wells.py        -> results/thin_wells.json, figures/thin_wells.png, .pdf

research/interfaces/dft/sige_well.py computed the hole barrier phi of Ge1, Ge2, Ge4 and of S8 (eight layers, every second one Ge).
Here a square well of depth V and width n x d is fitted to these four:

    -hbar^2/(2 m_z) psi'' - V(z) psi = -phi psi

Model A keeps the project's hole mass m_z = 0.277 m_e and fits the depth; model B fits both. The difference between the two, and
leaving one well out, tell how far a prediction for thicker wells can be trusted. Ge8 and S16 never enter the fit: where their DFT
result exists, it is compared with the prediction. The prediction (commit 0f2c5cf4, 2026-12-22 20:06 UTC) was made without knowing
the result for Ge8, but not before it: that had been committed on another branch four minutes earlier (49cb6ac9).
"""

import json
import pathlib
import sys

import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import least_squares

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path[:0] = [
    str(REPO / 'src'),
    str(REPO / 'research' / 'interfaces'),
    str(REPO / 'research' / 'interfaces' / 'dft'),
]
import qwell  # noqa: E402
import sige_well  # noqa: E402

FITTED = ('Ge1', 'Ge2', 'Ge4', 'S8')
PREDICTED = ('Ge8', 'S16')
LAYER = {'Ge': 1.48, 'S': 0.5 * (1.48 + 1.3675)}  # spacing of the layers in the well, A
Z = qwell.grid(500, 0.1)


def barrier(depth, width, mass):
    """Binding energy of the lowest level (eV) of a square well; the solver of the project with another mass."""
    scale = (
        mass / qwell.MZ
    )  # H2M / mass enters only as a factor, so energies scale: solve in units of the project's mass
    e, _ = qwell.solve(Z, scale * depth * qwell.box(Z, width), 1)
    return -float(e[0]) / scale


def width(name):
    kind = 'Ge' if name.startswith('Ge') else 'S'
    return int(name[len(kind) :]) * LAYER[kind]


def isolated(record):
    """DFT barrier with spin-orbit coupling, corrected for the overlap with the periodic copies."""
    return record['phi_SO'] * sige_well.isolated(record['phi_SR'], record['nat']) / record['phi_SR']


def fit(wells, free_mass):
    """Depth of pure Ge, depth of the alternating layer, and the mass; relative errors count."""
    names = list(wells)

    def model(p, name):
        mass = p[2] if free_mass else qwell.MZ
        return barrier(p[0] if name.startswith('Ge') else p[1], width(name), mass)

    def miss(p):
        return [np.log(model(p, n) / wells[n]) for n in names] + ([] if free_mass else [0.0])

    s = least_squares(miss, [0.9, 0.45, qwell.MZ], bounds=([0.2, 0.1, 0.1], [3, 2, 0.8]))
    return {
        'depth_Ge': s.x[0],
        'depth_S': s.x[1],
        'mass': s.x[2] if free_mass else qwell.MZ,
    }, lambda n: model(s.x, n)


def main():
    records = json.loads((REPO / 'research/interfaces/results/sige_well.json').read_text())
    dft = {k: isolated(records[k]) for k in FITTED}
    tests = {k: isolated(records[k]) for k in PREDICTED if k in records}
    out = {'dft_eV': dft, 'models': {}, 'prediction_eV': {}, 'test': {}}
    guesses = {k: [] for k in PREDICTED}
    curves = {}
    for label, free in (('A: depth', False), ('B: depth and mass', True)):
        p, f = fit(dft, free)
        out['models'][label] = {**p, 'fitted_eV': {k: f(k) for k in dft}}
        print(
            label,
            {k: round(float(v), 3) for k, v in p.items()},
            {k: f'{f(k):.3f} (DFT {v:.3f})' for k, v in dft.items()},
        )
        for k in guesses:
            guesses[k].append(f(k))
        curves[label] = f
    for left_out in ('Ge1', 'Ge2', 'Ge4'):
        _, f = fit({k: v for k, v in dft.items() if k != left_out}, False)
        out['models'][f'A without {left_out}'] = {'predicts': f(left_out), 'dft': dft[left_out]}
        print(f'without {left_out}: predicted {f(left_out):.3f}, DFT {dft[left_out]:.3f} eV')
        guesses['Ge8'].append(f('Ge8'))
    for k, v in guesses.items():
        out['prediction_eV'][k] = [min(v), max(v)]
        print(f'{k}: {min(v):.2f} to {max(v):.2f} eV')
    for k, v in tests.items():
        by_model = {label: f(k) for label, f in curves.items()}
        inside = min(guesses[k]) <= v <= max(guesses[k])
        out['test'][k] = {'dft_eV': v, 'models_eV': by_model, 'inside_the_range': bool(inside)}
        print(
            f'test {k}: DFT {v:.3f} eV,',
            ', '.join(f'model {m} {e:.3f}' for m, e in by_model.items()),
            '-> inside the range' if inside else '-> OUTSIDE the range',
        )
    (HERE / 'results/thin_wells.json').write_text(json.dumps(out, indent=1) + '\n')
    draw(dft, tests, curves, out['prediction_eV'])


def draw(dft, tests, curves, prediction):
    ink, muted, grid, blue, orange = '#0b0b0b', '#52514e', '#e1e0d9', '#2a78d6', '#eb6834'
    plt.rcParams.update(
        {'font.family': 'sans-serif', 'font.size': 9, 'axes.edgecolor': '#c3c2b7', 'text.color': ink}
    )
    fig, ax = plt.subplots(figsize=(5.4, 3.5), layout='constrained')
    f = curves['A: depth']
    for kind, wells, color, name, n in (
        ('Ge', ('Ge1', 'Ge2', 'Ge4'), blue, 'Pure Ge', np.arange(1, 11)),
        ('S', ('S8',), orange, 'Every second layer Ge', np.arange(2, 19)),
    ):
        ax.plot(n, [f(f'{kind}{i}') for i in n], color=color, lw=2, label=f'{name}: one square well')
        ax.plot(
            [int(w[len(kind) :]) for w in wells],
            [dft[w] for w in wells],
            'o',
            color=color,
            ms=8,
            mec='white',
            label=f'{name}: DFT',
        )
    for w, c in (('Ge8', blue), ('S16', orange)):
        n, (lo, hi) = int(w.lstrip('GeS')), prediction[w]
        ax.plot([n, n], [lo, hi], color=c, lw=7, alpha=0.35, solid_capstyle='round')
        ax.annotate(
            f'{w} predicted\n{lo:.2f} to {hi:.2f} eV',
            (n, lo),
            xytext=(6, -26),
            textcoords='offset points',
            color=muted,
        )
        if w in tests:
            ax.plot(n, tests[w], 'o', color='white', ms=8, mec=c, mew=2, label=f'{w}: DFT, not in the fit')
    ax.set(
        xlabel='Layers in the well',
        ylabel='Hole barrier (eV)',
        ylim=(0, 0.92),
        xlim=(0, 19.5),
        xticks=range(0, 20, 2),
    )
    ax.grid(color=grid, lw=0.6)
    ax.set_axisbelow(True)
    ax.tick_params(length=0, colors=muted)
    for s in ('top', 'right'):
        ax.spines[s].set_visible(False)
    ax.legend(frameon=False, fontsize=8, loc='upper right')
    for ext in ('png', 'pdf'):
        fig.savefig(HERE / f'figures/thin_wells.{ext}', dpi=220)


if __name__ == '__main__':
    main()
