"""Compare GPAW's two spin-orbit operators with Quantum ESPRESSO: table and figure from results/soc_zora.json.

    python soc_zora_report.py      -> results/soc_zora_table.json, figures/soc_zora.png, .pdf

Sign convention, as in data/benchmarks/soc_correction.json: positive = normal order, negative = inverted order of the band edges.
The runs in soc_zora.json use a cheaper grid (6 x 6 x 6, 350 eV) than the project's reference (8 x 8 x 8, 600 eV). Only the CHANGE
between the two operators is therefore taken from them and added to the project's own GPAW value.
"""

import json
import pathlib

import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
RUNS = json.loads((HERE / 'results/soc_zora.json').read_text())
REFERENCE = json.loads((HERE.parents[1] / 'data/benchmarks/soc_correction.json').read_text())
ZINCBLENDE = ('Ge', 'GaAs', 'InSb', 'InAs', 'GaSb')
BLUE, ORANGE, INK, MUTED, GRID = '#2a78d6', '#eb6834', '#0b0b0b', '#52514e', '#e1e0d9'


def doublets(levels):
    """Distinct energies of the listed levels (every level is at least twofold degenerate)."""
    out = []
    for e in levels:
        if not out or abs(e - out[-1]) > 1e-3:
            out.append(e)
    return out


def signed_zincblende(r, zora):
    """E(Gamma_6) - E(Gamma_8). Gamma_6 is s-like and does not feel spin-orbit coupling: the level both operators agree on."""
    both = [set(np.round(doublets(r[f'levels zora={z}']), 3)) for z in (False, True)]
    levels = r[f'levels zora={zora}']
    fourfold = next(e for e in doublets(levels) if sum(abs(x - e) < 1.1e-3 for x in levels) == 4)
    s_like = min((e for e in both[0] & both[1] if e > -1), key=lambda e: abs(e - fourfold))
    return s_like - fourfold


def signed(name, zora, bands):
    """Signed gap (eV). Outside zincblende: the gap at the symmetry point; negative when it closed on the way from no
    coupling to full coupling."""
    r = RUNS[name]
    if name in ZINCBLENDE:
        return signed_zincblende(r, zora)
    gap = r[f'zora={zora}'][str(bands)]
    inverted = r[f'inverts zora={zora}'] and REFERENCE[name]['compare'] == 'signed'
    return -gap if inverted else gap


def main():
    table = {}
    for name in ('GaAs', 'InAs', 'Ge', 'InSb', 'GaSb', 'SnTe', 'Bi2Se3', 'PbTe'):
        ref = REFERENCE[name]
        change = signed(name, True, 160) - signed(name, False, 12)
        table[name] = {
            'qe': ref['qe'],
            'gpaw_default': ref['gpaw_pbe_k'],
            'gpaw_zora': ref['gpaw_pbe_k'] + change,
            'error_default_meV': 1e3 * (ref['gpaw_pbe_k'] - ref['qe']),
            'error_zora_meV': 1e3 * (ref['gpaw_pbe_k'] + change - ref['qe']),
        }
    mean = {
        k: float(np.mean([abs(r[k]) for r in table.values()]))
        for k in ('error_default_meV', 'error_zora_meV')
    }
    out = {'unit': 'eV unless stated', 'mean_abs_error_meV': mean, 'materials': table}
    (HERE / 'results/soc_zora_table.json').write_text(json.dumps(out, indent=1) + '\n')
    print(f'{"":8s}{"QE":>9s}{"default":>9s}{"ZORA":>9s}   errors (meV)')
    for m, r in table.items():
        print(
            f'{m:8s}{r["qe"]:9.3f}{r["gpaw_default"]:9.3f}{r["gpaw_zora"]:9.3f}'
            f'{r["error_default_meV"]:9.0f}{r["error_zora_meV"]:7.0f}'
        )
    print('mean |error|', {k: round(v, 1) for k, v in mean.items()})

    plt.rcParams.update(
        {'font.family': 'sans-serif', 'font.size': 9, 'axes.edgecolor': GRID, 'text.color': INK}
    )
    fig, ax = plt.subplots(figsize=(5.6, 3.3), layout='constrained')
    y = np.arange(len(table))[::-1]
    before = [r['error_default_meV'] for r in table.values()]
    after = [r['error_zora_meV'] for r in table.values()]
    ax.axvline(0, color=MUTED, lw=1)
    ax.hlines(y, before, after, color=GRID, lw=2, zorder=1)
    ax.scatter(before, y, s=42, color=ORANGE, zorder=2, label='Default operator, few empty bands')
    ax.scatter(after, y, s=42, color=BLUE, zorder=3, label='ZORA operator, 160 empty bands')
    ax.set_yticks(y, table)
    ax.set_xlabel('GPAW gap minus Quantum ESPRESSO gap (meV)', color=MUTED)
    ax.tick_params(colors=MUTED, length=0)
    ax.grid(axis='x', color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    for s in ('top', 'right', 'left'):
        ax.spines[s].set_visible(False)
    ax.annotate(
        f'{before[-1]:.0f}',
        (before[-1], y[-1]),
        xytext=(0, 7),
        textcoords='offset points',
        ha='center',
        color=INK,
    )
    ax.annotate(
        f'{after[-1]:.0f}',
        (after[-1], y[-1]),
        xytext=(0, 7),
        textcoords='offset points',
        ha='center',
        color=INK,
    )
    ax.legend(frameon=False, loc='upper left', labelcolor=INK)
    (HERE / 'figures').mkdir(exist_ok=True)
    for ext in ('png', 'pdf'):
        fig.savefig(HERE / f'figures/soc_zora.{ext}', dpi=220)


if __name__ == '__main__':
    main()
