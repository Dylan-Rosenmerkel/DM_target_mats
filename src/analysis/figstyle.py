"""Shared matplotlib style for all report figures (latex/figures/).

Conventions (dataviz method, print/light mode):
- categorical colors in FIXED order: SERIES[0] is always "this work / best estimate", then SERIES[1], ...; never cycle past 8
  (fold extra series into small multiples). The same physical entity keeps the same color in every figure (see ENTITY).
- sequential maps: one hue light->dark (SEQ_CMAP); diverging: two hues with a neutral midpoint (DIV_CMAP).
- thin marks: 1.6 pt lines, >= 4 pt markers; recessive grid; text in ink colors, not series colors.
- one y-axis per panel (no twin axes); >= 2 series -> legend, plus direct labels for <= 4 where it helps.
Usage:  from figstyle import use, SERIES, ENTITY, save;  use();  ...;  save(fig, 'T3_bands')
"""
import os
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

SERIES = ['#2a78d6', '#eb6834', '#1baf7a', '#eda100', '#e87ba4', '#008300', '#6250d6', '#e34948']
INK = '#0b0b0b'; INK2 = '#52514e'; MUTED = '#8a8984'; GRID = '#e6e5e1'; SURFACE = '#ffffff'
# fixed entity -> color mapping used across all technical reports
ENTITY = {
    'this work': SERIES[0], 'r2SCAN+SOC': SERIES[0], 'kp': SERIES[0],
    'PBE+SOC': SERIES[1], 'Dirac': SERIES[1],
    'QE': SERIES[1], 'GPAW': SERIES[0],
    'literature': SERIES[2], 'Inzani': SERIES[2], 'layered (old)': SERIES[2],
    'ZrTe5': SERIES[3], 'Si': SERIES[4], 'expt': INK,
    'TB09': SERIES[6], 'HSE06': SERIES[7],
}
SEQ_CMAP = LinearSegmentedColormap.from_list('seq_blue', ['#f3f7fd', '#9cc0ee', '#2a78d6', '#0d3a72'])
DIV_CMAP = LinearSegmentedColormap.from_list('div', ['#2a78d6', '#e9e8e4', '#eb6834'])
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
FIGDIR = os.path.join(ROOT, 'latex', 'figures')


def use():
    mpl.rcParams.update({
        'figure.dpi': 110, 'savefig.dpi': 220, 'savefig.bbox': 'tight', 'figure.facecolor': SURFACE,
        'font.family': 'serif', 'font.serif': ['Latin Modern Roman', 'CMU Serif', 'DejaVu Serif'], 'mathtext.fontset': 'cm',
        'font.size': 9, 'axes.titlesize': 9.5, 'axes.labelsize': 9, 'legend.fontsize': 8, 'xtick.labelsize': 8, 'ytick.labelsize': 8,
        'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'xtick.color': INK2, 'ytick.color': INK2, 'text.color': INK,
        'axes.linewidth': 0.6, 'axes.grid': True, 'grid.color': GRID, 'grid.linewidth': 0.5, 'axes.axisbelow': True,
        'axes.spines.top': False, 'axes.spines.right': False,
        'lines.linewidth': 1.6, 'lines.markersize': 4.5, 'legend.frameon': False,
        'axes.prop_cycle': mpl.cycler(color=SERIES),
    })


def save(fig, name):
    os.makedirs(FIGDIR, exist_ok=True)
    path = os.path.join(FIGDIR, name + '.pdf')
    fig.savefig(path); fig.savefig(path[:-4] + '.png')
    plt.close(fig)
    return path
