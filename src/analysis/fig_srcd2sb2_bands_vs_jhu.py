"""SrCd2Sb2 band structures of this work overlaid on the JHU r2SCAN band structure (CCD discovery summary,
docs/ccd_discovery_summary-2/figures/dft_SrCd2Sb2.png), digitized from the image.

Digitization: dark (black) pixels inside the plot frame, excluding the red/green gap markers, one point per connected vertical run
per pixel column; pixel -> energy from the frame (+2 eV at row 35.5, -2 eV at row 929); pixel -> k by piecewise-linear mapping of the
high-symmetry grid lines onto our path distances (common segment Gamma-M-K-Gamma-A-L-H-A). Energies are shifted so that the VBM is
0 (JHU VBM = E_F - 0.395 eV from their caption: VBM 10.192, E_F 10.587 eV). JHU's SOC setting is not stated.
Ours: GPAW r2SCAN with and without SOC (and PBE+SOC) along the same path, at the quoted lattice with r2SCAN-relaxed z (left) or
PBE-relaxed z (right), each aligned at its own VBM.
Output: latex/figures/srcd2sb2_bands_vs_jhu.pdf/.png, data/benchmarks/jhu_srcd2sb2_digitized.json
"""
import json, os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from PIL import Image

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
IMG = os.path.join(ROOT, 'docs', 'ccd_discovery_summary-2', 'figures', 'dft_SrCd2Sb2.png')
RUN = os.path.join(ROOT, 'dft', 'SrCd2Sb2', 'runs')
BLUE, ORANGE, INK, MUTED, GRID = '#2a78d6', '#eb6834', '#222222', '#6b6b6b', '#e4e4e0'
PX_K = [184, 389, 506, 741, 848, 1051, 1169, 1403]             # Gamma M K Gamma A L H A grid-line columns
ROW_TOP, ROW_BOT, E_TOP, E_BOT = 35.5, 929.0, 2.0, -2.0
JHU_VBM = -0.395                                                  # eV relative to their E_F


def digitize():
    im = np.asarray(Image.open(IMG).convert('RGB')).astype(int)
    r, g, b = im[..., 0], im[..., 1], im[..., 2]
    black = (r + g + b < 200) & (abs(r - g) < 40) & (abs(g - b) < 40)
    pts = []
    for col in range(PX_K[0] + 2, PX_K[-1] - 1):
        if any(abs(col - c) <= 1 for c in PX_K):
            continue                                              # grid lines
        rows = np.where(black[int(ROW_TOP) + 3:int(ROW_BOT) - 2, col])[0] + int(ROW_TOP) + 3
        if not len(rows):
            continue
        runs = np.split(rows, np.where(np.diff(rows) > 1)[0] + 1)
        for run in runs:
            y = run.mean()
            E = E_TOP + (y - ROW_TOP) / (ROW_BOT - ROW_TOP) * (E_BOT - E_TOP)
            pts.append((col, E - JHU_VBM))
    return np.array(pts)


def path(xc, sub, sfx):
    d = json.load(open(os.path.join(RUN, sub, f'path_SrCd2Sb2_{xc}{sfx}.json')))
    x, X = np.array(d['x']), np.array(d['X'])
    es, sc = np.array(d['e_soc']), np.array(d['e_scalar'])
    return x, X, d['labels'], es - es[:, 15].max(), sc - sc[:, 7].max()


def main():
    pts = digitize()
    x0, X, labels, _, _ = path('r2scan', 'r2z', '_r2z')
    kx = np.interp(pts[:, 0], PX_K, X)                             # piecewise-linear pixel -> our path coordinate
    json.dump(dict(source=os.path.relpath(IMG, ROOT), k=kx.tolist(), E_minus_VBM=pts[:, 1].tolist(), path_X=X.tolist(), labels=labels,
                   note='digitized black band lines; VBM at 0 (JHU E_F - 0.395 eV)'),
              open(os.path.join(ROOT, 'data', 'benchmarks', 'jhu_srcd2sb2_digitized.json'), 'w'))
    plt.rcParams.update({'font.size': 9, 'axes.edgecolor': MUTED, 'xtick.color': INK, 'ytick.color': MUTED})
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.9), sharey=True)
    for ax, (sub, sfx, title) in zip(axes, (('r2z', '_r2z', '(a) r$^2$SCAN-relaxed $z$ (best structure)'), ('', '', '(b) PBE-relaxed $z$'))):
        x, X, lab, es, sc = path('r2scan', sub, sfx)
        _, _, _, pes, _ = path('pbe', sub, sfx)
        ax.scatter(kx, pts[:, 1], s=1.2, color=INK, alpha=0.55, lw=0, label='JHU r$^2$SCAN (digitized)', zorder=2)
        for i in range(sc.shape[1]):
            ax.plot(x, sc[:, i], color=BLUE, lw=1.4, zorder=3, label='this work, r$^2$SCAN no SOC' if i == 0 else None)
        for i in range(es.shape[1]):
            ax.plot(x, es[:, i], color=ORANGE, lw=1.0, ls='--', zorder=4, label='this work, r$^2$SCAN + SOC' if i == 0 else None)
        for xx in X:
            ax.axvline(xx, color=GRID, lw=0.8, zorder=1)
        ax.axhline(0, color=MUTED, lw=0.6, ls=':')
        ax.set_xticks(X); ax.set_xticklabels(['Γ' if l == 'G' else l for l in lab])
        ax.set_xlim(X[0], X[-1]); ax.set_ylim(-1.6, 1.8)
        g_sc = 1e3 * sc[:, 8].min(); g_soc = 1e3 * es[:, 16].min()
        ax.set_title(f'{title}\ngap: ours {g_sc:.0f} meV (no SOC), {g_soc:.0f} meV (SOC); JHU 556 meV', fontsize=8, loc='left')
    axes[0].set_ylabel('E − VBM (eV)')
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, l, frameon=False, fontsize=7.5, loc='lower center', ncol=3, markerscale=6)
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    fig.savefig(os.path.join(ROOT, 'latex', 'figures', 'srcd2sb2_bands_vs_jhu.pdf'))
    fig.savefig(os.path.join(ROOT, 'latex', 'figures', 'srcd2sb2_bands_vs_jhu.png'), dpi=170)


if __name__ == '__main__':
    main()
