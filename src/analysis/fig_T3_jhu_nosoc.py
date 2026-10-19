"""T3 figure: JHU r2SCAN band structure (no SOC; digitized) against OUR r2SCAN without SOC only (like for like).

Ours: (1) direct GPAW r2SCAN scalar-relativistic bands along the full SEEK path at the experimental structure
(dft/SrSn2As2/runs/bands/path_r2scan_expt.json, from path_bands.py; shown when available); (2) QE scalar-relativistic r2SCAN at
11 key k (relaxed z; runs/r2scan/bands_r2scan.out). Each data set is aligned at its own VBM (JHU: stated VBM = E_F + 0.064 eV).
NOTE (2026-10-19): QE 7.3.1 r2SCAN is deficient with NLCC pseudopotentials (no core tau; fixed in QE 7.6), see T3 Sec.
'r2SCAN code cross-check' (sec:T3-r2check). GPAW r2SCAN passes the Si/GaAs check; the QE markers are kept for the record only.
Remaining known differences: JHU's structure (not provided; differs along c), their k sampling, digitization (~4-9 meV).
Output: latex/figures/T3_compare_jhu_nosoc.{pdf,png}
"""
import os, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from fig_T3_common import RUNS, DIGI, Q, kpath, SEEK, tick_labels
import figstyle as fs

D = json.load(open(DIGI))
J = D['JHU_r2SCAN_ccd_summary']; vJ = J['stated']['VBM'] - J['stated']['E_F']
pj = np.array(J['points']['x_invA']); ej = np.array(J['points']['E_eV']) - vJ
k, x, ticks = kpath(SEEK, n_per_invA=220); xt = [p for p, _ in ticks]; xG = xt[4]
kq, eq = Q.read_pw_bands(os.path.join(RUNS, 'r2scan', 'bands_r2scan.out'))
lab = ['kx=0.0', 'kx=0.03', 'kx=0.045', 'kx=0.055', 'kx=0.065', 'kx=0.08', 'VBM_spot', 'pocket', 'L', 'T', 'F']
r2 = {l: eq[i] - eq[:, 33].max() for i, l in enumerate(lab)}
xpos = {'L': xt[3], 'T': xt[1], 'F': xt[6]}
PATHS = []                                  # (label, json) for the structures computed so far
for st, nm in (('expt', 'expt structure'), ('relaxed', 'relaxed $z$')):
    pf = os.path.join(RUNS, 'bands', f'path_r2scan_{st}.json')
    if os.path.exists(pf):
        PATHS.append((nm, json.load(open(pf))['paths']['SEEK']))

fs.use()
fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.0), gridspec_kw=dict(width_ratios=[1.7, 1]))
for ax, xl, yl in ((axs[0], (x[0], x[-1]), (-2000, 2000)), (axs[1], (xG - 0.15, xG + 0.15), (-300, 400))):
    ax.plot(pj, 1e3 * ej, '.', ms=1.4, color=fs.ENTITY['literature'], label='JHU r$^2$SCAN, no SOC (digitized)')
    for (nm, path), ls_ in zip(PATHS, ('-', '--')):
        px = np.array(path['x']); pe = np.array(path['scalar'])
        for b in range(pe.shape[1]):
            ax.plot(px, 1e3 * pe[:, b], ls_, color=fs.SERIES[0], lw=1.0,
                    label=f'this work r$^2$SCAN, no SOC (GPAW, {nm}, full path)' if b == 0 else None)
    for l_, ee in r2.items():
        if l_ in ('VBM_spot', 'pocket'):
            continue
        ss = (1e3 * ee > yl[0]) & (1e3 * ee < yl[1])
        xs = [xG + float(l_.split('=')[1])] if l_.startswith('kx') else [xpos[l_]]
        if l_ == 'kx=0.0':
            xs = [0.0, xG, x[-1]]
        for xx in xs:
            ax.plot([xx] * ss.sum(), 1e3 * ee[ss], 'D', ms=3.4, color=fs.SERIES[0], mfc='white',
                    label='QE 7.3.1 r$^2$SCAN, no SOC (deficient, see Sec. 13.8; relaxed $z$, key k)' if l_ == 'L' else None)
    p, l = tick_labels(ticks); ax.set_xticks(p); ax.set_xticklabels(l)
    for pp in p:
        ax.axvline(pp, color=fs.GRID, lw=0.8, zorder=0)
    ax.axhline(0, color=fs.INK2, lw=0.6, ls=':'); ax.set_xlim(*xl); ax.set_ylim(*yl)
axs[0].set_ylabel('$E-E_{\\rm VBM}$ [meV]'); axs[0].set_title('(a) full path', fontsize=8); axs[1].set_title('(b) near Γ', fontsize=8)
h, l = axs[0].get_legend_handles_labels(); fig.legend(h, l, loc='lower center', ncol=2, fontsize=6.5, bbox_to_anchor=(0.5, -0.02))
fig.tight_layout(w_pad=0.6, rect=(0, 0.1, 1, 1)); fs.save(fig, 'T3_compare_jhu_nosoc')
