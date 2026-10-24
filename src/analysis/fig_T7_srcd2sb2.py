"""T7: SrCd2Sb2 band structures (PBE+SOC, r2SCAN+SOC, r2SCAN without SOC; GPAW, expt a, c, r2SCAN-relaxed z) next to the JHU r2SCAN plot
(docs/ccd_discovery_summary-2/figures/dft_SrCd2Sb2.png, shown as an image, not digitized), plus a gap summary vs experiment.
Data: dft/SrCd2Sb2/runs/r2z/ (improved structure; the PBE-z first pass is in dft/SrCd2Sb2/runs/). Output: latex/figures/T7_srcd2sb2_*.
"""
import os, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import figstyle as fs

ROOT = fs.ROOT; RUN = os.path.join(ROOT, 'dft', 'SrCd2Sb2', 'runs')
JHU = os.path.join(ROOT, 'docs', 'ccd_discovery_summary-2', 'figures', 'dft_SrCd2Sb2.png')
LAB = {'G': 'Γ'}


R2Z = os.path.join(RUN, 'r2z')     # improved structure: quoted expt a, c with r2SCAN-relaxed z (relax_variants.py)


def path(xc, d0=R2Z, sfx='_r2z'):
    d = json.load(open(os.path.join(d0, f'path_SrCd2Sb2_{xc}{sfx}.json')))
    return np.array(d['x']), d['X'], [LAB.get(l, l) for l in d['labels']], np.array(d['e_soc']), np.array(d['e_scalar'])


def gaps():
    """Gap table (meV): path gaps for PBE/r2SCAN (with and without SOC), grid gaps for TB09 and HSE06."""
    out = {}
    for xc in ('pbe', 'r2scan'):
        x, X, lab, es, sc = path(xc)
        out[xc] = dict(soc=1e3 * (es[:, 16].min() - es[:, 15].max()), soc_direct=1e3 * (es[:, 16] - es[:, 15]).min(),
                       nosoc=1e3 * (sc[:, 8].min() - sc[:, 7].max()), x_cbm=float(x[np.argmin(es[:, 16])]), X=X)
    out['tb09'] = dict(soc=1e3 * json.load(open(os.path.join(R2Z, 'bench_SrCd2Sb2_tb09_r2z.json')))['indirect'])
    h = json.load(open(os.path.join(R2Z, 'hse_gpaw_SrCd2Sb2_k4.json'))); out['hse06'] = dict(soc_grid=1e3 * h['gap_hse_grid'])
    return out


def main():
    fs.use()
    fig = plt.figure(figsize=(7.2, 3.3))
    ax = fig.add_axes([0.07, 0.14, 0.46, 0.78]); ax2 = fig.add_axes([0.55, 0.02, 0.45, 0.96])
    for xc, c, nm in (('pbe', fs.ENTITY['PBE+SOC'], 'PBE+SOC'), ('r2scan', fs.ENTITY['r2SCAN+SOC'], 'r$^2$SCAN+SOC')):
        x, X, lab, es, sc = path(xc)
        for j in range(es.shape[1]):
            ax.plot(x, es[:, j], color=c, lw=1.0, label=nm if j == 0 else None)
        if xc == 'r2scan':
            for j in range(sc.shape[1]):
                ax.plot(x, sc[:, j], color=c, lw=0.8, ls='--', label='r$^2$SCAN, no SOC' if j == 0 else None)
    for p in X:
        ax.axvline(p, color=fs.GRID, lw=0.8, zorder=0)
    ax.axhline(0, color=fs.INK2, lw=0.6, ls=':')
    ax.set_xticks(X); ax.set_xticklabels(lab); ax.set_xlim(X[0], X[-1]); ax.set_ylim(-2, 2)
    ax.set_ylabel('$E-E_{\\rm VBM}$ (eV)'); ax.set_title('(a) this work (GPAW; expt $a,c$, r$^2$SCAN-relaxed $z$)', fontsize=7.5)
    ax.legend(fontsize=6, loc='upper right', frameon=True)
    ax2.imshow(plt.imread(JHU)); ax2.axis('off'); ax2.set_title('(b) JHU r$^2$SCAN (CCD summary; image)', fontsize=7.5)
    fs.save(fig, 'T7_srcd2sb2_bands')
    g = gaps()
    json.dump(g, open(os.path.join(R2Z, 'srcd2sb2_gap_summary_r2z.json'), 'w'), indent=1)
    print(json.dumps({k: {kk: (round(vv, 1) if isinstance(vv, float) else vv) for kk, vv in v.items() if kk != 'X'} for k, v in g.items()}))


if __name__ == '__main__':
    main()
