"""T3 off-L conduction pocket: where it is in the Brillouin zone, how the direct-DFT pattern search converged, and whether
r2SCAN+SOC keeps the minimum at the same k (3x3x3 cube, +-0.02 crystal).

Inputs: runs/wannier/descent_cb_pocket.json (QE PBE+SOC pattern search, 8^3 density), spot_srsn2as2_k6.json,
runs/gpaw/gpaw_r2scan_pocket_soc.json (relaxed z), gpaw_r2scan_expt_pocket_soc.json (experimental z).
Output: latex/figures/T3_pocket.(pdf|png); numbers -> T3_results.json ['pocket'].
"""
import os, json, itertools
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.spatial import Voronoi
from fig_T3_common import RUNS, recip, cart_to_crys, PTS, WannierTB, gpaw, update_results
import figstyle as fs


def bz_edges(B):
    pts = np.array([np.array(n) @ B for n in itertools.product(range(-2, 3), repeat=3)])
    vor = Voronoi(pts); i0 = int(np.argmin(np.linalg.norm(pts, axis=1)))
    edges = []
    for (p, q), rv in zip(vor.ridge_points, vor.ridge_vertices):
        if i0 in (p, q) and -1 not in rv:
            v = vor.vertices[rv]
            for a in range(len(v)):
                edges.append((v[a], v[(a + 1) % len(v)]))
    return edges


def point_ops():
    def Rz(t):
        c, s = np.cos(t), np.sin(t); return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])
    return [i * Rz(2 * np.pi * n / 3) @ m for n in range(3) for m in (np.eye(3), np.diag([1, -1, -1])) for i in (1, -1)]


def main():
    fs.use()
    B = recip(); edges = bz_edges(B)
    desc = json.load(open(os.path.join(RUNS, 'wannier', 'descent_cb_pocket.json')))
    H = desc['history']; vbm = 10.343                       # PBE+SOC ring VBM (fine_soc, 8^3 density)
    kbest = np.array(desc['k_best']); pc = kbest @ B
    imgs = np.array([o @ pc for o in point_ops()])
    tb = WannierTB(); ew = tb.eig(cart_to_crys(imgs))[:, 26]
    Lc = np.array([np.array(v) @ B for v in ([.5, 0, 0], [0, .5, 0], [0, 0, .5], [-.5, 0, 0], [0, -.5, 0], [0, 0, -.5])])
    Fc = np.array([o @ (np.array(PTS['F']) @ B) for o in point_ops()])
    Tc = np.array([[0, 0, 0.3526], [0, 0, -0.3526]])
    dL = float(np.min(np.linalg.norm(Lc - pc, axis=1)))
    fig, axs = plt.subplots(2, 2, figsize=(7.0, 5.6))
    for ax, (i, j), ttl in ((axs[0, 0], (0, 1), '(a) BZ top view ($k_x$–$k_y$)'), (axs[0, 1], (0, 2), '(b) BZ side view ($k_x$–$k_z$)')):
        for a, b in edges:
            ax.plot([a[i], b[i]], [a[j], b[j]], color=fs.MUTED, lw=0.5)
        ax.plot(0, 0, 'o', color=fs.INK, ms=5); ax.text(0.03, 0.03, 'Γ', fontsize=8)
        ax.plot(Lc[:, i], Lc[:, j], 's', color=fs.SERIES[3], ms=5, label='L')
        ax.plot(Fc[:, i], Fc[:, j], '^', color=fs.SERIES[2], ms=5, label='F')
        ax.plot(Tc[:, i], Tc[:, j], 'v', color=fs.SERIES[4], ms=5, label='T')
        ax.plot(imgs[:, i], imgs[:, j], '*', color=fs.SERIES[1], ms=8, label='CB pocket (12 images)')
        ax.plot(pc[i], pc[j], '*', mfc='none', mec=fs.INK, ms=12)
        ax.set_aspect('equal'); ax.set_title(ttl, fontsize=8)
        ax.set_xlabel('$k_x$ [Å$^{-1}$]'); ax.set_ylabel(['$k_y$', '$k_y$', '$k_z$'][j] + ' [Å$^{-1}$]')
    axs[0, 1].legend(fontsize=6.5, loc='upper center', ncol=2, bbox_to_anchor=(0.5, -0.42))
    # (c) pattern search history
    ax = axs[1, 0]
    e = np.array([h['e'] for h in H]); dk = np.array([h['dk'] for h in H])
    step = np.repeat(np.arange(len(H) // 7), 7)[:len(H)]
    mk = {0.02: 'o', 0.01: 's', 0.005: '^', 0.0025: 'D'}
    for d in sorted(set(dk), reverse=True):
        s = dk == d
        ax.plot(np.flatnonzero(s), 1e3 * (e[s] - vbm), mk.get(d, 'o'), ms=3.5, color=fs.SERIES[1], mfc='none' if d < 0.01 else fs.SERIES[1],
                label=f'$\\delta k$ = {d:g}')
    best = np.minimum.accumulate(e)
    ax.plot(np.arange(len(H)), 1e3 * (best - vbm), '-', color=fs.INK, lw=1, label='running minimum')
    ax.axhline(0, color=fs.INK2, ls=':', lw=0.6)
    ax.set_xlabel('DFT evaluation #  (7-point stars)'); ax.set_ylabel('CB $-$ VBM$_{\\rm PBE}$ [meV]')
    ax.set_title('(c) direct-DFT pattern search (PBE+SOC)', fontsize=8)
    ax.text(0.98, 0.35, f'final: {1e3 * (desc["e_best"] - vbm):.1f} meV at\n$k$ = ({kbest[0]:.3f}, {kbest[1]:.3f}, {kbest[2]:.3f})', transform=ax.transAxes,
            ha='right', fontsize=6.8, color=fs.INK2)
    ax.legend(fontsize=6.3, ncol=2)
    # (d) r2SCAN cube around the PBE pocket
    ax = axs[1, 1]
    out = {}
    for d, nm, c, m in (('gpaw_r2scan_pocket_soc', 'relaxed $z$', fs.SERIES[0], 'o'), ('gpaw_r2scan_expt_pocket_soc', 'expt $z$', fs.SERIES[0], 's')):
        g = gpaw(d); cb = g['cb'][:27]; vbmg = g['vb'].max(); rel = 1e3 * (cb - cb[13])
        off = np.array([[int(l[6:8]), int(l[8:10]), int(l[10:12])] for l in g['labels'][:27]])
        r = np.linalg.norm(off, axis=1)
        jit = (-0.08 if 'relaxed' in nm else 0.08)
        ax.plot(r + jit, rel, m, color=c, mfc='none' if 'expt' in nm else c, ms=4, label=f'r$^2$SCAN+SOC, {nm}')
        out[d] = dict(centre_minus_vbm_meV=float(1e3 * (cb[13] - vbmg)), min_minus_vbm_meV=float(1e3 * (cb.min() - vbmg)),
                      argmin=g['labels'][int(np.argmin(cb))], min_minus_centre_meV=float(1e3 * (cb.min() - cb[13])))
    ax.axhline(0, color=fs.INK2, ls=':', lw=0.6)
    ax.set_xticks([0, 1, np.sqrt(2), np.sqrt(3)]); ax.set_xticklabels(['centre', 'face', 'edge', 'corner'])
    ax.set_xlabel('cube point ($\\pm0.02$ crystal around PBE pocket)'); ax.set_ylabel('$E_{\\rm CB}-E_{\\rm CB}$(centre) [meV]')
    ax.set_title('(d) r$^2$SCAN+SOC cube around the PBE pocket', fontsize=8); ax.legend(fontsize=6.3)
    fig.tight_layout(); fs.save(fig, 'T3_pocket')
    spot = json.load(open(os.path.join(RUNS, 'wannier', 'spot_srsn2as2_k6.json')))
    res = dict(k_best_crystal=kbest.tolist(), k_best_cart=pc.tolist(), k_abs=float(np.linalg.norm(pc)), dist_to_nearest_L=dL,
               e_best=desc['e_best'], pbe_pocket_minus_vbm_meV=1e3 * (desc['e_best'] - vbm), n_dft_evaluations=len(H),
               final_dk=float(dk[-1]), last_star_spread_meV=float(1e3 * (e[-7:].max() - e[-7:].min())),
               wannier_cb_at_12_images=ew.tolist(), wannier_image_spread_meV=float(1e3 * (ew.max() - ew.min())),
               wannier_minus_dft_at_pocket_meV=float(1e3 * (tb.eig(kbest)[0, 26] - desc['e_best'])),
               spot_wannier_cbm_dft=spot['cbm_dft'], cube=out)
    update_results('pocket', res)
    print(json.dumps(res, indent=1))


if __name__ == '__main__':
    main()
