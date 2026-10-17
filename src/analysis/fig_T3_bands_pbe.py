"""T3 PBE+SOC band figures (QE, relaxed z, experimental lattice).

(1) T3_pbe_path: Wannier (6^3, 32 WFs) PBE+SOC bands on the seekpath hR1 path, with direct-DFT points
    (fine_soc lines along Gamma-S0 = k_x and Gamma-T = k_z; spot check at Gamma, L, T, F).
(2) T3_pbe_fine: direct-DFT fine lines k_x, k_y, k_z through Gamma with the BHZ fit (|k| <= 0.08 1/A).
Energies relative to the PBE+SOC VBM on the ring (fine_soc max of band 68).
"""
import os, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from fig_T3_common import (RUNS, Q, WannierTB, kpath, SEEK, PTS, tick_labels, fine_lines, bhz_fit, cart_to_crys,
                           update_results, HBARC, NOCC_W)
import figstyle as fs


def main():
    fs.use()
    fl = fine_lines()
    vbm = max(fl[d][1][:, 67].max() for d in 'xyz')
    tb = WannierTB()
    k, x, ticks = kpath(SEEK, n_per_invA=220)
    ew = tb.eig(k)
    spot = Q.read_pw_bands(os.path.join(RUNS, 'wannier', 'spot_srsn2as2_k6.out'))[1]
    # direct DFT on the path: Gamma, T, L, F (spot rows 21..24 = Gamma, L(0.5,0,0), F(0.5,0.5,0), T)
    xt = dict(); [xt.setdefault(n, p) for p, n in ticks]
    xG2 = ticks[4][0]
    fig, ax = plt.subplots(figsize=(7.0, 3.3))
    for b in range(18, 30):
        ax.plot(x, 1e3 * (ew[:, b] - vbm), color=fs.SERIES[1], lw=1.1, label='PBE+SOC Wannier (6$^3$)' if b == 18 else None)
    tx, ex = fl['x']; tz, ez = fl['z']
    sel = tx >= 0
    for b in (66, 67, 68, 69):
        ax.plot(xG2 + tx[sel], 1e3 * (ex[sel, b] - vbm), 'o', ms=1.8, color=fs.INK, label='direct DFT (fine lines)' if b == 66 else None)
    for b in (66, 67, 68, 69):
        ax.plot(tz[tz >= 0], 1e3 * (ez[tz >= 0, b] - vbm), 'o', ms=1.8, color=fs.INK)
    for xx, row in ((0.0, 21), (ticks[1][0], 24), (ticks[3][0], 22), (ticks[6][0], 23), (ticks[-1][0], 21), (xG2, 21)):
        ax.plot([xx] * 2, 1e3 * (spot[row, [67, 68]] - vbm), 'D', ms=4, mfc='none', mec=fs.SERIES[2],
                label='direct DFT (spot check)' if row == 21 and xx == 0 else None)
    p, l = tick_labels(ticks)
    ax.set_xticks(p); ax.set_xticklabels(l)
    for pp in p:
        ax.axvline(pp, color=fs.GRID, lw=0.8, zorder=0)
    ax.axhline(0, color=fs.INK2, lw=0.6, ls=':')
    ax.set_xlim(x[0], x[-1]); ax.set_ylim(-800, 900); ax.set_ylabel('$E-E_{\\rm VBM}$ [meV]')
    ax.set_xlabel('wave vector along the path [Å$^{-1}$]', fontsize=7.5)
    ax.legend(loc='upper right', fontsize=6.5, ncol=3, frameon=True, facecolor='white', edgecolor='none')
    fig.tight_layout(); fs.save(fig, 'T3_pbe_path')
    # path band edges from Wannier
    vbw, cbw = ew[:, NOCC_W - 1], ew[:, NOCC_W]
    path = dict(VBM_minus_ringVBM_meV=1e3 * (vbw.max() - vbm), x_VBM=float(x[vbw.argmax()]), CBM_meV=1e3 * (cbw.min() - vbm),
                x_CBM=float(x[cbw.argmin()]), ticks=[(float(a), b) for a, b in ticks])

    # ---- fine lines with BHZ fits ----
    fig, axs = plt.subplots(1, 3, figsize=(7.0, 2.6), sharey=True)
    fits = {}
    for ax, d in zip(axs, 'xyz'):
        t, e = fl[d]; ev, ec = e[:, 67], e[:, 68]
        f = bhz_fit(t, ev, ec, 0.08); fits[d] = f
        fits[d]['gap_Gamma_DFT'] = float(ec[np.argmin(abs(t))] - ev[np.argmin(abs(t))])
        fits[d]['gap_min_DFT'] = float((ec - ev).min()); fits[d]['k_gapmin_DFT'] = float(abs(t[np.argmin(ec - ev)]))
        fits[d]['rms_all_k012'] = float(np.sqrt(np.mean(np.concatenate([Q.bhz_model(t, f['C'], f['D'], f['M'], f['B'], f['A_eVA'])[0] - ev,
                                                                       Q.bhz_model(t, f['C'], f['D'], f['M'], f['B'], f['A_eVA'])[1] - ec]) ** 2)))
        for b in (64, 65, 66, 67):
            ax.plot(t, 1e3 * (e[:, b] - vbm), 'o', ms=2.2, color=fs.SERIES[1], mfc='none' if b < 66 else fs.SERIES[1],
                    label='DFT VB' if b == 67 else None)
        for b in (68, 69, 70, 71):
            ax.plot(t, 1e3 * (e[:, b] - vbm), 's', ms=2.2, color=fs.SERIES[1], mfc='none', label='DFT CB' if b == 68 else None)
        tt = np.linspace(-0.12, 0.12, 400)
        lo, hi = Q.bhz_model(tt, f['C'], f['D'], f['M'], f['B'], f['A_eVA'])
        ax.plot(tt, 1e3 * (lo - vbm), '-', color=fs.INK, lw=1.0, label='BHZ fit ($|k|\\leq0.08$)')
        ax.plot(tt, 1e3 * (hi - vbm), '-', color=fs.INK, lw=1.0)
        ax.axvspan(-0.12, -0.08, color=fs.GRID, alpha=0.6, lw=0); ax.axvspan(0.08, 0.12, color=fs.GRID, alpha=0.6, lw=0)
        ax.axhline(0, color=fs.INK2, lw=0.6, ls=':')
        lab = {'x': '$k_x$ (Γ→S$_0$, in-plane)', 'y': '$k_y$ (in-plane)', 'z': '$k_z$ (Γ→T, along $c$)'}[d]
        ax.set_xlabel(lab + ' [Å$^{-1}$]', fontsize=7.5)
        ax.set_title(f"$M$={1e3 * f['M']:.0f} meV, $A$={f['A_eVA']:.2f} eV Å", fontsize=7.5)
        ax.set_xlim(-0.12, 0.12)
    axs[0].set_ylim(-300, 350); axs[0].set_ylabel('$E-E_{\\rm VBM}$ [meV]')
    axs[0].legend(fontsize=6.3, loc='upper left')
    fig.tight_layout(w_pad=0.4); fs.save(fig, 'T3_pbe_fine')
    update_results('pbe_soc_relaxed', dict(vbm_ring_eV=float(vbm), bhz=fits, wannier_path=path))
    for d in 'xyz':
        f = fits[d]
        print(d, {k: round(v, 4) for k, v in f.items() if isinstance(v, float)}, 'v/c', f['A_eVA'] / HBARC)
    print(path)


if __name__ == '__main__':
    main()
