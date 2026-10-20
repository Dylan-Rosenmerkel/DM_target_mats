"""T3 comparison with published and group band structures (digitized by fig_T3_digitize.py).

Figures: T3_compare_inzani (PBE+SOC), T3_compare_gibson (mBJ), T3_compare_jhu (JHU r2SCAN).
All curves are aligned at their own valence-band maximum (VBM): reference VBM = maximum of the digitized top valence band
(JHU: their stated VBM = E_F + 0.064 eV); ours = max of the occupied band over the k we computed.
Our data: PBE+SOC Wannier 6^3 model (relaxed z, rms error 14/23 meV VB/CB near Gamma); direct DFT points (QE fine lines,
spot check; QE scalar-relativistic r2SCAN and PBE at 11 key k, runs/r2scan/bands_*.out; GPAW r2SCAN+SOC key k).
NOTE (2026-10-19): QE 7.3.1 r2SCAN is deficient with NLCC pseudopotentials (no core tau; fixed in QE 7.6), see T3 Sec.
'r2SCAN code cross-check' (sec:T3-r2check) and data/benchmarks/r2check/. The QE r2SCAN markers are kept for the record only.
Numbers (differences ours - reference) -> T3_results.json ['literature'].
"""
import os, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from fig_T3_common import (RUNS, DIGI, Q, WannierTB, kpath, SEEK, GIBSON, PTS, tick_labels, fine_lines, gpaw, gpaw_lines,
                           cart_to_crys, update_results, tb09_on_path, hse_on_path)
import figstyle as fs

LIT = fs.ENTITY['literature']


def r2_nosoc(f='r2scan'):
    """QE scalar-relativistic bands at the 11 key k of delta_functional.py (relaxed z). Returns dict label -> all bands (eV, rel VBM)."""
    k, e = Q.read_pw_bands(os.path.join(RUNS, 'r2scan', f'bands_{f}.out'))
    lab = ['kx=0.0', 'kx=0.03', 'kx=0.045', 'kx=0.055', 'kx=0.065', 'kx=0.08', 'VBM_spot', 'pocket', 'L', 'T', 'F']
    vbm = e[:, 33].max()
    return {l: e[i] - vbm for i, l in enumerate(lab)}, vbm


def plot_tb09(ax, segments, ymax_meV, label=True):
    """TB09(=mBJ)+SOC at the 8^3 grid points lying on the path (open squares)."""
    for i_, (xx, ee, ne) in enumerate(tb09_on_path(segments)):
        ss = np.abs(ee) < ymax_meV / 1e3
        ax.plot([xx] * ss.sum(), 1e3 * ee[ss], 's', ms=3.0, color=fs.ENTITY['TB09'], mfc='none', mew=0.9,
                label='TB09(=mBJ)+SOC, expt $z$ (8$^3$ grid points)' if (label and i_ == 0) else None)


def plot_hse(ax, segments, ymax_meV, label=True):
    """HSE06+SOC at the 4^3 grid points lying on the path (filled triangles; runs/hse/hse_grid_bands_k4.json)."""
    for i_, (xx, ee, ne) in enumerate(hse_on_path(segments)):
        ss = np.abs(ee) < ymax_meV / 1e3
        ax.plot([xx] * ss.sum(), 1e3 * ee[ss], '^', ms=3.4, color=fs.ENTITY['HSE06'], mew=0.0,
                label='HSE06+SOC, expt $z$ (4$^3$ grid points)' if (label and i_ == 0) else None)


def decorate(ax, ticks, xlim=None):
    p, l = tick_labels(ticks)
    ax.set_xticks(p); ax.set_xticklabels(l)
    for pp in p:
        ax.axvline(pp, color=fs.GRID, lw=0.8, zorder=0)
    ax.axhline(0, color=fs.INK2, lw=0.6, ls=':')
    if xlim:
        ax.set_xlim(*xlim)


def main():
    fs.use()
    D = json.load(open(DIGI))
    tb = WannierTB(); fl = fine_lines(); vq = max(fl[d][1][:, 67].max() for d in 'xyz')
    k, x, ticks = kpath(SEEK, n_per_invA=220); ew = tb.eig(k) - vq
    xt = [p for p, _ in ticks]; xG = xt[4]
    res = {}
    # ======================= Inzani (PBE+SOC) =======================
    I = D['Inzani2021_PBE_SOC_Fig4']; vI = I['summary_inset']['VBM']
    sens_k, sens_e = Q.read_pw_bands(os.path.join(RUNS, 'sensitivity', 'sen_lattp15_diag.out'))
    s_vb, s_cb = sens_e[:, 67], sens_e[:, 68]; s_vbm = s_vb[:6].max(); ring = np.array([0, 0.03, 0.045, 0.055, 0.065, 0.08])
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.0), gridspec_kw=dict(width_ratios=[1.6, 1]))
    ax = axs[0]
    ax.plot(I['points']['x_invA'], 1e3 * (np.array(I['points']['E_eV']) - vI), '.', ms=1.2, color=LIT, label='Inzani 2021 PBE+SOC (digitized)')
    for b in range(18, 30):
        ax.plot(x, 1e3 * ew[:, b], '-', color=fs.SERIES[1], lw=1.0, label='this work PBE+SOC (Wannier, expt lattice)' if b == 18 else None)
    plot_tb09(ax, SEEK, 1000)
    plot_hse(ax, SEEK, 1000)
    decorate(ax, ticks, (x[0], x[-1])); ax.set_ylim(-1000, 1000); ax.set_ylabel('$E-E_{\\rm VBM}$ [meV]')
    ax.set_title('(a) full path', fontsize=8); ax.legend(fontsize=6, loc='upper right', frameon=True, facecolor='white', edgecolor='none')
    ax = axs[1]
    ax.plot(I['inset_points']['x_invA'], 1e3 * (np.array(I['inset_points']['E_eV']) - vI), '.', ms=1.2, color=LIT, label='Inzani inset (digitized)')
    sel = (x > xG - 0.3) & (x < xG + 0.3)
    for b in (24, 25, 26, 27):
        ax.plot(x[sel], 1e3 * ew[sel, b], '-', color=fs.SERIES[1], lw=1.0, label='Wannier PBE+SOC' if b == 24 else None)
    t, e = fl['x']; s = t >= 0
    ax.plot(xG + t[s], 1e3 * (e[s, 67] - vq), 'o', ms=2.2, color=fs.SERIES[1], mfc='white', label='DFT PBE+SOC, expt lattice')
    ax.plot(xG + t[s], 1e3 * (e[s, 68] - vq), 'o', ms=2.2, color=fs.SERIES[1], mfc='white')
    ax.plot(xG + ring, 1e3 * (s_vb[:6] - s_vbm), 'D', ms=3.5, color=fs.INK, label='DFT PBE+SOC, lattice +1.5%')
    ax.plot(xG + ring, 1e3 * (s_cb[:6] - s_vbm), 'D', ms=3.5, color=fs.INK)
    decorate(ax, ticks, (xG - 0.3, xG + 0.3)); ax.set_ylim(-250, 300)
    ax.set_xticks([xG - 0.2, xG, xG + 0.2]); ax.set_xticklabels(['0.2 (→L)', 'Γ', '0.2 (→S$_0$)'])
    ax.set_title('(b) near Γ', fontsize=8); ax.legend(fontsize=5.6, loc='upper center', ncol=1, frameon=True, facecolor='white', edgecolor='none')
    fig.tight_layout(w_pad=0.6); fs.save(fig, 'T3_compare_inzani')
    sI = I['summary_main']; sIi = I['summary_inset']
    ours_exp = dict(gap_Gamma=1e3 * (fl['x'][1][24, 68] - fl['x'][1][24, 67]), direct_min=1e3 * np.min(fl['x'][1][:, 68] - fl['x'][1][:, 67]),
                    CB_L=1e3 * (10.3764 - vq), CB_Gamma=1e3 * (fl['x'][1][24, 68] - vq), VB_Gamma=1e3 * (fl['x'][1][24, 67] - vq))
    ours_p15 = dict(gap_Gamma=1e3 * (s_cb[0] - s_vb[0]), direct_min=1e3 * np.min(s_cb[:6] - s_vb[:6]), CB_L=1e3 * (s_cb[13] - s_vbm),
                    CB_Gamma=1e3 * (s_cb[0] - s_vbm), VB_Gamma=1e3 * (s_vb[0] - s_vbm))
    ref = dict(gap_Gamma=1e3 * (sIi['CB_Gamma'] - sIi['VB_Gamma']), direct_min=1e3 * sIi['direct_min'], CB_L=1e3 * (sI['CB_L'] - vI),
               CB_Gamma=1e3 * (sIi['CB_Gamma'] - vI), VB_Gamma=1e3 * (sIi['VB_Gamma'] - vI), indirect_path=1e3 * sIi['indirect_path'],
               gap_Gamma_main=1e3 * (sI['CB_Gamma'] - sI['VB_Gamma']), stated_indirect=57.0)
    res['Inzani'] = dict(reference=ref, ours_expt_lattice=ours_exp, ours_lattice_p15=ours_p15,
                         unc_meV=dict(inset=I['pixel_size']['inset_meV'], main=I['pixel_size']['main_meV'],
                                      halfwidth_inset=I['line_halfwidth_meV']['inset'], halfwidth_main=I['line_halfwidth_meV']['main']))
    # ======================= Gibson (mBJ) =======================
    Gb = D['Gibson2015_mBJ_Fig4d']; vG = Gb['summary']['VBM']
    kg, xg, tg = kpath(GIBSON, n_per_invA=220); ewg = tb.eig(kg) - vq
    r2, _ = r2_nosoc('r2scan')
    gx = {t_[1]: t_[0] for t_ in tg}; xgG = tg[3][0]
    ge = gpaw('gpaw_r2scan_expt_soc'); gr = gpaw('gpaw_r2scan_soc')
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.0), gridspec_kw=dict(width_ratios=[1.45, 1]))
    for ax, ylim in ((axs[0], (-2000, 2000)), (axs[1], (-300, 350))):
        ax.plot(Gb['points']['x_invA'], 1e3 * (np.array(Gb['points']['E_eV']) - vG), '.', ms=1.2, color=LIT, label='Gibson 2015 mBJ(+SOC) (digitized)')
        for b in range(16, 32):
            ax.plot(xg, 1e3 * ewg[:, b], '-', color=fs.SERIES[1], lw=0.9, alpha=0.8, label='PBE+SOC (Wannier)' if b == 16 else None)
        for (lab, xx) in (('F', gx['Fg']), ('L', gx['Lg']), ('T', tg[-1][0])):
            ee = r2[lab]; ss = np.abs(ee) < ylim[1] / 1e3
            ax.plot([xx] * ss.sum(), 1e3 * ee[ss], 'D', ms=3.5, color=fs.SERIES[0], mfc='white', label='QE 7.3.1 r$^2$SCAN, no SOC (deficient, see Sec. 13.8)' if lab == 'F' else None)
            for g_, mf, nm in ((ge, fs.SERIES[0], 'r$^2$SCAN+SOC, expt $z$'), (gr, 'none', 'r$^2$SCAN+SOC, relaxed $z$')):
                i = g_['labels'].index({'F': 'F', 'L': 'L', 'T': 'T'}[lab]); vb_ = g_['vb'].max()
                ax.plot([xx] * 2, 1e3 * (np.array([g_['vb'][i], g_['cb'][i]]) - vb_), 'o', ms=3.5, color=fs.SERIES[0], mfc=mf,
                        label=nm if lab == 'F' else None)
        ee = r2['kx=0.0']; ss = np.abs(ee) < ylim[1] / 1e3
        for xx in (0.0, xgG):
            ax.plot([xx] * ss.sum(), 1e3 * ee[ss], 'D', ms=3.5, color=fs.SERIES[0], mfc='white')
        for g_, mf in ((ge, fs.SERIES[0]), (gr, 'none')):
            K, V, C = gpaw_lines(g_)['z']; s = K >= 0; vb_ = g_['vb'].max()
            ax.plot(xgG + K[s], 1e3 * (V[s] - vb_), 'o', ms=2.5, color=fs.SERIES[0], mfc=mf)
            ax.plot(xgG + K[s], 1e3 * (C[s] - vb_), 'o', ms=2.5, color=fs.SERIES[0], mfc=mf)
        # TB09+SOC (= mBJ, Gibson's functional): 8^3 grid points on the path + shifted-grid line points along k_z near Gamma
        TBG = fs.ENTITY['TB09']
        for i_, (xx, ee, ne) in enumerate(tb09_on_path(GIBSON)):
            ss = np.abs(ee) < ylim[1] / 1e3
            ax.plot([xx] * ss.sum(), 1e3 * ee[ss], 's', ms=3.2, color=TBG, mfc='none', mew=0.9,
                    label='TB09(=mBJ)+SOC, expt $z$ (8$^3$ grid points)' if i_ == 0 else None)
        plot_hse(ax, GIBSON, ylim[1])
        tl = json.load(open(os.path.join(RUNS, 'tb09', 'tb09_lines.json'))); v0 = tl['tb09:G']['Ev']
        for key, v in tl.items():
            if key.startswith('tb09:z') or key == 'tb09:G':
                kz = 0.0 if key == 'tb09:G' else float(key[6:])
                ax.plot([xgG + kz] * 2, [1e3 * (v['Ev'] - v0), 1e3 * (v['Ec'] - v0)], 's', ms=3.2, color=TBG)
        decorate(ax, tg, (xg[0], xg[-1])); ax.set_ylim(*ylim)
    axs[1].set_xlim(xgG - 0.25, xg[-1]); axs[0].set_ylabel('$E-E_{\\rm VBM}$ [meV]')
    axs[0].set_title('(a) Γ–F–L–Γ–Z (Gibson path)', fontsize=8); axs[1].set_title('(b) near Γ (L–Γ–Z)', fontsize=8)
    h, l = axs[0].get_legend_handles_labels(); fig.legend(h, l, loc='lower center', ncol=3, fontsize=6.3, bbox_to_anchor=(0.5, -0.01))
    fig.tight_layout(w_pad=0.6, rect=(0, 0.1, 1, 1)); fs.save(fig, 'T3_compare_gibson')
    sg = Gb['summary']
    res['Gibson'] = dict(reference=dict(VB_Gamma=1e3 * (sg['VB_Gamma'] - vG), CB_Gamma=1e3 * (sg['CB_Gamma'] - vG),
                                        gap_Gamma=1e3 * (sg['CB_Gamma'] - sg['VB_Gamma']), CB_L=1e3 * (sg['CB_Lg'] - vG),
                                        CB_T=1e3 * (sg['CB_T'] - vG), CB_F=1e3 * (sg['CB_Fg'] - vG), indirect_path=1e3 * sg['indirect_path']),
                         ours_r2scan_soc_expt={l: 1e3 * (ge['cb'][ge['labels'].index(l)] - ge['vb'].max()) for l in ('L', 'T', 'F')},
                         ours_r2scan_soc_relaxed={l: 1e3 * (gr['cb'][gr['labels'].index(l)] - gr['vb'].max()) for l in ('L', 'T', 'F')},
                         unc_meV=dict(pixel=Gb['pixel_size']['meV'], halfwidth=Gb['line_halfwidth_meV']))
    # ======================= JHU (r2SCAN) =======================
    J = D['JHU_r2SCAN_ccd_summary']; vJ = J['stated']['VBM'] - J['stated']['E_F']
    pj = np.array(J['points']['x_invA']); ej = np.array(J['points']['E_eV']) - vJ
    pb, _ = r2_nosoc('pbe')
    xpos = {'kx': lambda kk: xG + kk, 'L': xt[3], 'T': xt[1], 'F': xt[6]}
    fig, axs = plt.subplots(1, 3, figsize=(7.2, 3.1), gridspec_kw=dict(width_ratios=[1.7, 0.75, 0.75]))
    for ax, xl, yl in ((axs[0], (x[0], x[-1]), (-2000, 2000)), (axs[1], (xG - 0.12, xG + 0.12), (-250, 300)), (axs[2], (0, xt[1]), (-250, 300))):
        ax.plot(pj, 1e3 * ej, '.', ms=1.2, color=LIT, label='JHU r$^2$SCAN (digitized)')
        for b in range(16, 32):
            ax.plot(x, 1e3 * ew[:, b], '-', color=fs.SERIES[1], lw=0.9, alpha=0.8, label='this work PBE+SOC (Wannier)' if b == 16 else None)
        for lab in r2:
            if lab in ('VBM_spot', 'pocket'):
                continue
            ee = r2[lab]; ss = (1e3 * ee > yl[0]) & (1e3 * ee < yl[1])
            xs = xpos['kx'](float(lab.split('=')[1])) if lab.startswith('kx') else xpos[lab]
            xs = [xs] if not lab == 'kx=0.0' else [0.0, xG, x[-1]]
            for xx in xs:
                ax.plot([xx] * ss.sum(), 1e3 * ee[ss], 'D', ms=3.2, color=fs.SERIES[0], mfc='white',
                        label='QE 7.3.1 r$^2$SCAN, no SOC (deficient, see Sec. 13.8)' if (lab == 'L') else None)
        for g_, mf, nm in ((ge, fs.SERIES[0], 'this work r$^2$SCAN+SOC, expt $z$'), (gr, 'none', 'this work r$^2$SCAN+SOC, relaxed $z$')):
            vb_ = g_['vb'].max(); GL = gpaw_lines(g_)
            K, V, C = GL['x']; s = K >= 0
            ax.plot(xG + K[s], 1e3 * (V[s] - vb_), 'o', ms=2.4, color=fs.SERIES[0], mfc=mf, label=nm)
            ax.plot(xG + K[s], 1e3 * (C[s] - vb_), 'o', ms=2.4, color=fs.SERIES[0], mfc=mf)
            K, V, C = GL['z']; s = K >= 0
            ax.plot(K[s], 1e3 * (V[s] - vb_), 'o', ms=2.4, color=fs.SERIES[0], mfc=mf)
            ax.plot(K[s], 1e3 * (C[s] - vb_), 'o', ms=2.4, color=fs.SERIES[0], mfc=mf)
            for lab in ('L', 'T', 'F'):
                i = g_['labels'].index(lab)
                ax.plot([xpos[lab]] * 2, 1e3 * (np.array([g_['vb'][i], g_['cb'][i]]) - vb_), 'o', ms=3.2, color=fs.SERIES[0], mfc=mf)
        plot_tb09(ax, SEEK, abs(yl[1]), label=ax is axs[0])
        plot_hse(ax, SEEK, abs(yl[1]), label=ax is axs[0])
        decorate(ax, ticks, xl); ax.set_ylim(*yl)
    axs[1].set_xticks([xG - 0.1, xG, xG + 0.1]); axs[1].set_xticklabels(['0.1\n(→L)', 'Γ', '0.1\n(→S$_0$)'])
    axs[2].set_xticks([0, 0.1, 0.2, 0.3, xt[1]]); axs[2].set_xticklabels(['Γ', '0.1', '0.2', '0.3', 'T'])
    axs[0].set_ylabel('$E-E_{\\rm VBM}$ [meV]'); axs[0].set_title('(a) full path', fontsize=8)
    axs[1].set_title('(b) L–Γ–S$_0$ zoom', fontsize=8); axs[2].set_title('(c) Γ–T zoom', fontsize=8)
    h, l = axs[0].get_legend_handles_labels(); fig.legend(h, l, loc='lower center', ncol=3, fontsize=6.3, bbox_to_anchor=(0.5, -0.01))
    fig.tight_layout(w_pad=0.5, rect=(0, 0.12, 1, 1)); fs.save(fig, 'T3_compare_jhu')
    sj = J['summary']
    # Gamma doublets in the JHU plot (unsplit E_g pairs => no SOC)
    def clusters(xc, lo, hi, dx=0.004):
        s = (np.abs(pj - xc) < dx) & (ej + vJ > lo) & (ej + vJ < hi)
        return sorted(set(np.round(ej[s] + vJ, 2)))
    gam = {f'Gamma_{i}': dict(window_1eV=clusters(xc, 0.8, 1.2), window_m1p6=clusters(xc, -1.8, -1.4)) for i, xc in enumerate([0.004, xG, x[-1] - 0.004])}
    k_r2, e_r2 = Q.read_pw_bands(os.path.join(RUNS, 'r2scan', 'bands_r2scan.out'))
    k_so, e_so = Q.read_pw_bands(os.path.join(RUNS, 'fine_soc.out'))
    iG = int(np.argmin(np.linalg.norm(k_so, axis=1)))
    jhu_rel = dict(VB_Gamma_first=1e3 * (sj['VB_Gamma'] - vJ), CB_Gamma=1e3 * (sj['CB_Gamma'] - vJ), CB_L=1e3 * (sj['CB_L'] - vJ),
                   CB_T=1e3 * (sj['CB_T'] - vJ), CB_F=1e3 * (sj['CB_F'] - vJ), VB_L=1e3 * (sj['VB_L'] - vJ), VB_T=1e3 * (sj['VB_T'] - vJ),
                   gap_Gamma=1e3 * (sj['CB_Gamma'] - sj['VB_Gamma']), indirect_digitized=1e3 * sj['indirect_path'],
                   direct_digitized=1e3 * sj['direct_min'], doublet_hi=0.99 - vJ, doublet_lo=-1.61 - vJ)
    ours_nosoc = dict(VB_Gamma=1e3 * r2['kx=0.0'][33], CB_Gamma=1e3 * r2['kx=0.0'][34], CB_L=1e3 * r2['L'][34], CB_T=1e3 * r2['T'][34],
                      CB_F=1e3 * r2['F'][34], VB_L=1e3 * r2['L'][33], VB_T=1e3 * r2['T'][33], gap_Gamma=1e3 * (r2['kx=0.0'][34] - r2['kx=0.0'][33]),
                      gap_on_11k=1e3 * min(r2[l][34] for l in r2) - 0.0, doublets_Gamma=[float(v) for v in r2['kx=0.0'][28:38]])
    ours_soc = {nm: dict(CB_L=1e3 * (g_['cb'][g_['labels'].index('L')] - g_['vb'].max()), CB_T=1e3 * (g_['cb'][g_['labels'].index('T')] - g_['vb'].max()),
                         CB_F=1e3 * (g_['cb'][g_['labels'].index('F')] - g_['vb'].max()), gap_Gamma=1e3 * (g_['cb'][0] - g_['vb'][0]),
                         indirect=1e3 * g_['gap_indirect'])
                for nm, g_ in (('relaxed', gr), ('expt', ge))}
    res['JHU'] = dict(reference=jhu_rel, gamma_clusters=gam, ours_r2scan_nosoc=ours_nosoc, ours_r2scan_soc=ours_soc,
                      pbe_soc_gamma_bands_rel_vbm=[float(v) for v in (e_so[iG, 60:76] - vq)],
                      path_points_estimate=dict(CBM_index=177, x_CBM=sj['x_CBM'], points_per_invA=177 / sj['x_CBM'],
                                                dk=sj['x_CBM'] / 177, VBM_index=327, x_VBM_pred=327 * sj['x_CBM'] / 177, x_end=x[-1]),
                      unc_meV=dict(pixel=J['pixel_size']['meV'], halfwidth=J['line_halfwidth_meV']),
                      segment_px_per_invA=J['calibration']['px_per_invA_by_segment'])
    update_results('literature', res)
    print(json.dumps(res, indent=1, default=float))


if __name__ == '__main__':
    main()
