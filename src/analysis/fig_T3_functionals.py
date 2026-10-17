"""T3 functional comparison along k_x (Gamma->S0) and k_z (Gamma->T).

(1) T3_gpaw_vs_qe: GPAW PBE (PAW, scalar-relativistic SCF + non-self-consistent second-variational SOC) vs QE PBE+SOC
    (norm-conserving FR, self-consistent SOC); same structure (relaxed z). Also the 'noxc' GPAW run (xc part of dV/dr dropped).
(2) T3_r2scan_bands: r2SCAN+SOC (GPAW) at the relaxed and experimental structure vs PBE+SOC (QE), with BHZ fits; plus the
    scalar-relativistic r2SCAN - PBE shift at key k (QE, runs/r2scan/delta_functional.json).
Energies relative to each calculation's own VBM (max of band N_occ over the sampled k). Output -> T3_results.json ['functionals'].
"""
import os, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from fig_T3_common import RUNS, Q, fine_lines, gpaw, gpaw_lines, bhz_fit, update_results, HBARC
import figstyle as fs


def qe_lines():
    fl = fine_lines(); vbm = max(fl[d][1][:, 67].max() for d in 'xyz')
    return {d: (fl[d][0], fl[d][1][:, 67], fl[d][1][:, 68]) for d in 'xyz'}, vbm


def main():
    fs.use()
    qe, vq = qe_lines()
    G = {n: gpaw(n) for n in ('gpaw_pbe_soc', 'gpaw_pbe_noxc_soc', 'gpaw_r2scan_soc', 'gpaw_r2scan_expt_soc')}
    GL = {n: gpaw_lines(g) for n, g in G.items()}
    fits = {}
    for n in G:
        for d in 'xz':
            K, V, C = GL[n][d]; fits[f'{n}_{d}'] = bhz_fit(K, V, C, 0.08)
    for d in 'xyz':
        fits[f'qe_pbe_soc_{d}'] = bhz_fit(*qe[d], 0.08)
    # one-sided fit (k >= 0 only, unmirrored) for comparison with the logbook value A_par = 0.90
    for n in ('gpaw_r2scan_expt_soc', 'gpaw_r2scan_soc'):
        K, V, C = GL[n]['x']; s = K >= 0
        fits[f'{n}_x_onesided'] = bhz_fit(K[s], V[s], C[s], 0.08)
        fits[f'{n}_x_k006'] = bhz_fit(K, V, C, 0.06)
        fits[f'{n}_x_k010'] = bhz_fit(K, V, C, 0.10)
    # ---------- (1) GPAW vs QE ----------
    fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.6), gridspec_kw=dict(width_ratios=[1, 1, 0.9]))
    diffs = {}
    for ax, d, ttl in ((axs[0], 'x', '(a) $k_x$ (Γ→S$_0$)'), (axs[1], 'z', '(b) $k_z$ (Γ→T)')):
        t, v, c = qe[d]
        ax.plot(t, 1e3 * (v - vq), '-', color=fs.ENTITY['QE'], lw=1.4, label='QE PBE+SOC (scSOC, NC)')
        ax.plot(t, 1e3 * (c - vq), '-', color=fs.ENTITY['QE'], lw=1.4)
        g = G['gpaw_pbe_soc']; K, V, C = GL['gpaw_pbe_soc'][d]; vg = g['vb'].max()
        ax.plot(K, 1e3 * (V - vg), 'o', ms=3, color=fs.ENTITY['GPAW'], label='GPAW PBE + non-SC SOC (PAW)')
        ax.plot(K, 1e3 * (C - vg), 'o', ms=3, color=fs.ENTITY['GPAW'])
        gn = G['gpaw_pbe_noxc_soc']; Kn, Vn, Cn = GL['gpaw_pbe_noxc_soc'][d]; vn = gn['vb'].max()
        ax.plot(Kn, 1e3 * (Vn - vn), 'x', ms=3, color=fs.INK, label='GPAW, xc dropped from SOC')
        ax.plot(Kn, 1e3 * (Cn - vn), 'x', ms=3, color=fs.INK)
        ax.set_xlim(-0.105, 0.105); ax.set_ylim(-250, 300); ax.axhline(0, color=fs.INK2, ls=':', lw=0.6)
        ax.set_xlabel(f'$k_{d}$ [Å$^{{-1}}$]'); ax.set_title(ttl, fontsize=8)
        # differences on the common k
        idx = [int(np.argmin(abs(t - kk))) for kk in K]
        diffs[d] = dict(k=K.tolist(), dVB=(1e3 * ((V - vg) - (v[idx] - vq))).tolist(), dCB=(1e3 * ((C - vg) - (c[idx] - vq))).tolist(),
                        dgap=(1e3 * ((C - V) - (c[idx] - v[idx]))).tolist(),
                        noxc_minus_xc_gap=(1e3 * ((Cn - Vn) - (C - V))).tolist())
    axs[0].set_ylabel('$E-E_{\\rm VBM}$ [meV]'); axs[0].legend(fontsize=5.8, loc='upper center')
    ax = axs[2]
    for d, m in (('x', 'o'), ('z', '^')):
        D = diffs[d]; K = np.array(D['k']); s = K >= 0
        ax.plot(K[s], np.array(D['dgap'])[s], m + '-', ms=3, color=fs.ENTITY['GPAW'], lw=1, label=f'gap GPAW$-$QE, $k_{d}$')
        ax.plot(K[s], np.array(D['noxc_minus_xc_gap'])[s], m + '--', ms=3, color=fs.INK, lw=1, mfc='none', label=f'gap noxc$-$xc, $k_{d}$')
    ax.axhline(0, color=fs.INK2, lw=0.6); ax.set_xlabel('$|k|$ [Å$^{-1}$]'); ax.set_ylabel('$\\Delta E_{\\rm CB-VB}$ [meV]')
    ax.set_ylim(-4, 12); ax.legend(fontsize=5.8, loc='upper left'); ax.set_title('(c) direct-gap differences', fontsize=8)
    fig.tight_layout(w_pad=0.5); fs.save(fig, 'T3_gpaw_vs_qe')
    # ---------- (2) r2SCAN+SOC vs PBE+SOC ----------
    dfj = json.load(open(os.path.join(RUNS, 'r2scan', 'delta_functional.json')))
    fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.7), gridspec_kw=dict(width_ratios=[1, 1, 1.05]))
    for ax, d, ttl in ((axs[0], 'x', '(a) $k_x$ (Γ→S$_0$)'), (axs[1], 'z', '(b) $k_z$ (Γ→T)')):
        t, v, c = qe[d]
        ax.plot(t, 1e3 * (v - vq), '-', color=fs.ENTITY['PBE+SOC'], lw=1.3, label='PBE+SOC (QE), relaxed $z$')
        ax.plot(t, 1e3 * (c - vq), '-', color=fs.ENTITY['PBE+SOC'], lw=1.3)
        for n, mf, lab in (('gpaw_r2scan_soc', 'none', 'r$^2$SCAN+SOC, relaxed $z$'), ('gpaw_r2scan_expt_soc', fs.SERIES[0], 'r$^2$SCAN+SOC, expt $z$')):
            K, V, C = GL[n][d]; vg = G[n]['vb'].max()
            ax.plot(K, 1e3 * (V - vg), 'o', ms=3, color=fs.SERIES[0], mfc=mf, label=lab)
            ax.plot(K, 1e3 * (C - vg), 's', ms=3, color=fs.SERIES[0], mfc=mf)
            if 'expt' in n:
                f = fits[f'{n}_{d}']; tt = np.linspace(-0.1, 0.1, 300)
                lo, hi = Q.bhz_model(tt, f['C'], f['D'], f['M'], f['B'], f['A_eVA'])
                ax.plot(tt, 1e3 * (lo - vg), '--', color=fs.INK, lw=0.9, label='BHZ fit (expt $z$)')
                ax.plot(tt, 1e3 * (hi - vg), '--', color=fs.INK, lw=0.9)
        ax.set_xlim(-0.105, 0.105); ax.set_ylim(-200, 250); ax.axhline(0, color=fs.INK2, ls=':', lw=0.6)
        ax.set_xlabel(f'$k_{d}$ [Å$^{{-1}}$]'); ax.set_title(ttl, fontsize=8)
    axs[0].set_ylabel('$E-E_{\\rm VBM}$ [meV]')
    h, l = axs[0].get_legend_handles_labels(); fig.legend(h, l, loc='lower center', ncol=4, fontsize=6.5, bbox_to_anchor=(0.36, -0.01))
    ax = axs[2]
    keys = ['kx=0.0', 'kx=0.03', 'kx=0.055', 'kx=0.08', 'pocket', 'L', 'T', 'F']
    y = np.arange(len(keys))
    dv = [1e3 * dfj[k]['band34']['delta'] for k in keys]; dc = [1e3 * dfj[k]['band35']['delta'] for k in keys]
    ax.barh(y - 0.2, dv, 0.38, color=fs.SERIES[3], label='VB (band 34)')
    ax.barh(y + 0.2, dc, 0.38, color=fs.SERIES[6], label='CB (band 35)')
    ax.set_yticks(y); ax.set_yticklabels(['Γ', '$k_x$=0.03', '$k_x$=0.055', '$k_x$=0.08', 'pocket', 'L', 'T', 'F'], fontsize=7)
    ax.invert_yaxis(); ax.axvline(0, color=fs.INK2, lw=0.6)
    ax.set_xlabel('r$^2$SCAN $-$ PBE (no SOC) [meV]'); ax.set_xlim(-170, 470); ax.legend(fontsize=6, loc='upper right')
    ax.set_title('(c) functional shift, no SOC (QE)', fontsize=8)
    fig.tight_layout(w_pad=0.5, rect=(0, 0.07, 1, 1)); fs.save(fig, 'T3_r2scan_bands')
    # ---------- numbers ----------
    summ = {}
    for n, g in G.items():
        vb, cb = g['vb'], g['cb']; lab = g['labels']; vbm = vb.max()
        pt = {l: 1e3 * (cb[i] - vbm) for i, l in enumerate(lab) if l in ('pocket', 'L', 'T', 'F', 'kx=0.000')}
        summ[n] = dict(gap_Gamma=1e3 * (cb[0] - vb[0]), direct_min=1e3 * g['gap_direct_min'], direct_min_at=g['direct_min_at'],
                       indirect=1e3 * g['gap_indirect'], vbm_at=g['vbm_at'], cbm_at=g['cbm_at'], CB_minus_VBM=pt)
    out = dict(fits=fits, gpaw_minus_qe=diffs, summary=summ, fermi_scalar_rel=dict(pbe=6.842, r2scan=6.999, r2scan_expt=6.968))
    update_results('functionals', out)
    for k, f in fits.items():
        print(f"{k:34s} M={1e3 * f['M']:6.1f} B={f['B']:6.2f} A={f['A_eVA']:.3f} D={f['D']:6.2f} v={f['A_eVA'] / HBARC:.2e} "
              f"gapG={1e3 * f['gap_Gamma']:.1f} gmin={1e3 * f['gap_min']:.1f}@{f['k_gapmin']:.3f} rms={1e3 * f['rms']:.2f} inv={f['inverted']}")
    print(json.dumps(summ, indent=1))
    for d in 'xz':
        print(d, 'max|dgap| GPAW-QE', np.max(np.abs(diffs[d]['dgap'])), 'max|noxc-xc|', np.max(np.abs(diffs[d]['noxc_minus_xc_gap'])))


if __name__ == '__main__':
    main()
