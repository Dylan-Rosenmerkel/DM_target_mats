"""T3 Wannier validation: 32 spinor MLWFs (Sn s,p + As s,p) from 4^3 and 6^3 grids vs direct QE PBE+SOC.

Inputs: runs/wannier/srsn2as2_k6_hr.dat.gz (6^3 model), srsn2as2_k{4,6}_analysis.json (stored statistics), fine_soc.out
(147 k on lines through Gamma), spot_srsn2as2_k6.{out,json} (25 k incl. pocket, ring, Gamma, L, F, T), srsn2as2_k{4,6}.wout.
Output: latex/figures/T3_wannier.(pdf|png); numbers -> T3_results.json ['wannier'].
"""
import os, re, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from fig_T3_common import RUNS, Q, WannierTB, fine_lines, cart_to_crys, update_results, NOCC_W
import figstyle as fs


def wout(path):
    t = open(path).read()
    om = {k: float(v) for k, v in re.findall(r'Omega (I|D|OD|Total)\s+=\s+(-?\d+\.\d+)', t.split('Final State')[-1])}
    spreads = [float(x) for x in re.findall(r'WF centre and spread\s+\d+\s+\(.*?\)\s+(\d+\.\d+)', t.split('Final State')[-1])]
    conv = re.findall(r'<-- CONV', t)
    dis = re.findall(r'^\s+\d+\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d\.\d+E[-+]\d+)\s+[\d.]+\s+<-- DIS', t, re.M)
    last = re.findall(r'^\s+(\d+)\s+(-?\d\.\d+E[-+]\d+)\s+(\d+\.\d+)\s+(\d+\.\d+)\s+[\d.]+\s+<-- CONV', t, re.M)
    return dict(Omega=om, spread_min=min(spreads), spread_max=max(spreads), spread_mean=float(np.mean(spreads)),
                n_dis_iter=len(dis), dis_last_delta=float(dis[-1][2]) if dis else None,
                n_wannierise_iter=int(last[-1][0]) if last else None, last_dOmega=float(last[-1][1]) if last else None)


def main():
    fs.use()
    tb = WannierTB(); fl = fine_lines()
    kk, ed, lab = [], [], []
    for d in 'xyz':
        t, e = fl[d]; kc = np.zeros((len(t), 3)); kc[:, 'xyz'.index(d)] = t
        kk.append(cart_to_crys(kc)); ed.append(e); lab += [(d, x) for x in t]
    kk = np.vstack(kk); ed = np.vstack(ed); ew = tb.eig(kk)
    dv = 1e3 * (ew[:, NOCC_W - 1] - ed[:, 67]); dc = 1e3 * (ew[:, NOCC_W] - ed[:, 68])
    sp = json.load(open(os.path.join(RUNS, 'wannier', 'spot_srsn2as2_k6.json')))
    ks = np.array(sp['k_crystal']); ews = tb.eig(ks)
    sv = 1e3 * (ews[:, NOCC_W - 1] - np.array(sp['vb'])); sc = 1e3 * (ews[:, NOCC_W] - np.array(sp['cb']))
    A = {n: json.load(open(os.path.join(RUNS, 'wannier', f'srsn2as2_{n}_analysis.json')))['validation_fine_lines_meV'] for n in ('k4', 'k6')}
    W = {n: wout(os.path.join(RUNS, 'wannier', f'srsn2as2_{n}.wout')) for n in ('k4', 'k6')}
    ref = 10.343
    fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.6), gridspec_kw=dict(width_ratios=[1, 1.25, 1]))
    ax = axs[0]
    ax.plot(1e3 * (ed[:, 67] - ref), 1e3 * (ew[:, NOCC_W - 1] - ref), 'o', ms=2, color=fs.SERIES[1], mfc='none', label='VB, fine lines')
    ax.plot(1e3 * (ed[:, 68] - ref), 1e3 * (ew[:, NOCC_W] - ref), 's', ms=2, color=fs.SERIES[3], mfc='none', label='CB, fine lines')
    ax.plot(1e3 * (np.array(sp['cb']) - ref), 1e3 * (ews[:, NOCC_W] - ref), 'D', ms=3, color=fs.INK, label='CB, spot check')
    lim = [-250, 350]; ax.plot(lim, lim, color=fs.MUTED, lw=0.8)
    ax.set_xlim(lim); ax.set_ylim(lim); ax.set_aspect('equal')
    ax.set_xlabel('direct DFT [meV]'); ax.set_ylabel('Wannier 6$^3$ [meV]'); ax.legend(fontsize=6, loc='upper left')
    ax.set_title('(a) parity (rel. 10.343 eV)', fontsize=8)
    ax = axs[1]
    mk = {'x': 'o', 'y': 's', 'z': '^'}
    for i, d in enumerate('xyz'):
        s = slice(49 * i, 49 * (i + 1)); t = fl[d][0]
        ax.plot(t, dv[s], mk[d], ms=2.2, color=fs.SERIES[1], mfc='none' if d != 'x' else fs.SERIES[1], label=f'VB, $k_{d}$')
        ax.plot(t, dc[s], mk[d], ms=2.2, color=fs.SERIES[3], mfc='none' if d != 'x' else fs.SERIES[3], label=f'CB, $k_{d}$')
    ax.axhline(0, color=fs.INK2, lw=0.6)
    ax.set_xlabel('$k$ along line through Γ [Å$^{-1}$]'); ax.set_ylabel('$E_{\\rm W}-E_{\\rm DFT}$ [meV]')
    ax.legend(fontsize=5.8, ncol=3, loc='lower center'); ax.set_ylim(-60, 60); ax.set_title('(b) 6$^3$ error along the fine lines', fontsize=8)
    ax = axs[2]
    cats = ['VB rms', 'CB rms', 'VB max', 'CB max']
    v4 = [A['k4']['VB_rms'], A['k4']['CB_rms'], A['k4']['VB_max_abs'], A['k4']['CB_max_abs']]
    v6 = [A['k6']['VB_rms'], A['k6']['CB_rms'], A['k6']['VB_max_abs'], A['k6']['CB_max_abs']]
    y = np.arange(4)
    ax.barh(y + 0.2, v4, 0.38, color=fs.SERIES[3], label='4$^3$ grid')
    ax.barh(y - 0.2, v6, 0.38, color=fs.SERIES[1], label='6$^3$ grid')
    for yy, a, b in zip(y, v4, v6):
        ax.text(a + 2, yy + 0.2, f'{a:.0f}', va='center', fontsize=6.3, color=fs.INK2); ax.text(b + 2, yy - 0.2, f'{b:.0f}', va='center', fontsize=6.3, color=fs.INK2)
    ax.set_yticks(y); ax.set_yticklabels(cats, fontsize=7); ax.invert_yaxis(); ax.set_xlim(0, 175)
    ax.set_xlabel('error vs DFT [meV]'); ax.legend(fontsize=6.3, loc='center right'); ax.set_title('(c) 4$^3$ vs 6$^3$ (147 $k$)', fontsize=8)
    fig.tight_layout(w_pad=0.5); fs.save(fig, 'T3_wannier')
    res = dict(recomputed_k6=dict(VB_rms=float(np.sqrt(np.mean(dv ** 2))), CB_rms=float(np.sqrt(np.mean(dc ** 2))),
                                  VB_max=float(np.abs(dv).max()), CB_max=float(np.abs(dc).max())),
               stored=A, wout=W, spot=dict(VB_err=sv.tolist(), CB_err=sc.tolist(), CB_err_pocket=float(sc[7]), CB_err_Gamma=float(sc[21]),
                                           VB_err_Gamma=float(sv[21]), CB_err_L=float(sc[22]), rms_CB=float(np.sqrt(np.mean(sc ** 2))),
                                           rms_VB_nearGamma=float(np.sqrt(np.mean(sv[:7] ** 2)))),
               windows=json.load(open(os.path.join(RUNS, 'wannier', 'srsn2as2_k6_windows.json'))), nR=tb.nR)
    update_results('wannier', res)
    print(json.dumps(res, indent=1, default=float)[:2500])


if __name__ == '__main__':
    main()
