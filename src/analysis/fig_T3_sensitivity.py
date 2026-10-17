"""T3 structure sensitivity of the PBE+SOC band edges (QE, 80 Ry, 6^3 SCF, diagnostic k list of sensitivity.py).

Variants: isotropic lattice scaling -1.0 %, 0, +1.5 % (relaxed z) and internal coordinates (relaxed, experimental, initial guess)
at the experimental lattice. Inputs: runs/sensitivity/sen_*_{scf,diag}.out. Output: latex/figures/T3_sensitivity.(pdf|png);
numbers -> T3_results.json ['sensitivity'].
"""
import os, re, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from fig_T3_common import RUNS, Q, update_results
import figstyle as fs

V = {'latt-1.0': ('lattm10', -1.0), 'base': ('base_k6', 0.0), 'latt+1.5': ('lattp15', 1.5), 'z_expt': ('z_expt', 0.0), 'z_initial': ('z_initial', 0.0)}


def analyse(tag):
    k, e = Q.read_pw_bands(os.path.join(RUNS, 'sensitivity', f'sen_{tag}_diag.out'))
    vb, cb = e[:, 67], e[:, 68]; vbm = vb[:6].max()
    t = open(os.path.join(RUNS, 'sensitivity', f'sen_{tag}_scf.out')).read()
    E = float(re.findall(r'!\s+total energy\s+=\s+(-?\d+\.\d+)', t)[-1])
    r = dict(gap_Gamma=1e3 * (cb[0] - vb[0]), ring_direct=1e3 * np.min(cb[:6] - vb[:6]), CB_Gamma=1e3 * (cb[0] - vbm),
             CB_L=1e3 * (cb[13] - vbm), CB_Lline_min=1e3 * (cb[6:11].min() - vbm), CB_pocket=1e3 * (min(cb[11], cb[12]) - vbm),
             vbm_kx=[0.0, 0.03, 0.045, 0.055, 0.065, 0.08][int(np.argmax(vb[:6]))], E_tot=E,
             kramers_max_split_meV=float(1e3 * max(np.abs(e[:, 0::2] - e[:, 1::2]).max(), 0)))
    r['indirect'] = min(r['CB_Gamma'], r['CB_L'], r['CB_pocket'], r['CB_Lline_min'], r['ring_direct'])
    r['inverted'] = True
    return r


def main():
    fs.use()
    R = {n: analyse(t) for n, (t, _) in V.items()}
    lat = ['latt-1.0', 'base', 'latt+1.5']; s = np.array([V[n][1] for n in lat])
    E = np.array([R[n]['E_tot'] for n in lat]); Er = 1e3 * (E - E[1])
    c = np.polyfit(s, Er, 2); s_min = -c[1] / (2 * c[0])
    fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.7), gridspec_kw=dict(width_ratios=[1.25, 0.8, 1.1]))
    ax = axs[0]
    qs = [('gap_Gamma', 'gap at Γ', 'o', '-'), ('ring_direct', 'ring direct gap', 's', '--'), ('CB_L', 'CB(L)$-$VBM', '^', '-.'),
          ('CB_pocket', 'CB(pocket)$-$VBM = indirect gap', 'D', '-')]
    cols = [fs.SERIES[1], fs.SERIES[3], fs.SERIES[4], fs.INK]
    for (key, lab, m, ls), col in zip(qs, cols):
        y = [R[n][key] for n in lat]
        ax.plot(s, y, marker=m, ls=ls, color=col, label=lab, ms=4.5 if m != '*' else 7)
        sl = np.polyfit(s, y, 1)[0]
        R.setdefault('_slopes', {})[key] = float(sl)
    ax.plot([1.5], [57], 'P', color=fs.ENTITY['literature'], ms=7, label='Inzani 2021 PBE+SOC (PBE lattice)')
    ax.axhline(0, color=fs.INK2, lw=0.6)
    ax.set_xlabel('isotropic lattice strain vs experiment [%]'); ax.set_ylabel('energy [meV]')
    ax.set_title('(a) PBE+SOC band edges vs lattice', fontsize=8); ax.legend(fontsize=5.6, loc='upper center', ncol=2)
    ax.set_ylim(-80, 470); ax.set_yticks([-50, 0, 50, 100, 150, 200, 250])
    ax = axs[1]
    ss = np.linspace(-1.3, 2.2, 100)
    ax.plot(s, Er, 'o', color=fs.SERIES[1], label='PBE+SOC $E_{\\rm tot}$ ($6^3$)')
    ax.plot(ss, np.polyval(c, ss), '-', color=fs.SERIES[1], lw=1)
    ax.axvline(s_min, color=fs.INK2, ls=':', lw=0.8); ax.text(s_min + 0.05, max(Er) * 0.8, f'min {s_min:+.2f}%', fontsize=6.5, color=fs.INK2)
    ax.set_xlabel('lattice strain [%]'); ax.set_ylabel('$E-E_{\\rm expt}$ [mRy/cell]'); ax.set_title('(b) PBE equilibrium lattice', fontsize=8)
    ax.legend(fontsize=6, loc='upper center')
    ax = axs[2]
    zv = [('base', 'relaxed $z$'), ('z_expt', 'expt $z$'), ('z_initial', 'initial $z$')]
    keys = ['gap_Gamma', 'ring_direct', 'CB_L', 'CB_pocket', 'CB_Gamma', 'indirect']
    labs = ['Γ gap', 'ring', 'L', 'pocket', 'CB(Γ)', 'indirect']
    x = np.arange(len(keys)); w = 0.26
    for j, ((n, lab), col) in enumerate(zip(zv, [fs.SERIES[1], fs.INK, fs.MUTED])):
        ax.bar(x + (j - 1) * w, [R[n][k] for k in keys], w, color=col, label=lab)
    ax.set_xticks(x); ax.set_xticklabels(labs, fontsize=6.8, rotation=30); ax.axhline(0, color=fs.INK2, lw=0.6)
    ax.set_ylabel('energy [meV]'); ax.set_title('(c) internal coordinates (expt lattice)', fontsize=8); ax.legend(fontsize=6)
    fig.tight_layout(w_pad=0.5); fs.save(fig, 'T3_sensitivity')
    R['_Etot_fit'] = dict(coef_mRy=c.tolist(), strain_min_percent=float(s_min), curvature=float(c[0]))
    update_results('sensitivity', R)
    print(json.dumps(R, indent=1, default=float))


if __name__ == '__main__':
    main()
