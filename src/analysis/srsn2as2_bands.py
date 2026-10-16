"""Analyse SrSn2As2 PBE(+SOC) bands: gap, location, Dirac-fit of v_F along x, y, z through Gamma.

Inputs (dft/SrSn2As2/runs/): fine_soc.out, fine_soc_t.npy, [bands_soc.out, bands_soc_kx.npy, bands_soc_labels.json,
bands_nosoc.out, scf_nosoc.out]. Outputs: data/calculations/srsn2as2_dirac.json, latex/figures/srsn2as2_*.png
"""
import os, sys, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'src'))
from dmtargets import qe_tools as Q

RUNS = os.environ.get('RUNS', os.path.join(ROOT, 'dft', 'SrSn2As2', 'runs'))
FIG = os.path.join(ROOT, 'latex', 'figures')
NOCC_SOC = 68
PAL = ['#2a78d6', '#eb6834', '#1baf7a', '#eda100', '#e87ba4', '#008300', '#6250d6', '#e34948']
plt.rcParams.update({'font.size': 10, 'axes.grid': True, 'grid.color': '#e4e3df', 'axes.spines.top': False,
                     'axes.spines.right': False, 'savefig.dpi': 160, 'lines.linewidth': 1.6})


def fine_lines():
    k, e = Q.read_pw_bands(os.path.join(RUNS, 'fine_soc.out'))
    t = np.load(os.path.join(RUNS, 'fine_soc_t.npy'))
    n = len(t); out = {}
    for i, d in enumerate('xyz'):
        out[d] = (t, e[i * n:(i + 1) * n])
    return out


def main():
    res = {}
    lines = fine_lines()
    fig, axs = plt.subplots(1, 3, figsize=(10, 3.6), sharey=True)
    for ax, d in zip(axs, 'xyz'):
        t, e = lines[d]
        ev, ec = e[:, NOCC_SOC - 1], e[:, NOCC_SOC]
        mid = 0.5 * (ev.max() + ec.min())
        fits = {str(kf): {k: (float(v) if not isinstance(v, bool) else v) for k, v in Q.fit_bhz(t, ev, ec, kfit=kf).items()}
                for kf in [0.06, 0.08, 0.12]}
        res[d] = {'gap_min_direct_eV': float(np.min(ec - ev)), 'k_at_min': float(abs(t[np.argmin(ec - ev)])),
                  'vbm_line_eV': float(ev.max()), 'cbm_line_eV': float(ec.min()),
                  'm_VB_Gamma': float(Q.parabola_mass(t, ev, 0.03)), 'm_CB_Gamma': float(Q.parabola_mass(t, ec, 0.03)),
                  'bhz': fits}
        for b in range(NOCC_SOC - 4, NOCC_SOC + 4):
            ax.plot(t, e[:, b] - mid, color=PAL[0] if b < NOCC_SOC else PAL[1], lw=1.4)
        f = fits['0.08']; tt = np.linspace(t.min(), t.max(), 400)
        lo, hi = Q.bhz_model(tt, f['C'], f['D'], f['M'], f['B'], f['A_eVA'])
        ax.plot(tt, lo - mid, '--', color=PAL[6], lw=1); ax.plot(tt, hi - mid, '--', color=PAL[6], lw=1)
        ax.set_title(f"k$_{d}$: A = {f['A_eVA']:.2f} eV Å (v = {f['v_c']:.1e} c)", fontsize=9, loc='left')
        ax.set_xlabel(f'$k_{d}$ [Å$^{{-1}}$] through Γ')
    axs[0].set_ylabel('E − E$_{mid}$ [eV]'); axs[0].set_ylim(-0.4, 0.45)
    fig.text(0.01, 0.01, 'solid: PBE+SOC (blue VB, orange CB); dashed: inverted-band (BHZ) fit, |k| ≤ 0.08 Å⁻¹', fontsize=7, color='#52514e')
    fig.tight_layout(rect=(0, 0.04, 1, 1)); fig.savefig(os.path.join(FIG, 'srsn2as2_fine_lines.png'))

    for tag, nocc in [('bands_soc', NOCC_SOC), ('bands_nosoc', NOCC_SOC // 2)]:
        f = os.path.join(RUNS, tag + '.out')
        if not os.path.exists(f) or 'JOB DONE' not in open(f).read():
            continue
        k, e = Q.read_pw_bands(f)
        x = np.load(os.path.join(RUNS, tag + '_kx.npy')); lab = json.load(open(os.path.join(RUNS, tag + '_labels.json')))
        g = Q.gap_info(e, nocc)
        res[tag] = {k2: (float(v) if not isinstance(v, (int, np.integer)) else int(v)) for k2, v in g.items()}
        res[tag]['x_vbm'] = float(x[g['k_vbm']]); res[tag]['x_cbm'] = float(x[g['k_cbm']])
        fig, ax = plt.subplots(figsize=(7, 4.2))
        ref = g['vbm']
        for b in range(e.shape[1]):
            ax.plot(x, e[:, b] - ref, color=PAL[0] if b < nocc else PAL[1], lw=1.1)
        ticks = sorted({round(p, 6): n for p, n in lab}.items())
        ax.set_xticks([p for p, _ in ticks]); ax.set_xticklabels([n.replace('G', 'Γ') for _, n in ticks])
        for p, _ in ticks:
            ax.axvline(p, color='#c3c2b7', lw=0.6)
        ax.axhline(0, color='#52514e', lw=0.6, ls=':')
        ax.set_ylim(-2, 2); ax.set_xlim(x.min(), x.max()); ax.set_ylabel('E − E$_{VBM}$ [eV]')
        ax.set_title(f"SrSn$_2$As$_2$ PBE{'+SOC' if 'nosoc' not in tag else ' (no SOC)'}: "
                     f"indirect gap {1e3*g['indirect']:.0f} meV, direct {1e3*g['direct']:.0f} meV", fontsize=9, loc='left')
        fig.tight_layout(); fig.savefig(os.path.join(FIG, f'srsn2as2_{tag}.png'))
    json.dump(res, open(os.path.join(ROOT, 'data', 'calculations', 'srsn2as2_dirac.json'), 'w'), indent=1)
    print(json.dumps(res, indent=1)[:3000])


if __name__ == '__main__':
    main()
