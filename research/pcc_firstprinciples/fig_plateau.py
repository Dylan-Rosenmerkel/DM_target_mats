"""Which plateau: schematic of the back-side phosphorus profile, marking the ~3e20 cm^-3 plateau that the first-principles work
(active phosphorus, eeh Auger) is about.

Drawn from the user's description of the Rice TOF-SIMS of a DAMIC-M CCD (docs/theory/user_pcc_diffusion_round2_2026-11-18.md):
coating stack ~0.9 um; ~3e20 cm^-3 plateau; tail e-folding 0.43-0.52 um, measured down to 3e19 cm^-3; below that the Fe-55 data
need a flatter ~0.7 um/e-fold tail; collection 10/50/90 % at 1.7/3.1/4.0 um. The user placed the plateau in the crystalline Si
just after the polysilicon (2026-12-14). The raw SIMS is not in this repo, so the plateau width (0.6 um) is illustrative only.
Depth is measured below the poly/Si interface, as in src/dmtargets/cce_models.py.

Run: python research/pcc_firstprinciples/fig_plateau.py  ->  research/pcc_firstprinciples/figures/plateau_schematic.png
"""
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

# reference palette (dataviz skill), validated: slots 1-3, light surface
BLUE, ORANGE, AQUA = '#257de0', '#f47230', '#00b894'
INK, INK2, GRID, COAT = '#191919', '#666666', '#e6e6e6', '#ededed'

N_PLAT, N_KINK = 3e20, 3e19
ZP = 0.6                      # plateau width inside the Si: NOT in the description, illustrative
LAM_MEAS = (0.43, 0.52)       # measured tail e-folding range (um)
LAM1, LAM2 = 0.47, 0.70       # central measured e-fold; flatter tail needed by the Fe-55 data
COATING = 0.9                 # coating stack thickness (um)
FE55 = (1.7, 3.1, 4.0)        # user's 10/50/90 % collection depths (um)
OUT = Path(__file__).resolve().parent / 'figures' / 'plateau_schematic.png'


def main():
    plt.rcParams.update({'font.size': 8.5, 'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'xtick.color': INK2,
                         'ytick.color': INK2, 'font.family': 'DejaVu Sans'})
    fig, ax = plt.subplots(figsize=(7.8, 4.9), dpi=200)
    x0, x1, y0, y1 = -1.15, 6.0, 1e16, 1.2e22
    ax.set_xlim(x0, x1); ax.set_yscale('log'); ax.set_ylim(y0, y1)
    ax.grid(True, which='major', color=GRID, lw=0.6); ax.set_axisbelow(True)
    for s in ('top', 'right'):
        ax.spines[s].set_visible(False)

    # coating stack and the poly/Si interface
    ax.axvspan(-COATING, 0.0, color=COAT, lw=0, zorder=0)
    ax.axvline(0.0, color=INK2, lw=0.8, zorder=1)
    ax.text(-COATING / 2, 2.2e16, 'coating stack\n≈0.9 µm,\nends in the\nP-doped poly', ha='center', va='bottom',
            color=INK2, fontsize=7.5)
    ax.text(-0.06, 1.5e18, 'poly / Si interface', ha='right', va='center', rotation=90, color=INK2, fontsize=7.5)
    ax.text(5.95, 2.2e16, 'crystalline Si  →  depleted bulk', ha='right', va='bottom', color=INK2, fontsize=7.5)

    # partial-collection layer from the user's Fe-55 analysis
    ax.axvspan(FE55[0], FE55[2], color=AQUA, alpha=0.10, lw=0, zorder=0)
    for z, lab in zip(FE55, ('10 %', '50 %', '90 %')):
        ax.plot([z, z], [y0, 5e16], color=AQUA, lw=2.0, solid_capstyle='butt', zorder=2)
        ax.text(z, 5.6e16, lab, ha='center', va='bottom', color=INK, fontsize=7)
    ax.text(np.mean(FE55[::2]), 1.25e17, 'partial charge collection\n(your Fe-55: 1.7 / 3.1 / 4.0 µm)', ha='center',
            va='bottom', color=INK, fontsize=7.5)

    # measured part: plateau + tail (band = 0.43-0.52 um e-folding), down to 3e19
    zk = {l: ZP + l * np.log(N_PLAT / N_KINK) for l in (*LAM_MEAS, LAM1)}
    z = np.linspace(ZP, zk[LAM_MEAS[1]], 200)
    lo = np.maximum(N_PLAT * np.exp(-(z - ZP) / LAM_MEAS[0]), N_KINK)
    hi = np.maximum(N_PLAT * np.exp(-(z - ZP) / LAM_MEAS[1]), N_KINK)
    ax.fill_between(z, lo, hi, color=BLUE, alpha=0.18, lw=0, zorder=2)
    zt = np.linspace(ZP, zk[LAM1], 100)
    ax.plot(np.r_[0.0, zt], np.r_[N_PLAT, N_PLAT * np.exp(-(zt - ZP) / LAM1)], color=BLUE, lw=2.0, zorder=3,
            label='SIMS as described: plateau, then tail (0.43–0.52 µm per e-fold)')
    # inferred flatter tail below 3e19
    zd = np.linspace(zk[LAM1], x1, 200)
    ax.plot(zd, N_KINK * np.exp(-(zd - zk[LAM1]) / LAM2), color=BLUE, lw=2.0, ls=(0, (4, 3)), zorder=3,
            label='below the SIMS: flatter tail (≈0.7 µm per e-fold) the Fe-55 data need')

    # A: the plateau the first-principles work is about
    ax.fill_between([0.0, ZP], 2.0e20, 4.6e20, color=ORANGE, alpha=0.30, lw=0, zorder=2)
    ax.annotate('A: the plateau I mean\n≈3×10²⁰ P cm⁻³ in crystalline Si, just below the poly\n'
                '(width drawn 0.6 µm, illustrative)\ncomputing here: active fraction of P, Auger C at 135 K',
                xy=(ZP * 0.6, 4.6e20), xytext=(0.85, 7.5e20), ha='left', va='bottom', color=INK, fontsize=7.5,
                arrowprops=dict(arrowstyle='-', color=ORANGE, lw=1.2))

    # B: the other possible reading, the deep end of the SIMS
    ax.plot([zk[LAM1]], [N_KINK], 'o', ms=9, mfc='none', mec=INK2, mew=1.0, zorder=4)
    ax.annotate('B (other reading?): the deep end of the SIMS,\n≈3×10¹⁹, where the tail must flatten',
                xy=(zk[LAM1] + 0.08, N_KINK * 1.05), xytext=(2.25, 3.2e19), ha='left', va='center', color=INK2,
                fontsize=7.5, arrowprops=dict(arrowstyle='-', color=INK2, lw=0.8))

    ax.set_xlabel('depth below the poly/Si interface (µm)')
    ax.set_ylabel('phosphorus concentration (cm⁻³)')
    ax.set_title('Which plateau: back-side phosphorus profile (schematic of the Rice TOF-SIMS description)', fontsize=9,
                 color=INK, loc='left')
    leg = ax.legend(loc='upper right', bbox_to_anchor=(1.0, 0.765), frameon=False, fontsize=7.2, handlelength=2.6)
    for t in leg.get_texts():
        t.set_color(INK)
    fig.tight_layout()
    OUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT, facecolor='white')
    print(OUT)


if __name__ == '__main__':
    main()
