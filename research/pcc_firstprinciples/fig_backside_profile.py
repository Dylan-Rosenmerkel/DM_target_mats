"""Back-side phosphorus profile, corrected 2026-12-14: the ~3e20 cm^-3 SIMS plateau is the inner in-situ-doped polysilicon (the
phosphorus source and the contact); the crystalline Si holds only the phosphorus that diffused in from it (no plateau in the Si).

Drawn from the user's descriptions:
- Back-side stack, outside in: oxides / ISDP poly / nitride / ISDP poly gettering layer directly on the Si
  (docs/theory/first_principles_directions_2026-11-26.md); the coating stack is ~0.9 um.
- Rice TOF-SIMS: ~3e20 plateau (= the inner poly), then the tail in Si with e-folding 0.43-0.52 um, measured down to 3e19; below
  that the Fe-55 data need a flatter ~0.7 um/e-fold tail; collection 10/50/90 % at 1.7/3.1/4.0 um
  (docs/theory/user_pcc_diffusion_round2_2026-11-18.md).
The raw SIMS and the layer thicknesses are not in this repo, so the widths of the layers inside the stack are illustrative.
Depth is measured below the poly/Si interface, as in src/dmtargets/cce_models.py.

Run: python research/pcc_firstprinciples/fig_backside_profile.py -> research/pcc_firstprinciples/figures/backside_P_profile.png
"""
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

# reference palette (dataviz skill), validated: slots 1-3, light surface
BLUE, ORANGE, AQUA = '#257de0', '#f47230', '#00b894'
INK, INK2, GRID, COAT = '#191919', '#666666', '#e6e6e6', '#ededed'

N_S, N_KINK = 3e20, 3e19      # SIMS plateau (poly) = concentration at the Si side of the interface; end of the measured tail
LAM_MEAS = (0.43, 0.52)       # measured tail e-folding range in the Si (um)
LAM1, LAM2 = 0.47, 0.70       # central measured e-fold; flatter tail needed by the Fe-55 data
COATING = 0.9                 # whole coating stack (um)
W_POLY = 0.3                  # inner poly thickness: NOT known here, illustrative
FE55 = (1.7, 3.1, 4.0)        # user's 10/50/90 % collection depths (um)
OUT = Path(__file__).resolve().parent / 'figures' / 'backside_P_profile.png'


def main():
    plt.rcParams.update({'font.size': 8.5, 'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'xtick.color': INK2,
                         'ytick.color': INK2, 'font.family': 'DejaVu Sans'})
    fig, ax = plt.subplots(figsize=(7.8, 4.9), dpi=200)
    x0, x1, y0, y1 = -1.15, 6.0, 1e16, 1.2e22
    ax.set_xlim(x0, x1); ax.set_yscale('log'); ax.set_ylim(y0, y1)
    ax.grid(True, which='major', color=GRID, lw=0.6); ax.set_axisbelow(True)
    for s in ('top', 'right'):
        ax.spines[s].set_visible(False)

    # the stack: outer layers, then the inner P-doped poly (the SIMS plateau), then the Si
    ax.axvspan(-COATING, -W_POLY, color=COAT, lw=0, zorder=0)
    ax.axvspan(-W_POLY, 0.0, color=ORANGE, alpha=0.22, lw=0, zorder=0)
    ax.axvline(0.0, color=INK2, lw=0.8, zorder=1)
    ax.text(-(COATING + W_POLY) / 2, 2.2e16, 'outer layers:\noxides /\nISDP poly /\nnitride', ha='center', va='bottom',
            color=INK2, fontsize=7.2)
    ax.text(-W_POLY / 2, 2.2e16, 'inner\nISDP\npoly', ha='center', va='bottom', color=INK, fontsize=7.2)
    ax.text(-COATING / 2, 6.5e21, 'coating stack\n≈0.9 µm', ha='center', va='center', color=INK2, fontsize=7)
    ax.text(-COATING / 2, 1.2e18, 'layer widths\nin the stack\nillustrative', ha='center', va='center', color=INK2, fontsize=6.8)
    ax.text(0.06, 3e17, 'poly / Si interface', ha='left', va='center', rotation=90, color=INK2, fontsize=7.5)
    ax.text(5.95, 2.2e16, 'crystalline Si  →  depleted bulk', ha='right', va='bottom', color=INK2, fontsize=7.5)

    # partial-collection layer from the user's Fe-55 analysis
    ax.axvspan(FE55[0], FE55[2], color=AQUA, alpha=0.10, lw=0, zorder=0)
    for zz, lab in zip(FE55, ('10 %', '50 %', '90 %')):
        ax.plot([zz, zz], [y0, 5e16], color=AQUA, lw=2.0, solid_capstyle='butt', zorder=2)
        ax.text(zz, 5.6e16, lab, ha='center', va='bottom', color=INK, fontsize=7)
    ax.text(np.mean(FE55[::2]), 1.25e17, 'partial charge collection\n(your Fe-55: 1.7 / 3.1 / 4.0 µm)', ha='center',
            va='bottom', color=INK, fontsize=7.5)

    # SIMS as described: the poly plateau, then the diffusion tail in the Si (band = 0.43-0.52 um e-folding) down to 3e19
    zk = {l: l * np.log(N_S / N_KINK) for l in (*LAM_MEAS, LAM1)}
    z = np.linspace(0.0, zk[LAM_MEAS[1]], 200)
    lo = np.maximum(N_S * np.exp(-z / LAM_MEAS[0]), N_KINK)
    hi = np.maximum(N_S * np.exp(-z / LAM_MEAS[1]), N_KINK)
    ax.fill_between(z, lo, hi, color=BLUE, alpha=0.18, lw=0, zorder=2)
    zt = np.linspace(0.0, zk[LAM1], 100)
    ax.plot(np.r_[-W_POLY, zt], np.r_[N_S, N_S * np.exp(-zt / LAM1)], color=BLUE, lw=2.0, zorder=3,
            label='SIMS: poly plateau, then the Si diffusion tail (0.43–0.52 µm per e-fold)')
    zd = np.linspace(zk[LAM1], x1, 200)
    ax.plot(zd, N_KINK * np.exp(-(zd - zk[LAM1]) / LAM2), color=BLUE, lw=2.0, ls=(0, (4, 3)), zorder=3,
            label='below the SIMS: ≈0.7 µm per e-fold tail the Fe-55 data need')

    ax.annotate('the ≈3×10²⁰ SIMS plateau = the inner P-doped poly\n(phosphorus source and contact; enters the '
                'model as\nthe surface recombination velocity S at the interface)',
                xy=(-W_POLY / 2, 3.6e20), xytext=(0.35, 1.6e21), ha='left', va='bottom', color=INK, fontsize=7.5,
                arrowprops=dict(arrowstyle='-', color=ORANGE, lw=1.2))
    # the only Si with P above 1e20: the first ~lam1 ln 3 of the tail
    z1e20 = LAM1 * np.log(N_S / 1e20)
    ax.annotate('', xy=(0.0, 1.9e20), xytext=(z1e20, 1.9e20),
                arrowprops=dict(arrowstyle='<->', color=INK2, lw=0.8, shrinkA=0, shrinkB=0))
    ax.text(z1e20 + 0.08, 1.9e20, f'Si with P > 10²⁰: only the first ≈{z1e20:.1f} µm', ha='left',
            va='center', color=INK2, fontsize=7.2)

    ax.set_xlabel('depth below the poly/Si interface (µm)')
    ax.set_ylabel('phosphorus concentration (cm⁻³)')
    ax.set_title('Back-side phosphorus profile: the 3×10²⁰ plateau is the poly, the Si holds only the diffusion tail',
                 fontsize=9, color=INK, loc='left')
    leg = ax.legend(loc='upper right', bbox_to_anchor=(1.0, 0.60), frameon=False, fontsize=7.2, handlelength=2.6)
    for t in leg.get_texts():
        t.set_color(INK)
    fig.tight_layout()
    OUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT, facecolor='white')
    print(OUT)


if __name__ == '__main__':
    main()
