"""Back side of the CCD vs depth from the OUTER surface (corrected 2026-12-14, after the user's notes: the ~3e20 cm^-3 SIMS plateau is
the polysilicon, ~1 um of poly in all, an ohmic contact that carries the front-side-applied substrate voltage; the Fe-55 10/50/90 %
depths 1.7/3.1/4.0 um count from the outer surface).

Top: the measured back-side ToF-SIMS phosphorus (data/pcc/sims_back_P_digitized.json, digitized from
docs/ccd_discovery_summary-2/figures/tofsims_back.png by src/analysis/sims_back_digitize.py), the layers it shows, the poly/Si
interface at D_STACK_UM = 1.45 um, and the doping the collection model uses in the Si (the SIMS, then the fitted e-folding tail).
Bottom: the collection probability from the H4 model (Fermi-Dirac + many-body band-gap narrowing, 135 K, ohmic poly) with the
fitted effective Auger coefficient and with the standard 2.8e-31 cm^6/s, the band from the contact's recombination velocity
(1e4 cm/s to a perfect sink), and the user's Fe-55 points. Layer boundaries inside the stack come from the SIMS on a Si-calibrated
depth axis (oxide/nitride widths +-30 %).

Run: python research/pcc_firstprinciples/fig_backside_profile.py -> research/pcc_firstprinciples/figures/backside_P_profile.png
"""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / 'src'))
from dmtargets.cce_models import D_STACK_UM, FE55_OUTER_UM, SIMS_END_UM, cce, s_ohmic, sims_doping_table   # noqa: E402
from dmtargets.paths import REPO   # noqa: E402

# reference palette (dataviz skill), validated: slots 1-3, light surface
BLUE, ORANGE, AQUA = '#257de0', '#f47230', '#00b894'
INK, INK2, GRID, COAT = '#191919', '#666666', '#e6e6e6', '#ededed'
OUT = HERE / 'figures' / 'backside_P_profile.png'
OUTER_LAYERS = 0.9            # oxides / outer ISDP poly / nitride, from the SIMS (HANDOFF 2026-11-30)


def main():
    sims = json.load(open(Path(REPO) / 'data' / 'pcc' / 'sims_back_P_digitized.json'))
    zs, Ns = np.array(sims['depth_um']), np.array(sims['P_cm3'])
    cal = json.load(open(Path(REPO) / 'data' / 'pcc' / 'cce_h4_manybody.json'))['calibration']
    z = np.linspace(0, 8, 1601); tab = sims_doping_table(cal['lam2'], z_grid=z); zo = z + D_STACK_UM
    T = 135.0
    p_fit = cce('H4', z, S_cm_s=s_ohmic(T), T=T, C_auger=cal['C_auger_eff'], table=tab)
    p_std = cce('H4', z, S_cm_s=s_ohmic(T), T=T, C_auger=2.8e-31, table=tab)
    p_lo = cce('H4', z, S_cm_s=1e12, T=T, C_auger=cal['C_auger_eff'], table=tab)
    p_hi = cce('H4', z, S_cm_s=1e4, T=T, C_auger=cal['C_auger_eff'], table=tab)

    plt.rcParams.update({'font.size': 8.5, 'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'xtick.color': INK2,
                         'ytick.color': INK2, 'font.family': 'DejaVu Sans'})
    fig, (a, b) = plt.subplots(2, 1, figsize=(7.8, 7.0), dpi=200, sharex=True, gridspec_kw=dict(height_ratios=[1.15, 1]))
    x1 = 6.0
    for ax in (a, b):
        ax.set_xlim(0, x1); ax.set_yscale('log'); ax.grid(True, which='major', color=GRID, lw=0.6); ax.set_axisbelow(True)
        for s in ('top', 'right'):
            ax.spines[s].set_visible(False)
        ax.axvspan(0, OUTER_LAYERS, color=COAT, lw=0, zorder=0)
        ax.axvspan(OUTER_LAYERS, D_STACK_UM, color=ORANGE, alpha=0.18, lw=0, zorder=0)
        ax.axvline(D_STACK_UM, color=INK2, lw=0.8, zorder=1)

    # (a) phosphorus
    y0, y1 = 1e16, 3e21
    a.set_ylim(y0, y1)
    m = zs <= SIMS_END_UM                       # the last ~0.1 um runs into the panel edge of the SIMS plot (digitizer artefact)
    a.plot(zs[m], Ns[m], color=BLUE, lw=2.0, zorder=3, label='ToF-SIMS phosphorus (measured)')
    zt = z[z >= SIMS_END_UM - D_STACK_UM]
    a.plot(zt + D_STACK_UM, np.interp(zt, tab[0], tab[1]), color=BLUE, lw=2.0, ls=(0, (4, 3)), zorder=3,
           label=f'model tail below the SIMS ({cal["lam2"]:.2f} µm per e-fold, fitted)')
    a.text(OUTER_LAYERS / 2, 2.5e16, 'oxides /\nISDP poly /\nnitride', ha='center', va='bottom', color=INK2, fontsize=7.2)
    a.text((OUTER_LAYERS + D_STACK_UM) / 2, 2.5e16, 'gettering\npoly', ha='center', va='bottom', color=INK, fontsize=7.2)
    a.text(D_STACK_UM + 0.06, 2.5e16, f'poly / Si interface, {D_STACK_UM:.2f} µm', ha='left', va='bottom', rotation=90,
           color=INK2, fontsize=7.2)
    a.text(x1 - 0.05, 1.6e21, 'crystalline Si  →  depleted bulk', ha='right', va='center', color=INK2, fontsize=7.5)
    a.annotate('≈3×10²⁰ plateau = the gettering poly: the phosphorus\nsource and the ohmic contact that carries the substrate\n'
               'voltage applied from the front (≈1 µm of poly in all)',
               xy=(1.1, 3.3e20), xytext=(1.75, 4e20), ha='left', va='bottom', color=INK, fontsize=7.4,
               arrowprops=dict(arrowstyle='-', color=ORANGE, lw=1.2))
    a.annotate('', xy=(D_STACK_UM, 1.2e19), xytext=(SIMS_END_UM, 1.2e19),
               arrowprops=dict(arrowstyle='<->', color=INK2, lw=0.8, shrinkA=0, shrinkB=0))
    a.text(SIMS_END_UM + 0.08, 1.2e19, 'P that diffused into the Si (measured to 3×10¹⁹)', ha='left', va='center',
           color=INK2, fontsize=7.2)
    a.set_ylabel('phosphorus (cm⁻³)')
    a.set_title('Back side vs depth from the outer surface: dead stack, ohmic poly, P tail in the Si, collection',
                fontsize=9, color=INK, loc='left')
    leg = a.legend(loc='upper right', bbox_to_anchor=(1.0, 0.72), frameon=False, fontsize=7.2, handlelength=2.6)
    for t in leg.get_texts():
        t.set_color(INK)

    # (b) collection
    b.set_ylim(1e-4, 1.5)
    b.fill_between(zo, np.maximum(p_lo, 1e-6), p_hi, color=AQUA, alpha=0.20, lw=0, zorder=2,
                   label='contact recombination velocity 10⁴ cm/s … perfect sink')
    b.plot(zo, p_fit, color=AQUA, lw=2.0, zorder=3,
           label=f'H4, ohmic poly (S = {s_ohmic(T):.1e} cm/s), Auger C fitted = {cal["C_auger_eff"]:.1e} cm⁶/s')
    b.plot(zo, p_std, color=AQUA, lw=1.6, ls=(0, (4, 3)), zorder=3, label='H4, standard Auger C = 2.8e-31 cm⁶/s')
    b.plot(FE55_OUTER_UM, (0.1, 0.5, 0.9), 'o', color=INK, ms=5, zorder=5, label='your Fe-55 points (1.7 / 3.1 / 4.0 µm)')
    b.text(D_STACK_UM / 2, 2e-4, 'dead:\nnothing\ncollected', ha='center', va='bottom', color=INK2, fontsize=7.2)
    b.set_ylabel('collection probability')
    b.set_xlabel('depth from the outer back surface (µm)')
    leg = b.legend(loc='lower right', frameon=False, fontsize=7.0, handlelength=2.6)
    for t in leg.get_texts():
        t.set_color(INK)
    fig.tight_layout()
    OUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT, facecolor='white')
    print(OUT)


if __name__ == '__main__':
    main()
