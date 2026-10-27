"""All SrCd2Sb2 band gaps computed in this project, one figure: gap per method, at the two structures (quoted lattice with PBE-relaxed
or r2SCAN-relaxed internal coordinates), with and without spin-orbit coupling, against the measured optical gap.
Data: dft/SrCd2Sb2/runs/srcd2sb2_gap_summary_structures.json (PBE, r2SCAN path minima; TB09 8x8x16 grid; HSE06 4x4x2 grid and its
dispersion-corrected estimate), the TB09 response ground state of the dmchain package (6x6x4, no SOC) and the TB09 semicore run
(data/benchmarks/semicore_levels.json), JHU r2SCAN (CCD summary plot) and the measured optical gap (Chem. Eng. J. 2021).
Output: latex/figures/srcd2sb2_gaps.pdf/.png
"""
import json, os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
S = json.load(open(os.path.join(ROOT, 'dft', 'SrCd2Sb2', 'runs', 'srcd2sb2_gap_summary_structures.json')))
sc = json.load(open(os.path.join(ROOT, 'data', 'benchmarks', 'semicore_levels.json')))['SrCd2Sb2']
pz, rz = S['pbe_z'], S['r2scan_z']
BLUE, ORANGE, INK, MUTED, GRID, GREEN = '#2a78d6', '#eb6834', '#222222', '#6b6b6b', '#e4e4e0', '#1baf7a'

# (label, PBE-z value, r2SCAN-z value) in meV; None = not computed at that structure
rows = [('PBE, no SOC', pz['pbe_nosoc'], rz['pbe_nosoc']),
        ('PBE + SOC', pz['pbe_soc'], rz['pbe_soc']),
        ('r$^2$SCAN, no SOC', pz['r2scan_nosoc'], rz['r2scan_nosoc']),
        ('r$^2$SCAN + SOC', pz['r2scan_soc'], rz['r2scan_soc']),
        ('r$^2$SCAN + SOC, direct', pz['r2scan_direct'], rz['r2scan_direct']),
        ('TB09, no SOC (response run)', None, 656.0),
        ('TB09, no SOC (semicore setups)', None, 1e3 * sc['tb09_gap_eV']),
        ('TB09 + SOC', pz['tb09_soc'], rz['tb09_soc']),
        ('HSE06 + SOC, 4x4x2 grid', pz['hse_grid'], rz['hse_grid']),
        ('HSE06 + SOC, estimate', pz['hse_est'], rz['hse_est'])]

plt.rcParams.update({'font.size': 9, 'axes.edgecolor': MUTED, 'xtick.color': MUTED, 'ytick.color': INK,
                     'axes.spines.top': False, 'axes.spines.right': False})
fig, ax = plt.subplots(figsize=(7.2, 4.4))
n = len(rows)
for i, (lab, vp, vr) in enumerate(rows[::-1]):
    y = i
    if vp is not None and vr is not None:
        ax.plot([vp, vr], [y, y], color=GRID, lw=3, zorder=1)
    if vp is not None:
        ax.plot(vp, y, 'o', ms=7, mfc='white', mec=ORANGE, mew=2, zorder=3, label='PBE-relaxed $z$' if i == n - 1 else None)
        ax.annotate(f'{vp:.0f}', (vp, y), xytext=(0, 7), textcoords='offset points', ha='center', fontsize=7, color=MUTED)
    if vr is not None:
        ax.plot(vr, y, 'o', ms=7, color=BLUE, mec='white', mew=1, zorder=4, label='r$^2$SCAN-relaxed $z$ (best)' if i == n - 1 else None)
        ax.annotate(f'{vr:.0f}', (vr, y), xytext=(0, -11), textcoords='offset points', ha='center', fontsize=7, color=INK)
ax.axvline(630, color=GREEN, lw=2, zorder=2)
ax.text(632, n - 0.45, 'measured 630 (optical)', color=INK, fontsize=7.5, va='top')
ax.axvspan(556, 603, color=GRID, alpha=0.6, zorder=0)
ax.text(579, -0.85, 'JHU r$^2$SCAN\n556 / 603 direct', color=MUTED, fontsize=7, ha='center', va='bottom')
ax.axvline(0, color=MUTED, lw=0.8)
ax.set_yticks(range(n)); ax.set_yticklabels([r[0] for r in rows[::-1]])
ax.set_ylim(-1, n - 0.3); ax.set_xlim(-260, 720)
ax.set_xlabel('band gap (meV); negative = band overlap (semimetal)')
ax.grid(axis='x', color=GRID, lw=0.6); ax.set_axisbelow(True)
ax.tick_params(axis='y', length=0)
ax.legend(frameon=False, fontsize=7.5, loc='lower left')
ax.set_title('SrCd$_2$Sb$_2$ band gaps, all calculations (quoted lattice a = 4.704, c = 7.822 Å)', fontsize=9, loc='left', color=INK)
fig.tight_layout()
fig.savefig(os.path.join(ROOT, 'latex', 'figures', 'srcd2sb2_gaps.pdf'))
fig.savefig(os.path.join(ROOT, 'latex', 'figures', 'srcd2sb2_gaps.png'), dpi=160)
