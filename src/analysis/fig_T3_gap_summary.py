"""T3 gap summary: gap at Gamma, minimum direct gap, indirect gap for every functional x structure we computed, vs literature.

Reads latex/figures/T3_results.json (written by the other fig_T3_*.py scripts; run them first) and literature values:
Inzani 2021 Table I (PBE+SOC 57 meV indirect, HSE06 29, HSE06+SOC 70 direct), Gibson 2015 (digitized), JHU CCD summary
(stated 21/23 meV, unpublished). TB09+SOC (expt structure, trivial ordering) from dft/SrSn2As2/runs/tb09/tb09_srsn2as2.json
(gap at Gamma, 8^3 SCF grid) and tb09_lines.json (shifted-grid line points |k| <= 0.08/A: min direct and indirect gap).
Output: latex/figures/T3_gap_summary.(pdf|png).
"""
import json
import os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from fig_T3_common import RESULTS, update_results
import figstyle as fs


TB09_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'dft', 'SrSn2As2', 'runs', 'tb09')


def tb09_gaps():
    """TB09+SOC gaps (meV): at Gamma (SCF grid), minimum direct and indirect over the shifted-grid line points."""
    g = json.load(open(os.path.join(TB09_DIR, 'tb09_srsn2as2.json')))['tb09_As_p']['gap_grid'] * 1e3
    pts = [v for k, v in json.load(open(os.path.join(TB09_DIR, 'tb09_lines.json'))).items() if k.startswith('tb09:')]
    direct = min(p['Ec'] - p['Ev'] for p in pts) * 1e3
    indirect = (min(p['Ec'] for p in pts) - max(p['Ev'] for p in pts)) * 1e3
    return g, direct, indirect


HSE_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'dft', 'SrSn2As2', 'runs', 'hse')


def tb09_sc_gap():
    """TB09+SOC with the semicore (3d-in-valence) As LDA setup, plan E6: gap at Gamma on the 8^3 grid (meV; = grid gap)."""
    d = json.load(open(os.path.join(TB09_DIR, '..', 'tb09_sc', 'tb09_srsn2as2_sc.json')))
    return d['tb09_As_p']['gap_grid'] * 1e3


def hse_gaps():
    """HSE06+SOC gaps (meV) on the 4^3 SCF grid (Gamma included): gap at Gamma, minimum direct, indirect (grid-limited)."""
    d = json.load(open(os.path.join(HSE_DIR, 'hse_grid_bands_k4.json'))); E = np.array(d['eig']); n = d['nocc'] - d['lo']
    g = json.load(open(os.path.join(HSE_DIR, 'hse_gpaw_k4.json')))['soc_gap_Gamma'] * 1e3
    return g, (E[:, n] - E[:, n - 1]).min() * 1e3, (E[:, n].min() - E[:, n - 1].max()) * 1e3


def main():
    fs.use()
    R = json.load(open(RESULTS))
    S = R['sensitivity']; F = R['functionals']['summary']; P = R['pbe_soc_relaxed']['bhz']; L = R['literature']; poc = R['pocket']
    rows = [  # label, color, marker-fill, gap_Gamma, direct_min, indirect, note
        ('r$^2$SCAN+SOC, expt $a,c,z$ (best)', fs.SERIES[0], 'full', F['gpaw_r2scan_expt_soc']['gap_Gamma'], F['gpaw_r2scan_expt_soc']['direct_min'],
         F['gpaw_r2scan_expt_soc']['indirect']),
        ('r$^2$SCAN+SOC, PBE-relaxed $z$', fs.SERIES[0], 'none', F['gpaw_r2scan_soc']['gap_Gamma'], F['gpaw_r2scan_soc']['direct_min'],
         F['gpaw_r2scan_soc']['indirect']),
        ('r$^2$SCAN no SOC, relaxed $z$ (11 $k$)', fs.SERIES[0], 'none', L['JHU']['ours_r2scan_nosoc']['gap_Gamma'], np.nan,
         L['JHU']['ours_r2scan_nosoc']['gap_on_11k']),
        ('HSE06+SOC, expt $a,c,z$ (inverted; 4$^3$ grid)', fs.ENTITY['HSE06'], 'full', *hse_gaps()),
        ('TB09+SOC, expt $a,c,z$ (trivial)', fs.ENTITY['TB09'], 'full', *tb09_gaps()),
        ('TB09+SOC, As 3d semicore (trivial; 8$^3$ grid)', fs.ENTITY['TB09'], 'none', *[tb09_sc_gap()] * 3),
        ('PBE+SOC, expt $z$ (QE)', fs.SERIES[1], 'full', S['z_expt']['gap_Gamma'], S['z_expt']['ring_direct'], S['z_expt']['indirect']),
        ('PBE+SOC, relaxed $z$ (QE)', fs.SERIES[1], 'none', P['x']['gap_Gamma_DFT'] * 1e3, P['x']['gap_min_DFT'] * 1e3, poc['pbe_pocket_minus_vbm_meV']),
        ('PBE+SOC, lattice +1.5% (QE)', fs.SERIES[1], 'none', S['latt+1.5']['gap_Gamma'], S['latt+1.5']['ring_direct'], S['latt+1.5']['indirect']),
        ('Inzani 2021 PBE+SOC', fs.ENTITY['literature'], 'full', L['Inzani']['reference']['gap_Gamma'], L['Inzani']['reference']['direct_min'], 57.0),
        ('Inzani 2021 HSE06 (no SOC)', fs.ENTITY['literature'], 'none', np.nan, np.nan, 29.0),
        ('Inzani 2021 HSE06+SOC (trivial)', fs.ENTITY['literature'], 'full', np.nan, 70.0, np.nan),
        ('Gibson 2015 mBJ+SOC (digitized)', fs.ENTITY['literature'], 'none', L['Gibson']['reference']['gap_Gamma'], np.nan,
         L['Gibson']['reference']['indirect_path']),
        ('JHU r$^2$SCAN (unpublished, unverified)', fs.INK2, 'full', L['JHU']['reference']['gap_Gamma'], 23.0, 21.0),
    ]
    fig, ax = plt.subplots(figsize=(7.0, 3.9))
    y = np.arange(len(rows))[::-1]
    for yy, (lab, c, fill, g, d, i) in zip(y, rows):
        for v, m, off in ((g, 'o', 0.18), (d, 's', 0.0), (i, 'D', -0.18)):
            if np.isfinite(v):
                ax.plot(v, yy + off, m, color=c, mfc=c if fill == 'full' else 'white', ms=5.5)
    ax.axvspan(39 - 20, 39 + 20, color=fs.SERIES[0], alpha=0.08, lw=0)
    ax.axvline(0, color=fs.INK2, lw=0.7)
    ax.set_yticks(y); ax.set_yticklabels([r[0] for r in rows], fontsize=7)
    ax.set_xlabel('energy [meV]  (negative indirect gap = semimetal)')
    for m, lab in (('o', 'gap at Γ'), ('s', 'minimum direct gap'), ('D', 'indirect gap')):
        ax.plot([], [], m, color=fs.INK2, mfc='white', label=lab)
    ax.legend(fontsize=7, loc='lower right', frameon=True, facecolor='white', edgecolor='none')
    ax.text(40, y[0] + 0.55, 'best estimate ±20 meV', fontsize=6.5, color=fs.SERIES[0], ha='center')
    ax.set_xlim(-70, 215)
    fig.tight_layout(); fs.save(fig, 'T3_gap_summary')
    update_results('gap_summary_rows', [dict(label=r[0], gap_Gamma=r[3], direct_min=r[4], indirect=r[5]) for r in rows])
    for r in rows:
        print(f'{r[0]:45s} {r[3]:7.1f} {r[4]:7.1f} {r[5]:7.1f}')


if __name__ == '__main__':
    main()
