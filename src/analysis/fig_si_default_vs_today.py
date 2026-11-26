"""Si DM-electron limits: CCDarkSens default vs the treatment built on 2026-11-25/26 (1 kg-yr, 90 % CL).

Curves (per panel: analysis x mediator):
  default   : CCDarkSens as shipped - p100K yield, shipped pattern-efficiency table (A 803, b 6.5e-4), default n_e counting
              (sum over accepted labels), no PCC                               -> cpp_scan_Si_<med>_<an>_p100K_v2026-11-25.json
  today     : migration counting (patch 0007) + the user's measured diffusion (A 185, b 1.40e-3; acceptance from the CCDarkSens
              efficiency MC), p100K yield, no PCC                              -> cpp_scan_Si_<med>_<an>_p100K_mig_effmeas.json
  + 210Pb   : today + back-surface 210Pb PCC (DAMIC-SNOLAB 56 nBq/cm2, user's physics collection profile, NO surface floor:
              the worst case)                                                  -> cpp_scan_Si_<med>_<an>_pcc_phys_mig_effmeas.json
              shaded between 'today' and '+210Pb': the unknown back-surface collection (>= 3 % makes PCC negligible, 0 % = curve).
  yield band: near-threshold Si yield uncertainty, as the ratio of the migration-mode limits with the Lewis 2025 and bulk-cascade
              tables to p100K (shipped acceptance), applied to 'today'; shown where those scans exist (queue 34).
Output: latex/figures/si_default_vs_today.{pdf,png}; ratios printed and saved to data/benchmarks/si_default_vs_today.json.
"""
import json, os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
INT = os.path.join(R, 'data', 'benchmarks', 'integration')
BLUE, ORANGE, AQUA, INK, INK2, GRID = '#257de0', '#f47230', '#00b894', '#191919', '#666666', '#e4e4e0'
plt.rcParams.update({'font.size': 8, 'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False,
                     'axes.edgecolor': INK2, 'xtick.color': INK2, 'ytick.color': INK2, 'axes.labelcolor': INK})


def load(name):
    f = os.path.join(INT, f'cpp_scan_{name}.json')
    if not os.path.exists(f):
        return None
    r = json.load(open(f))['result']
    m, s = np.array(r['mchi_MeV']), np.array(r['sigma_UL_cm2'])
    s = np.where((s < 0.99e-26) & np.isfinite(s), s, np.nan)
    return m, s


out = {}
fig, axes = plt.subplots(2, 2, figsize=(7.2, 6.0), sharex=True)
for i, (an, an_lab) in enumerate((('pattern', 'projection, $n_e$ = 1-5, low dark current'), ('ne20', '$n_e$ = 1-20, 36.5 e$^-$/pix/yr'))):
    for j, med in enumerate(('heavy', 'light')):
        ax = axes[i, j]
        d, t, p = load(f'Si_{med}_{an}_p100K_v2026-11-25'), load(f'Si_{med}_{an}_p100K_mig_effmeas'), load(f'Si_{med}_{an}_pcc_phys_mig_effmeas')
        m = d[0]
        # yield band (ratio transfer), where the migration-mode yield scans exist
        base, lew, bulk = load(f'Si_{med}_{an}_p100K_mig'), load(f'Si_{med}_{an}_lewis2025_mig'), load(f'Si_{med}_{an}_bulkcascade_mig')
        if base is not None and lew is not None and bulk is not None:
            hi = np.nanmax(np.vstack([lew[1] / base[1], bulk[1] / base[1], np.ones_like(m)]), axis=0)
            ax.fill_between(m, t[1], t[1] * hi, color=AQUA, alpha=0.25, lw=0, label='Si yield uncertainty (Lewis / bulk model)')
        ax.fill_between(m, t[1], p[1], color=ORANGE, alpha=0.18, lw=0)
        ax.loglog(m, d[1], color=INK2, lw=1.6, ls='--', label='CCDarkSens default')
        ax.loglog(m, t[1], color=BLUE, lw=2.0, label='today: migration + measured diffusion')
        ax.loglog(m, p[1], color=ORANGE, lw=2.0, label='today + $^{210}$Pb PCC (0 % surface collection)')
        ax.set_title(f'{med} mediator, {an_lab}', fontsize=7.5, loc='left', color=INK)
        ax.grid(color=GRID, lw=0.5); ax.set_xlim(0.3, 1000)
        lo = np.nanmin(np.concatenate([d[1], t[1], p[1]])); ax.set_ylim(lo / 4, lo * 1e7)   # zoom on the region where the curves differ
        ok = (m > 0.3) & np.isfinite(d[1]) & np.isfinite(t[1]) & np.isfinite(p[1])
        out[f'{med}_{an}'] = dict(today_over_default_median=float(np.median(t[1][ok] / d[1][ok])),
                                  today_pcc_over_default_median=float(np.median(p[1][ok] / d[1][ok])),
                                  today_pcc_over_default_max=float(np.max(p[1][ok] / d[1][ok])))
        print(f'{med:5s} {an:7s}: today/default median x{out[f"{med}_{an}"]["today_over_default_median"]:.2f}; '
              f'with 210Pb x{out[f"{med}_{an}"]["today_pcc_over_default_median"]:.2f} (max x{out[f"{med}_{an}"]["today_pcc_over_default_max"]:.1f})')
for ax in axes[1]:
    ax.set_xlabel(r'DM mass $m_\chi$ (MeV)')
for ax in axes[:, 0]:
    ax.set_ylabel(r'$\bar\sigma_e$ 90% CL, 1 kg yr (cm$^2$)')
h, l = axes[0, 0].get_legend_handles_labels()
fig.legend(h, l, loc='lower center', ncol=2, fontsize=7, bbox_to_anchor=(0.5, -0.01))
fig.suptitle('Si projections: CCDarkSens default vs the 2026-11-26 detector model', fontsize=9, x=0.02, ha='left', color=INK)
fig.tight_layout(rect=(0, 0.07, 1, 0.97))
fig.savefig(os.path.join(R, 'latex', 'figures', 'si_default_vs_today.pdf'))
fig.savefig(os.path.join(R, 'latex', 'figures', 'si_default_vs_today.png'), dpi=170)
json.dump(out, open(os.path.join(R, 'data', 'benchmarks', 'si_default_vs_today.json'), 'w'), indent=1)

# companion: every curve as a ratio to the CCDarkSens default (> 1 = weaker limit than the default claims)
fig, axes = plt.subplots(2, 2, figsize=(7.2, 5.4), sharex=True, sharey=True)
for i, (an, an_lab) in enumerate((('pattern', 'projection, $n_e$ = 1-5'), ('ne20', '$n_e$ = 1-20'))):
    for j, med in enumerate(('heavy', 'light')):
        ax = axes[i, j]
        d, t, p = load(f'Si_{med}_{an}_p100K_v2026-11-25'), load(f'Si_{med}_{an}_p100K_mig_effmeas'), load(f'Si_{med}_{an}_pcc_phys_mig_effmeas')
        m = d[0]
        base, lew, bulk = load(f'Si_{med}_{an}_p100K_mig'), load(f'Si_{med}_{an}_lewis2025_mig'), load(f'Si_{med}_{an}_bulkcascade_mig')
        if base is not None and lew is not None and bulk is not None:
            hi = np.nanmax(np.vstack([lew[1] / base[1], bulk[1] / base[1], np.ones_like(m)]), axis=0)
            ax.fill_between(m, t[1] / d[1], t[1] * hi / d[1], color=AQUA, alpha=0.3, lw=0, label='Si yield uncertainty (Lewis / bulk model)')
        ax.fill_between(m, t[1] / d[1], p[1] / d[1], color=ORANGE, alpha=0.18, lw=0, label='back-surface collection 3 % ... 0 %')
        ax.axhline(1.0, color=INK2, lw=1.2, ls='--', label='CCDarkSens default')
        ax.semilogx(m, t[1] / d[1], color=BLUE, lw=2.0, label='today: migration + measured diffusion')
        ax.semilogx(m, p[1] / d[1], color=ORANGE, lw=2.0, label='today + $^{210}$Pb PCC (0 % surface collection)')
        ax.set_yscale('log'); ax.set_ylim(0.5, 40); ax.set_xlim(0.3, 1000)
        ax.set_title(f'{med} mediator, {an_lab}', fontsize=7.5, loc='left', color=INK)
        ax.grid(color=GRID, lw=0.5)
for ax in axes[1]:
    ax.set_xlabel(r'DM mass $m_\chi$ (MeV)')
for ax in axes[:, 0]:
    ax.set_ylabel('limit / CCDarkSens default')
h, l = axes[0, 0].get_legend_handles_labels()
fig.legend(h, l, loc='lower center', ncol=2, fontsize=7, bbox_to_anchor=(0.5, -0.01))
fig.suptitle('Si projections relative to the CCDarkSens default (> 1: weaker than the default projection)', fontsize=9, x=0.02, ha='left', color=INK)
fig.tight_layout(rect=(0, 0.1, 1, 0.96))
fig.savefig(os.path.join(R, 'latex', 'figures', 'si_default_vs_today_ratio.pdf'))
fig.savefig(os.path.join(R, 'latex', 'figures', 'si_default_vs_today_ratio.png'), dpi=170)

# main-page version: the 1-5 e- projection only, two panels side by side, larger type
plt.rcParams.update({'font.size': 9})
fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.9))
for j, med in enumerate(('heavy', 'light')):
    ax = axes[j]; an = 'pattern'
    d, t, p = load(f'Si_{med}_{an}_p100K_v2026-11-25'), load(f'Si_{med}_{an}_p100K_mig_effmeas'), load(f'Si_{med}_{an}_pcc_phys_mig_effmeas')
    m = d[0]
    base, lew, bulk = load(f'Si_{med}_{an}_p100K_mig'), load(f'Si_{med}_{an}_lewis2025_mig'), load(f'Si_{med}_{an}_bulkcascade_mig')
    if base is not None and lew is not None and bulk is not None:
        hi = np.nanmax(np.vstack([lew[1] / base[1], bulk[1] / base[1], np.ones_like(m)]), axis=0)
        ax.fill_between(m, t[1], t[1] * hi, color=AQUA, alpha=0.3, lw=0, label='Si yield uncertainty')
    ax.fill_between(m, t[1], p[1], color=ORANGE, alpha=0.18, lw=0)
    ax.loglog(m, d[1], color=INK2, lw=1.6, ls='--', label='CCDarkSens default')
    ax.loglog(m, t[1], color=BLUE, lw=2.0, label='our detector model')
    ax.loglog(m, p[1], color=ORANGE, lw=2.0, label='+ $^{210}$Pb, no surface collection')
    lo = np.nanmin(np.concatenate([d[1], t[1], p[1]])); ax.set_ylim(lo / 3, lo * 3e5); ax.set_xlim(0.5, 1000)
    ax.set_title(f'{med} mediator', fontsize=9, loc='left', color=INK); ax.grid(color=GRID, lw=0.5)
    ax.set_xlabel(r'DM mass $m_\chi$ (MeV)')
axes[0].set_ylabel(r'$\bar\sigma_e$ 90% CL (cm$^2$)')
h, l = axes[0].get_legend_handles_labels()
fig.legend(h, l, loc='lower center', ncol=4, fontsize=8, bbox_to_anchor=(0.5, -0.02))
fig.tight_layout(rect=(0, 0.1, 1, 1))
fig.savefig(os.path.join(R, 'latex', 'figures', 'si_sensitivity_main.pdf'))
fig.savefig(os.path.join(R, 'latex', 'figures', 'si_sensitivity_main.png'), dpi=200)
