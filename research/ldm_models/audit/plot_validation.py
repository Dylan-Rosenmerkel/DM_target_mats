"""Figure for report App. B: recasts of published limits (markers, this code) on the published curves (lines), and the Lindhard
quenching against the Si measurements. Reads audit/validation_recasts.json, audit/validation_physics.json, CCDarkSens previous_limits.
Run: python research/ldm_models/audit/plot_validation.py"""
import json, os, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.argv = sys.argv[:1]
import validation_recasts as V   # noqa: E402

rc = json.load(open(os.path.join(HERE, 'validation_recasts.json')))
ph = json.load(open(os.path.join(HERE, 'validation_physics.json')))
fig, ax = plt.subplots(1, 4, figsize=(17, 4.2))
panels = [(ax[0], 'DM--$e^-$, heavy mediator: $\\bar\\sigma_e$ [cm$^2$]',
           [('heavy_mediator/DAMIC-M_2025_QEDark_DMe_heavymediator.txt', 'damicm2025_heavy_vs_QEdark', 'DAMIC-M 2025', 'C0'),
            ('heavy_mediator/SENSEI.csv', 'sensei2020_heavy', 'CCDarkSens "SENSEI" curve', 'C1')], 'MeV'),
          (ax[1], 'Migdal, heavy mediator: $\\bar\\sigma_n$ [cm$^2$]',
           [('Migdal_heavy/DAMIC-M_2025_DMn-Migdal_heavymediator.txt', 'damicm2025_migdal_ours', 'DAMIC-M 2025', 'C0')], 'MeV'),
          (ax[2], 'hidden-photon absorption: $\\kappa$',
           [('dark_photon/DAMIC-M_2025_DAMICmodel_HP.txt', 'damicm2025_hp', 'DAMIC-M 2025', 'C0')], 'eV')]
for a, title, items, unit in panels:
    for f, key, lab, col in items:
        x, y = V.load_prev(f)
        a.loglog(x, y, color=col, lw=1.5, label=f'{lab} (published)')
        rows = [r for r in rc[key] if r['ours']]
        rl = 'recast of SENSEI@MINOS 2020' if 'sensei' in key else f'{lab}: our recast'
        a.loglog([r['m'] for r in rows], [r['ours'] for r in rows], 'o', mfc='none', color=col, label=rl)
        if key == 'sensei2020_heavy' and 'sensei2023_heavy' in rc:
            rows = [r for r in rc['sensei2023_heavy'] if r['ours']]
            a.loglog([r['m'] for r in rows], [r['ours'] for r in rows], '^', mfc='none', color=col, label='recast of SENSEI@SNOLAB 2023')
    a.set_xlabel(f'$m$ [{unit}]')
    a.set_title(title, fontsize=10)
    a.legend(fontsize=7)
ax[0].set_xlim(0.8, 1100); ax[1].set_xlim(1, 40); ax[2].set_xlim(2.5, 25)
ax[2].set_xticks([3, 5, 10, 20]); ax[2].set_xticklabels(['3', '5', '10', '20']); ax[2].minorticks_off()
ax[2].axvline(16.7, color='0.6', ls=':', lw=1); ax[2].text(16.9, 3e-12, 'Si plasmon', fontsize=7, color='0.4', rotation=90)
iz, ch = ph['lindhard']['izraelevitch2017'], ph['lindhard']['chavarria2016']
a = ax[3]
a.errorbar([r['E_keVnr'] for r in iz], [r['data'] for r in iz], [r['err'] for r in iz], fmt='s', ms=3, label='Izraelevitch 2017')
a.errorbar([r['E_keVnr'] for r in ch], [r['data'] for r in ch], [r['err'] for r in ch], fmt='o', ms=3, label='Chavarria 2016')
sys.path.insert(0, os.path.join(HERE, '..'))
from ldm import higgs_portal as H   # noqa: E402
E = np.geomspace(0.05, 25, 200)
a.semilogx(E, H.lindhard_quenching(E * 1e3), 'k-', label='Lindhard ($k=0.146$)')
im = ph['lindhard']['impact2023']
a.errorbar([r['E_keVnr'] for r in im], [r['data'] for r in im], [r['err'] for r in im], fmt='D', ms=3, label='IMPACT 2023')
a.semilogx(E, H.measured_quenching(E * 1e3, 'impact'), 'k--', label='IMPACT power law (default "measured")')
a.semilogx(E, H.measured_quenching(E * 1e3, 'chavarria'), 'k:', label='Chavarria-based low edge')
a.axvspan(0.05, 0.1, color='0.9')
a.set_xlabel('$E_R$ [keV$_{\\rm nr}$]'); a.set_ylabel('ionization efficiency'); a.set_title('Si nuclear-recoil quenching', fontsize=10)
a.legend(fontsize=7); a.set_ylim(0, 0.4)
fig.tight_layout()
out = os.path.join(HERE, '..', 'latex', 'figures', 'validation.png')
fig.savefig(out, dpi=150)
print('wrote', out)
