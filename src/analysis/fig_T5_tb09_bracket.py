"""T5 figure: the band-ordering bracket. TB09+SOC line points (shifted-grid SCFs) with the trivial BHZ fit, against the
r2SCAN+SOC bands and their inverted BHZ fit; and the resulting DM reach (full ELF: k.p below w_c, DFT RPA above).

Data: dft/SrSn2As2/runs/tb09/tb09_lines.json, dft/SrSn2As2/runs/gpaw/gpaw_r2scan_expt_soc.json,
data/calculations/srsn2as2_{kp,full_elf}_reach{,_tb09}.json. Output: latex/figures/T5_tb09_bracket.{pdf,png}
"""
import os, sys, json, numpy as np
import matplotlib.pyplot as plt
from figstyle import use, save, ENTITY, INK2, MUTED
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'src'))
from dmtargets.qe_tools import bhz_model
CALC = os.path.join(ROOT, 'data', 'calculations'); RUNS = os.path.join(ROOT, 'dft', 'SrSn2As2', 'runs')
tb = json.load(open(os.path.join(RUNS, 'tb09', 'tb09_lines.json')))
r2 = json.load(open(os.path.join(RUNS, 'gpaw', 'gpaw_r2scan_expt_soc.json')))
kp = {b: json.load(open(os.path.join(CALC, f'srsn2as2_kp_reach{s}.json'))) for b, s in (('r2scan', ''), ('tb09', '_tb09'))}
fe = {b: json.load(open(os.path.join(CALC, f'srsn2as2_full_elf_reach{s}.json'))) for b, s in (('r2scan', ''), ('tb09', '_tb09'))}
cR, cT = ENTITY['r2SCAN+SOC'], ENTITY['TB09']
use()
fig, ax = plt.subplots(1, 3, figsize=(7.4, 2.75), gridspec_kw=dict(wspace=0.38))
a = ax[0]
kk = np.linspace(-0.09, 0.09, 301)
for ad, pre, key, sgn in (('x', 'kx=', 'fit_x', 1), ('z', 'kz=', 'fit_z', -1)):
    # r2SCAN points and fit (pre-computed fits stored by s8 for TB09; r2SCAN fit stored in its kp file params)
    lab = r2['labels']; idx = [0] + [i for i, l in enumerate(lab) if l.startswith(pre) and 0 < float(l[3:]) <= 0.09]
    t = np.array([0.0] + [float(lab[i][3:]) for i in idx[1:]]); E0 = r2['vb'][0]
    a.plot(sgn * t, 1e3 * (np.array(r2['vb'])[idx] - E0), 'o', ms=2.2, color=cR, alpha=0.6)
    a.plot(sgn * t, 1e3 * (np.array(r2['cb'])[idx] - E0), 'o', ms=2.2, color=cR, alpha=0.6)
    pts = sorted((float(k[6:]), v) for k, v in tb.items() if k.startswith(f'tb09:{ad}'))
    t2 = np.array([0.0] + [p[0] for p in pts]); T0 = tb['tb09:G']['Ev']
    ev = np.array([tb['tb09:G']['Ev']] + [p[1]['Ev'] for p in pts]); ec = np.array([tb['tb09:G']['Ec']] + [p[1]['Ec'] for p in pts])
    a.plot(sgn * t2, 1e3 * (ev - T0), 'D', ms=3.2, color=cT); a.plot(sgn * t2, 1e3 * (ec - T0), 'D', ms=3.2, color=cT)
    f = kp['tb09'][key]; k1 = np.linspace(0, 0.09, 151)
    lo, hi = bhz_model(k1, f['C'], f['D'], f['M'], f['B'], f['A_eVA'])
    a.plot(sgn * k1, 1e3 * (lo - T0), color=cT, lw=1.0); a.plot(sgn * k1, 1e3 * (hi - T0), color=cT, lw=1.0)
a.axvline(0, color=MUTED, lw=0.5)
a.text(-0.085, 330, r'$k_z$', fontsize=8, color=INK2); a.text(0.07, 330, r'$k_x$', fontsize=8, color=INK2)
a.set_xlim(-0.09, 0.09); a.set_ylim(-120, 380)
a.set_xlabel('$k$ (Å$^{-1}$)'); a.set_ylabel(r'$E-E_v(\Gamma)$ (meV)')
a.set_title('(a) bands: dots r$^2$SCAN, ◆ TB09', loc='left', fontsize=8.5)
m = np.array(fe['r2scan']['masses']) / 1e3
for a, med, title in ((ax[1], 'light', '(b) light mediator'), (ax[2], 'heavy', '(c) heavy mediator')):
    for b, c, lab in (('r2scan', cR, r'r$^2$SCAN (inverted)'), ('tb09', cT, 'TB09 (trivial)')):
        a.loglog(m, fe[b]['res']['full: kp + DFT RPA'][med], color=c, label=lab)
        a.loglog(m, fe[b]['res']['kp only (w<w_c)'][med], color=c, ls='--', lw=0.9)
    a.set_xlabel(r'$m_\chi$ (keV)')
    a.set_title(title, loc='left', fontsize=8.5)
ax[1].set_ylabel(r'$\bar\sigma_e$ reach (cm$^2$; 1 kg yr, 3 events)')
ax[1].legend(fontsize=6.5, loc='upper right'); ax[1].set_ylim(3e-42, 3e-40)
ax[2].text(0.04, 0.05, 'dashed: $k\\cdot p$ only ($\\omega<\\omega_c$)', transform=ax[2].transAxes, fontsize=6.5, color=INK2)
save(fig, 'T5_tb09_bracket')
