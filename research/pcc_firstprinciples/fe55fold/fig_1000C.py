"""Plot: our collection curve with the 1000 C diffusion tail vs the current default (exp tail), against the curve the Fe-55
spectrum prefers (empirical beta fit, onset placed at the poly/Si interface) and the old round-2 targets. Writes figures/pcc_1000C.png."""
import json, os, sys
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.special import betainc
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
sys.path.insert(0, TOP); sys.path.insert(0, os.path.join(TOP, 'tail'))
import corrections_scan as cs  # noqa: E402
sys.path.insert(0, HERE); import smooth_test as st  # noqa: E402  (recomputes curves_smooth.npz)
from compare_paula import cm  # noqa: E402
C = np.load(os.path.join(HERE, 'curves.npz')); z = C['z_um']; nm = list(C['names'])
fit = json.load(open(os.path.join(HERE, 'results', 'pcc_fit_cicero_0.15_main_bs_phys.json')))
t = fit['fits']['tail']; pf = fit['physics_fits']
beta = betainc(t['a'], t['b'], np.clip(z / t['width_um'], 0, 1))
fig, (a1, a2) = plt.subplots(1, 2, figsize=(12, 4.8))
# doping
zs, Ns = cs.zs, cs.Ns
for lab, (zt, N), col, ls in (('current default (exponential tail)', cs.exp_tab, '0.45', '--'),
                              ('SIMS (smoothed 0.06 µm) + 1000 °C diffusion tail', st.sm_tab(0.06), 'C3', '-')):
    a1.semilogy(zt, N, color=col, ls=ls, lw=2.2, label=lab)
a1.semilogy(zs, Ns, 'ko', ms=4, label='SIMS (current CCD)')
a1.set(xlim=(0, 4), ylim=(1e15, 3e20), xlabel='depth in silicon from poly/Si interface (µm)', ylabel='phosphorus (cm$^{-3}$)',
       title='(a) back-side doping')
a1.legend(frameon=False, fontsize=9)
# collection
a2.plot(z, beta, color='C0', lw=5, alpha=0.35, label=f"preferred by Fe-55 spectrum (free fit, χ² {t['chi2']:.0f}/{t['ndf']})")
k = 'H4 exp tail (no-fit)'
a2.plot(z, C['phi'][nm.index(k)], color='0.45', ls='--', lw=2.2, label=f"current default (no free parameter, χ² {pf[k]['fixed_shift']['chi2']:.0f}/103)")
S = np.load(os.path.join(HERE, 'curves_smooth.npz')); k = '1000C tail, SIMS smoothed 0.06 um'
pS = json.load(open(os.path.join(HERE, 'results', 'pcc_fit_cicero_0.15_smooth_bs_phys.json')))['physics_fits'][k]
a2.plot(S['z_um'], S['phi'][list(S['names']).index(k)], color='C3', lw=2.2, label=f"this work, 1000 °C tail (no free parameter, χ² {pS['fixed_shift']['chi2']:.0f}/103)")
sh = pf['H2 as Paula']['shift_only']
a2.plot(z - sh['shift_um'], C['phi'][nm.index('H2 as Paula')], color='C2', ls=':', lw=2.2,
        label=f"Paula H2, extra dead layer {sh['shift_um']:.1f} µm fitted (χ² {sh['chi2']:.0f}/102)")
tg = np.array(cm.FE55_OUTER_UM) - cm.D_STACK_UM
a2.plot(tg, [0.1, 0.5, 0.9], 'kD', ms=6, mfc='none', label='old 10/50/90 targets (tuned model, not data)')
a2.set(xlim=(0, 4), ylim=(0, 1.02), xlabel='depth in silicon from poly/Si interface (µm)', ylabel='charge collected',
       title='(b) collection vs depth')
a2.legend(frameon=False, fontsize=8.5, loc='lower right')
fig.tight_layout(); os.makedirs(os.path.join(TOP, 'figures'), exist_ok=True)
fig.savefig(os.path.join(TOP, 'figures', 'pcc_1000C.png'), dpi=160)
