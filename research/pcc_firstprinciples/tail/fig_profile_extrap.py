"""How the doping profile is continued past the end of the SIMS. -> figures/pcc_profile_extrapolation.png"""
import os, json
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import default_profile as dp
cm = dp._cm()
d = json.load(open(dp.SIMS)); zr, Nr = np.array(d['depth_um']) - cm.D_STACK_UM, np.array(d['P_cm3'])
zs, Ns = dp.sims_in_si(); z, N = dp.default_table(np.linspace(0, 12, 10)); N = N + cm.N_BULK
ze, Ne = dp.default_table(np.linspace(0, 12, 10), tail='eag'); Ne = Ne + cm.N_BULK
fig, a = plt.subplots(figsize=(8.5, 5.4))
a.axhspan(2e11, 4e11, color='0.88', lw=0); a.text(4.3, 2.5e11, 'bulk 2–4e11 (expected)', fontsize=9, color='#666666', va='bottom')
m = (zr > -0.1) & (zr < zs[-1] + 0.05)
a.plot(zr[m], Nr[m], '.', color='k', ms=4, label='SIMS (measured)')
a.plot(z[z <= zs[-1]], N[z <= zs[-1]], color='#257de0', lw=2.2, label='SIMS, smoothed (used)')
a.plot(z[z >= zs[-1]], N[z >= zs[-1]], color='#257de0', lw=2.2, ls='--', label=f'past the SIMS: our P diffusion calculation ({dp.T_C} °C, default)')
a.plot(ze[ze >= zs[-1]], Ne[ze >= zs[-1]], color='#f47230', lw=1.8, ls=':', label='before: shape of an older CCD\'s deeper SIMS')
a.axvline(zs[-1], color='0.6', lw=1); a.text(zs[-1] + 0.05, 3e20, 'SIMS ends', fontsize=9, color='#666666')
z15 = z[np.argmax(N < 1e15)]; a.axhline(1e15, color='0.6', lw=0.8, ls='-.')
a.text(4.3, 1.4e15, 'model stops here: past 1e15 every\nhole is collected (changing it: no effect)', fontsize=8.5, color='#666666')
a.set(yscale='log', xlim=(0, 6), ylim=(5e10, 1e21), xlabel='depth below the poly/Si interface (µm)', ylabel='phosphorus (cm⁻³)',
      title='Back-side doping: measured, then continued by diffusion physics')
a.legend(frameon=False, fontsize=9, loc='upper right', bbox_to_anchor=(1, 0.88))
fig.tight_layout(); fig.savefig(os.path.join(dp.TOP, 'figures', 'pcc_profile_extrapolation.png'), dpi=160)
print('z at 1e18/1e17/1e16/1e15/1e12:', [round(float(z[np.argmax(N < v)]), 2) for v in (1e18, 1e17, 1e16, 1e15, 1e12)], 'floor', N[-1])
