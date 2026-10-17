"""T5 figure: low-energy bands of the r2SCAN+SOC 3D BHZ model of SrSn2As2 (k_par and k_z lines through Gamma),
compared with the massive Dirac model with the same M and A (B = D = 0). Basic picture of what the DM 'sees'.
Input: data/calculations/srsn2as2_kp_reach.json (params). Output: latex/figures/T5_bands.{pdf,png}
"""
import os, sys, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import matplotlib.pyplot as plt
from figstyle import use, SERIES, INK2, MUTED, save, ROOT
from dmtargets import kp_response as K

use()
p = json.load(open(os.path.join(ROOT, 'data', 'calculations', 'srsn2as2_kp_reach.json')))['params']
kp = K.BHZ3D(**p); di = K.BHZ3D(**dict(p, B_par=0, B_z=0, D_par=0, D_z=0))
k = np.linspace(-0.1, 0.1, 801)
fig, axs = plt.subplots(1, 2, figsize=(6.6, 2.9), sharey=True)
for ax, d, lab in [(axs[0], [1, 0, 0], r'$k_\parallel$ (Å$^{-1}$)'), (axs[1], [0, 0, 1], r'$k_z$ (Å$^{-1}$)')]:
    kk = np.outer(k, d)
    E = 1e3 * kp.bands(kk)[0]; E2 = 1e3 * di.bands(kk)[0]
    for b in (1, 2):
        ax.plot(k, E[:, b], color=SERIES[0], label='k$\\cdot$p (BHZ, r$^2$SCAN+SOC)' if b == 1 else None)
        ax.plot(k, E2[:, b], color=SERIES[1], ls='--', label='massive Dirac (B = D = 0)' if b == 1 else None)
    ax.set_xlabel(lab)
    ax.set_xlim(-0.1, 0.1); ax.set_ylim(-150, 150)
    ax.axhline(0, color=MUTED, lw=0.5)
axs[0].set_ylabel('energy (meV)')
# annotate gaps on the in-plane panel
Ex = 1e3 * kp.bands(np.outer(k, [1, 0, 0]))[0]
iv = np.argmax(Ex[:, 1]); ic = np.argmin(Ex[:, 2])
axs[0].annotate('', xy=(0, Ex[ic, 2]), xytext=(0, 1e3 * (-p['M'])), arrowprops=dict(arrowstyle='<->', color=INK2, lw=0.8))
axs[0].text(-0.004, 4, r'$2|M|$=%.1f meV' % (2e3 * p['M']), fontsize=7.5, color=INK2, ha='right')
axs[0].plot([k[iv]], [Ex[iv, 1]], 'v', color=SERIES[0], ms=5)
axs[0].annotate('VB max on ring\n$k_0$=%.3f Å$^{-1}$\n$E_g^{\\rm ind}$=%.1f meV' % (abs(k[iv]), Ex[ic, 2] - Ex[iv, 1]),
                xy=(k[iv], Ex[iv, 1]), xytext=(0.03, -135), fontsize=7, color=INK2,
                arrowprops=dict(arrowstyle='->', color=INK2, lw=0.6))
axs[0].set_title('in-plane line through $\\Gamma$'); axs[1].set_title('out-of-plane line through $\\Gamma$')
axs[1].legend(loc='lower right', fontsize=7)
fig.tight_layout()
save(fig, 'T5_bands')
