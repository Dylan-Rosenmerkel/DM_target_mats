"""Can the cluster width tell the depth of the partially collected X-rays? Width offset ds = s - s_back(CCD) of back-side
clusters (fe55fold/extract_widths.py) vs energy, against the diffusion model sigma^2 = -A ln(1 - B z) (peer's CICERO depth fit,
ALL nominal: A 180.4 um^2, B 1.418e-3 /um, z from the front, back surface at 669 um, 15 um pixels). -> figures/pcc_widths.png"""
import os
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
d = np.load(os.path.join(HERE, 'results', 'back_widths.npz')); E, ds = d['E'], d['ds']
A, B, T, PX, LAM = 180.4, 1.4183e-3, 669.0, 15.0, 19.0
sig = lambda zb: np.sqrt(-A * np.log(1 - B * (T - zb))) / PX
zz = np.linspace(0, 300, 30001); w = np.exp(-zz / LAM); w /= w.sum(); s_ka = (sig(zz) * w).sum()
fig, (a1, a2) = plt.subplots(1, 2, figsize=(13, 5))
z = np.linspace(0, 60, 601)
a1.plot(z, sig(z) - s_ka, color='k', lw=2)
a1.axvspan(0, 2, color='C3', alpha=0.15); a1.text(2.5, 0.2, 'red band: where partial collection happens (0–2 µm)', fontsize=9, color='C3', va='top')
a1.axvline(LAM, color='0.5', ls=':'); a1.text(LAM - 0.7, -0.2, ha='right', s= 'average depth of the\nfully collected X-rays (19 µm)', fontsize=9, color='0.35')
a1.errorbar([30], [0], yerr=[[0.21], [0.21]], fmt='none', color='C0', capsize=6, lw=2)
a1.text(31.5, 0.03, 'scatter of ONE cluster\'s width\n(±0.21 px)', fontsize=9, color='C0')
a1.set(xlim=(0, 60), ylim=(-0.25, 0.25), xlabel='depth below the back surface (µm)',
       ylabel='expected width − average peak width (pixels)', title='(a) Width vs depth (diffusion model)')
bins = [(0.15, 0.6), (0.6, 1.5), (1.5, 3.0), (3.0, 4.5), (4.5, 5.3), (5.7, 6.1)]
x, y, e = [], [], []
for lo, hi in bins:
    m = (E >= lo) & (E < hi) & (ds > -0.6) & (ds < 0.8)
    x.append((lo + hi) / 2); y.append(np.median(ds[m])); e.append(1.2533 * ds[m].std() / np.sqrt(m.sum()))
a2.errorbar(x, y, yerr=e, fmt='o', color='k', ms=7, capsize=4, label='measured (median of each energy bin)')
a2.axhline(sig(1.0) - s_ka, color='C3', lw=2, label='expected if stopped within 2 µm of the surface')
a2.axhline(0, color='0.5', ls=':', lw=1.5, label='expected for the fully collected peak (avg 19 µm)')
a2.set(xlabel='measured energy (keV)', ylabel='width − peak width (pixels)', ylim=(-0.06, 0.13), xlim=(0, 6.3),
       title='(b) Measured width of the partially collected X-rays')
a2.legend(frameon=False, fontsize=9, loc='upper right')
fig.tight_layout(); fig.savefig(os.path.join(TOP, 'figures', 'pcc_widths.png'), dpi=160)
