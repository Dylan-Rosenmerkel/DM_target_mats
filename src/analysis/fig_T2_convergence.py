"""T2 figure: numerical convergence of the BHZ Im eps (SrSn2As2 parameters, q = 0.02 1/A along x).  -> T2_convergence

(a) grid n = 50, 70, 90, 110 (kcut = 0.2 1/A, sigma = 3 meV); (b) Gaussian width sigma = 1.5, 3, 6 meV (n = 90);
(c) ball radius kcut = 0.15, 0.20, 0.25 1/A at fixed spacing 2 kcut / n = 0.00444 1/A.
Printed: L1 deviation from the reference (n = 110, sigma = 3 meV, kcut = 0.2) on 50-300 meV and the first moment int w Im eps dw.
"""
from fig_T2_common import *
import json
import matplotlib.pyplot as plt

fs.use()
q = np.array([0.02, 0, 0]); w = np.linspace(0.0005, W_C, 600); mk = model(SRSN)
win = (w > 0.05)


def run(kcut, n, s):
    k, dV = K.kgrid_ball(kcut, n)
    return K.im_eps(mk, q, w, k, dV, s)


ref = run(0.2, 110, 0.003)
L1 = lambda y: float(np.trapezoid(np.abs(y - ref)[win], w[win]) / np.trapezoid(ref[win], w[win]))
m1 = lambda y: float(np.trapezoid(w * y, w))
out = {'ref_first_moment': m1(ref)}
fig, ax = plt.subplots(1, 3, figsize=(7.6, 2.8), sharey=True, gridspec_kw=dict(wspace=0.08))
styles = ['-', '--', '-.', ':']
for i, n in enumerate([50, 70, 90, 110]):
    y = ref if n == 110 else run(0.2, n, 0.003)
    ax[0].plot(w * 1e3, y, color=fs.SERIES[i], ls=styles[i], lw=1.2, label=f'$n={n}$')
    out[f'n={n}'] = dict(L1=L1(y), m1=m1(y))
for i, s in enumerate([0.0015, 0.003, 0.006]):
    y = run(0.2, 90, s)
    ax[1].plot(w * 1e3, y, color=fs.SERIES[i], ls=styles[i], lw=1.2, label=rf'$\sigma={1e3 * s:g}$ meV')
    out[f'sigma={s}'] = dict(L1=L1(y), m1=m1(y))
for i, kc in enumerate([0.15, 0.2, 0.25]):
    y = run(kc, int(round(2 * kc / (0.4 / 90))), 0.003)
    ax[2].plot(w * 1e3, y, color=fs.SERIES[i], ls=styles[i], lw=1.2, label=rf'$k_{{\rm cut}}={kc}$ Å$^{{-1}}$')
    out[f'kcut={kc}'] = dict(L1=L1(y), m1=m1(y))
ax[0].set_ylabel(r'Im $\epsilon$')
for a, t in zip(ax, ['(a) grid points per side', r'(b) broadening ($n=90$)', '(c) ball radius (fixed spacing)']):
    a.set(xlabel=r'$\omega$ (meV)', title=t, xlim=(0, 300), xticks=[0, 100, 200]); a.legend(loc='upper right', fontsize=7)
for kk_, v in out.items():
    print(kk_, v)
json.dump(out, open(os.path.join(os.environ.get('T2_OUT', '/tmp'), 'T2_convergence.json'), 'w'), indent=1)
fs.save(fig, 'T2_convergence')
