"""Collection curve read straight off the Fe-55 data (no model): an X-ray that reads below E stopped shallower than the depth where
CCE = E / 5.9 keV. X-rays stop with the depth distribution P(z) of the source's spread of entry angles (slant.py; SLANT=single:
one average angle, the pre-Dec-17 treatment), so the fraction of back X-rays read below E gives that depth: z(E) = P^-1(N(<E)/N_all). Same transform on every model's predicted spectrum (resolution/efficiency treated identically).
Background (narrow fully-collected clusters) subtracted first. Depth origin = the first detected energy (0.15 keV).
Writes figures/pcc_measured_cce.png."""
import json
import os
import numpy as np
import sys
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import slant as SL  # noqa: E402
A = np.load(os.path.join(HERE, 'results', 'pred_cicero_0.15_default_bs.npz')); M = np.load(os.path.join(HERE, 'results', 'pred_cicero_0.15_main_bs.npz'))
P = np.load(os.path.join(HERE, 'results', 'pred_cicero_0.15_paula_bs.npz'))
L = np.load(os.path.join(HERE, 'results', 'pred_cicero_0.15_default_bs.npz'))
EC, B, F, bkg = A['EC'], A['B'], A['F'], A['bkg']
LAM, KA = 29.0 * 0.655, 5.8951
dE = EC[1] - EC[0]; Eup = EC + dE / 2
get = lambda D, k: D['pred'][list(D['names']).index(k)]
RKB = json.load(open(os.path.join(HERE, 'results', 'pcc_fit_cicero_0.15_default_bs_phys.json')))['front_resolution']['kb_over_ka']
_pk = (EC > 5.5) & (EC < 6.2); _pk = _pk & (B > 0.3 * B[_pk].max())
E_KA = float((EC[_pk] * B[_pk]).sum() / B[_pk].sum())          # back-side K-alpha peak position = 100 % collected
E_KB = E_KA * 6.4904 / 5.8951
LAM_B = LAM * 37.6 / 29.0                                       # K-beta attenuation length (same slant factor)
W_A, W_B = 1 / (1 + RKB), RKB / (1 + RKB)                       # share of K-alpha / K-beta among the back-side X-rays


def curve(sig):
    """Both lines: the fraction f(E) of back X-rays read below E = W_A P_A(z(E/E_KA)) + W_B P_B(z(E/E_KB)), P = slant.depth_cdf.
    Solved in increasing E: the K-beta term needs z at the lower fraction E/E_KB, already solved (0 below the first point)."""
    c = np.cumsum(sig); N = sig.sum()
    pk = (EC > 5.5) & (EC < 6.2); pk = pk & (sig > 0.3 * sig[pk].max())
    eka = float((EC[pk] * sig[pk]).sum() / sig[pk].sum())        # each spectrum's own K-alpha peak = 100 % collected
    ekb = eka * 6.4904 / 5.8951
    m = Eup <= 5.3
    f = c[m] / N; phi = Eup[m] / eka; z = np.zeros(m.sum())
    for i in range(len(f)):
        zb = np.interp(Eup[m][i] / ekb, phi[:i], z[:i]) if i > 0 and Eup[m][i] / ekb >= phi[0] else 0.0
        pa = (f[i] - W_B * SL.depth_cdf(zb, LAM_B)[0]) / W_A
        z[i] = float(SL.depth_of(min(max(pa, 0.0), 0.999), LAM))
    return z, phi, c[m], N


SIG = B - bkg; ADJ = 0.0          # ADJ: fold prediction -> with escape physics (front escape out of the background, back escape in)
if os.environ.get('ESCAPE', '1') not in ('', '0'):     # escape physics (default): same background and back escape events as the fold
    _argv = sys.argv; sys.argv = ['x']; import chi2_diag as _Dg; sys.argv = _argv
    if len(_Dg.B) == len(B) and np.allclose(_Dg.B, B):
        SIG = B - _Dg.BKG - _Dg.ESC_B; ADJ = (_Dg.ESC_R - 1, _Dg.BKG + _Dg.ESC_B - bkg)
z, y, c, N = curve(SIG)
var = np.cumsum(B + F)[Eup <= 5.3]                    # Poisson variance of the cumulative count (data + subtracted background)
zerr = np.sqrt(var) / N / W_A / np.maximum(SL.depth_pdf(z, LAM), 1e-6)    # dz = dP / p(z)
zsys = None                                         # total error (stat + systematics) from points_errors.py, if computed for this slant
_PE = os.path.join(HERE, 'results', 'measured_points_err.npz')
if os.path.exists(_PE) and json.load(open(os.path.join(HERE, 'results', 'measured_points_err.json'))).get('slant') == SL.SLANT:
    _e = np.load(_PE); zerr = np.interp(y, _e['phi'], _e['stat']); zsys = np.interp(y, _e['phi'], _e['total'])
_adj = lambda p: p if np.isscalar(ADJ) else p + ADJ[0] * (p - bkg) + ADJ[1]
chi = lambda D, k: float((((B - _adj(get(D, k))) / np.sqrt(np.maximum(B + F, 1.0)))[A['tail'].astype(bool)] ** 2).sum())
ours = ('this work', A, 'this work', 'C3', '-')
panels = [("(a) Paula's models as she published them", [ours,
              ("Paula H2 (her slide)", P, 'Paula slide H2', 'C2', ':'), ("Paula H3 (her slide)", P, 'Paula slide H3', 'C1', '-.')]),
          ("(b) Paula's models, corrected statistics, our doping profile", [ours,
              ("Paula H2, Fermi–Dirac + Mott", L, 'H2 corrected (FD+Mott)', 'C2', ':'), ("Paula H3, Fermi–Dirac + Mott", L, 'H3 corrected (FD+Mott)', 'C1', '-.')])]
# each model's own collection curve phi(z), to continue past 90 % where the spectrum merges into the full-energy peak
CUR = {}
for f in ('curves_default.npz', 'curves_paula.npz'):
    _d = np.load(os.path.join(HERE, f))
    for _n, _p in zip(_d['names'], _d['phi']):
        CUR.setdefault(str(_n), (_d['z_um'], np.maximum.accumulate(np.clip(_p, 0, 1))))
XMAX = (5.0, 5.0)
fig, axs = plt.subplots(1, 2, figsize=(14, 5.6), sharey=True)
k = slice(1, None, 3)                                 # every 150 eV for clarity (cumulative points are correlated)
for a, (title, rows), xmax in zip(axs, panels, XMAX):
    a.axhspan(0.9, 1.02, color='0.93', zorder=0)
    if zsys is not None:
        a.fill_betweenx(y[k], z[k] - zsys[k], z[k] + zsys[k], color='0.75', alpha=0.6, lw=0, zorder=3,
                        label='measured: total uncertainty (stat. + systematics)')
    a.plot(z[k], y[k], 'o', color='k', ms=4, zorder=5, label='measured (from the Fe-55 spectrum)')
    kk = np.flatnonzero(k)[::3]
    a.errorbar(z[kk], y[kk], xerr=zerr[kk], fmt='none', ecolor='k', lw=1.1, capsize=2, zorder=6)
    a.fill_between([], [], color='0.93', label='above ~90 %: inside the 5.9 keV peak, not measurable')
    for lab, D, key, col, ls in rows:
        zz, yy, *_ = curve(get(D, key) - bkg)
        if key in CUR:                                  # continue with the model's own phi(z) up to 1
            zc, pc_ = CUR[key]                           # its own axis can start elsewhere (Paula's slides: her 3.2 um dead layer),
            zc = zc + zz[-1] - float(np.interp(yy[-1], pc_, zc))   # so line it up where the spectrum-derived part ends
            mm = (zc > zz[-1]) & (pc_ > yy[-1])
            zz, yy = np.r_[zz, zc[mm]], np.r_[yy, pc_[mm]]
        a.plot(zz, yy, color=col, lw=2.4, ls=ls, label=f'{lab}   χ² {chi(D, key):.0f}/103')
    a.set(xlim=(0, xmax), ylim=(0, 1.02), xlabel='depth below where collection starts (µm)', title=title)
    a.legend(frameon=False, fontsize=9.5, loc='lower right')
axs[0].set_ylabel('fraction of charge collected')
fig.text(0.01, 0.01, 'Black points: the fraction of back-side X-rays read below E (background removed) gives the depth where collection reaches E / E(peak); '
         'both X-ray lines included.\nEach model goes through the same steps from its predicted spectrum; above 90 % it continues with its own collection curve. '
         'No shift or stretch; χ² over 0.15-5.3 keV.', fontsize=8, color='0.3')
fig.tight_layout(rect=(0, 0.06, 1, 1)); fig.savefig(os.path.join(TOP, 'figures', 'pcc_measured_cce.png'), dpi=160)
_q = [float(np.interp(q, np.maximum.accumulate(y), z)) for q in (0.1, 0.5, 0.9)]
print('depth where measured CCE = 0.1/0.5/0.9:', [round(v, 2) for v in _q], '|', SL.label())
json.dump(dict(note='10/50/90 % depths (um into the silicon, below the stack) read off the measured back spectrum by fig_measured_cce.py',
               slant=SL.SLANT, depths_um=_q), open(os.path.join(HERE, 'results', 'measured_points.json'), 'w'), indent=1)
