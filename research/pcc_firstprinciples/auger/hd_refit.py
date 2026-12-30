"""Phonon-assisted Auger at the collection-layer densities, re-extrapolated to eta -> 0 from the high-statistics runs
(run_auger_hd.sh: k = 18000, eta 0.625-40 meV, seed 404 -> results/auger_pa_hd_135_{n}_s404.json).
-> results/auger_hd_factor.json (read by fe55fold/gaps_curves.py), figures/auger_hd_refit.png

Rule fixed BEFORE looking at the new numbers (Dec 18):
  central  = a/eta + b + c*eta over all 7 etas (the more general form; 7 etas down to 0.625 meV pin it)
  syst     = largest shift of b when instead using a/eta + b on eta <= 10 meV, or a/eta + b on all etas
  stat     = correlated-bootstrap b3_err from the run itself
  factor(n) = [C_dir + C_pa_new](n) / [C_dir + C_pa_fit](n) at 135 K, with C_dir, C_pa_fit from tscan/ctn_fit.py.
The three-body Coulomb factor multiplies both and cancels in the ratio. The old seeds (101/202/303, k = 6000) are printed
for comparison only; they are not averaged in (different eta grid and 3x fewer samples)."""
import glob, json, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE); RES = os.path.join(TOP, 'results')
PM = os.environ.get('AUGER_PA_MODEL', '')   # opt-in (Dec 18 night): 'hot18' = 18-function runs (..._s404_hot18.json) vs the 18-function fit
SFX = f'_{PM}' if PM else ''
F = json.load(open(os.path.join(RES, 'auger_ctn_fit_8wf.json' if not PM else f'auger_ctn_fit_dir{PM}_pa{PM}.json')))


def law(kind, T, n):
    x = np.log10(n) - 19; t = np.log(T / 135.0)
    return float(np.exp(np.array([1, x, x * x, t]) @ np.array(F[kind]['p'])))


def refits(d):
    s = d['eta_fit']['sigma']; etas = sorted(float(k.split('|')[1]) for k in d['C'] if k.split('|')[0] == f'{s}')
    c = np.array([d['C'][f'{s}|{e}']['C_cm6_s'] for e in etas]); w = 1 / np.array([d['C'][f'{s}|{e}']['err'] for e in etas])
    e = np.array(etas); out = {}
    for name, cols, m in (('b3_all', [1 / e, e ** 0, e], e > 0), ('b_le10', [1 / e, e ** 0], e <= 0.0100001),
                          ('b_all', [1 / e, e ** 0], e > 0)):
        A = np.vstack(cols).T[m]; out[name] = float(np.linalg.lstsq(A * w[m, None], c[m] * w[m], rcond=None)[0][1])
    return out, dict(eta=etas, C=c.tolist())


rows, show = [], []
for f in sorted(glob.glob(os.path.join(RES, f'auger_pa_hd_135_*_s404{SFX}.json')), key=lambda f: json.load(open(f))['args']['n']):
    d = json.load(open(f)); n = d['args']['n']; T = d['args']['T']
    r, curve = refits(d)
    cen = r['b3_all']; syst = max(abs(r['b_le10'] - cen), abs(r['b_all'] - cen)); stat = d['eta_fit']['b3_err']
    old = []
    for g in sorted(x for x in glob.glob(os.path.join(RES, f'auger_pa_ctn_135_{n:.0e}*.json')) if not x.endswith('_hot18.json')):
        e = json.load(open(g))['eta_fit']; old.append(dict(f=os.path.basename(g), b=e['b'], b_err=e['b_err'], b3=e['b3'], b3_err=e['b3_err']))
    cd, cp = law('direct', T, n), law('pa', T, n)
    row = dict(T=T, n=n, C_pa_new=cen, stat=stat, syst=syst, fits=r, C_pa_fit=cp, C_dir_fit=cd,
               factor=(cd + cen) / (cd + cp), factor_lo=(cd + max(cen - np.hypot(stat, syst), 0)) / (cd + cp),
               factor_hi=(cd + cen + np.hypot(stat, syst)) / (cd + cp), old_seeds=old, curve=curve)
    rows.append(row)
    print(f"n {n:.0e}: C_pa new {cen:.2e} +- {stat:.1e} (stat) +- {syst:.1e} (form) | fit {cp:.2e} | "
          f"old b {', '.join(f'{o['b']:.2e}' for o in old)} | factor on C {row['factor']:.3f} [{row['factor_lo']:.3f}, {row['factor_hi']:.3f}]")
if not rows:
    raise SystemExit('no auger_pa_hd_135_*_s404.json yet')
json.dump(dict(doc=__doc__, rows=rows), open(os.path.join(RES, f'auger_hd_factor{SFX}.json'), 'w'), indent=1)

import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fig, (a, b) = plt.subplots(1, 2, figsize=(10.5, 4.2))
for i, r in enumerate(rows):
    e = np.array(r['curve']['eta']) * 1e3; a.semilogx(e, np.array(r['curve']['C']) * 1e32, 'o-', color=f'C{i}', ms=4, label=f"{r['n']:.0e} cm$^{{-3}}$")
    a.plot(0.4, r['C_pa_new'] * 1e32, '*', color=f'C{i}', ms=10)
a.set(xlabel='broadening $\\eta$ (meV)', ylabel='$C_{pa}(\\eta)$ ($10^{-32}$ cm$^6$/s)', title='stars: extrapolated to $\\eta\\to0$')
a.legend(frameon=False, fontsize=8)
n = np.array([r['n'] for r in rows])
b.errorbar(n, [r['C_pa_new'] * 1e32 for r in rows], yerr=[np.hypot(r['stat'], r['syst']) * 1e32 for r in rows], fmt='*', ms=10, color='k', label='new (k = 18000, seed 404)')
for r in rows:
    for j, o in enumerate(r['old_seeds']):
        b.errorbar(r['n'] * (1 + 0.06 * (j - 1)), o['b'] * 1e32, yerr=o['b_err'] * 1e32, fmt='o', mfc='none', color='0.5', ms=5,
                   label='earlier seeds (k = 6000)' if (r is rows[0] and j == 0) else None)
nn = np.logspace(18.9, 20.35, 60); b.semilogx(nn, [law('pa', 135, x) * 1e32 for x in nn], 'C0--', label='C(T, n) fit used now')
b.set(xlabel='donor density (cm$^{-3}$)', ylabel='$C_{pa}$ at 135 K ($10^{-32}$ cm$^6$/s)', ylim=(0, None)); b.legend(frameon=False, fontsize=8)
fig.tight_layout(); fig.savefig(os.path.join(TOP, 'figures', f'auger_hd_refit{SFX}.png'), dpi=140)
