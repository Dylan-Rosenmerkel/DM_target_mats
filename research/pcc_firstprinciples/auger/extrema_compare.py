"""Initial-state placement test of the phonon-assisted Auger coefficient (Dec 18).

Question: Bushick & Kioupakis (PRL 131, 076902, 2023) place the initial carriers at the band extrema; we draw them from the
thermal distributions. Does that choice explain why our phonon-assisted coefficient at 300 K and 1e18 cm^-3 is 0.29 times theirs?

Inputs (results/):
  auger_pa_extrema_{model}_{T}_{n}_s505.json   AUGER_INIT=extrema, same settings as the production map
  thermal references: 8-WF model  auger_pa_ctn_{T}_{n}{,_s202,_s303}.json (seed mean and standard error)
                      18-WF model  auger_pa_nint_{T}_{n}_s505.json (one seed; same seed as the extrema run)
For each run: b from a/eta + b on all etas (production rule), and b from a/eta + b on 10-40 meV only (their protocol).
-> results/auger_extrema_compare.json and a plain-text summary on stdout.
Run:  python auger/extrema_compare.py
"""
import glob, json, os
import numpy as np

RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results')
B_BK = 2.33e-31 / 2          # Bushick-Kioupakis phonon-assisted C at 300 K, 1e18, converted to our counting (theirs = 2 x ours)


def J(f):
    return json.load(open(os.path.join(RES, f)))


def refit(d, emin=0.0):
    s = d['eta_fit']['sigma']; km = {}
    for kk in d['C']:
        p = kk.split('|')
        if len(p) == 2 and abs(float(p[0]) - s) < 1e-9:
            km[float(p[1])] = kk
    e = np.array(sorted(x for x in km if x >= emin - 1e-12)); c = np.array([d['C'][km[x]]['C_cm6_s'] for x in e])
    w = 1 / np.array([d['C'][km[x]]['err'] for x in e]); A = np.vstack([1 / e, np.ones_like(e)]).T
    return float(np.linalg.lstsq(A * w[:, None], c * w, rcond=None)[0][1])


def stats(files):
    b = [J(f)['eta_fit']['b'] for f in files]; bk = [refit(J(f), 0.01) for f in files]
    m = float(np.mean(b)); se = float(np.std(b, ddof=1) / np.sqrt(len(b))) if len(b) > 1 else J(files[0])['eta_fit']['b_err']
    return dict(files=files, b=m, b_err=se, b_bkprotocol=float(np.mean(bk)))


out = {}
for f in sorted(glob.glob(os.path.join(RES, 'auger_pa_extrema_*_s505.json'))):
    name = os.path.basename(f); _, _, _, model, T, n, _ = name[:-5].split('_')
    d = J(name)
    ex = dict(b=d['eta_fit']['b'], b_err=d['eta_fit']['b_err'], b_bkprotocol=refit(d, 0.01), init=d.get('init'))
    if model == 'w8':
        ref = stats([os.path.basename(g) for g in sorted([g for g in glob.glob(os.path.join(RES, f'auger_pa_ctn_{T}_{float(n):.0e}*.json')) if not g.endswith('_hot18.json')])])
    else:
        g = f'auger_pa_nint_{T}_{n}_s505.json'
        ref = stats([g]) if os.path.exists(os.path.join(RES, g)) else None
    row = dict(model=model, T=float(T), n=float(n), extrema=ex, thermal=ref)
    if ref:
        r = ex['b'] / ref['b']; row['ratio_extrema_over_thermal'] = r
        row['ratio_err'] = r * float(np.hypot(ex['b_err'] / ex['b'], ref['b_err'] / ref['b']))
    if float(T) == 300 and float(n) == 1e18:
        row['extrema_over_BK'] = ex['b'] / B_BK; row['extrema_bkprotocol_over_BK'] = ex['b_bkprotocol'] / B_BK
        if ref:
            row['thermal_over_BK'] = ref['b'] / B_BK
    out[name] = row
    print(f"{model:5s} T={T} n={n}: extrema b {ex['b']:.3e} +- {ex['b_err']:.1e} (BK protocol {ex['b_bkprotocol']:.3e}); "
          + (f"thermal {ref['b']:.3e} +- {ref['b_err']:.1e}; ratio {row['ratio_extrema_over_thermal']:.2f} +- {row['ratio_err']:.2f}" if ref else 'no thermal ref')
          + (f"; vs BK: extrema {row['extrema_over_BK']:.2f}, thermal {row.get('thermal_over_BK', float('nan')):.2f}" if 'extrema_over_BK' in row else ''))
json.dump(out, open(os.path.join(RES, 'auger_extrema_compare.json'), 'w'), indent=1)
print('wrote results/auger_extrema_compare.json')
