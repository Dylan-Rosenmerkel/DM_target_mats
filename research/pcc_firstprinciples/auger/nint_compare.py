"""Band-model test of the Auger coefficients (Dec 18): the 18-Wannier-function model (hot-electron bands, m_l 0.995)
against the 8-function production model, and the intermediate-band truncation inside the 18-function model.

Inputs (results/):
  auger_pa_nint_{300_1e18,135_1e19}_s505.json   phonon-assisted, 18-WF model, keys 'sigma|eta' (all 18 bands in the
                                                second-order sums), 'sigma|eta|n8' (lowest 8 only), '|n18' (= all)
  auger_pa_ctn_{300_1e+18,135_1e+19}{,_s202,_s303}.json   production 8-WF runs, three seeds
  auger_direct_hot_300_1e18_s505.json, auger_direct_ctn_300_1e+18{,_s303}.json   direct process, both models
The a/eta + b extrapolation is redone for each key set exactly as in phonon_auger.py (weighted least squares at the middle
sigma), with a paired bootstrap over the SAME Monte Carlo samples for the n8/all ratio (so its error is the error of the
truncation effect, not of C itself).  Ratios to production use the seed mean and its standard error.
Run:  python auger/nint_compare.py  -> results/auger_nint_compare.json
"""
import json, os
import numpy as np

RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results')
PREF = np.pi / (4 * 6.582119569e-16) * 1e-48          # as in phonon_auger.py
WCLS = {'xx': 1 / 6, 'x-x': 1 / 6, 'xy': 4 / 6}
rng = np.random.default_rng(7)


def J(f):
    return json.load(open(os.path.join(RES, f)))


def boot_fit(d, suf, idxs):
    """b for each bootstrap resample idxs[cl][i] (same indices for every key set -> paired)."""
    s = d['eta_fit']['sigma']
    kmap = {}
    for kk in d['C']:
        p = kk.split('|')
        if float(p[0]) == s and ((len(p) == 2 and suf == '') or (len(p) == 3 and p[2] == suf)):
            kmap[float(p[1])] = kk
    e = np.array(sorted(kmap)); ks = [kmap[x] for x in e]
    er = np.array([d['C'][k]['err'] for k in ks]); w = 1 / np.maximum(er, 1e-40)
    A = np.vstack([1 / e, np.ones_like(e)]).T
    mp = {cl: d['classes'][cl]['meanP'] for cl in WCLS}
    mps = {cl: (mp[cl][str(s)] if isinstance(mp[cl], dict) else None) for cl in WCLS}
    xs = {cl: np.array([d['classes'][cl]['x'][k] for k in ks]) for cl in WCLS}
    out = []
    for i in range(len(idxs['xx'])):
        cb = sum(WCLS[cl] * mps[cl] * xs[cl][:, idxs[cl][i]].mean(1) for cl in WCLS) * PREF
        out.append(np.linalg.lstsq(A * w[:, None], cb * w, rcond=None)[0][1])
    return np.array(out)


def seed_mean(files, field='b'):
    v = []
    for f in files:
        if os.path.exists(os.path.join(RES, f)):
            d = J(f)
            v.append(d['eta_fit']['b'] if field == 'b' else None)
    v = np.array(v)
    return v.mean(), (v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else np.nan), len(v)


def direct_val(d):
    """direct C at the production sigma (the key with the middle sigma, no eta)."""
    ks = [k for k in d['C'] if '|' not in k] or list(d['C'])
    return d['C'][ks[0]]['C_cm6_s'], d['C'][ks[0]]['err'], ks[0]


out = {}
for tag, ptag in (('300_1e18', '300_1e+18'), ('135_1e19', '135_1e+19')):
    d = J(f'auger_pa_nint_{tag}_s505.json')
    s = d['eta_fit']['sigma']
    print(tag, 'meanP keys type', type(d['classes']['xx']['meanP']).__name__, 'sigma', s)
    nk = {cl: len(d['classes'][cl]['x'][next(iter(d['classes'][cl]['x']))]) for cl in WCLS}
    idxs = {cl: [rng.integers(0, nk[cl], nk[cl]) for _ in range(1000)] for cl in WCLS}
    b_all = boot_fit(d, '', idxs); b_n8 = boot_fit(d, 'n8', idxs); b_n18 = boot_fit(d, 'n18', idxs)
    e0 = sorted({float(k.split('|')[1]) for k in d['C']})
    # central values from the full sample
    full = {cl: [np.arange(nk[cl])] for cl in WCLS}
    c_all = boot_fit(d, '', full)[0]; c_n8 = boot_fit(d, 'n8', full)[0]; c_n18 = boot_fit(d, 'n18', full)[0]
    r8 = b_n8 / b_all
    pm, pe, nn = seed_mean([f'auger_pa_ctn_{ptag}.json', f'auger_pa_ctn_{ptag}_s202.json', f'auger_pa_ctn_{ptag}_s303.json'])
    out[tag] = dict(b_18wf=c_all, b_18wf_err=float(np.std(b_all)), b_18wf_file_check=d['eta_fit']['b'],
                    b_n18=c_n18, b_n8=c_n8, ratio_n8_over_all=float(c_n8 / c_all), ratio_n8_err=float(np.std(r8)),
                    prod_8wf_mean=pm, prod_8wf_sem=pe, prod_seeds=nn,
                    ratio_18wf_over_prod=float(c_all / pm),
                    ratio_18wf_over_prod_err=float(c_all / pm * np.hypot(np.std(b_all) / c_all, pe / pm)))
    print(tag, json.dumps({k: (round(v, 4) if isinstance(v, float) and abs(v) > 1e-3 else v) for k, v in out[tag].items()}))

# direct process, 300 K 1e18: hot 18-WF model vs production
dh = J('auger_direct_hot_300_1e18_s505.json')
print('direct hot keys', list(dh['C'])[:6])
vals = []
for f in ('auger_direct_ctn_300_1e+18.json', 'auger_direct_ctn_300_1e+18_s303.json'):
    if os.path.exists(os.path.join(RES, f)):
        dp = J(f); print(f, 'keys', list(dp['C'])[:6]); vals.append(dp)
out['direct_300_1e18'] = dict(hot_keys=list(dh['C']), hot={k: dh['C'][k] for k in dh['C']},
                              prod=[{k: dp['C'][k] for k in dp['C']} for dp in vals])
json.dump(out, open(os.path.join(RES, 'auger_nint_compare.json'), 'w'), indent=1, default=float)
print('wrote results/auger_nint_compare.json')
