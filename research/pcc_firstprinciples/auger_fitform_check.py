"""Check (Dec 18): sensitivity of the collection curve to the functional form of the smooth Auger fit (tscan/ctn_fit.py).
Default form: log C = a0 + a1 x + a2 x^2 + a3 t (x = log10 n - 19, t = ln(T/135)); variant adds x^3 and x t for both direct and
phonon-assisted fits, and a variant with a 6 % error floor on the direct points (seed scatter). -> results/auger_fitform_check.json"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
for d in ('', 'auger', 'tail', 'tscan'):
    sys.path.insert(0, os.path.join(HERE, d))
import sens_budget as sb, default_profile as dp, auger_default as ad, ctn_fit as CF
cm = sb.cm; pc = sb.pc
rows = CF.load()


def fit(kind, cols, floor=None):
    r = [q for q in rows if q['kind'] == kind]
    T = np.array([q['T'] for q in r]); n = np.array([q['n'] for q in r]); y = np.log([q['C'] for q in r])
    rel = np.array([q['err'] / q['C'] for q in r]); rel = np.maximum(rel, floor) if floor else rel
    A = des(T, n, cols); w = 1 / rel
    p, *_ = np.linalg.lstsq(A * w[:, None], y * w, rcond=None); res = (y - A @ p) * w
    return p, float(res @ res), len(y) - len(p)


def des(T, n, cols):
    x = np.log10(n) - 19; t = np.log(np.asarray(T, float) / 135.)
    allc = {'1': np.ones_like(x), 'x': x, 'x2': x ** 2, 't': t, 'xt': x * t, 'x3': x ** 3}
    return np.stack([allc[c] for c in cols], -1)


def law(cols, floor=None, T=135.0):
    pd_, c2d, dd = fit('direct', cols, floor); pp_, c2p, dp_ = fit('pa', cols)
    def C(n):
        sh = np.shape(n); nn = np.clip(np.atleast_1d(np.asarray(n, float)), 1e18, 2e20)
        A = des(np.full_like(nn, T), nn, cols)
        return (CF.g(T, nn, 'g', '3body') * (np.exp(A @ pd_) + np.exp(A @ pp_))).reshape(sh)
    return C, dict(direct_chi2=c2d, direct_dof=dd, pa_chi2=c2p, pa_dof=dp_)


z = np.linspace(0, 8, 1601); S0 = cm.s_ohmic(135.0); tab0 = dp.default_table(z_grid=z)
sb.PAR.clear(); sb.PAR.update(sb.PAR0); sb.setup(); pc.set_bgn('rpa'); pc.set_transport('fp', 'fossum')
base = sb.run_tab(z, tab0, ad.law(), S0)
out = dict(doc=__doc__, base=base.tolist(), variants={})
for name, cols, floor in (('default form (refit here)', ['1', 'x', 'x2', 't'], None), ('+ x^3 + x t', ['1', 'x', 'x2', 'x3', 't', 'xt'], None),
                          ('default form, 6% floor on direct', ['1', 'x', 'x2', 't'], 0.06)):
    C, st = law(cols, floor)
    c = sb.run_tab(z, tab0, C, S0)
    out['variants'][name] = dict(crossings=c.tolist(), shift=(c - base).tolist(), C_1e19=float(C(np.array([1e19]))[0]),
                                 C_3e19=float(C(np.array([3e19]))[0]), **st)
json.dump(out, open(os.path.join(HERE, 'results', 'auger_fitform_check.json'), 'w'), indent=1)
print(json.dumps(out['variants'], indent=0))
