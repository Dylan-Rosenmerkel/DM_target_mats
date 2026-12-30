"""Phonon-assisted Auger: extrapolate C(eta) to eta -> 0 per valley class and in total, from phonon_auger.py outputs.

Model C(eta) = a/eta + b (the a/eta part is the resonant, sequential process: a real phonon scattering followed by a direct
Auger event, already in the direct term); b is the phonon-assisted coefficient. A second fit adds c*eta to test the
robustness of b. Weighted least squares with the bootstrap errors; the error on b is from the covariance.

Run: python auger/analyze_pa.py results/auger_pa_w12_*.json [--sigma 0.012]
"""
from __future__ import annotations

import argparse
import json

import numpy as np

HBAR = 6.582119569e-16
PREF = np.pi / (4 * HBAR) * 1e-48
WCLS = {'xx': 1 / 6, 'x-x': 1 / 6, 'xy': 4 / 6}


def fit(eta, y, err, linear=False):
    cols = [1 / eta, np.ones_like(eta)] + ([eta] if linear else [])
    A = np.vstack(cols).T
    w = 1 / np.maximum(err, 1e-300)
    Aw, yw = A * w[:, None], y * w
    coef, *_ = np.linalg.lstsq(Aw, yw, rcond=None)
    cov = np.linalg.pinv(Aw.T @ Aw)
    return coef, np.sqrt(np.diag(cov))


def analyze(path, sigma, etas_use=None):
    d = json.load(open(path))
    keys = list(d['classes']['xx']['est'].keys())
    etas = sorted({float(k.split('|')[1]) for k in keys if k.startswith(f'{sigma}|')})
    if etas_use:
        etas = [e for e in etas if e in etas_use]
    e = np.array(etas)
    out = dict(T=d['args']['T'], n=d['args']['n'], classes={})
    tot = {'b2': [0.0, 0.0], 'b3': [0.0, 0.0], 'raw': np.zeros(len(e))}
    for c, wc in WCLS.items():
        est = d['classes'][c]['est']
        y = np.array([est[f'{sigma}|{x}']['value'] for x in etas]) * PREF * wc
        er = np.array([est[f'{sigma}|{x}']['err'] for x in etas]) * PREF * wc
        (a2, b2), (ea2, eb2) = fit(e, y, er)
        c3, e3 = fit(e, y, er, linear=True) if len(e) >= 4 else (np.array([np.nan] * 3), np.array([np.nan] * 3))
        out['classes'][c] = dict(C_eta=dict(zip(map(str, etas), y.tolist())), b=b2, b_err=eb2, a=a2, b_lin=c3[1], b_lin_err=e3[1])
        tot['b2'][0] += b2; tot['b2'][1] += eb2 ** 2
        tot['b3'][0] += c3[1]; tot['b3'][1] += e3[1] ** 2
        tot['raw'] += y
    out.update(b=tot['b2'][0], b_err=np.sqrt(tot['b2'][1]), b_lin=tot['b3'][0], b_lin_err=np.sqrt(tot['b3'][1]),
               C_eta=dict(zip(map(str, etas), tot['raw'].tolist())))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('files', nargs='+')
    ap.add_argument('--sigma', default='0.012')
    a = ap.parse_args()
    for f in a.files:
        r = analyze(f, a.sigma)
        print(f"{f}: T {r['T']:.0f} K, n {r['n']:.0e}: C_pa = {r['b']:.3e} +- {r['b_err']:.1e} (with c*eta: {r['b_lin']:.3e} +- "
              f"{r['b_lin_err']:.1e}) cm^6/s")
        for c, v in r['classes'].items():
            print(f"    {c:4s} b = {v['b']:.3e} +- {v['b_err']:.1e}  (lin {v['b_lin']:.3e})   C(eta): " +
                  ', '.join(f'{k}: {x:.2e}' for k, x in v['C_eta'].items()))


if __name__ == '__main__':
    main()
