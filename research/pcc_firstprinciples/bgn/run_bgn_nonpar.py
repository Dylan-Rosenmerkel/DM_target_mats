"""Non-parabolic vs parabolic band-gap narrowing (opt-in; bgn_nonpar.py). Writes results/bgn_rpa_nonpar*.json; nothing else.

For every temperature and donor density N of run_bgn.py's grid (free-electron density n from the CCE statistics, the same n for
both band models) the DEFAULT model of run_bgn.py (RPA + DFT eps_M(q) + Bloch form factors, hole-donor all orders) is evaluated
twice, with bgn_rpa (parabolic valleys) and with bgn_nonpar (non-parabolic valley, dispersion from --src/--fit), and the
device-relevant combination is formed:
    d_dEg  = dEg_np - dEg_par                      (meV)
    d_eta0 = eta0_np - eta0_par                    (non-interacting reduced Fermi level at the same n)
    d_lnp0 = d_dEg / kT - d_eta0                   (p0 = Nv exp(-(Eg0 - dEg)/kT) / exp(eta0))
Options: --T 20,300  --N 1e18,1e20 (default: run_bgn.NS)  --src dft  --fit table  --out bgn_rpa_nonpar.json
         --variant dft_ff (default model) | ema (eps = 11.7, no form factors)   --parlimit (also run bgn_nonpar with the
         parabolic dispersion: must equal bgn_rpa).  The JSON is rewritten after every point (restartable with --resume).
Environment for threads: OMP_NUM_THREADS etc. are set by the caller.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, 'src'))
import bgn_rpa as B  # noqa: E402
import bgn_nonpar as NP  # noqa: E402
import hole_mobility as hm  # noqa: E402

RES = os.path.join(HERE, '..', 'results')
NS = np.logspace(16, 20.7, 22)                       # = run_bgn.NS (not imported: run_bgn imports cce_models at load)
KEYS = ('mu_x', 'mu_c', 'mu_ei', 'h_ring', 'h_ion', 'h_ion_2nd', 'dEg', 'eta', 'ks', 'electron', 'hole', 'R_hole_ion')


def setmodel(variant):
    if variant == 'dft_ff':
        B.BG_MODEL, B.FORM_FACTORS = 'dft', True
    elif variant == 'ema':
        B.BG_MODEL, B.FORM_FACTORS = 'const', False
    else:
        raise ValueError(variant)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--T', default='20,300')
    ap.add_argument('--N', default=None)
    ap.add_argument('--src', default='dft')
    ap.add_argument('--fit', default='table')
    ap.add_argument('--variant', default='dft_ff')
    ap.add_argument('--parlimit', action='store_true')
    ap.add_argument('--out', default='bgn_rpa_nonpar.json')
    ap.add_argument('--resume', action='store_true')
    a = ap.parse_args()
    t0 = time.time()
    disp = NP.Dispersion.from_fit(a.src, a.fit)
    Ns = NS if a.N is None else np.array([float(x) for x in a.N.split(',')])
    path = os.path.join(RES, a.out)
    bands = json.load(open(NP.BANDS_FILE))[a.src]
    res = json.load(open(path)) if (a.resume and os.path.exists(path)) else dict(
        doc=__doc__, module_doc=NP.__doc__, dispersion=dict(label=disp.label, source=a.src, fit=a.fit,
                                                            fit_record=bands['fits'][a.fit], ml_src=bands['ml'], mt_src=bands['mt']),
        bgn_masses=dict(ML=B.ML, MT=B.MT, MD=B.MD), variant=a.variant, T={})
    setmodel(a.variant)
    for T in (float(x) for x in a.T.split(',')):
        key = f'{T:.0f}'
        rows = res['T'].setdefault(key, [])
        done = {round(r['N'] / 1e10) for r in rows}
        n_free, _, _ = hm.electron_gas(Ns, T)
        kT = B.KB * T
        for N, n in zip(Ns, n_free):
            if round(N / 1e10) in done:
                continue
            t1 = time.time()
            par = {k: float(v) for k, v in B.bgn_terms(float(n), T).items() if k in KEYS}
            t2 = time.time()
            npr = {k: float(v) for k, v in NP.bgn_terms_np(float(n), T, disp=disp).items() if k in KEYS}
            t3 = time.time()
            r = dict(N=float(N), n_cm3=float(n), T=T, par=par, np=npr,
                     d_dEg_meV=1e3 * (npr['dEg'] - par['dEg']), d_eta0=npr['eta'] - par['eta'],
                     time_par_s=t2 - t1, time_np_s=t3 - t2)
            r['d_lnp0'] = (npr['dEg'] - par['dEg']) / kT - r['d_eta0']
            r['d_parts_meV'] = {k: 1e3 * (npr[k] - par[k]) for k in ('mu_x', 'mu_c', 'mu_ei', 'h_ring', 'h_ion')}
            if a.parlimit:
                pl = {k: float(v) for k, v in NP.bgn_terms_np(float(n), T, disp=NP.DISP_PAR).items() if k in KEYS}
                r['parlimit'] = pl
                r['parlimit_max_abs_diff_meV'] = max(abs(1e3 * (pl[k] - par[k])) for k in ('mu_x', 'mu_c', 'mu_ei', 'h_ring', 'h_ion', 'dEg'))
                r['parlimit_d_eta'] = pl['eta'] - par['eta']
            rows.append(r)
            rows.sort(key=lambda x: x['N'])
            print(f"T {T:.0f} N {N:.2e} n {n:.2e}  dEg par {1e3 * par['dEg']:7.2f} np {1e3 * npr['dEg']:7.2f} "
                  f"(d {r['d_dEg_meV']:+6.2f} meV)  eta par {par['eta']:7.3f} np {npr['eta']:7.3f}  d ln p0 {r['d_lnp0']:+.3f}"
                  + (f"  parlimit {r['parlimit_max_abs_diff_meV']:.1e} meV" if a.parlimit else '')
                  + f"  t {t2 - t1:.0f}+{t3 - t2:.0f}s  tot {time.time() - t0:.0f}s", flush=True)
            json.dump(res, open(path + '.tmp', 'w'), indent=1)
            os.replace(path + '.tmp', path)
    print('done %.0f s' % (time.time() - t0))


if __name__ == '__main__':
    main()
