"""Goodness of fit of the Fe-55 fold WITH the detector systematics, as constrained nuisance parameters (profile likelihood).

Raw chi2 (chi2_diag.py) holds every detector input at its central value, but some move chi2 by more than the physics does
(background +-10 % alone: ~+-35 with the old line shape; +1/+5 after the Dec 18 line-shape fix). Here each one is a fit parameter with a Gaussian penalty of its 1-sigma uncertainty:
    chi2_tot = sum_bins pull^2 + sum_k ((q_k - q0_k) / sigma_k)^2,     ndf = number of tail bins - free curve parameters
(each constrained nuisance adds one parameter and one penalty term, so it does not change ndf).
Nuisances and 1-sigma (why):
  background scale   1 +- 0.10   the front-derived background template, as points_errors.py
  depth scale        1 +- 0.047  attenuation length +-3 % (tables) and source geometry +-3.6 % (geometry cases, points_errors.py),
                                 in quadrature; applied as a scale of the absorption length
  back noise scale   1 +- s_rs   from the fit error of the back peak width (noise = width minus Fano)
  Fano factor        0.119 +- 0.010   spread of measured Si values
  energy offset      0 +- 0.020 keV   calibration linearity below the peak
  K-beta share       1 +- s_kb   fit error of the front two-peak fit, floor 3 %
Results: physics curves (nothing free but the nuisances) and the free monotone curve (16 knots + 1, as chi2_diag 'flex'),
p-values from the chi2 distribution, and the curve-shape test chi2(curve) - chi2(free) with 17 dof.
    python gof.py  -> results/gof.json
"""
import json, os, sys
import numpy as np
from scipy.optimize import least_squares, curve_fit
from scipy.stats import chi2 as CHI2
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import chi2_diag as D  # noqa: E402  (escape physics on by default, fixed line shape)

m = D.m
# priors from the peak fits
pf, cf = curve_fit(D.P.gauss2, D.EC[m], D.F[m], p0=D.p, maxfev=20000)
pbk, cb = curve_fit(D.P.gauss2, D.EC[m], D.B[m], p0=D.pb, maxfev=20000)
s_kb = max(float(np.sqrt(cf[1, 1] / pf[1] ** 2 + cf[0, 0] / pf[0] ** 2 - 2 * cf[0, 1] / (pf[0] * pf[1]))), 0.03)
# back width^2 = s0^2 + w E: its error at the K-alpha peak, then the noise part (width^2 - Fano) and rs = sqrt(noise ratio)
J = np.array([0, 0, abs(pbk[4]), 2 * pbk[3], pbk[2]])
var_w2 = float(J @ cb @ J); fano_part = D.P.FANO * D.EPS * D.scale_back * pbk[2]
noise = pbk[3] ** 2 + abs(pbk[4]) * pbk[2] - fano_part
s_rs = float(0.5 * np.sqrt(var_w2) / max(noise, 1e-9))
PRI = dict(rs=(1.0, s_rs), fano=(D.P.FANO, 0.010), de0=(0.0, 0.020), bk=(1.0, 0.10), lam=(1.0, 0.047), kb=(1.0, s_kb))
NAMES = list(PRI)
q0 = np.array([PRI[k][0] for k in NAMES]); sg = np.array([PRI[k][1] for k in NAMES])
RKB0 = D.rKB


def pred(cce, q):
    rs, fano, de0, bk, lam, kb = q
    D.rKB = RKB0 * kb
    try:
        return D.predict(cce, rs, max(fano, 0.0), de0, bk, D.LAM * lam)
    finally:
        D.rKB = RKB0


def resid_phys(q, cce):
    return np.r_[D.pulls(pred(cce, q)), (q - q0) / sg]


def fit_phys(cce):
    r = least_squares(resid_phys, q0, args=(cce,), x_scale=sg)
    pl = D.pulls(pred(cce, r.x))
    return dict(chi2_raw=float((D.pulls(pred(cce, q0)) ** 2).sum()), chi2_data=float((pl ** 2).sum()),
                chi2_tot=float(2 * r.cost), nuis={k: float(v) for k, v in zip(NAMES, r.x)},
                pulls_nuis={k: float(v) for k, v in zip(NAMES, (r.x - q0) / sg)}, bands=D.bands(pl))


def fit_free():
    nq = len(D.KN) + 1
    def r(x):
        return np.r_[D.pulls(pred(D.flex_cce(x[:nq]), x[nq:])), (x[nq:] - q0) / sg]
    best = None
    for k in range(3):
        x0 = np.r_[np.full(nq, np.log(1.0 / nq)) + (0 if k == 0 else np.random.default_rng(k).normal(0, 0.5, nq)), q0]
        lo = np.r_[np.full(nq, -12.0), q0 - 6 * sg]; hi = np.r_[np.full(nq, 5.0), q0 + 6 * sg]
        res = least_squares(r, np.clip(x0, lo + 1e-6, hi - 1e-6), bounds=(lo, hi))
        if best is None or res.cost < best.cost:
            best = res
    x = best.x; cce = D.flex_cce(x[:nq]); pl = D.pulls(pred(cce, x[nq:]))
    zq = [float(np.interp(v, cce, D.z)) for v in (0.1, 0.5, 0.9)]
    return dict(chi2_data=float((pl ** 2).sum()), chi2_tot=float(2 * best.cost), npar=nq, depths_um=zq,
                nuis={k: float(v) for k, v in zip(NAMES, x[nq:])}, pulls_nuis={k: float(v) for k, v in zip(NAMES, (x[nq:] - q0) / sg)},
                bands=D.bands(pl))


if __name__ == '__main__':
    nb = int(D.tail.sum())
    C = np.load(os.path.join(HERE, os.environ.get('CURVES', 'curves_default.npz')))
    out = dict(note=__doc__, priors={k: list(v) for k, v in PRI.items()}, nbins=nb, escape=bool(np.any(D.ESC_B)), phys={})
    fr = fit_free(); fr['ndf'] = nb - fr['npar']; fr['p'] = float(CHI2.sf(fr['chi2_tot'], fr['ndf'])); out['free'] = fr
    print(f"priors: " + ', '.join(f'{k} {v[0]:g}+-{v[1]:.3g}' for k, v in PRI.items()))
    print(f"{'free monotone curve':44s} chi2 {fr['chi2_tot']:6.1f}/{fr['ndf']}  p {fr['p']:.3f}  depths {np.round(fr['depths_um'], 2)}  "
          f"nuisance pulls {', '.join(f'{k} {v:+.1f}' for k, v in fr['pulls_nuis'].items())}")
    for nm, ph in zip(C['names'], C['phi']):
        cce = np.interp(D.z, C['z_um'], np.maximum.accumulate(np.clip(ph, 0, 1)), left=0, right=1)
        r = fit_phys(cce); r['ndf'] = nb; r['p'] = float(CHI2.sf(r['chi2_tot'], nb))
        r['shape_test'] = dict(dchi2=r['chi2_tot'] - fr['chi2_tot'], dof=fr['npar'], p=float(CHI2.sf(max(r['chi2_tot'] - fr['chi2_tot'], 0), fr['npar'])))
        out['phys'][str(nm)] = r
        print(f"{str(nm):44s} raw {r['chi2_raw']:6.1f}  with nuisances {r['chi2_tot']:6.1f}/{nb}  p {r['p']:.2g}  "
              f"vs free: dchi2 {r['shape_test']['dchi2']:.1f}/{fr['npar']} p {r['shape_test']['p']:.2g}  "
              f"pulls {', '.join(f'{k} {v:+.1f}' for k, v in r['pulls_nuis'].items())}")
    json.dump(out, open(os.path.join(HERE, 'results', f"gof{os.environ.get('OUT_TAG', '')}.json"), 'w'), indent=1)
    print('-> results/gof.json')
