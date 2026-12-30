"""Why is chi2 of the Fe-55 fold high for every curve?  -> results/chi2_diag.json, figures/pcc_chi2_diag.png

Same fold as pcc_forward_fit.py (imported, CICERO spectra, back energy scale, efficiency, Poisson errors), then:
  beta      : the free 3-parameter beta-function curve (reproduces the ~150/100 of the fold)
  flex      : a free monotone collection curve on 16 knots (any shape): the best any collection curve can do
  flex+det  : flex plus detector nuisances: back energy offset dE0, resolution scale, Fano factor, background-template scale
  phys      : our physics curves (fixed, nothing free), from results/pred_cicero_0.15<TAG>.npz
If flex stays far above ndf, the excess is not about the collection curve: it is the detector / selection model (or errors).
"""
import os, sys, json
import numpy as np
from scipy.optimize import least_squares, curve_fit
from scipy.special import betainc

HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
Sd = os.path.expandvars('$FE55_SURVEY_DIR/results')
os.environ.setdefault('SPECTRA_NPZ', f'{Sd}/pcc_fit_cicero_0.15_eff_sat6_occ0.3_spectra.npz')
os.environ.setdefault('EFF', f'{Sd}/image5_efficiency_cicero_hs.json')
os.environ.setdefault('SAT_PX', '6'); os.environ.setdefault('OCC_MAX', '0.3')
sys.argv = ['pcc_forward_fit.py', 'cicero', '0.15']
sys.path.insert(0, HERE)
import pcc_forward_fit as P  # noqa: E402

EC, EDGES, KA, KB, EPS, E_REL, LAM = P.EC, P.EDGES, P.KA, P.KB, P.EPS, P.E_REL, P.LAM_FIX
_z = np.load(os.environ['SPECTRA_NPZ']); B, F = _z['back'].astype(float), _z['front'].astype(float)
if os.environ.get('FRONT_NPZ'):          # vet_split x slices: front spectrum (resolution, energy scale, background) from the full data, scaled
    F = np.load(os.environ['FRONT_NPZ'])['front'].astype(float) * float(os.environ.get('BKG_FAC', 1.0))
m = (EC > 5.4) & (EC < 6.9)
p, _ = curve_fit(P.gauss2, EC[m], F[m], p0=(F[m].max(), 0.15 * F[m].max(), KA, 0.05, 0.003), maxfev=20000)
_LO, _HI = [0, 0, 5.5, 0, 0], [np.inf, np.inf, 6.2, 0.3, 0.02]    # small subsets (vet_split): the free fit can run off -> bounded refit
if not (0.03 < p[1] / max(p[0], 1e-9) < 0.6 and 5.5 < p[2] < 6.2 and abs(p[3]) < 0.3 and 0 <= abs(p[4]) < 0.02):
    p, _ = curve_fit(P.gauss2, EC[m], F[m], p0=(F[m].max(), 0.15 * F[m].max(), 5.76, 0.01, 0.0012), bounds=(_LO, _HI), maxfev=20000)
n1, n2, m1, s0, w = p; scale = m1 / KA
rKB = n2 / n1 * np.sqrt((s0 ** 2 + abs(w) * m1 * KB / KA) / (s0 ** 2 + abs(w) * m1))
pb, _ = curve_fit(P.gauss2, EC[m], B[m], p0=(B[m].max(), 0.15 * B[m].max(), m1, 0.05, 0.003), maxfev=20000)
if not (0.03 < pb[1] / max(pb[0], 1e-9) < 0.6 and 5.5 < pb[2] < 6.2):
    pb, _ = curve_fit(P.gauss2, EC[m], B[m], p0=(B[m].max(), 0.15 * B[m].max(), m1, 0.01, 0.0012), bounds=(_LO, _HI), maxfev=20000)
scale_back = pb[2] / KA
# Line shape (fix 2026-12-18, as pcc_forward_fit.py): noise = each side's own fitted peak width minus the Fano part (it was the front
# width for both sides with the Fano term added again). LINE_NOISE=old restores the earlier shape.
_old = os.environ.get('LINE_NOISE') == 'old'
_fw = lambda sc: 0.0 if _old else P.FANO * EPS * sc
NOISE = dict(front=(s0, max(abs(w) - _fw(scale), 0.0)), back=(s0, abs(w)) if _old else (pb[3], max(abs(pb[4]) - _fw(scale_back), 0.0)))
noise2 = lambda e, side='back': NOISE[side][0] ** 2 + NOISE[side][1] * e
z = np.linspace(0, 80, 4001); dz = z[1] - z[0]; binw = EDGES[1] - EDGES[0]
tail = EC < 5.3; pk = (EC > 5.5) & (EC < 6.8)
err = np.sqrt(np.maximum(B + F, 1.0))


def line_template(cce_z, pz, E0, sc, rs=1.0, fano=P.FANO, de0=0.0, side='back'):
    n = E0 / EPS
    mu = n * cce_z * EPS * sc + de0
    sig2 = rs ** 2 * noise2(np.maximum(mu, 1e-3), side)
    var = (EPS * sc) ** 2 * (n * cce_z * (1 - cce_z) + fano * n * cce_z ** 2) + sig2
    g = np.exp(-0.5 * (EC[None, :] - mu[:, None]) ** 2 / var[:, None]) / np.sqrt(2 * np.pi * var[:, None]) * binw
    return (pz[:, None] * g).sum(0) * dz


Mf = line_template(np.ones(1), np.ones(1) / dz, KA, scale, side='front') + rKB * line_template(np.ones(1), np.ones(1) / dz, KB, scale, side='front')
Nf = F[m].sum() / Mf[m].sum()
BKG = F - Nf * Mf


import slant as SL  # noqa: E402  (depth pdf: angle spread by default; SLANT=single for the old single angle)
SLANT = SL.SLANT


def depth_pdf(l):
    return SL.depth_pdf(z, l)


def M_back(cce, rs=1.0, fano=P.FANO, de0=0.0, lam=LAM):
    out = 0
    for E0, rel, l in ((KA, 1.0, lam), (KB, rKB, lam * 37.6 / 29.0)):
        out = out + rel * line_template(cce, depth_pdf(l), E0, scale_back, rs, fano, de0)
    return out * E_REL


def predict(cce, rs=1.0, fano=P.FANO, de0=0.0, bk=1.0, lam=LAM):
    Mb = M_back(cce, rs, fano, de0, lam)
    s = (B[pk].sum() - bk * BKG[pk].sum()) / (Nf * Mb[pk].sum())
    return s * Nf * Mb + bk * BKG


ESC_B = 0.0                                                      # back-side fluorescence events (set by escape.install)
if os.environ.get('ESCAPE', '1') not in ('', '0'):               # Si K fluorescence / escape physics (escape.py), default since Dec 18
    import escape as _esc
    print('escape physics:', _esc.install(sys.modules[__name__]))


def pulls(pred):
    return ((B - pred) / err)[tail]


KN = np.array([0, .05, .1, .2, .3, .45, .6, .8, 1.0, 1.25, 1.5, 1.8, 2.1, 2.5, 3.0, 4.0])


def flex_cce(q):
    d = np.exp(q[:len(KN)])                                        # positive increments -> monotone, phi(0) = d0 / total
    phi = np.cumsum(d) / (d.sum() + np.exp(q[len(KN)]))
    return np.interp(z, np.r_[KN, 6.0], np.r_[phi, 1.0])


def fit_flex(det):
    nq = len(KN) + 1
    def r(q):
        cce = flex_cce(q)
        if not det:
            return pulls(predict(cce))
        rs, fano, de0, bk = q[nq:]
        return pulls(predict(cce, rs, fano, de0, bk))
    q0 = np.r_[np.full(nq, np.log(1.0 / nq)), [1.0, P.FANO, 0.0, 1.0] if det else []]
    lo = np.r_[np.full(nq, -12.0), [0.5, 0.0, -0.1, 0.7] if det else []]
    hi = np.r_[np.full(nq, 5.0), [2.0, 1.0, 0.1, 1.3] if det else []]
    best = None
    for k in range(3):
        qq = q0 + (0 if k == 0 else np.r_[np.random.default_rng(k).normal(0, 0.5, nq), np.zeros(len(q0) - nq)])
        res = least_squares(r, np.clip(qq, lo + 1e-6, hi - 1e-6), bounds=(lo, hi))
        if best is None or res.cost < best.cost:
            best = res
    return best


def fit_beta():
    def r(q):
        a, b, d = q
        return pulls(predict(betainc(a, b, np.clip(z / d, 0, 1))))
    best = None
    for q0 in ([2, 2, 3], [0.7, 0.7, 3], [4, 1.5, 2], [1.5, 4, 5]):
        res = least_squares(r, q0, bounds=([0.1, 0.1, 0.1], [30, 30, 20]))
        if best is None or res.cost < best.cost:
            best = res
    return best


BANDS = ((0.15, 0.5), (0.5, 1.0), (1.0, 2.0), (2.0, 3.5), (3.5, 4.5), (4.5, 5.3))


def bands(pl):
    e = EC[tail]
    return {f'{lo}-{hi}': dict(chi2=float((pl[(e >= lo) & (e < hi)] ** 2).sum()), nbins=int(((e >= lo) & (e < hi)).sum()))
            for lo, hi in BANDS}


if __name__ == '__main__':
    out = {}
    nt = int(tail.sum())
    rb = fit_beta(); out['beta'] = dict(chi2=float((rb.fun ** 2).sum()), ndf=nt - 3, bands=bands(rb.fun))
    rf = fit_flex(False); out['flex'] = dict(chi2=float((rf.fun ** 2).sum()), ndf=nt - len(KN) - 1, bands=bands(rf.fun))
    rd = fit_flex(True); nq = len(KN) + 1
    out['flex+det'] = dict(chi2=float((rd.fun ** 2).sum()), ndf=nt - nq - 4, bands=bands(rd.fun),
                           nuis=dict(zip(['res_scale', 'fano', 'dE0_keV', 'bkg_scale'], map(float, rd.x[nq:]))))
    # physics curves, nothing free (same predictions the fold saved) + the same curves with only the detector nuisances free
    tag = os.environ.get('TAG', '_default_bs')
    D = np.load(os.path.join(HERE, 'results', f'pred_cicero_0.15{tag}.npz'))
    C = np.load(os.path.join(HERE, os.environ.get('CURVES', 'curves_default.npz')))
    out['phys'] = {}
    for nm, ph in zip(C['names'], C['phi']):
        nm = str(nm); cce = np.interp(z, C['z_um'], np.maximum.accumulate(np.clip(ph, 0, 1)), left=0, right=1)
        p0 = pulls(predict(cce))
        rr = least_squares(lambda q: pulls(predict(cce, *q)), [1.0, P.FANO, 0.0, 1.0], bounds=([0.5, 0.0, -0.1, 0.7], [2.0, 1.0, 0.1, 1.3]))
        out['phys'][nm] = dict(chi2=float((p0 ** 2).sum()), bands=bands(p0), chi2_det=float((rr.fun ** 2).sum()),
                               nuis=dict(zip(['res_scale', 'fano', 'dE0_keV', 'bkg_scale'], map(float, rr.x))))
    out['ndf_tail'] = nt
    out['flex_cce'] = dict(knots_um=KN.tolist(), phi=np.interp(KN, z, flex_cce(rf.x)).tolist(),
                           phi_det=np.interp(KN, z, flex_cce(rd.x[:nq])).tolist())
    json.dump(out, open(os.path.join(HERE, 'results', f"chi2_diag{os.environ.get('OUT_TAG', '')}.json"), 'w'), indent=1)
    for k in ('beta', 'flex', 'flex+det'):
        print(f"{k:9s} chi2 {out[k]['chi2']:6.1f}/{out[k]['ndf']}  " + '  '.join(f"{b}:{v['chi2']:.0f}/{v['nbins']}" for b, v in out[k]['bands'].items()),
              out[k].get('nuis', ''))
    for nm, v in out['phys'].items():
        print(f"{nm[:40]:40s} chi2 {v['chi2']:6.1f}  det-free {v['chi2_det']:6.1f}  " + '  '.join(f"{b}:{x['chi2']:.0f}" for b, x in v['bands'].items()),
              {k: round(x, 3) for k, x in v['nuis'].items()})
    np.savez(os.path.join(HERE, 'results', f"chi2_diag_pulls{os.environ.get('OUT_TAG', '')}.npz"), E=EC[tail], beta=rb.fun, flex=rf.fun, flexdet=rd.fun,
             **{'phys_' + str(i): pulls(predict(np.interp(z, C['z_um'], np.maximum.accumulate(np.clip(ph, 0, 1)), left=0, right=1)))
                for i, ph in enumerate(C['phi'])}, names=C['names'])
