"""Vetting of the 'measured' collection curve (the black points of pcc_measured_cce.png) -> results/vet_points.json, vet_points.npz

The black points invert the cumulative back-side spectrum: the fraction f(E) of back X-rays read below E is turned into a depth with
the absorption law (both Mn lines), and the collection there is set to E / E_peak. That inversion ignores the energy resolution, the
selection efficiency and the Fano/binomial spread, so it is an 'apparent' curve. Questions answered here:
  1 closure : simulate the spectrum of a KNOWN collection curve through the full fold model (resolution, efficiency, background, both
              lines), add Poisson noise to back and front, apply exactly the black-point inversion, and compare with the true curve.
              Also an efficiency-corrected inversion (divide by the relative efficiency before accumulating).
  2 band    : bootstrap (Poisson resampling of back and front) of the free monotone 16-knot curve of chi2_diag.py: an unfolded
              measured curve with an honest uncertainty band, as an alternative to the black points.
  3 syst    : the black points and the chi2 of the default curve under the fold/inversion inputs varied by plausible amounts
              (absorption length, K-beta share, back energy scale, resolution, Fano, background scale, efficiency on/off).
"""
import os, sys, json, time
import numpy as np
from scipy.optimize import least_squares
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
PARTS = sys.argv[1:] or ['closure', 'syst', 'band']     # before chi2_diag resets sys.argv
sys.path.insert(0, HERE)
import chi2_diag as Dg  # noqa: E402  (same fold: spectra, front fit, back scale, efficiency, templates)

EC, B, F, BKG, E_REL, tail, err = Dg.EC, Dg.B, Dg.F, Dg.BKG, Dg.E_REL, Dg.tail, Dg.err
dE = EC[1] - EC[0]; Eup = EC + dE / 2
LAM, LAM_B_FAC = Dg.LAM, 37.6 / 29.0
RNG = np.random.default_rng(int(os.environ.get('SEED', 7)))
NTOY = int(os.environ.get('NTOY', 200)); NBOOT = int(os.environ.get('NBOOT', 100))


def invert(sig, lam=LAM, rkb=None, eff=None, emax=5.3):
    """The black-point inversion of fig_measured_cce.curve (same steps); eff: divide the spectrum by it first (efficiency-corrected)."""
    rkb = Dg.rKB if rkb is None else rkb
    WA, WB = 1 / (1 + rkb), rkb / (1 + rkb); lamb = lam * LAM_B_FAC
    s = sig / eff if eff is not None else sig
    c = np.cumsum(s); N = s.sum()
    pk = (EC > 5.5) & (EC < 6.2); pk = pk & (s > 0.3 * s[pk].max())
    eka = float((EC[pk] * s[pk]).sum() / s[pk].sum()); ekb = eka * 6.4904 / 5.8951
    m = Eup <= emax
    f = c[m] / N; phi = Eup[m] / eka; z = np.zeros(m.sum())
    for i in range(len(f)):
        zb = np.interp(Eup[m][i] / ekb, phi[:i], z[:i]) if i > 0 and Eup[m][i] / ekb >= phi[0] else 0.0
        pa = (f[i] - WB * Dg.SL.depth_cdf(zb, lamb)[0]) / WA
        z[i] = float(Dg.SL.depth_of(min(max(pa, 0.0), 0.999), lam))
    return z, phi


def q3(z, y):
    y = np.maximum.accumulate(y)
    return [float(np.interp(q, y, z)) for q in (0.1, 0.5, 0.9)]


def true_curves():
    C = np.load(os.path.join(HERE, 'curves_default.npz')); out = {}
    for k in ('this work', 'H3 corrected (FD+Mott)'):
        out[k] = (C['z_um'], np.maximum.accumulate(np.clip(C['phi'][list(C['names']).index(k)], 0, 1)))
    d = json.load(open(os.path.join(HERE, 'results', 'chi2_diag.json')))
    out['best free curve'] = (np.r_[d['flex_cce']['knots_um'], 6.0], np.r_[d['flex_cce']['phi'], 1.0])
    return out


def closure():
    res = {}
    for name, (zt, pt) in true_curves().items():
        cce = np.interp(Dg.z, zt, pt, left=0, right=1)
        pred = Dg.predict(cce)                                         # expected back spectrum (signal x efficiency + background)
        sig_true = pred - BKG - Dg.ESC_B
        rows, rows_eff = [], []
        zg = np.linspace(0, 3, 61)
        for t in range(NTOY):
            Bs = RNG.poisson(np.maximum(pred, 0)).astype(float); Fs = RNG.poisson(np.maximum(F, 0)).astype(float)
            bkg_s = Fs - Dg.Nf * Dg.Mf
            for eff, bucket in ((None, rows), (E_REL, rows_eff)):
                z, y = invert(Bs - bkg_s - Dg.ESC_B, eff=eff)
                yy = np.interp(zg, z, np.maximum.accumulate(y), left=np.nan, right=np.nan)
                bucket.append((q3(z, y), yy))
        zn, yn = invert(sig_true)                                      # noiseless
        out = dict(true_q=q3(zt, pt), noiseless_q=q3(zn, yn))
        for lab, rr in (('plain', rows), ('eff_corrected', rows_eff)):
            Q = np.array([r[0] for r in rr]); Y = np.array([r[1] for r in rr])
            ptrue = np.interp(zg, zt, pt)
            out[lab] = dict(q_mean=Q.mean(0).tolist(), q_std=Q.std(0).tolist(), q_bias=(Q.mean(0) - np.array(q3(zt, pt))).tolist(),
                            phi_bias_vs_z=(np.nanmean(Y, 0) - ptrue).tolist(), phi_std_vs_z=np.nanstd(Y, 0).tolist())
        out['z_grid'] = zg.tolist()
        res[name] = out
        print(f"closure {name:28s} true {out['true_q']}  noiseless {np.round(out['noiseless_q'], 3).tolist()}  "
              f"plain bias {np.round(out['plain']['q_bias'], 3).tolist()} +- {np.round(out['plain']['q_std'], 3).tolist()}  "
              f"eff-corr bias {np.round(out['eff_corrected']['q_bias'], 3).tolist()}", flush=True)
    return res


def band():
    nq = len(Dg.KN) + 1; phis = []
    B0, F0 = Dg.B.copy(), Dg.F.copy()
    t0 = time.time()
    for b in range(NBOOT):
        Dg.B = RNG.poisson(B0).astype(float); Dg.F = RNG.poisson(F0).astype(float)
        Dg.BKG = Dg.F - Dg.Nf * Dg.Mf; Dg.err = np.sqrt(np.maximum(Dg.B + Dg.F, 1.0))
        r = Dg.fit_flex(False)
        phis.append(np.interp(Dg.KN, Dg.z, Dg.flex_cce(r.x)))
        if b % 10 == 0:
            print(f'bootstrap {b}/{NBOOT}  ({time.time() - t0:.0f} s)', flush=True)
    Dg.B, Dg.F = B0, F0; Dg.BKG = F0 - Dg.Nf * Dg.Mf; Dg.err = np.sqrt(np.maximum(B0 + F0, 1.0))
    P = np.array(phis)
    zz = np.linspace(0, 4, 401); Pz = np.array([np.interp(zz, np.r_[Dg.KN, 6.0], np.r_[p, 1.0]) for p in P])
    qs = np.array([q3(zz, p) for p in Pz])
    return dict(knots_um=Dg.KN.tolist(), phi_median=np.median(P, 0).tolist(), phi_lo=np.percentile(P, 16, 0).tolist(),
                phi_hi=np.percentile(P, 84, 0).tolist(), q_median=np.median(qs, 0).tolist(), q_std=qs.std(0).tolist(), n=len(P))


def syst():
    C = np.load(os.path.join(HERE, 'curves_default.npz'))
    cce0 = np.interp(Dg.z, C['z_um'], np.maximum.accumulate(np.clip(C['phi'][0], 0, 1)), left=0, right=1)
    chi = lambda pred: float((((B - pred) / err)[tail] ** 2).sum())
    base_pts = q3(*invert(B - BKG - Dg.ESC_B)); base_chi = chi(Dg.predict(cce0))
    out = dict(base=dict(points_q=base_pts, chi2_default=base_chi))
    rkb0 = Dg.rKB
    V = {'absorption length x0.95': dict(lam=0.95), 'absorption length x1.05': dict(lam=1.05),
         'K-beta share x0.8': dict(rkb=0.8), 'K-beta share x1.2': dict(rkb=1.2),
         'resolution x0.8': dict(rs=0.8), 'resolution x1.2': dict(rs=1.2), 'Fano 0.08': dict(fano=0.08), 'Fano 0.16': dict(fano=0.16),
         'background x0.9': dict(bk=0.9), 'background x1.1': dict(bk=1.1),
         'energy offset -20 eV': dict(de0=-0.02), 'energy offset +20 eV': dict(de0=0.02), 'efficiency off': dict(eff_off=True)}
    for k, v in V.items():
        lam = LAM * v.get('lam', 1.0); Dg.rKB = rkb0 * v.get('rkb', 1.0)
        er0 = Dg.E_REL
        if v.get('eff_off'):
            Dg.E_REL = np.ones_like(er0)
        pred = Dg.predict(cce0, rs=v.get('rs', 1.0), fano=v.get('fano', Dg.P.FANO), de0=v.get('de0', 0.0), bk=v.get('bk', 1.0), lam=lam)
        pts = q3(*invert(B - v.get('bk', 1.0) * BKG - Dg.ESC_B, lam=lam, rkb=Dg.rKB))
        out[k] = dict(points_q=pts, points_shift=(np.array(pts) - np.array(base_pts)).tolist(), chi2_default=chi(pred))
        Dg.rKB = rkb0; Dg.E_REL = er0
        print(f"syst {k:26s} points {np.round(pts, 3).tolist()} (shift {np.round(out[k]['points_shift'], 3).tolist()})  chi2(default) {out[k]['chi2_default']:.0f}", flush=True)
    return out


if __name__ == '__main__':
    parts = PARTS
    path = os.path.join(HERE, 'results', f"vet_points{os.environ.get('VTAG', '')}.json")
    res = json.load(open(path)) if os.path.exists(path) else {}
    for p in parts:
        res[p] = globals()[p]()
        json.dump(res, open(path, 'w'), indent=1)
    print('VET_DONE', parts)
