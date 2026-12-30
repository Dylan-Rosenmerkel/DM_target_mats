"""Dec 18 (opt-in, investigation only): why does the non-parabolic conduction band make the Fe-55 fold worse?
Shared helpers for np_inv_curves.py / np_inv_fold.py / np_inv_summary.py. Nothing here changes a default: every swap is done at
run time on module attributes and undone afterwards; every file written is named np_inv_*.

Pieces:
  eff_table()      p0-equivalent gap tables (bgn_rpa.json format) built from results/bgn_rpa_nonpar.json, written as
                   results/np_inv_bgn_<tag>.json and read through predict_cce.set_bgn (env BGN_JSON);
  fnp()            the non-interacting electron density of the non-parabolic valley (bgn_nonpar.NPValley, DFT table dispersion)
                   as a function of the reduced Fermi level, normalised to its own non-degenerate limit: F_np(eta) replaces the
                   parabolic F_1/2 in cce_models.fermi_eta (so n(N), eta(N), dn/dmu all follow the real valley DOS);
  install_stats()  puts F_np into cce_models.fermi_eta (calculated donor statistics, DFT N_c(T) as in the default);
  ks_ratio()       (dn/dmu)_np / (dn/dmu)_par at the same n (screening wavevector squared ratio).
"""
import json, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
RES = os.path.join(TOP, 'results')
KB = 8.617333e-5


def load_rows(T='135'):
    base = json.load(open(os.path.join(RES, 'bgn_rpa.json')))['T'][T]
    npj = json.load(open(os.path.join(RES, 'bgn_rpa_nonpar.json')))['T'][T]
    for ra, rb in zip(base, npj):
        assert abs(ra['N'] / rb['N'] - 1) < 1e-9 and abs(rb['par']['dEg'] - ra['dEg']) < 1e-6
    return base, npj


def parts(T='135'):
    """log10 n grid, default dEg, and the pieces of the non-parabolic change of ln p0 (in eV, p0-equivalent):
    full = kT (d_lnp0 - d_lnp0(low n)), gap = dEg_np - dEg_par, eta = -kT (d_eta0 - d_eta0(low n))."""
    base, npj = load_rows(T)
    kT = KB * float(T)
    ln = np.log10([r['n_cm3'] for r in base]); d0 = np.array([r['dEg'] for r in base])
    gap = np.array([r['np']['dEg'] - r['par']['dEg'] for r in npj])
    deta = np.array([r['d_eta0'] for r in npj])
    eta = -kT * (deta - deta[0])
    full = kT * (np.array([r['d_lnp0'] for r in npj]) - npj[0]['d_lnp0'])    # = (gap - gap[0]) + eta (as nonpar_curves.py)
    return ln, d0, dict(full=full, gap=gap - gap[0], eta=eta)


def eff_table(tag, piece='full', n_thr=None, side=None, extra=None):
    """Write results/np_inv_bgn_<tag>.json: dEg = default + Delta, Delta = parts()[piece] (optionally restricted to the field
    change below / above n_thr: below = min(Delta, Delta(n_thr)), above = Delta - below; the two add up to the full change).
    extra: optional callable (T, log10 n) -> additional p0-equivalent eV. Returns the file name."""
    out = {'doc': f'np_inv p0-equivalent gap table, piece={piece} n_thr={n_thr} side={side} (fe55fold/np_inv_lib.py)', 'T': {}}
    for T in ('135', '300'):
        ln, d0, P = parts(T)
        D = P[piece]
        grid = ln
        if n_thr is not None:
            lt = np.log10(n_thr)
            grid = np.unique(np.r_[ln, lt])
            D = np.interp(grid, ln, D); d0g = np.interp(grid, ln, d0)
            Dt = np.interp(lt, ln, P[piece])
            below = np.minimum(D, Dt)          # Delta is monotone increasing in n
            D = below if side == 'below' else D - below
        else:
            d0g = d0
        tot = d0g + D + (extra(float(T), grid) if extra else 0.0)
        out['T'][T] = [{'N': float(10 ** g), 'n_cm3': float(10 ** g), 'dEg': float(t), 'dEg_default': float(a), 'delta': float(x)}
                       for g, t, a, x in zip(grid, tot, d0g, D)]
    fn = f'np_inv_bgn_{tag}.json'
    json.dump(out, open(os.path.join(RES, fn), 'w'), indent=1)
    return fn


def np_gap_table():
    """The non-parabolic gap itself (np dEg, indexed by n) for the consistent-statistics variants: results/np_inv_bgn_npgap.json."""
    out = {'doc': 'np_inv: bgn_rpa_nonpar np dEg as a bgn_rpa-format table (fe55fold/np_inv_lib.py)', 'T': {}}
    for T in ('135', '300'):
        base, npj = load_rows(T)
        out['T'][T] = [{'N': r['N'], 'n_cm3': r['n_cm3'], 'dEg': r['np']['dEg'], 'dEg_par': r['par']['dEg']} for r in npj]
    json.dump(out, open(os.path.join(RES, 'np_inv_bgn_npgap.json'), 'w'), indent=1)
    return 'np_inv_bgn_npgap.json'


# ------------------------------------------------------------------------------------------------ non-parabolic statistics
_FNP = {}


def _bgn_modules():
    sys.path[:0] = [os.path.join(TOP, 'bgn'), os.path.join(TOP, 'transport')]
    import bgn_rpa as B
    import bgn_nonpar as NP
    return B, NP


def fnp_table(T=135.0, src='dft', fit='table'):
    """eta grid, ln F_np(eta), ln F_par(eta) and ln of (dn/deta) for both, normalised to the non-degenerate limit
    (F -> e^eta). Cached in results/np_inv_fnp_<T>.json."""
    key = (float(T), src, fit)
    if key in _FNP:
        return _FNP[key]
    fn = os.path.join(RES, f'np_inv_fnp_{T:.0f}_{src}_{fit}.json')
    if os.path.exists(fn):
        d = json.load(open(fn))
    else:
        B, NP = _bgn_modules()
        disp = NP.Dispersion.from_fit(src, fit)
        eg = np.linspace(-30.0, 40.0, 701)
        dens = {}
        for lab, dp in (('np', disp), ('par', NP.DISP_PAR)):
            n = np.array([6 * NP.NPValley(float(e), T, disp=dp, nk=6000).n for e in eg])      # 1/A^3, 6 valleys x 2 spins
            dens[lab] = n
        lim = {lab: float(np.exp(np.log(v[:40]) - eg[:40]).mean()) for lab, v in dens.items()}
        d = dict(T=T, src=src, fit=fit, eta=eg.tolist(), Nc_np_over_par=lim['np'] / lim['par'],
                 Nc_par_cm3=lim['par'] * 1e24, lnF_np=np.log(dens['np'] / lim['np']).tolist(),
                 lnF_par=np.log(dens['par'] / lim['par']).tolist(),
                 note='F(eta) = n(eta) / [n(eta) e^-eta as eta -> -inf]; NPValley with bgn_rpa masses (MD = 0.3255), 6 valleys')
        json.dump(d, open(fn, 'w'), indent=0)
    eg = np.array(d['eta']); out = (eg, np.array(d['lnF_np']), np.array(d['lnF_par']), d)
    _FNP[key] = out
    return out


def F_func(T=135.0, which='np'):
    eg, lnp, lpa, _ = fnp_table(T)
    lf = lnp if which == 'np' else lpa
    from scipy.interpolate import CubicSpline
    cs = CubicSpline(eg, lf - eg)                     # smooth: ln F - eta -> 0 at low eta

    def F(e):
        e = np.asarray(e, float)
        x = np.clip(e, eg[0], eg[-1])
        val = np.exp(cs(x) + x)
        hi = e > eg[-1]                               # beyond the grid: parabolic-like continuation of the last slope (unused)
        if np.any(hi):
            s = (lf[-1] - lf[-2]) / (eg[-1] - eg[-2])
            val = np.where(hi, np.exp(lf[-1] + s * (e - eg[-1])), val)
        lo = e < eg[0]
        return np.where(lo, np.exp(e), val)
    return F


def install_stats(cm, T=135.0, which='np', Nc_scale=1.0):
    """cce_models.fermi_eta with F_np (or the bgn-mass parabola 'par' for a check) in place of F_1/2; same calculated donor
    statistics and DFT N_c(T) as the default. Returns a restore() callable."""
    sys.path.insert(0, os.path.join(TOP, 'mott'))
    import install as donor_install
    old = cm.fermi_eta
    cm.fermi_eta = donor_install.make_fermi_eta(F_func(T, which), 'donor_mott.json', Nc_scale=Nc_scale)

    def restore():
        cm.fermi_eta = old
    return restore


def ks_ratio(T=135.0):
    """(dn/dmu)_np / (dn/dmu)_par at the same n (both with the bgn masses), as a function of n (cm^-3)."""
    eg, lnp, lpa, d = fnp_table(T)
    # dn/deta in absolute units: n = Nc_x F_x(eta)
    Fn, Fp = np.exp(lnp) * d['Nc_np_over_par'], np.exp(lpa)
    dn_n, dn_p = np.gradient(Fn, eg), np.gradient(Fp, eg)
    ln_n, ln_p = np.log(Fn), np.log(Fp)

    def r(n_rel):
        """n_rel: n / Nc_par (dimensionless)."""
        x = np.log(np.asarray(n_rel, float))
        return np.interp(x, ln_n, dn_n) / np.interp(x, ln_p, dn_p)
    return lambda n_cm3: r(np.asarray(n_cm3, float) / d['Nc_par_cm3'])


def crossings(z, phi, levels=(0.1, 0.5, 0.9)):
    return [float(np.interp(l, phi, z)) for l in levels]
