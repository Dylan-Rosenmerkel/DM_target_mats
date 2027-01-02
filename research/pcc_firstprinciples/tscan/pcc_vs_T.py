"""Collection curve vs operating temperature and back-layer doping scale, everything at the operating T:
hole mobility (results/hole_mobility_fp_mott_Tscan.json), band-gap narrowing (results/bgn_rpa_Tscan.json), Fermi-Dirac/Mott
statistics and the ohmic contact (cce_models at T), SRH (Fossum, T-independent as in the default), Auger C(T, n) from the map
(ctn_fit.py: 'abs' = calculated x e-h Coulomb enhancement, 'abs_ee' = also e-e repulsion, 'anch' = measured 300 K size x calculated T dependence).
Profile: default (tail/default_profile.default_table: our SIMS + our in-diffusion tail since Dec 18), scaled by f = 0.5 / 1 / 2 (layer doping as a variable).
-> results/pcc_vs_T.json, figures/pcc_vs_T.png"""
import json, os, sys, io, contextlib
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
sys.path[:0] = [HERE, os.path.join(TOP, 'tail'), os.path.join(TOP, 'auger'), TOP]
with contextlib.redirect_stdout(io.StringIO()):
    from compare_paula import cm  # noqa: E402
import default_profile as dp  # noqa: E402
import ctn_fit as CF  # noqa: E402
RES = os.path.join(TOP, 'results'); Z = np.linspace(0, 40, 8001)
MOB = json.load(open(os.path.join(RES, 'hole_mobility_fp_mott_Tscan.json')))
BGN = json.load(open(os.path.join(RES, 'bgn_rpa_Tscan.json')))
_mob0, _bgn0 = cm.mobility_p, cm.bgn_table


def set_T(T):
    t = MOB['T'][f'{T:.0f}']['table']; lN = np.log([r['N'] for r in t]); lm = np.log([r['mu'] for r in t])
    cm.mobility_p = lambda N, T_=T: np.exp(np.interp(np.log(np.maximum(N, 1.0)), lN, lm))
    d = BGN['T'][f'{T:.0f}']; ln = np.log10([r['n_cm3'] for r in d]); tb = np.array([r['dEg'] for r in d]); o = np.argsort(ln)
    cm.bgn_table = lambda N, T_=T: np.interp(np.log10(np.maximum(cm.free_electrons_fd(np.maximum(np.asarray(N, float), 1.0), T_), 1.0)), ln[o], tb[o])


def run(T, law, f=1.0):
    z, N = dp.default_table(Z); tab = (z, np.maximum(N * f, 1.0))
    mob0, bgn0 = cm.mobility_p, cm.bgn_table                # restore whatever is installed now (not at import time)
    set_T(T)
    try:
        phi = cm.cce('H4', Z, S_cm_s=cm.s_ohmic(T), T=T, C_auger=CF.laws()[law](float(T)), table=tab)
    finally:
        cm.mobility_p, cm.bgn_table = mob0, bgn0
    phi = np.maximum.accumulate(np.clip(np.asarray(phi), 0, 1))
    return phi, [float(np.interp(q, phi, Z)) for q in (0.1, 0.5, 0.9)]


if __name__ == '__main__':
    TS = [float(t) for t in MOB['T']]
    out = dict(doc=__doc__.split('->')[0], rows=[]); curves = {}
    for law in [k for k in ('abs', 'abs_ee', 'anch') if k in CF.laws()]:
        for f in (0.5, 1.0, 2.0):
            for T in sorted(TS):
                phi, c = run(T, law, f)
                out['rows'].append(dict(law=law, f=f, T=T, z10=c[0], z50=c[1], z90=c[2]))
                curves[f'{law} f{f:g} T{T:.0f}'] = phi
                print(f'{law:4s} doping x{f:<3g} T {T:5.0f} K: 10/50/90 % at ' + '/'.join(f'{x:.2f}' for x in c) + ' um', flush=True)
    json.dump(out, open(os.path.join(RES, 'pcc_vs_T.json'), 'w'), indent=1)
    np.savez(os.path.join(HERE, 'curves_vs_T.npz'), z_um=Z, names=np.array(list(curves)), phi=np.array(list(curves.values())))
