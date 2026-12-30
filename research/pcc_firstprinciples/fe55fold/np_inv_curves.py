"""Dec 18 (opt-in investigation): collection curves for the non-parabolic BGN decomposition and the consistent-DOS variants.
Same machinery as nonpar_curves.py (H4, default profile, default Auger law, fp mobility, Fossum SRH, 135 K). Nothing fitted.

  SET=decomp  (question 1) -> curves_np_inv_decomp.npz
     this work | full (= nonpar_curves) | gap part only | Fermi-level (eta) part only |
     full change below / above 3e19 | below / above 1e20   (below + above = full, as a change of the field d ln p0/dz)
  SET=consist (question 2) -> curves_np_inv_consist.npz
     this work | p0-equivalent full (= nonpar_curves) | statistics only (F_np in fermi_eta: eta, n(N), ionization) |
     statistics + non-parabolic gap (consistent p0) | + minority-hole mobility with non-parabolic screening |
     + Auger Coulomb factor with non-parabolic screening | mobility only | Auger only
     (mobility / Auger pieces need results/np_inv_mobility_135.json and results/np_inv_auger_g.json; skipped if absent)
  SET=extra (question 3/4) -> curves_np_inv_extra.npz   (see np_inv_extra.py for the tables it reads)
  SET=corr  (question 4) -> curves_np_inv_corr.npz: correlated donor positions (bgn/np_inv_bgn_corr.py) on the parabolic
     default and on the all-consistent non-parabolic variant
Fold: CURVES=curves_np_inv_<set>.npz OUT_TAG=_np_inv_<set> python np_inv_fold.py"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
sys.path[:0] = [TOP, os.path.join(TOP, 'tail'), HERE]
import np_inv_lib as L  # noqa: E402
import compare_paula_recomputed as r  # noqa: E402
import default_profile as dp  # noqa: E402

SET = os.environ.get('SET', 'decomp')
pc, cm = r.pc, r.pc.cm
pc.set_bgn(pc.BGN_DEFAULT)
C0 = r.auger_C(); tab = dp.default_table(r.ZG)
cur = {'this work': r.run('H4', tab, 'fp', C0)}


def with_bgn(fn, C=None, mob='fp'):
    os.environ['BGN_JSON'] = fn; pc.set_bgn(pc.BGN_DEFAULT)
    try:
        return r.run('H4', tab, mob, C or C0)
    finally:
        os.environ.pop('BGN_JSON'); pc.set_bgn(pc.BGN_DEFAULT)


def mob_from(path):
    """minority-hole mobility table (np_inv_mobility.py) installed in place of the 'fp' one (run with mob='fp' then patched)."""
    d = json.load(open(path)); tb = d['table']
    lN = np.log([x['N'] for x in tb]); lm = np.log([x['mu'] for x in tb])
    return lambda N, T_=135.0: np.exp(np.interp(np.log(np.maximum(N, 1.0)), lN, lm))


def run_custom(bgn_fn=None, stats=False, mob=None, C=None, Nc_scale=1.0):
    """H4 with optional: BGN table file, non-parabolic statistics in fermi_eta, mobility function, Auger law."""
    restore = L.install_stats(cm, Nc_scale=Nc_scale) if stats else (lambda: None)
    try:
        if bgn_fn:
            os.environ['BGN_JSON'] = bgn_fn
        pc.set_bgn(pc.BGN_DEFAULT)                  # re-index the table by n of the current statistics
        pc.set_transport('fp', 'fossum')
        if mob is not None:
            cm.mobility_p = mob
        phi = cm.cce('H4', r.ZG, S_cm_s=cm.s_ohmic(r.T), T=r.T, C_auger=C or C0, table=tab)
        return np.asarray(phi)
    finally:
        pc.set_transport(); restore(); os.environ.pop('BGN_JSON', None); pc.set_bgn(pc.BGN_DEFAULT)


if SET == 'decomp':
    cur['non-parabolic, full (p0-equivalent)'] = with_bgn(L.eff_table('full', 'full'))
    cur['gap part only'] = with_bgn(L.eff_table('gap', 'gap'))
    cur['Fermi-level part only'] = with_bgn(L.eff_table('eta', 'eta'))
    for nt, lab in ((3e19, '3e19'), (1e20, '1e20')):
        cur[f'full change below n = {lab}'] = with_bgn(L.eff_table(f'below{lab}', 'full', nt, 'below'))
        cur[f'full change above n = {lab}'] = with_bgn(L.eff_table(f'above{lab}', 'full', nt, 'above'))
    # sanity: the reproduction must equal curves_nonpar.npz
    ref = np.load(os.path.join(HERE, 'curves_nonpar.npz'))['phi'][1]
    dmax = float(np.abs(np.maximum.accumulate(np.clip(cur['non-parabolic, full (p0-equivalent)'], 0, 1)) - ref).max())
    print('reproduction of curves_nonpar.npz: max |dphi| =', dmax)
elif SET == 'consist':
    cur['non-parabolic, full (p0-equivalent)'] = with_bgn(L.eff_table('full', 'full'))
    cur['check: parabolic F in fermi_eta (bgn masses)'] = None
    restore = L.install_stats(cm, which='par')
    try:
        pc.set_bgn(pc.BGN_DEFAULT); cur['check: parabolic F in fermi_eta (bgn masses)'] = r.run('H4', tab, 'fp', C0)
    finally:
        restore(); pc.set_bgn(pc.BGN_DEFAULT)
    npg = L.np_gap_table()
    cur['statistics only (eta, n, ionization)'] = run_custom(stats=True)
    cur['statistics + gap (consistent p0)'] = run_custom(bgn_fn=npg, stats=True)
    fm = os.path.join(L.RES, 'np_inv_mobility_135.json')
    fa = os.path.join(L.RES, 'np_inv_auger_g.json')
    mob = mob_from(fm) if os.path.exists(fm) else None
    Cnp = None
    if os.path.exists(fa):
        g = json.load(open(fa))
        lg = np.log10(g['n']); lr = np.log(np.array(g['g_np']) / np.array(g['g_par']))
        Cnp = lambda n: C0(n) * np.exp(np.interp(np.log10(np.clip(np.maximum(n, 1.0), 1e18, 2e20)), lg, lr))
    if mob is not None:
        cur['p0 + mobility (np screening)'] = run_custom(bgn_fn=npg, stats=True, mob=mob)
        cur['mobility only (np screening)'] = run_custom(mob=mob)
    if Cnp is not None:
        cur['p0 + mobility + Auger (all consistent)'] = run_custom(bgn_fn=npg, stats=True, mob=mob, C=Cnp)
        cur['Auger only (np screening)'] = run_custom(C=Cnp)
elif SET == 'extra':
    import np_inv_extra as X
    for lab, kw in X.variants(mob_from, C0).items():
        cur[lab] = run_custom(**kw)
elif SET == 'corr':
    import np_inv_extra as X
    for lab, kw in X.variants_corr(mob_from, C0).items():
        cur[lab] = run_custom(**kw)
else:
    raise SystemExit(SET)

cur = {k: v for k, v in cur.items() if v is not None}
phi = np.array([np.maximum.accumulate(np.clip(v, 0, 1)) for v in cur.values()])
np.savez(os.path.join(HERE, f'curves_np_inv_{SET}.npz'), z_um=r.ZG, names=np.array(list(cur)), phi=phi)
for k, v in zip(cur, phi):
    print(f'{k:58s}', '/'.join(f'{np.interp(q, v, r.ZG):.3f}' for q in (0.1, 0.5, 0.9)))
