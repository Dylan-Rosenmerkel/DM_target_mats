"""Dec 18 (opt-in investigation, question 3/4): checks of the device-model bookkeeping of the non-parabolic band.
variants(mob_from, C0) -> {label: run_custom kwargs} for np_inv_curves.py SET=extra:
  - 'p0-equivalent full, low-density offset NOT removed': nonpar_curves.py subtracted d_lnp0(1e16) (the thermal N_c change)
    as an n_i double count. cce_models normalises ln p0 to its maximum, so a constant cannot matter: this checks it.
  - 'all consistent, N_c from the bgn masses': the consistent variant with the DOS mass of the BGN calculation
    (ML 0.94, MT 0.1915; N_c x 0.987 at 135 K) instead of the DFT-box N_c of the default statistics (DOS mass 0.333).
  - 'all consistent' (repeated here as the reference of this set)."""
import json, os
import numpy as np
import np_inv_lib as L


def variants(mob_from, C0):
    out = {}
    _, _, P = L.parts('135')
    off135 = None
    base, npj = L.load_rows('135')
    off = {T: L.KB * float(T) * L.load_rows(T)[1][0]['d_lnp0'] for T in ('135', '300')}
    fn = L.eff_table('full_nooffset', 'full', extra=lambda T, g: off[f'{T:.0f}'] * np.ones_like(g))
    out['p0-equivalent full, low-density offset NOT removed'] = dict(bgn_fn=fn)
    npg = L.np_gap_table()
    mob = mob_from(os.path.join(L.RES, 'np_inv_mobility_135.json'))
    g = json.load(open(os.path.join(L.RES, 'np_inv_auger_g.json')))
    lg = np.log10(g['n']); lr = np.log(np.array(g['g_np']) / np.array(g['g_par']))
    Cnp = lambda n: C0(n) * np.exp(np.interp(np.log10(np.clip(np.maximum(n, 1.0), 1e18, 2e20)), lg, lr))
    eg, lnp, lpa, d = L.fnp_table(135.0)
    sys_path_nc = json.load(open(os.path.join(L.RES, 'nc_dft.json')))['T']['135']['Nc']
    nc_scale = d['Nc_np_over_par'] * d['Nc_par_cm3'] / sys_path_nc
    out['all consistent'] = dict(bgn_fn=npg, stats=True, mob=mob, C=Cnp)
    out[f'all consistent, N_c from the bgn masses (x{nc_scale:.3f})'] = dict(bgn_fn=npg, stats=True, mob=mob, C=Cnp, Nc_scale=nc_scale)
    return out


# ------------------------------------------------------------------------------------------------ correlated donors (question 4)
def corr_delta(tf_key, model):
    """(log10 n, Delta dEg in eV) at 135 K from results/np_inv_bgn_corr.json: dEg with the Debye-Hueckel donor structure factor
    minus dEg with S = 1, for model 'par' or 'np'; tapered linearly in log n to 0 at 1e17 (S -> 1 there)."""
    d = json.load(open(os.path.join(L.RES, 'np_inv_bgn_corr.json')))['rows']
    ln = np.log10([r['n_cm3'] for r in d]); dl = np.array([r[model][tf_key]['dEg'] - r[model]['S1']['dEg'] for r in d])
    return np.r_[17.0, ln], np.r_[0.0, dl]


def corr_tables(tf_key):
    """p0-equivalent tables: parabolic default + correlated-donor change; non-parabolic np gap + its correlated change."""
    lnp, dp = corr_delta(tf_key, 'par')
    out = {'doc': f'np_inv: default (parabolic) dEg + correlated-donor change ({tf_key}; applied at 135 K only)', 'T': {}}
    for T in ('135', '300'):
        base, _ = L.load_rows(T)
        out['T'][T] = [{'N': r['N'], 'n_cm3': r['n_cm3'], 'dEg_default': r['dEg'],
                        'dEg': r['dEg'] + (float(np.interp(np.log10(r['n_cm3']), lnp, dp)) if T == '135' else 0.0)} for r in base]
    fn_par = f'np_inv_bgn_corr_par_{tf_key}.json'
    json.dump(out, open(os.path.join(L.RES, fn_par), 'w'), indent=1)
    lnn, dn_ = corr_delta(tf_key, 'np')
    npj = json.load(open(os.path.join(L.RES, L.np_gap_table())))
    for T, rows in npj['T'].items():
        for r in rows:
            r['dEg'] = r['dEg'] + (float(np.interp(np.log10(r['n_cm3']), lnn, dn_)) if T == '135' else 0.0)
    npj['doc'] = f'np_inv: non-parabolic dEg + correlated-donor change ({tf_key}, 135 K only)'
    fn_np = f'np_inv_bgn_npgap_corr_{tf_key}.json'
    json.dump(npj, open(os.path.join(L.RES, fn_np), 'w'), indent=1)
    return fn_par, fn_np


def variants_corr(mob_from, C0):
    base = variants(mob_from, C0)['all consistent']
    out = {}
    for tf in ('Tf1050C', 'Tf800C'):
        fp, fn = corr_tables(tf)
        out[f'parabolic + correlated donors ({tf[2:]})'] = dict(bgn_fn=fp)
        out[f'all consistent + correlated donors ({tf[2:]})'] = dict(base, bgn_fn=fn)
    out['all consistent'] = base
    return out
