"""Smooth C(T, n) from the Auger map (auger/run_auger_ctn.sh -> results/auger_{direct,pa}_ctn_*.json, plus the extra-seed
convergence runs at 1e18/1e19), our counting = physical.
- direct: log C = a0 + a1 x + a2 x^2 + a3 t      (x = log10 n - 19, t = ln(T/135))
- phonon-assisted: same form; each point's error = max(quoted, 15 %): seeds scatter about twice the quoted error.
- Coulomb enhancement g(T, n) from results/coulomb_enh.json (auger/coulomb_enh.py), interpolated in (log n, T).
Laws offered to the collection model (cm^6/s, n in cm^-3):
  C_abs(T, n)    = g (C_dir + C_pa)                          fully calculated, no measured input
  C_calc(T, n)   = C_dir + C_pa                              without the enhancement
  C_anch(T, n)   = 2.8e-31 x [g(C_dir+C_pa)](T, n) / [g(C_dir+C_pa)](300 K, n)   measured 300 K size, calculated T dependence
-> results/auger_ctn_fit.json, figures/pcc_auger_ctn.png
Default since Dec 19 (user): both maps on the 18-function Wannier model (AUGER_*_MODEL=hot18); AUGER_DIRECT_MODEL=AUGER_PA_MODEL=8wf
reproduces the earlier 8-function production fit (results/auger_ctn_fit_8wf.json)."""
import glob, json, os, re
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE); RES = os.path.join(TOP, 'results')
SIG = '0.006'


def load():
    rows = []
    # phonon-assisted: default = the 8-function production map (+ its convergence runs); opt-in AUGER_PA_MODEL=hot18 uses only
    # the 18-function map (run_auger_ctn.sh WDIR=..., SFX=_hot18, MODES=pa; Dec 18 night). The two are never mixed.
    pm = os.environ.get('AUGER_PA_MODEL', 'hot18')          # Dec 19 (user): 18-function model is the default; '8wf' = old production map
    pm = '' if pm == '8wf' else pm
    if pm:
        pfiles = glob.glob(os.path.join(RES, f'auger_pa_ctn_*_{pm}.json'))
    else:
        pfiles = [f for f in glob.glob(os.path.join(RES, 'auger_pa_ctn_*.json')) if not re.search(r'_hot\d+\.json$', f)] \
            + glob.glob(os.path.join(RES, 'auger_pa_w12_*_conv*.json')) + glob.glob(os.path.join(RES, 'auger_pa_w12_300_1e19_eta1p25_*.json'))
    for f in pfiles:
        d = json.load(open(f)); a = d['args']; e = d['eta_fit']
        rows.append(dict(kind='pa', T=a['T'], n=a['n'], C=e['b'], err=max(e.get('b_err', 0.15 * e['b']), 0.15 * e['b']), f=os.path.basename(f)))
    # direct process: default = the 8-function production model (files without a model suffix); opt-in AUGER_DIRECT_MODEL=hot18
    # uses the 18-function model map (run_auger_ctn.sh WDIR=..., SFX=_hot18, Dec 18) instead. The two are never mixed.
    dm = os.environ.get('AUGER_DIRECT_MODEL', 'hot18')      # Dec 19 (user): 18-function default; '8wf' = old production map
    dm = '' if dm == '8wf' else dm
    dfiles = [f for f in glob.glob(os.path.join(RES, 'auger_direct_ctn_*.json'))
              if (f.endswith(f'_{dm}.json') if dm else not re.search(r'_hot\d+\.json$', f))]
    for f in dfiles:
        d = json.load(open(f)); a = d['args']; c = d['C'][SIG]
        rows.append(dict(kind='direct', T=a['T'], n=a['n'], C=c['C_cm6_s'], err=max(c['err'], 0.03 * c['C_cm6_s']), f=os.path.basename(f)))
    return rows


def design(T, n):
    x = np.log10(n) - 19; t = np.log(np.asarray(T, float) / 135.0)
    return np.stack([np.ones_like(x), x, x ** 2, t], -1)


def fit(rows, kind):
    r = [q for q in rows if q['kind'] == kind]
    T = np.array([q['T'] for q in r]); n = np.array([q['n'] for q in r]); y = np.log([q['C'] for q in r])
    w = 1 / (np.array([q['err'] / q['C'] for q in r]))
    A = design(T, n)
    p, *_ = np.linalg.lstsq(A * w[:, None], y * w, rcond=None)
    res = (y - A @ p) * w; chi2 = float(res @ res); dof = max(len(y) - len(p), 1)
    cov = np.linalg.inv((A * w[:, None]).T @ (A * w[:, None])) * max(chi2 / dof, 1.0)
    return dict(p=p.tolist(), cov=cov.tolist(), chi2=chi2, dof=dof, npts=len(y))


_FINE = os.path.join(RES, 'coulomb_enh_fine.json')
_LIND = os.path.join(RES, 'coulomb_enh_lindhard.json')


def _load_g(src=None):
    """src: None/'tf' = Thomas-Fermi screening (fine grid if present); 'lindhard' = q-dependent RPA screening."""
    src = src or os.environ.get('CE_SRC', 'tf')
    if src == '3body_pimc':                             # check (Dec 18): g3 straight from the path integral at T_eff, bound pair states included
        G = [dict(T=r['T'], n=r['n'], g=r['Teff']['g3'][0], g_eeh=r['Teff']['g3'][0]) for r in json.load(open(os.path.join(RES, 'coulomb_3body.json')))['rows']]
    elif src == '3body':                                # one hole + two electrons, PIMC (auger/coulomb_3body.py): 'g' = g3
        G = [dict(T=r['T'], n=r['n'], g=r['g3'], g_eeh=r['g3']) for r in json.load(open(os.path.join(RES, 'coulomb_3body.json')))['rows']]
    else:
        path = _LIND if src == 'lindhard' else (_FINE if os.path.exists(_FINE) else os.path.join(RES, 'coulomb_enh.json'))
        G = json.load(open(path))['rows']
    GT = sorted({r['T'] for r in G}); GN = sorted({r['n'] for r in G})
    tab = {key: np.array([[[r[key] for r in G if r['T'] == T and r['n'] == n][0] for n in GN] for T in GT])
           for key in ('g', 'g_eeh') if all(r.get(key) for r in G)}
    return GT, GN, tab


_GSRC = {}


def g(T, n, key='g', src=None):
    """e-h attraction only ('g', upper) or with the e-e repulsion ('g_eeh', lower; fine grid only)."""
    from scipy.interpolate import RegularGridInterpolator
    src = src or os.environ.get('CE_SRC', 'tf')
    if src not in _GSRC: _GSRC[src] = _load_g(src)
    _GT, _GN, _TAB = _GSRC[src]
    f = RegularGridInterpolator((np.array(_GT, float), np.log10(_GN)), np.log(_TAB[key]), bounds_error=False, fill_value=None)
    T = np.broadcast_to(np.asarray(T, float), np.shape(n)); x = np.clip(np.log10(np.maximum(n, 1.0)), np.log10(_GN[0]), np.log10(_GN[-1]))
    return np.exp(f(np.stack([np.clip(T, _GT[0], _GT[-1]), x], -1)))


def laws(F=None, src=None):
    F = F or json.load(open(os.path.join(RES, 'auger_ctn_fit.json')))
    pd, pp = np.array(F['direct']['p']), np.array(F['pa']['p'])
    def calc(T, n):
        sh = np.shape(n); n = np.clip(np.atleast_1d(np.asarray(n, float)), 1e18, 2e20)   # constant outside the computed range
        out = np.exp(design(np.full_like(n, T), n) @ pd) + np.exp(design(np.full_like(n, T), n) @ pp)
        return out.reshape(sh)
    C_calc = lambda T: (lambda n: calc(T, n))
    C_abs = lambda T: (lambda n: np.reshape(g(T, np.clip(np.atleast_1d(np.asarray(n, float)), 1e18, 2e20), 'g', src), np.shape(n)) * calc(T, n))
    C_anch = lambda T: (lambda n: 2.8e-31 * C_abs(T)(n) / C_abs(300.0)(n))
    out = dict(calc=C_calc, abs=C_abs, anch=C_anch)
    out['abs_ee'] = lambda T: (lambda n: np.reshape(g(T, np.clip(np.atleast_1d(np.asarray(n, float)), 1e18, 2e20), 'g_eeh', src), np.shape(n)) * calc(T, n))
    out['anch_ee'] = lambda T: (lambda n: 2.8e-31 * out['abs_ee'](T)(n) / out['abs_ee'](300.0)(n))
    return out


if __name__ == '__main__':
    rows = load()
    F = dict(doc=__doc__.split('->')[0], direct=fit(rows, 'direct'), pa=fit(rows, 'pa'), points=rows)
    _dm = os.environ.get('AUGER_DIRECT_MODEL', 'hot18'); _pm = os.environ.get('AUGER_PA_MODEL', 'hot18')
    # default (both 18-function) -> auger_ctn_fit.json; both '8wf' -> auger_ctn_fit_8wf.json; mixed -> auger_ctn_fit_dir{dm}_pa{pm}.json
    _tag = '' if (_dm, _pm) == ('hot18', 'hot18') else ('8wf' if (_dm, _pm) == ('8wf', '8wf') else f'dir{_dm}_pa{_pm}')
    json.dump(F, open(os.path.join(RES, 'auger_ctn_fit.json' if not _tag else f'auger_ctn_fit_{_tag}.json'), 'w'), indent=1)
    for k in ('direct', 'pa'):
        print(k, F[k]['npts'], 'points, chi2/dof %.1f/%d' % (F[k]['chi2'], F[k]['dof']), 'p', np.round(F[k]['p'], 3))
    L = laws(F)
    for T in (100, 135, 185, 250, 300):
        print(T, 'K  C_abs(1e19,1e20) = %.2e %.2e   C_anch = %.2e %.2e' % (L['abs'](T)(1e19), L['abs'](T)(1e20), L['anch'](T)(1e19), L['anch'](T)(1e20)))
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    cols = {100: '#257de0', 135: '#00b894', 185: '#f2a600', 250: '#f47230', 300: '#ee7fac'}
    fig, (a, b) = plt.subplots(1, 2, figsize=(13, 5.2))
    nn = np.logspace(18, np.log10(2e20), 60)
    for T, c in cols.items():
        for kind, mk, ax in (('direct', 's', a), ('pa', 'o', a)):
            r = [q for q in rows if q['kind'] == kind and q['T'] == T]
            if r: ax.errorbar([q['n'] for q in r], [q['C'] * 1e32 for q in r], yerr=[q['err'] * 1e32 for q in r], fmt=mk, color=c, ms=5,
                              mfc='white' if kind == 'pa' else c, lw=1, capsize=2)
        a.plot(nn, np.exp(design(np.full_like(nn, T), nn) @ np.array(F['direct']['p'])) * 1e32, color=c, lw=1.5)
        a.plot(nn, np.exp(design(np.full_like(nn, T), nn) @ np.array(F['pa']['p'])) * 1e32, color=c, lw=1.5, ls='--')
        b.plot(nn, L['abs'](T)(nn) * 1e31, color=c, lw=2, label=f'{T} K')
    a.set(xscale='log', xlabel='electron density (cm⁻³)', ylabel='Auger coefficient (10⁻³² cm⁶/s)',
          title='(a) Calculated: direct (squares, solid) and phonon-assisted (circles, dashed)')
    b.axhspan(2.5, 3.1, color='0.88', lw=0); b.text(1.1e18, 2.6, 'measured, 300 K', fontsize=8.5, color='#666666')
    b.set(xscale='log', xlabel='electron density (cm⁻³)', ylabel='Auger coefficient (10⁻³¹ cm⁶/s)',
          title='(b) With the Coulomb enhancement, by temperature')
    b.legend(frameon=False, fontsize=9)
    fig.tight_layout(); fig.savefig(os.path.join(TOP, 'figures', 'pcc_auger_ctn.png'), dpi=160)
