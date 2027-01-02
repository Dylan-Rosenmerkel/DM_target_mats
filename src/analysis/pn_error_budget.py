"""Error budget of the fully ab initio bulk p_n(E) (registry: docs/theory/dm_bulk_physics_2026-12-17.md sec. 5).

Every nuisance k is propagated through the WHOLE p_n table and gives a signed shift vector delta_k(E, n) at +1 sigma (for a
bracket [a, b]: delta = (b - a) / 2). The covariance of the table is C = sum_k delta_k delta_k^T + diag(stat); the shift vectors
are stored (not only C), so any derived quantity (rate in an n-electron bin, <n>, P(n >= 2)) gets its correlated error exactly.

How each nuisance is propagated:
  chain    : the full ab initio chain rebuilt with the shifted input (loss package -> band tables -> cascade) via abinitio_switch;
             read from data/si_ionization/abinitio/raw_{T}K{suffix}.json (yield_si_dm_abinitio.py outputs, same seed = common
             random numbers)
  variant  : the same chain, other model variant (all_X vs all_XW)
  mod      : the central cascade built in-process with one input shifted (phonon rates, ii rate, handover window, split rule, T),
             same seed (common random numbers)
Status of the sigma: 'computed' (from the physics / convergence), 'placeholder' (a stated bracket until the calculation in the
registry is done; reported separately so it can never be mistaken for a result), 'pending' (chain not yet run: not included).

  pair     : (2026-12-18) a difference of two chains with FIXED suffixes, scaled, applied to the central (a correction measured on
             a reference chain and transferred: k mesh on RPA, BSE form / mesh / direction quadrature on PBE bands, QP bands)
  walkmesh : (2026-12-18) the change of the full-band walk correction between fb meshes N16 and N20 (RPA chain, rawwalk_*.json)
  (2026-12-18 pm) also: F150 (Fano factor at 150 eV) per row (d_F150) and in total; m_chi row (dm_mass); common random numbers at
  150 eV; the gap row and the central are updated by the ab initio lattice constant when si_lattice_abinitio.json exists
  (gap_lattice.py: central += (shift/sigma_old) x gap half-range, gap row x sigma_new/sigma_old).

Central chain (2026-12-18): any ab initio chain at the central gap, selected by the environment exactly as for the producers
(DMT_EXC, DMT_IIPAW, DMT_CASC_EXT); raw files are read with the same suffixes (raw_{T}K{gap}{XSUF}{opt}{ext}.json). If the full-band
walk table of the central chain exists (fb_walk_ladder.py table=1 -> rawwalk_{T}K{suffixes}_N20.json), the central p_n is the
walk (the more complete physics below E_fb; identical cascade mechanics above); all deltas are evaluated on the cascade and added.

Usage: DMT_ABINITIO=1 [DMT_EXC=bse_qp DMT_IIPAW=10 DMT_CASC_EXT=...] python pn_error_budget.py [T=135 events=6000 jobs=8 mode=heavy]
Outputs: data/si_ionization/abinitio/pn_budget_{T}K_{mode}{suffixes}.npz (E, n, central P, delta_k, stat) and .json (summary).
"""
import json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), HERE]
OD = os.path.join(ROOT, 'data', 'si_ionization', 'abinitio')
from yield_si_dm_abinitio import E_TABLE, NMAX          # noqa: E402  (same energy grid as the shipped tables)

# ---- registry: (id in the doc's sec. 5, name, how, spec, sigma statement, status) --------------------------------------------
REGISTRY = [
    (1, 'gap', 'chain', dict(plus='_p1', minus='_m1'), 'E_g^ab(T) +- 0.063 eV (G0W0@PBE + AHC; lattice, GW, e-ph)', 'computed'),
    (5, 'local_fields', 'variant', dict(alt='all_X'), 'full-W vs diagonal screening: full |all_X - all_XW| as 1 sigma', 'computed'),
    (4, 'elf_k_mesh', 'chain', dict(alt='_k16'), 'loss package 8^3 -> 16^3 k mesh (full shift; becomes k12->k16 once k16 is central)',
     'computed'),
    (12, 'handover', 'mod', dict(lo=dict(band_blend=(5.0, 6.0)), hi=dict(band_blend=(7.25, 10.0))),
     'band -> loss-function handover window (5,6) vs (7.25,10) eV, half-range', 'computed'),
    (16, 'split_rule', 'mod', dict(lo=dict(band_secondary=False), hi=dict()), 'secondary split: JDOS vs band integrand, half-range',
     'computed'),
    (20, 'temperature', 'mod', dict(lo=dict(_T=-5.0), hi=dict(_T=+5.0), scale=0.4), 'CCD temperature +- 2 K via E_g(T) (run at +-5 K, x 0.4)',
     'computed'),
    (13, 'phonon_rates', 'mod', dict(lo=dict(_ph=0.8), hi=dict(_ph=1.2)),
     'EPW e-ph rates +- 20 %: PLACEHOLDER until the EPW convergence (mesh, quadrupoles, functional; item 13)', 'placeholder'),
    (11, 'ii_exchange', 'mod', dict(lo=dict(_ii=0.93), hi=dict(_ii=1.07)),
     'exchange factor f_x ~0.69 (ii_exchange.py, central): +-7 % = static vs dynamic W (+0.05) (+) N10 vs N12 (0.03)', 'computed'),
    (6, 'bse_pair_interaction', 'chain', dict(alt='_bse_hold', alt2='_bse_taper'),
     'BSE created-pair interaction: hold vs taper beyond computed q (the BSE itself is a correction to the central)', 'pending'),
]

# 2026-12-18: rows for a BSE / QP central (sec. 8g, 8m, 8n). 'pair' spec: a, b = (gap suffix, chain suffix), delta = scale (a - b).
REGISTRY_BSE = [
    (1, 'gap', 'chain', dict(plus='_p1', minus='_m1'), 'E_g^ab(T) +- 0.063 eV: the central chain rebuilt at +-1 sigma (own package, '
     'band tables, exact rates)', 'computed'),
    (5, 'local_fields', 'variant', dict(alt='all_X'), 'full-W vs diagonal screening: full |all_X - all_XW| as 1 sigma', 'computed'),
    (4, 'elf_k_mesh', 'pair', dict(a=('', '_k16'), b=('', ''), scale=1.0),
     'loss package 8^3 -> 16^3 k mesh, full shift, measured on the RPA chain and transferred', 'computed'),
    (6, 'bse_large_q', 'pair', dict(a=('', '_bse_alignt'), b=('', '_bse_align'), scale=0.5),
     'BSE ratio above the computed |q|: hold vs taper, half-range (PBE bands, X/L)', 'computed'),
    (7, 'bse_mesh', 'pair', dict(a=('', '_bse_aligns'), b=('', '_bse_align'), scale=1.0),
     'BSE k-mesh convergence of the aligned ratio: (R - 1) x 1.2, full shift (N10 vs N12 spread)', 'computed'),
    (8, 'bse_directions', 'pair', dict(a=('', '_bse_align3'), b=('', '_bse_align'), scale=1.0),
     'direction quadrature of the BSE ratio: X/K/L cubic rule (10/16/9)/35 vs X/L, full difference', 'computed'),
    (9, 'qp_bands', 'pair', dict(a=('', '_bse_qp'), b=('', '_bse_align3'), scale=0.5),
     'G0W0 quasiparticle bands: +-50 % of the computed QP correction (G0W0@PBE vs higher-level GW not computed)', 'assessed'),
    (12, 'handover', 'mod', dict(lo=dict(band_blend=(5.0, 6.0)), hi=dict(band_blend=(7.25, 10.0))),
     'band -> loss-function handover window (5,6) vs (7.25,10) eV, half-range', 'computed'),
    (16, 'split_rule', 'mod', dict(lo=dict(band_secondary=False), hi=dict()), 'secondary split: JDOS vs band integrand, half-range',
     'computed'),
    (20, 'temperature', 'mod', dict(lo=dict(_T=-5.0), hi=dict(_T=+5.0), scale=0.4), 'CCD temperature +- 2 K via E_g(T) (run at +-5 K, x 0.4)',
     'computed'),
    (13, 'phonon_rates', 'mod', dict(lo=dict(_ph=0.8), hi=dict(_ph=1.2)),
     'EPW e-ph rates +- 20 %: PLACEHOLDER until the EPW convergence (mesh, quadrupoles, functional; item 13)', 'placeholder'),
    (11, 'ii_exchange', 'mod', dict(lo=dict(_ii=0.93), hi=dict(_ii=1.07)),
     'exchange factor f_x ~0.69 (ii_exchange.py, central): +-7 % = static vs dynamic W (+0.05) (+) N10 vs N12 (0.03)', 'computed'),
    (21, 'paw_conv', 'mod', dict(lo=dict(_ii=0.99), hi=dict(_ii=1.01)),
     'PAW all-electron pair-density factor: N8 / N10 / N12 ratios agree to +-1 % (only with DMT_IIPAW)', 'computed'),
    (15, 'walk_mesh', 'walkmesh', dict(a=('_N28', '_N24', '_N16'), b='_N20'),
     'full-band walk correction, densest fb mesh run (N28 only if walkmesh_gate.py opened, else N24; N16 fallback) vs the N20 '
     'central (RPA chain), full change (only when the walk is central)', 'computed'),
    (22, 'dm_mass', 'mod', dict(lo=dict(_mchi=10.0), hi=dict(_mchi=1000.0)),
     'DM first pair (Q, w kernel) at m_chi = 10 vs 1000 MeV around the 100 MeV reference, half-range: one shipped table for all '
     'masses (kinematically closed deposits fall back to the JDOS split, as in the central)', 'computed'),
]


EPW_CMP = os.path.join(ROOT, 'data', 'si_ionization', 'epw_conv_compare.json')
EPW_TERMS = [('q24', 1.0), ('q6', 1.0), ('d01-d04', 0.5), ('soc', 1.0), ('soc_qp', 1.0), ('soc_c6', 1.0)]


def phonon_from_epw(path=EPW_CMP, smooth_eV=1.0):
    """Registry item 13 (+ SOC item 3) from epw_conv_compare.json: energy-dependent 1 sigma on the net phonon loss rate,
    sigma(E)^2 = sum_t [w_t (R_t(E) - 1)]^2 - err_t(E)^2 (bootstrap k-noise removed, floored at 0), each R_t smoothed over smooth_eV;
    the smearing pair enters as the half-range (R_d04 - R_d01) / 2. Ratios are of the net loss rate (emission - absorption,
    energy-weighted), which is what the cascade's phonon loss per pair depends on. Electrons above the sp3 range of the SOC
    sets use the remaining terms only. Returns None unless every term is available."""
    if not os.path.exists(path):
        return None
    r = json.load(open(path)); Ec = np.array(r['E']); P = {p['run']: p for p in r['pairs'] if p['status'] == 'done'}
    if not all(k in P for k in ('q24', 'q6', 'd01', 'd04', 'soc', 'soc_qp', 'soc_c6')):
        return None
    nb = max(1, int(round(smooth_eV / r['bins'])))

    def sm(x):
        x = np.asarray(x, float); ok = np.isfinite(x); k = np.ones(nb)
        num = np.convolve(np.where(ok, x, 0), k, 'same'); den = np.convolve(ok.astype(float), k, 'same')
        return np.where(den > 0, num / np.maximum(den, 1e-300), np.nan)
    out, parts = {}, {}
    for kind, name in ((0, 'e'), (1, 'h')):
        var = np.zeros_like(Ec)
        for t, w in EPW_TERMS:
            if t == 'd01-d04':
                R = 1 + (np.array(P['d04'][name]['loss']['R'], float) - np.array(P['d01'][name]['loss']['R'], float))
                e2 = np.array(P['d04'][name]['loss']['err'], float) ** 2 + np.array(P['d01'][name]['loss']['err'], float) ** 2
            else:
                R = np.array(P[t][name]['loss']['R'], float); e2 = np.array(P[t][name]['loss']['err'], float) ** 2
            d2 = np.clip((w * (sm(R) - 1)) ** 2 - w ** 2 * sm(e2) / nb, 0, None)
            d2 = np.where(np.isfinite(d2), d2, np.nan)
            # outside a term's valid window (sp3 electrons above ~2 eV) hold its last value flat: no silent zero
            ok = np.isfinite(d2)
            if ok.any():
                d2 = np.interp(Ec, Ec[ok], d2[ok])
            else:
                d2 = np.zeros_like(Ec)
            parts[f'{name}:{t}'] = np.sqrt(d2).tolist(); var += d2
        out[kind] = np.sqrt(var)
    return dict(E=Ec, sig=out, parts=parts)


def _table(mc, events):
    P = np.zeros((len(E_TABLE), NMAX))
    for i, e in enumerate(E_TABLE):
        if e < mc.Eg:
            continue
        n = np.clip(mc.pairs(float(e), events), 1, NMAX)
        P[i] = np.bincount(n - 1, minlength=NMAX)[:NMAX] / len(n)
    # common random numbers at 150 eV for every task (the table above leaves the generators in task-dependent states): reset in place
    # (other components hold references to these generators)
    mc.rng.bit_generator.state = np.random.default_rng(150150).bit_generator.state
    if hasattr(getattr(mc, 'first_pair', None), 'rng'):
        mc.first_pair.rng.bit_generator.state = np.random.default_rng(150151).bit_generator.state
    hi = np.asarray(mc.pairs(150.0, events), float)                  # 2026-12-18: full count (was events/10), as the producers
    m, v = hi.mean(), hi.var()
    sF = float(np.sqrt(max(((hi - m) ** 4).mean() - v * v, 0.0) / len(hi)) / m)   # MC error of F (sample-variance error / mean)
    return P, float(150.0 / m), float(v / m), sF


G = {}


def _task(t):
    key, extra = t
    extra = dict(extra); S = G['S']; T = G['T']; dT = extra.pop('_T', 0.0)
    ph = extra.pop('_ph', None); ii = extra.pop('_ii', None); mchi = extra.pop('_mchi', None)
    # temperature: the EPW tables are snapped to the nearest computed T (135 K), so dT enters through E_g(T + dT); the phonon
    # occupation change is negligible here (n ~ 0.01 for 40-60 meV phonons at 135 K)
    if dT:
        extra['Eg_shift'] = S.eg(T + dT) - S.eg(T)
    mc = S.build(T, variant='all_XW', first=G['mode'], seed=4000 + int(G['T']), **extra)
    if ph is not None:
        for k in (0, 1):
            # scalar, or energy-dependent {kind: (E_kin, ratio)} from epw_conv_compare.py (held flat outside its range)
            f = ph if np.isscalar(ph) else np.interp(mc._grid, *ph[k])
            mc._rate_em[k] = mc._rate_em[k] * f
            if k in mc._rate_ab:
                mc._rate_ab[k] = mc._rate_ab[k] * f
    if ii is not None:
        for k in (0, 1):
            mc._rate_ee[k] = mc._rate_ee[k] * ii
    if mchi is not None:                                              # 2026-12-18: DM first pair at another m_chi (same seed)
        import si_cascade_setup as SCS
        from dmtargets.dm_first_pair import DMSplit
        assert SCS.DM_FIRST == 'split' and G['mode'] in ('heavy', 'light')
        ds = DMSplit(mchi, G['mode'], S.m, SCS.DM_SPLIT_TABLE, mc.Eg, seed=4000 + int(G['T']) + (12 if G['mode'] == 'light' else 13))
        ds.jdos = mc._split2; mc.first_pair = ds
    return key, _table(mc, G['events'])


def _raw(T, suffix, mode, variant='all_XW'):
    p = os.path.join(OD, f'raw_{int(round(T))}K{suffix}.json')
    if not os.path.exists(p):
        return None
    r = json.load(open(p)).get(f'{mode}|{variant}')
    return (np.array(r['P']), r['eps150'], r.get('fano150', np.nan)) if r else None


def _rawwalk(T, suffix, mode, which):
    """(P, eps150) of the walk ('walk') or its cascade reference ('cascade') from fb_walk_ladder.py table=1."""
    p = os.path.join(OD, f'rawwalk_{int(round(T))}K{suffix}.json')
    if not os.path.exists(p):
        return None
    r = json.load(open(p)).get(f'{mode}|{which}')
    return (np.array(r['P']), r['eps150'], r.get('fano150', np.nan)) if r else None


def metrics(P):
    """Derived quantities per E: <n>, P(n>=2), P(n>=3)."""
    n = np.arange(1, NMAX + 1)
    return dict(mean=P @ n, ge2=P[:, 1:].sum(1), ge3=P[:, 2:].sum(1))


def main():
    D = dict(T=135.0, events=6000, jobs=8, mode='heavy')
    for tok in sys.argv[1:]:
        k, v = tok.split('=', 1); D[k] = type(D[k])(v)
    import abinitio_switch as AB
    import opt_suffix as OS
    assert AB.ON and AB.NS == 0, 'run on a central-gap ab initio chain (DMT_ABINITIO=1, no DMT_EG_NSIGMA)'
    CS = AB.XSUF + OS.opt_suffix() + OS.ext_suffix()                  # central chain suffix ('' = the RPA central)
    global REGISTRY
    if AB.XSUF:                                                       # BSE / QP central: 2026-12-18 registry
        REGISTRY = [r for r in REGISTRY_BSE if r[1] != 'paw_conv' or OS.opt_suffix().startswith('_paw')]
    from si_cascade_setup import Setup
    t0 = time.time()
    G.update(S=Setup(first='heavy'), T=D['T'], events=D['events'], mode=D['mode'])
    if hasattr(G['S'].bt.d, 'files'):                                  # forked workers must not share one zip handle
        G['S'].bt.d = {k: G['S'].bt.d[k] for k in G['S'].bt.d.files}
    ph = phonon_from_epw()
    if ph is not None:                                                # item 13 computed from the EPW convergence set
        for i, row in enumerate(REGISTRY):
            if row[1] == 'phonon_rates':
                lo = {k: (ph['E'], 1 - ph['sig'][k]) for k in (0, 1)}; hi = {k: (ph['E'], 1 + ph['sig'][k]) for k in (0, 1)}
                REGISTRY[i] = (13, 'phonon_rates', 'mod', dict(lo=dict(_ph=lo), hi=dict(_ph=hi)),
                               'EPW net phonon loss rate, energy-dependent: fine q 16->24, coarse 8/4->12/6, smearing half-range, '
                               'SOC, quadrupoles, SOC coarse (epw_conv_compare.json), in quadrature', 'computed')
        G['phonon_sigma'] = {('e' if k == 0 else 'h'): ph['sig'][k].tolist() for k in (0, 1)}
        G['phonon_sigma']['E'] = ph['E'].tolist(); G['phonon_sigma']['parts'] = ph['parts']
    tasks = [('central', {})]
    for (_, name, how, spec, _, status) in REGISTRY:
        if how == 'mod':
            tasks += [(f'{name}|lo', spec['lo']), (f'{name}|hi', spec['hi'])]
    from multiprocessing import get_context
    res = {}
    with get_context('fork').Pool(D['jobs']) as pool:
        for key, r in pool.imap_unordered(_task, tasks):
            res[key] = r; print(f'{key:22s} eps150 {r[1]:.3f} F {r[2]:.4f} ({time.time() - t0:.0f} s)', flush=True)
    P0, eps0, F0, sF0 = res['central']
    Pc, epsc, Fc, central_src = P0, eps0, F0, 'cascade (in-process)'
    wk = _rawwalk(D['T'], CS + '_N20', D['mode'], 'walk')
    if wk is not None and AB.XSUF:
        Pc, epsc, Fc, central_src = wk[0], wk[1], wk[2], f'full-band walk rawwalk_{int(D["T"])}K{CS}_N20.json'
    print('central p_n:', central_src, f'eps150 {epsc:.3f} (cascade {eps0:.3f})', flush=True)
    deltas, rows = {}, []
    for (rid, name, how, spec, sig, status) in REGISTRY:
        d = deps = dF = None
        if how == 'mod':
            (Pl, el, Fl, _), (Ph, eh, Fh, _) = res[f'{name}|lo'], res[f'{name}|hi']
            s = spec.get('scale', 1.0); d = 0.5 * (Ph - Pl) * s; deps = 0.5 * (eh - el) * s; dF = 0.5 * (Fh - Fl) * s
        elif how == 'variant':
            c, a = _raw(D['T'], CS, D['mode']), _raw(D['T'], CS, D['mode'], spec['alt'])
            if c and a:
                d = a[0] - c[0]; deps = a[1] - c[1]; dF = a[2] - c[2]
        elif how == 'pair':
            a, b = _raw(D['T'], ''.join(spec['a']), D['mode']), _raw(D['T'], ''.join(spec['b']), D['mode'])
            if a and b:
                s = spec.get('scale', 1.0); d = s * (a[0] - b[0]); deps = s * (a[1] - b[1]); dF = s * (a[2] - b[2])
        elif how == 'walkmesh':
            if central_src.startswith('full-band'):
                sa = next((x for x in spec['a'] if _rawwalk(D['T'], x, D['mode'], 'walk') is not None), spec['a'][-1])
                w = [_rawwalk(D['T'], x, D['mode'], k) for x in (sa, spec['b']) for k in ('walk', 'cascade')]
                if all(v is not None for v in w):
                    d = (w[0][0] - w[1][0]) - (w[2][0] - w[3][0]); deps = (w[0][1] - w[1][1]) - (w[2][1] - w[3][1])
                    dF = (w[0][2] - w[1][2]) - (w[2][2] - w[3][2])
            else:
                rows.append(dict(id=rid, name=name, sigma=sig, status='n/a (cascade central)'))
                continue
        elif how == 'chain':
            c = _raw(D['T'], CS, D['mode'])
            if 'plus' in spec:
                p, m = _raw(D['T'], spec['plus'] + CS, D['mode']), _raw(D['T'], spec['minus'] + CS, D['mode'])
                if c and p and m:
                    d = 0.5 * (p[0] - m[0]); deps = 0.5 * (p[1] - m[1]); dF = 0.5 * (p[2] - m[2])
            else:
                a = _raw(D['T'], spec['alt'], D['mode'])
                if c and a:
                    d = a[0] - c[0]; deps = a[1] - c[1]; dF = a[2] - c[2]
        if d is None:
            rows.append(dict(id=rid, name=name, sigma=sig, status='pending (chain not run yet)'))
            continue
        row = dict(id=rid, name=name, sigma=sig, status=status, d_eps150=float(deps),
                   d_F150=None if dF is None or not np.isfinite(dF) else float(dF))
        if name == 'gap':                                             # 2026-12-18: ab initio lattice update of E_g (gap_lattice.py)
            import gap_lattice as GL
            u = GL.update(D['T']); row['lattice'] = u
            if u['status'] == 'applied':
                Pc = Pc + u['nsig'] * d; epsc += u['nsig'] * deps
                Fc = Fc + u['nsig'] * dF if row['d_F150'] is not None else Fc
                d = u['ratio'] * d; row['d_eps150'] *= u['ratio']
                row['d_F150'] = None if row['d_F150'] is None else row['d_F150'] * u['ratio']
                row['sigma'] = sig + f" -> lattice-updated: E_g shift {u['shift_Eg']:+.4f} eV, sigma {u['sigma_new']:.4f} eV"
        deltas[name] = d
        rows.append(row)
    stat = np.sqrt(np.maximum(Pc * (1 - Pc), 0) / D['events'])
    # ---- summary at probe energies: relative 1-sigma on <n>, P(n>=2), P(n>=3) per nuisance and totals ----------------------
    m0 = metrics(Pc)
    probes = [e for e in (3.0, 4.0, 4.5, 5.0, 6.0, 7.0, 8.0, 10.0, 12.0, 16.0, 20.0, 30.0, 50.0)]
    idx = [int(np.argmin(np.abs(E_TABLE - e))) for e in probes]

    def rel(d):
        md = {k: metrics(Pc + d)[k] - m0[k] for k in m0}
        return {k: [float(md[k][i] / m0[k][i]) if m0[k][i] > 0.01 else None for i in idx] for k in m0}
    for r in rows:
        if r['name'] in deltas:
            r['rel'] = rel(deltas[r['name']])

    def tot(names):
        out = {}
        for k in m0:
            v = []
            for i in idx:
                if m0[k][i] <= 0.01:
                    v.append(None); continue
                s2 = sum((metrics(Pc + deltas[n])[k][i] - m0[k][i]) ** 2 for n in names)
                v.append(float(np.sqrt(s2) / m0[k][i]))
            out[k] = v
        return out
    comp = [r['name'] for r in rows if r.get('status') in ('computed', 'assessed')]
    allk = [r['name'] for r in rows if r.get('status') in ('computed', 'assessed', 'placeholder')]
    summary = dict(T=D['T'], mode=D['mode'], events=D['events'], E_probe=probes, eps150_central=epsc, eps150_cascade=eps0,
                   chain=AB.TAG + OS.opt_suffix() + OS.ext_suffix(), central_source=central_src, rows=rows,
                   F150_central=float(Fc), F150_cascade=float(F0), F150_stat=sF0,
                   F150_sys_computed=float(np.sqrt(sum(r['d_F150'] ** 2 for r in rows if r.get('d_F150') is not None
                                                       and r['status'] in ('computed', 'assessed')))),
                   F150_sys_with_placeholders=float(np.sqrt(sum(r['d_F150'] ** 2 for r in rows if r.get('d_F150') is not None
                                                                and r['status'] in ('computed', 'assessed', 'placeholder')))),
                   eps150_sys_computed=float(np.sqrt(sum(r['d_eps150'] ** 2 for r in rows if r['status'] in ('computed', 'assessed')
                                                         and 'd_eps150' in r))),
                   total_computed=tot(comp), total_with_placeholders=tot(allk),
                   note='relative 1-sigma; None where the quantity < 0.01. Placeholders are stated brackets, not results.',
                   phonon_sigma=G.get('phonon_sigma'))
    tag = f"{int(round(D['T']))}K_{D['mode']}{CS}"                    # '' for the RPA central: name unchanged
    np.savez_compressed(os.path.join(OD, f'pn_budget_{tag}.npz'), E=E_TABLE, P=Pc, P_cascade=P0, stat=stat,
                        names=np.array(list(deltas)), deltas=np.array([deltas[k] for k in deltas]))
    json.dump(summary, open(os.path.join(OD, f'pn_budget_{tag}.json'), 'w'), indent=1)
    for q, lab in (('ge2', 'P(n>=2)'), ('ge3', 'P(n>=3)'), ('mean', '<n>')):
        print(f'\nrelative 1-sigma (%) on {lab} at E =', probes)
        for r in rows:
            if 'rel' in r:
                print(f"  {r['name']:20s} [{r['status'][:5]}] " + ' '.join('  -  ' if x is None else f'{100 * abs(x):5.1f}' for x in r['rel'][q]))
            else:
                print(f"  {r['name']:20s} [{r['status'][:7]}]")
        for lab2, t in (('TOTAL computed', summary['total_computed']), ('TOTAL + placeholders', summary['total_with_placeholders'])):
            print(f'  {lab2:20s}         ' + ' '.join('  -  ' if x is None else f'{100 * x:5.1f}' for x in t[q]))
    print('wrote', os.path.join(OD, f'pn_budget_{tag}.json'), f'({time.time() - t0:.0f} s)')


if __name__ == '__main__':
    main()
