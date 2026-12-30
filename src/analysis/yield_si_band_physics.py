"""Near-threshold Si yield with the band-resolved impact-ionization physics switched on one piece at a time (dmtargets.ii_band;
plan doc section 10). Nothing is fitted: EPW phonons at T, Varshni E_g(T), vertical first pair (photons).
Variants: band (shell-mean band rate only), +sec (band loss + pair split), +dir, +brd(T), +first, all, all x umklapp correction U(E)
(exact plane-wave overlaps with umklapp / Wannier minimal image, data/benchmarks/ii_band_validate.json), all x U x 0.75 (exchange bound).
Benchmarks: Lewis 2025 p2 at 163/213/233 K (rms E >= 4.5 eV), eps and Fano at 150 eV (163 K), Bauer & Ludeke BEEM (300 K),
Canfield eta (300 K). Output: data/benchmarks/yield_si_band_physics.json, latex/figures/Y_band_physics.png
Usage: python src/analysis/yield_si_band_physics.py [--events 3000]
"""
import argparse, json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), HERE]
from dmtargets.paths import expand as dmt_expand          # noqa: E402

OUT = os.path.join(ROOT, 'data', 'benchmarks', 'yield_si_band_physics.json')
FIG = os.path.join(ROOT, 'latex', 'figures', 'Y_band_physics.png')


def umklapp_correction():
    """U_kind(E) = sum C / sum A per 0.5 eV bin from the exact-overlap validation (None if not available)."""
    p = os.path.join(ROOT, 'data', 'benchmarks', 'ii_band_validate.json')
    if not os.path.exists(p) or 'overlaps' not in json.load(open(p)):
        return None
    st = json.load(open(p))['overlaps']['states']
    out = {}
    for kind in (0, 1):
        s = [x for x in st if x['kind'] == kind]
        E = np.array([x['E'] for x in s]); A = np.array([x['A_tb_min'] for x in s]); C = np.array([x['C_pw_umklapp'] for x in s])
        edges = np.arange(1.5, 6.51, 1.0); Ec, U = [], []
        for a, b in zip(edges[:-1], edges[1:]):
            m = (E >= a) & (E < b)
            if m.sum() >= 3:
                Ec.append(0.5 * (a + b)); U.append(C[m].sum() / A[m].sum())
        out[kind] = (np.array(Ec), np.array(U))
    return out


def exact_correction():
    """X_kind(E) = exact plane-wave + umklapp rate (mean of ii_band_exact_N16/N20, state-count weighted) / Wannier base table,
    geometric mean per 0.5 eV bin (None if not available)."""
    from dmtargets.paths import expand as dmt_expand
    import abinitio_switch as AB
    fs = [AB.exact_json(n) for n in (16, 20)]
    miss = [f for f in fs if not os.path.exists(f)]
    if miss and AB.ON and AB.TAG != '_ab':
        raise FileNotFoundError(f'per-chain exact rates missing for {AB.TAG}: {miss} (run ii_band_exact.py in this chain)')
    fs = [f for f in fs if os.path.exists(f)]
    tp = dmt_expand(AB.BAND_TABLES)                         # per chain (2026-12-17): exact and Wannier rates of the SAME chain
    if not fs or not os.path.exists(tp):
        return None
    t = np.load(tp); out = {}
    for kind in (0, 1):
        E, R = [], []
        for f in fs:
            d = json.load(open(f)); sh = d['shells'][str(kind)]; w = 2.0 if '_N20' in f else 1.0     # N20 has 2x the states per shell
            Ex = np.array(sh['E']); rx = np.array(sh['mean']); rw = np.interp(Ex, t['E_shell'], t[f'rate_base_{kind}'])
            ok = (rx > 0) & (rw > 0); E += list(Ex[ok]); R += [(np.log(r), w) for r in (rx[ok] / rw[ok])]
        E = np.array(E); L = np.array([r[0] for r in R]); W = np.array([r[1] for r in R])
        edges = np.arange(1.25, 7.26, 0.5); Ec, X = [], []
        for a, b in zip(edges[:-1], edges[1:]):
            m = (E >= a) & (E < b)
            if m.any():
                Ec.append(0.5 * (a + b)); X.append(float(np.exp(np.sum(L[m] * W[m]) / W[m].sum())))
        out[kind] = (np.array(Ec), np.array(X))
    return out


def exact_rates():
    """Exact plane-wave + umklapp ii rates per kind on 0.5 eV bins (geometric mean of the N16 / N20 shell means, N20 weighted x2),
    extended above 7 eV by ii_band_exact_N16*_E{emax}.json when present. Used as the loss-function-side target of the split
    correction (exact / loss-function rate)."""
    import abinitio_switch as AB, glob
    fs = [f for f in (AB.exact_json(16), AB.exact_json(20)) if os.path.exists(f)]
    ext = sorted(glob.glob(AB.exact_json(16).replace('.json', '_E*.json')))
    if not fs:
        return None
    out = {}
    for kind in (0, 1):
        E, L, W = [], [], []
        for f in fs + ext:
            sh = json.load(open(f))['shells'][str(kind)]; w = 2.0 if '_N20' in f else 1.0
            for e, r in zip(sh['E'], sh['mean']):
                if r > 0 and (f in fs or e > 7.0):
                    E.append(e); L.append(np.log(r)); W.append(w)
        E, L, W = np.array(E), np.array(L), np.array(W)
        edges = np.arange(1.25, E.max() + 0.5, 0.5); Ec, R = [], []
        for a, b in zip(edges[:-1], edges[1:]):
            m = (E >= a) & (E < b)
            if m.any():
                Ec.append(0.5 * (a + b)); R.append(float(np.exp(np.sum(L[m] * W[m]) / W[m].sum())))
        out[kind] = (np.array(Ec), np.array(R))
    return out


def qp_factor():
    """{kind: (E, ratio)}: exact ii rate on G0W0 quasiparticle bands / on PBE bands per shell (ii_band_exact_qp.py vs ii_band_exact.py,
    same mesh, same package; N16 to 7 eV joined with the E12 runs above), held outside. Opt-in: DMT_IIQP=1 (completeness item M2).
    Rate-level correction: the phonon / DOS side of the cascade stays on the PBE Wannier bands (doc sec. 8l)."""
    if os.environ.get('DMT_IIQP', '0') in ('0', ''):
        return None
    b = os.path.join(ROOT, 'data', 'benchmarks', 'ii_band_exact_N16_ab')
    out = {}
    for k in ('0', '1'):
        E, R = [], []
        for suf in ('', '_E12'):
            if not (os.path.exists(f'{b}{suf}.json') and os.path.exists(f'{b}_qp{suf}.json')):
                if suf == '':
                    raise FileNotFoundError('DMT_IIQP=1 but no ii_band_exact_N16_ab_qp.json')
                continue
            p, q = json.load(open(f'{b}{suf}.json'))['shells'][k], json.load(open(f'{b}_qp{suf}.json'))['shells'][k]
            for e, m in zip(q['E'], q['mean']):
                if e in p['E'] and (not E or e > E[-1]) and p['mean'][p['E'].index(e)] > 0:
                    E.append(e); R.append(m / p['mean'][p['E'].index(e)])
        out[int(k)] = (np.array(E), np.array(R))
    print('[qp_factor] ' + ' '.join(f'{e:.2f}:{r:.2f}' for e, r in zip(*out[0]) if e in (2.375, 3.375, 4.375, 6.375)), flush=True)
    return out


def paw_factor():
    """{kind: (E, ratio)}: all-electron (PAW-augmented) / pseudo exact ii rate per 0.5 eV shell (src/analysis/ii_paw_ratio.py), the
    densest mesh available (N10, else N8), held outside the computed shells. Opt-in: DMT_IIPAW=1 (completeness item M1)."""
    if os.environ.get('DMT_IIPAW', '0') in ('0', ''):
        return None
    v = os.environ['DMT_IIPAW']                                  # '1': densest mesh present; '8' / '10' / '12': pin that mesh
    for n in ((int(v),) if v in ('8', '10', '12') else (12, 10, 8)):
        p = os.path.join(ROOT, 'data', 'benchmarks', f'ii_paw_ratio_N{n}_ab.json')
        if os.path.exists(p):
            sh = json.load(open(p))['shells']
            print(f'[paw_factor] {os.path.basename(p)}', flush=True)
            return {k: (np.array([r['E'] for r in sh[str(k)]]), np.array([r['ratio'] for r in sh[str(k)]])) for k in (0, 1)}
    raise FileNotFoundError('DMT_IIPAW=1 but no data/benchmarks/ii_paw_ratio_N*_ab.json')


def exchange_factor():
    """f_x,kind(E): exchange factor of the ii rate, 1 - <Re M_D M_E*> / <2|M_D|^2> (ii_exchange.py), inverse-variance pooled over
    the N10 / N12 meshes (and the N10 run to 10 eV) per 0.5 eV shell. Held below 3 eV (noisy shells, negligible rates), computed
    to 10 eV (f_x stays ~0.65 there: single-pair creation dominates), held to the plasmon-emission onset and tapered to 1 over
    DMT_IIEXCH_TAPER = 'E1,E2' (default 17,25 eV; 'hold' = never taper: nuisance).
    DMT_IIEXCH=0 switches it off (direct-only, the GW / loss-function form)."""
    if os.environ.get('DMT_IIEXCH', '1') in ('0', ''):
        return None
    fs = [os.path.join(ROOT, 'data', 'si_ionization', f) for f in ('ii_exchange_N10.json', 'ii_exchange_N12.json', 'ii_exchange_N10_Emax10.json')]
    fs = [f for f in fs if os.path.exists(f)]
    if not fs:
        return None
    taper = os.environ.get('DMT_IIEXCH_TAPER', '17,25')
    out = {}
    for k in (0, 1):
        acc = {}
        for f in fs:
            for r in json.load(open(f))['shells'][str(k)]:
                if r['E'] >= 2.99 and r['err'] > 0:
                    acc.setdefault(r['E'], []).append((r['fx'], r['err']))
        E = np.array(sorted(acc)); F = np.array([np.average([a for a, _ in acc[e]], weights=[1 / b ** 2 for _, b in acc[e]]) for e in E])
        Emax, Flast = E[-1], F[-1]

        def f(x, E=E, F=F, Emax=Emax, Flast=Flast):
            x = np.asarray(x, float); y = np.interp(x, E, F)
            if taper != 'hold':                         # held to the plasmon-emission onset (~E_pl + threshold), then -> 1
                t1, t2 = (float(z) for z in taper.split(','))
                y = np.where(x > t1, Flast + (1 - Flast) * np.clip((x - t1) / (t2 - t1), 0, 1), y)
            return y
        out[k] = f
    return out


def variants(U):
    v = {'band': dict(), '+sec': dict(band_secondary=True), '+dir': dict(band_variant='dir'), '+brd': dict(band_variant='brd{T}'),
         '+first': dict(band_first=True),
         'all': dict(band_variant='dirbrd{T}', band_secondary=True, band_first=True)}
    if U is not None:
        v['all_U'] = dict(band_variant='dirbrd{T}', band_secondary=True, band_first=True, ii_scale=U)
        v['all_U_x0.75'] = dict(band_variant='dirbrd{T}', band_secondary=True, band_first=True,
                                ii_scale={k: (U[k][0], 0.75 * U[k][1]) for k in (0, 1)})
    X = exact_correction()
    if X is not None:
        # legacy single-factor forms (exact / Wannier applied to the blended rate at all E): kept for comparison only
        v['band_X_legacy'] = dict(ii_scale=X)
        v['all_X_legacy'] = dict(band_variant='dirbrd{T}', band_secondary=True, band_first=True, ii_scale=X)
        # SPLIT correction (2026-12-17): band part x exact/Wannier, loss-function part x exact/(this cascade's ELF rate),
        # both x exchange f_x (ii_exchange.py) [x full-W/diag for all_XW]. Above the last exact point X_elf is held
        # (DMT_XELF=hold, default) or tapered to 1 by 12 eV (DMT_XELF=taper): nuisance until the exact rates reach 12 eV.
        R = exact_rates(); fx = exchange_factor()
        hold_to = None if os.environ.get('DMT_XELF', 'hold') == 'hold' else (float(R[0][0][-1]), 12.0)
        Eg_ = np.arange(1.5, 50.01, 0.5)

        pw = paw_factor()
        qf = qp_factor()
        import abinitio_switch as AB
        xpb = {0: Eg_, 1: Eg_}
        if AB.QPBANDS:                                          # QP chain: f_x, full-W and PAW were computed per state on PBE
            assert qf is None, 'DMT_IIQP (rate-level QP factor) on a QP-band chain would count the QP bands twice'
            from dmtargets.qp_bands import qp_maps, inverse     # energies: evaluate them at the state's PBE energy m^-1(E)
            mp = qp_maps(); xpb = {0: inverse(mp['c'][0], Eg_), 1: inverse(mp['v'][0], Eg_)}

        def split(k, extra=None):
            band = np.interp(Eg_, X[k][0], X[k][1])
            common = fx[k](xpb[k]) if fx is not None else np.ones_like(Eg_)
            if pw is not None:                                  # PAW augmentation of the exact pair densities (ii_paw_ratio.py)
                common = common * np.interp(xpb[k], pw[k][0], pw[k][1])
            if qf is not None:                                  # G0W0 band energies (ii_band_exact_qp.py), rate level
                common = common * np.interp(Eg_, qf[k][0], qf[k][1])
            if extra is not None:
                common = common * np.interp(xpb[k], extra[0], extra[1])
            return dict(E=Eg_, band=band, elf_E=R[k][0], elf_target=R[k][1], common=common, elf_hold_to=hold_to)
        v['all_X'] = dict(band_variant='dirbrd{T}', band_secondary=True, band_first=True, ii_scale={k: split(k) for k in (0, 1)})
        fw = os.path.join(ROOT, 'data', 'benchmarks', 'ii_band_fullW_N8.json')
        if os.path.exists(fw):                                  # x full-W / diagonal-W ratio (local fields; ii_band_fullW.py)
            sh = json.load(open(fw))['shells']; XW = {}
            for k in (0, 1):
                Er = np.array([r['E'] for r in sh[str(k)]]); Rr = np.array([r['ratio'] for r in sh[str(k)]])
                XW[k] = (Er, Rr)
            v['all_XW'] = dict(band_variant='dirbrd{T}', band_secondary=True, band_first=True,
                               ii_scale={k: split(k, XW[k]) for k in (0, 1)})
    return v


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--events', type=int, default=3000)
    ap.add_argument('--first', default='vertical', choices=['vertical', 'optical', 'optical_flat', 'optical_nobrd'],
                    help='photon first-pair split: QSplit vertical (flat weights) or OpticalSplit (|p_cv|^2, EPW lifetime width at T)')
    ap.add_argument('--optical-table', default='~/work/optical/Si_optical_transitions_N24.npz')
    ap.add_argument('--variants', default='', help='comma list (default all)')
    ap.add_argument('--escape', type=float, default=0.0, help='SENSITIVITY TEST ONLY: probability that a photo-excited carrier above '
                    'the Si/SiO2 barrier (e 3.1 eV, h 4.6 eV) is lost at the surface (CascadeELF first_escape); 0 = bulk')
    a = ap.parse_args()
    GAMMA_EH = {163: 0.0920 + 0.0679, 213: 0.1041 + 0.0761, 233: 0.1094 + 0.0797, 300: 0.1287 + 0.0932}   # EPW, ii_band_build
    from dmtargets.first_pair import OpticalSplit
    global OUT
    import abinitio_switch as _AB
    OUT = OUT.replace('.json', _AB.TAG + '.json')
    if a.first != 'vertical' or a.variants:
        OUT = OUT.replace('.json', f'_{a.first}' + ('_sel' if a.variants else '') + (f'_esc{a.escape:g}' if a.escape else '') + '.json')
    import yield_si_temperature as Y
    from yield_variants import si_inputs
    from yield_fit_v2 import load
    from dmtargets.material_response import MaterialResponse
    from dmtargets.ionization import CascadeELF
    from dmtargets.first_pair import QSplit
    from dmtargets.ii_band import BandTables
    import abinitio_switch as AB
    bt = BandTables(dmt_expand(AB.BAND_TABLES))
    temps, tables = Y.epw_inputs()
    E, nv, recip, _, f0, fC, lt = si_inputs(); d = load('Si')
    if AB.QPBANDS:                                             # G0W0 bands: DOS and EPW tables (as si_cascade_setup.Setup)
        from dmtargets.qp_bands import cascade_inputs
        d, tables = cascade_inputs(d, tables)
        if a.optical_table == '~/work/optical/Si_optical_transitions_N24.npz':
            a.optical_table = AB.OPTICAL_TABLE
    m = MaterialResponse.load(dmt_expand(AB.PKG))
    data = json.load(open(os.path.join(ROOT, 'data', 'benchmarks', 'si_yield_data.json')))
    bl = np.array(data['electron_injection_qy']['BauerLudeke1994_BEEM'])
    Eb = np.round(np.arange(2.0, 7.01, 0.5), 2); blq = np.interp(Eb, bl[:, 0], bl[:, 1])
    U = umklapp_correction()
    n = a.events
    rk = json.load(open(os.path.join(ROOT, 'data', 'benchmarks', 'yield_rk_baseline.json')))['lewis']
    chi_rk = 0.0; nrk = 0
    for x in rk:
        err = next(y.get('p2_err', 0.0122) for y in data['lewis2025_pn'][x['T']] if abs(y['E_eV'] - x['E']) < 1e-6)
        chi_rk += (x['RK p100K:p2'] - x['data_p2']) ** 2 / err ** 2; nrk += 1
    print(f'RK p100K    chi2 {chi_rk:.0f}/{nrk} (data errors only; RK table at 100 K)', flush=True)

    def build(T, kw, first_pair=True, seed=7):
        Tf, tab = tables(T); Eg = AB.eg(Tf, Y.eg_varshni)
        kw = {k: (v.format(T=int(round(Tf))) if isinstance(v, str) else v) for k, v in kw.items()}
        if 'band_variant' in kw and kw['band_variant'] not in bt.variants:
            kw['band_variant'] = kw['band_variant'].replace(str(int(round(Tf))), '163')
        return CascadeELF(m, d['Ev'], d['gv'], d['Ec'], d['gc'], Eg, 0.063, 7.65e8, d['V'], AB.density(), seed=seed, effective_mass=True,
                          ii_factor=fC, loss_table=lt, discrete_phonons=True, T_K=Tf,
                          first_pair=(None if not first_pair else QSplit(E, nv, Eg, mode='vertical', seed=11) if a.first == 'vertical'
                                      else OpticalSplit(dmt_expand(a.optical_table), Eg, seed=11,
                                                        gamma=0.0 if a.first == 'optical_nobrd' else GAMMA_EH[min(GAMMA_EH, key=lambda t: abs(t - Tf))],
                                                        weight='flat' if a.first == 'optical_flat' else 'optical')),
                          phonon_rates={k: tab[k] for k in (0, 1)}, band_tables=bt,
                          first_escape=(a.escape, 3.1, 4.6) if (a.escape > 0 and first_pair) else None, **kw)
    res = dict(note=__doc__.split('\n')[0], rk_chi2=chi_rk, rk_ndof=nrk, U={str(k): [x.tolist() for x in v] for k, v in U.items()} if U else None, variants={})
    sel = [x for x in a.variants.split(',') if x]
    for name, kw in variants(U).items():
        if sel and name not in sel:
            continue
        r = dict(lewis={}, rms={})
        for T in (163.0, 213.0, 233.0):
            mc = build(T, kw, seed=int(T) + 7)
            rows = [dict(E=x['E_eV'], data_p2=x['p2'], p2=float((mc.pairs(x['E_eV'], n) == 2).mean())) for x in data['lewis2025_pn'][f'{int(T)}K']]
            r['lewis'][f'{int(T)}K'] = rows
            r['rms'][f'{int(T)}K'] = float(np.sqrt(np.mean([(x['p2'] - x['data_p2']) ** 2 for x in rows if x['E'] >= 4.5])))
            errs = {x['E_eV']: x.get('p2_err', 0.0122) for x in data['lewis2025_pn'][f'{int(T)}K']}
            r.setdefault('chi2', {})[f'{int(T)}K'] = float(sum((x['p2'] - x['data_p2']) ** 2 / (errs[x['E']] ** 2 + x['p2'] * (1 - x['p2']) / n + 1e-8)
                                                          for x in rows))
            if T == 163.0:
                hi = mc.pairs(150.0, n); r['eps_150'], r['fano_150'] = float(150 / hi.mean()), float(hi.var() / hi.mean())
        mc = build(300.0, kw, first_pair=False, seed=5)
        qy = np.array([mc.pairs(e, n, inject=0).mean() for e in Eb]); r['beem_qy'] = qy.tolist(); r['beem_rms'] = float(np.sqrt(np.mean((qy - blq) ** 2)))
        mc = build(300.0, kw, seed=9)
        cf = data['eta_vs_E']['Canfield1998_300K']
        r['canfield'] = [dict(E=e, data_eta=eta, eta=float(mc.pairs(e, n // 2).mean())) for e, eta in cf]
        r['canfield_rms'] = float(np.sqrt(np.mean([(x['eta'] - x['data_eta']) ** 2 for x in r['canfield']])))
        r['chi2_total'] = float(sum(r['chi2'].values())); r['ndof'] = int(sum(len(v) for v in r['lewis'].values()))
        res['variants'][name] = r
        print(f'{name:12s} chi2 {r["chi2_total"]:.0f}/{r["ndof"]}  p2 rms ' + '/'.join(f'{r["rms"][t]:.3f}' for t in r['rms']) +
              f'  eps150 {r["eps_150"]:.3f} F {r["fano_150"]:.3f}  BEEM {r["beem_rms"]:.3f}  Canfield {r["canfield_rms"]:.3f}', flush=True)
        json.dump(res, open(OUT, 'w'), indent=1)
    res['beem'] = dict(E=Eb.tolist(), data=blq.tolist())
    json.dump(res, open(OUT, 'w'), indent=1)


if __name__ == '__main__':
    main()
