"""
Forward fit of the partial-charge-collection curve to a back-side Fe-55 spectrum. Needs reconstructed clusters that are not public:
set FE55_CLUSTER_DIR (and FE55_ALT_CLUSTER_DIR for the second reconstruction) and FE55_SURVEY_DIR.

Selection: drop clusters with pcaEccentricity > 0.9 AND Npix >= 8 (not available for stampfit), E > E_MIN.
Front = width < 0.6 px; back = width - s_back(CCD) in [-0.15, +0.30] (s_back: median back K-alpha width of the CCD).
Model:
  front  Mn K-alpha 5.8951 keV + K-beta 6.4904 keV (ratio free), Gaussian resolution sigma_E(E)^2 = s0^2 + w E (two-peak fit to front)
  back   depth z below the back surface ~ exp(-z/lambda_eff)/lambda_eff; CCE(z) = I_x(a, b) (regularized incomplete beta),
         x = (z - z0)/(z1 - z0) clipped to [0, 1]; collected k ~ Binomial(n, CCE) (Gaussian approximation, valid for k >~ 20, i.e.
         E >~ 0.08 keV) + Fano + sigma_E; lambda_eff free or fixed to LAM_FIX.
  fit    back(E) = s * N_f * M_back(E) + [front(E) - N_f * M_front(E)]   (excess = back - front = N_f (s M_back - M_front)),
         chi^2 with Poisson variances (back + front), E_MIN..7 keV in 50 eV bins. Free: a, b, z0, z1, s (+ lambda_eff).
    python pcc_forward_fit.py SOURCE [E_MIN]   (cicero / superwaders need the ROOT python)  -> results/pcc_fit_<source>_<emin>.json
"""
import glob, json, os, re, sys
import numpy as np
from scipy.optimize import least_squares, curve_fit
from scipy.special import betainc

HERE = os.path.dirname(os.path.abspath(__file__))
IMG5 = os.path.expanduser('~/work/diffusion_pcc_vsub/scratch/img5')
PROD = os.path.expanduser('~/data/Production_Modules')
SRC = sys.argv[1] if len(sys.argv) > 1 else 'superwaders'
E_MIN = float(sys.argv[2]) if len(sys.argv) > 2 else 0.1
OCC_MAX, EPS, FANO = float(os.environ.get('OCC_MAX', 0.45)), 3.74e-3, 0.119   # OCC_MAX: frames above ~0.30 add a crowding excess at 0.25-0.5 keV (2026-12-04)
KA, KB = 5.8951, 6.4904
LAM_FIX = 29.0 * 0.655                      # Fe-55 K-alpha attenuation length x <cos> for Image_5 (image5_geometry.py)
sys.path.insert(0, HERE)
import slant as SL                          # noqa: E402  (2026-12-17: depth pdf = real angle spread by default, see slant.py)
EDGES = np.arange(E_MIN, 7.0 + 1e-9, 0.05); EC = 0.5 * (EDGES[1:] + EDGES[:-1])
# Optional selection efficiency (2026-12-03): EFF=<inject/image5_efficiency*.json> (injection campaign, has_seed-0 clusters kept).
# The back-window efficiency of BACK events e_bb(E), relative to its K-alpha value (the peaks fix the normalization), multiplies the
# back model; log-E interpolation between band centres, flat outside. Front events in the front window: e_ff = 1.00 at all E.
EFF = os.environ.get('EFF', '')
if EFF:
    _e = json.load(open(EFF))['efficiency'][os.environ.get('EFF_OCC', 'occ0-0.45')]
    _c = np.array([np.sqrt(float(k.split('-')[0]) * float(k.split('-')[1])) for k in _e]); _v = np.array([v['e_bb'] for v in _e.values()])
    _o = np.argsort(_c); E_REL = np.interp(np.log(EC), np.log(_c[_o]), _v[_o]) / _e['5.7-6.1']['e_bb']
else:
    E_REL = np.ones_like(EC)
SAT_PX = float(os.environ.get('SAT_PX', 0))   # satellite veto, as image5_sw_analysis.py (2026-12-04)
TAGF = os.environ.get('FIT_TAG', ('_eff' if EFF else '') + (f'_sat{SAT_PX:g}' if SAT_PX > 0 else '') + (f'_occ{OCC_MAX:g}' if OCC_MAX != 0.45 else ''))
PAT = re.compile(r'avg_Image_5_(Low|High)_Temp_(\d+)_(\d{8}_\d{6})_(\d+)')


def frame_index():
    """(acm, stamp) -> (run, idx, temp letter); first index per (run, acm)"""
    m, first = {}, {}
    for f in glob.glob(os.path.join(PROD, '*', 'avg_Image_5_*.fz')):
        run = os.path.basename(os.path.dirname(f))
        if 'DM010' in run:
            continue
        k = PAT.search(os.path.basename(f))
        if k:
            m[(k.group(2), k.group(3))] = (run, int(k.group(4)), k.group(1)[0])
            first[(run, k.group(2))] = min(first.get((run, k.group(2)), 10 ** 9), int(k.group(4)))
    return m, first


def occupancy(run, T, acm, idx, ext):
    f = os.path.join(IMG5, f'{run}_{T}_{acm}_{idx}_ext{ext}.npz')
    return float(np.load(f)['occupancy']) if os.path.exists(f) else None


def load_root(files):
    import ROOT
    fi, first = frame_index()
    G = {}
    for f in files:
        k = PAT.search(os.path.basename(f)); ext = int(f[-6])
        if not k or (k.group(2), k.group(3)) not in fi:
            continue
        run, idx, T = fi[(k.group(2), k.group(3))]
        if idx == first[(run, k.group(2))]:
            continue
        occ = occupancy(run, T, k.group(2), idx, ext)
        if occ is None or occ >= OCC_MAX:
            continue
        t = ROOT.TFile.Open(f); tr = t.Get('clustersRec')
        if not tr or tr.GetEntries() == 0:
            t.Close(); continue
        if not tr.GetBranch('agmx_sxy_px'):
            t.Close(); continue
        cols = {c: [] for c in ('E', 's', 'ecc', 'npix', 'X', 'Y')}
        for i in range(tr.GetEntries()):
            tr.GetEntry(i)
            cols['E'] += list(tr.Energy); cols['s'] += list(tr.agmx_sxy_px); cols['ecc'] += list(tr.pcaEccentricity); cols['npix'] += list(tr.Npix)
            cols['X'] += list(tr.PosX); cols['Y'] += list(tr.PosY)
        t.Close()
        c = {k: np.array(v, float) for k, v in cols.items()}
        if SAT_PX > 0:
            big = np.flatnonzero(c['E'] > 5.0); low = np.flatnonzero(c['E'] < 0.5); keep = np.ones(len(c['E']), bool)
            if len(big) and len(low):
                keep[low[np.hypot(c['X'][low, None] - c['X'][None, big], c['Y'][low, None] - c['Y'][None, big]).min(1) < SAT_PX]] = False
            c = {k: v[keep] for k, v in c.items()}
        G.setdefault((run, k.group(2), ext), []).append(c)
    return G


def load_stampfit():
    G = {}; first = {}
    fs = glob.glob(os.path.join(IMG5, '*.npz'))
    for f in fs:
        m = re.match(r'(.+)_([LH])_(\d+)_(\d+)_ext(\d)\.npz', os.path.basename(f))
        first[(m.group(1), m.group(3))] = min(first.get((m.group(1), m.group(3)), 10 ** 9), int(m.group(4)))
    for f in fs:
        m = re.match(r'(.+)_([LH])_(\d+)_(\d+)_ext(\d)\.npz', os.path.basename(f)); run, acm, idx, ext = m.group(1), m.group(3), int(m.group(4)), int(m.group(5))
        z = np.load(f)
        if 'DM010' in run or idx == first[(run, acm)] or str(z['gain_src']) in ('default', 'none') or float(z['occupancy']) >= OCC_MAX or len(z['E']) == 0:
            continue
        ok = (z['other4'] < 20) & (z['chi2n'] < 3)
        G.setdefault((run, acm, ext), []).append(dict(E=z['E'][ok], s=np.sqrt((z['sx'][ok] ** 2 + z['sy'][ok] ** 2) / 2),
                                                      ecc=np.zeros(ok.sum()), npix=np.zeros(ok.sum())))
    return G


def spectra(G):
    B = np.zeros(len(EC)); F = np.zeros(len(EC)); nccd = 0
    for key, parts in G.items():
        E = np.concatenate([p['E'] for p in parts]); s = np.concatenate([p['s'] for p in parts])
        ecc = np.concatenate([p['ecc'] for p in parts]); npx = np.concatenate([p['npix'] for p in parts])
        keep = ~((ecc > 0.9) & (npx >= 8)) & (E > E_MIN) & np.isfinite(s) & (s > 0)
        E, s = E[keep], s[keep]
        ka = (E > 5.7) & (E < 6.1)
        if (ka & (s > 0.8)).sum() < 30 or (ka & (s < 0.6)).sum() < 30:
            continue
        sb = np.median(s[ka & (s > 0.8) & (s < 2.6)])
        B += np.histogram(E[(s - sb > -0.15) & (s - sb < 0.30)], EDGES)[0]; F += np.histogram(E[s < 0.6], EDGES)[0]; nccd += 1
    return B, F, nccd


def gauss2(E, n1, n2, m1, s0, w):
    sig = lambda e: np.sqrt(s0 ** 2 + w * e)
    return n1 * np.exp(-0.5 * ((E - m1) / sig(m1)) ** 2) + n2 * np.exp(-0.5 * ((E - m1 * KB / KA) / sig(m1 * KB / KA)) ** 2)


def main():
    if os.environ.get('SPECTRA_NPZ'):                                   # reuse the spectra of an earlier run (same selection)
        _z = np.load(os.environ['SPECTRA_NPZ']); assert np.allclose(_z['edges'], EDGES), 'E_MIN / binning differ from the saved spectra'
        B, F, nccd = _z['back'].astype(float), _z['front'].astype(float), -1
    elif SRC == 'stampfit':
        G = load_stampfit()
    else:
        root = (os.path.expandvars('$FE55_ALT_CLUSTER_DIR/root/panaSKImg_clustersRec_avg_Image_5_*_ext*.root') if SRC == 'superwaders'
                else os.path.expandvars('$FE55_CLUSTER_DIR/*/root/panaSKImg_clustersRec_avg_Image_5_*_ext*.root'))
        G = load_root(glob.glob(root))
    if not os.environ.get('SPECTRA_NPZ'):
        B, F, nccd = spectra(G)
    # front resolution + energy scale from the two-peak fit (5.4-6.9 keV)
    m = (EC > 5.4) & (EC < 6.9)
    p, _ = curve_fit(gauss2, EC[m], F[m], p0=(F[m].max(), 0.15 * F[m].max(), KA, 0.05, 0.003), maxfev=20000)
    n1, n2, m1, s0, w = p
    scale = m1 / KA                                                     # energy scale of this processing
    sigE = lambda e: np.sqrt(s0 ** 2 + abs(w) * e)
    rKB = n2 / n1 * np.sqrt((s0 ** 2 + abs(w) * m1 * KB / KA) / (s0 ** 2 + abs(w) * m1))   # K-beta/K-alpha area ratio
    z = np.linspace(0, 80, 4001); dz = z[1] - z[0]
    binw = EDGES[1] - EDGES[0]

    scale_back = scale
    if os.environ.get('BACK_SCALE') == 'back':                          # fppcc 2026-12-15: back gets its own scale (its K-alpha peak;
        mb_ = (EC > 5.4) & (EC < 6.9)                                   # the front peak is pulled low by the front dead layer)
        pb_, _ = curve_fit(gauss2, EC[mb_], B[mb_], p0=(B[mb_].max(), 0.15 * B[mb_].max(), m1, 0.05, 0.003), maxfev=20000)
        scale_back = pb_[2] / KA
        print(f'back energy scale {scale_back:.4f} (front {scale:.4f})', flush=True)
    # Line shape (fix 2026-12-18): the fitted peak width sqrt(s0^2 + w E) already contains the Fano spread, so the electronic /
    # clustering noise is that width minus the Fano part, w_noise = w - FANO EPS sc, for each side from its OWN peak (the front
    # peak is broadened by the front dead layer). Before, the front width was used for both sides and the Fano term added again
    # (model peaks 0.099 keV wide vs measured 0.084 front / 0.067 back). LINE_NOISE=old restores that.
    _old = os.environ.get('LINE_NOISE') == 'old'
    _fw = lambda sc: 0.0 if _old else FANO * EPS * sc
    _nf = (s0, max(abs(w) - _fw(scale), 0.0))
    _nb = _nf if (_old or os.environ.get('BACK_SCALE') != 'back') else (pb_[3], max(abs(pb_[4]) - _fw(scale_back), 0.0))
    noise2 = lambda e, side: (_nb if side == 'back' else _nf)[0] ** 2 + (_nb if side == 'back' else _nf)[1] * e

    def line_template(cce_z, pz, E0, sc=None, side='back'):
        sc = scale_back if sc is None else sc
        n = E0 / EPS
        mu = n * cce_z * EPS * sc
        var = (EPS * sc) ** 2 * (n * cce_z * (1 - cce_z) + FANO * n * cce_z ** 2) + noise2(np.maximum(mu, 1e-3), side)
        g = np.exp(-0.5 * (EC[None, :] - mu[:, None]) ** 2 / var[:, None]) / np.sqrt(2 * np.pi * var[:, None]) * binw
        return (pz[:, None] * g).sum(0) * dz

    def M_front():
        return line_template(np.ones(1), np.ones(1) / dz, KA, scale, 'front') + rKB * line_template(np.ones(1), np.ones(1) / dz, KB, scale, 'front')

    Mf = M_front(); Nf = F[m].sum() / Mf[m].sum()

    def M_back(a, b, z0, z1, lam):
        x = np.clip((z - z0) / max(z1 - z0, 1e-3), 0, 1)
        cce = betainc(a, b, x)
        out = 0
        for E0, rel, l in ((KA, 1.0, lam), (KB, rKB, lam * 37.6 / 29.0)):
            pz = SL.depth_pdf(z, l)                                   # angle spread of the source (slant.py; SLANT=single: old)
            out = out + rel * line_template(cce, pz, E0)
        return out

    tail = EC < 5.3                                                   # fit the PCC tail only; the peaks fix the normalization
    pk = (EC > 5.5) & (EC < 6.8)

    def s_from_peaks(Mb):                                             # back-window full-collection peak counts fix s * N_f
        return (B[pk].sum() - (F[pk] - Nf * Mf[pk]).sum()) / (Nf * Mb[pk].sum())

    def resid(q):
        a, b, dzz = q
        Mb = M_back(a, b, 0.0, dzz, LAM_FIX) * E_REL
        pred = s_from_peaks(Mb) * Nf * Mb + (F - Nf * Mf)
        return ((B - pred) / np.sqrt(np.maximum(B + F, 1.0)))[tail]

    out = dict(source=SRC, e_min=E_MIN, efficiency_file=EFF or None, e_rel_bands={f'{lo}-{hi}': float(E_REL[(EC >= lo) & (EC < hi)].mean()) for lo, hi in ((0.1, 0.25), (0.25, 0.5), (0.5, 1.0))}, n_ccd_runs=nccd, n_back=int(B.sum()), n_front=int(F.sum()), energy_scale=float(scale), energy_scale_back=float(scale_back),
               front_resolution=dict(s0_keV=float(abs(s0)), w_keV=float(abs(w)), kb_over_ka=float(rKB)),
               note='z0 (dead-layer depth) is degenerate with the back/front flux ratio s for an exponential depth pdf with lambda >> '
                    'the PCC width: it is set to 0 (depths are measured from the collection onset); s is fixed by the back K-alpha+K-beta '
                    'peak counts; only the tail (E < 5.3 keV) is fitted.', fits={})
    if os.environ.get('PHYS_CCE'):                                      # physics collection curves (pcc_physics/backside_collection.py)
        P = np.load(os.environ['PHYS_CCE']); zP = P['z_um']
        def M_phys(phi, shift, stretch, lam=LAM_FIX):
            cce = np.interp(z * stretch + shift, zP, phi, left=0.0, right=1.0)
            out = 0
            for E0, rel, l in ((KA, 1.0, lam), (KB, rKB, lam * 37.6 / 29.0)):
                out = out + rel * line_template(cce, SL.depth_pdf(z, l), E0)
            return out * E_REL
        def resid_phys(q, phi, free_stretch):
            Mb = M_phys(phi, q[0], q[1] if free_stretch else 1.0)
            pred = s_from_peaks(Mb) * Nf * Mb + (F - Nf * Mf)
            return ((B - pred) / np.sqrt(np.maximum(B + F, 1.0)))[tail]
        out['physics_fits'] = {}; PRED = {}
        for name, phi in zip(P['names'], P['phi']):
            z50 = float(np.interp(0.5, phi, zP)); row = {}
            for fs in (False, True):
                bestp = None
                for sh0 in (0.25 * z50, 0.6 * z50, 0.9 * z50):
                    q0 = [sh0, 1.0] if fs else [sh0]
                    r = least_squares(resid_phys, q0, args=(phi, fs), bounds=([0.0, 0.2] if fs else [0.0], [zP[-1], 5.0] if fs else [zP[-1]]))
                    if bestp is None or r.cost < bestp.cost:
                        bestp = r
                st = bestp.x[1] if fs else 1.0; sh = bestp.x[0]
                cc = np.interp(zz_ := np.linspace(0, 20, 4001), zP, phi, left=0, right=1)
                zq = {f'z{q}_um': float((np.interp(q / 100, phi, zP) - sh) / st) for q in (10, 50, 90)}
                row['shift_stretch' if fs else 'shift_only'] = dict(shift_um=float(sh), stretch=float(st), chi2=float((bestp.fun ** 2).sum()),
                                                                    ndf=int(tail.sum()) - (2 if fs else 1), **zq)
            fx = float(os.environ.get('FIXED_SHIFT', 0.0))           # fppcc copy: shift fixed by the SIMS/stack (z_um = Si depth)
            rf = resid_phys([fx], phi, False)
            _Mb = M_phys(phi, fx, 1.0); PRED[str(name)] = s_from_peaks(_Mb) * Nf * _Mb + (F - Nf * Mf)
            _Mb = M_phys(phi, row['shift_only']['shift_um'], 1.0); PRED[str(name) + '|free shift'] = s_from_peaks(_Mb) * Nf * _Mb + (F - Nf * Mf)
            row['fixed_shift'] = dict(shift_um=fx, stretch=1.0, chi2=float((rf ** 2).sum()), ndf=int(tail.sum()),
                                      **{f'z{q}_um': float(np.interp(q / 100, phi, zP) - fx) for q in (10, 50, 90)})
            print(f"phys {str(name):24s} FIXED shift {fx:.2f} chi2 {row['fixed_shift']['chi2']:6.0f}/{row['fixed_shift']['ndf']}  "
                  f"shift-only best shift {row['shift_only']['shift_um']:.2f}", flush=True)
            out['physics_fits'][str(name)] = row
            a_, b_ = row['shift_only'], row['shift_stretch']
            print(f"phys {str(name):24s} shift-only chi2 {a_['chi2']:6.0f}/{a_['ndf']}  | +stretch chi2 {b_['chi2']:6.0f}/{b_['ndf']} "
                  f"stretch {b_['stretch']:.2f} (model width x {1 / b_['stretch']:.2f} in data)  z10/50/90 {b_['z10_um']:.2f}/{b_['z50_um']:.2f}/{b_['z90_um']:.2f}", flush=True)
    best = None
    for q0 in ([2, 2, 3], [0.7, 0.7, 3], [4, 1.5, 2], [1.5, 4, 5]):              # a few starts (the beta-function shape is multimodal)
        r = least_squares(resid, q0, bounds=([0.1, 0.1, 0.1], [30, 30, 20]))
        if best is None or r.cost < best.cost:
            best = r
    a, b, dzz = best.x
    cce = lambda zz: betainc(a, b, np.clip(zz / dzz, 0, 1))
    zz = np.linspace(0, 20, 4001); c = cce(zz)
    Mb = M_back(a, b, 0.0, dzz, LAM_FIX) * E_REL; s_fit = s_from_peaks(Mb)
    pred = s_fit * Nf * Mb + (F - Nf * Mf); nka = B[(EC > 5.7) & (EC < 6.1)].sum()
    bands = {}
    for lo, hi in ((0.1, 0.25), (0.25, 0.5), (0.5, 1.0), (1.0, 2.0), (2.0, 5.3)):
        mm = (EC >= lo) & (EC < hi)
        bands[f'{lo}-{hi}'] = dict(data=float((B[mm] - F[mm] * B[pk].sum() / max(F[pk].sum(), 1)).sum() / nka),
                                   data_effcorr=float(((B[mm] - F[mm] * B[pk].sum() / max(F[pk].sum(), 1)) / E_REL[mm]).sum() / nka),
                                   model_true=float((s_fit * Nf * Mb[mm] / E_REL[mm]).sum() / nka),
                                   model=float((s_fit * Nf * Mb[mm] - Nf * Mf[mm] * 0).sum() / nka))
    chi2 = float((best.fun ** 2).sum()); ndf = int(tail.sum()) - 3
    if os.environ.get('PHYS_CCE'):                                      # fppcc: save predicted back spectra for plotting
        np.savez(os.path.join(HERE, 'results', f'pred_{SRC}_{E_MIN:g}{TAGF}.npz'), EC=EC, B=B, F=F, bkg=F - Nf * Mf, tail=tail, beta=pred,
                 names=np.array(list(PRED)), pred=np.array(list(PRED.values())))
    out['fits']['tail'] = dict(a=float(a), b=float(b), width_um=float(dzz), s=float(s_fit), chi2=chi2, ndf=ndf,
                               z10_um=float(np.interp(0.1, c, zz)), z50_um=float(np.interp(0.5, c, zz)), z90_um=float(np.interp(0.9, c, zz)),
                               cce_at_0p1um=float(cce(0.1)), cce_at_0p3um=float(cce(0.3)), bands_per_back_Ka=bands)
    print(f'{SRC:11s}{TAGF} E>{E_MIN}: chi2/ndf {chi2:.0f}/{ndf}  a {a:.2f} b {b:.2f}  width {dzz:.2f} um  '
          f'z10/50/90 above onset {np.interp(0.1, c, zz):.2f}/{np.interp(0.5, c, zz):.2f}/{np.interp(0.9, c, zz):.2f} um  '
          f'CCE(0.1 um) {cce(0.1):.3f} CCE(0.3 um) {cce(0.3):.3f}  s {s_fit:.3f}')
    print(f'{SRC}: {nccd} CCD-runs, back {int(B.sum())}, front {int(F.sum())}; energy scale {scale:.4f}, resolution s0 {s0 * 1e3:.0f} eV')
    os.makedirs(os.path.join(HERE, 'results'), exist_ok=True)
    json.dump(out, open(os.path.join(HERE, 'results', f'pcc_fit_{SRC}_{E_MIN:g}{TAGF}{"_phys" if os.environ.get("PHYS_CCE") else ""}.json'), 'w'), indent=1)
    np.savez_compressed(os.path.join(HERE, 'results', f'pcc_fit_{SRC}_{E_MIN:g}{TAGF}_spectra.npz'), edges=EDGES, back=B, front=F)


if __name__ == '__main__':
    main()
