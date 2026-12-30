"""Splits of the measured Fe-55 back spectrum: is the 'measured' collection curve the same in every subset, as it must be if it is
a property of the back contact and the fold is right?  -> results/vet_split.json

Subsets (same frame/occupancy/satellite selection as the fold, events from vet_extract.py):
  all            must reproduce the fold's spectra exactly (check)
  run / acm / ext   per production run, per readout module, per amplifier: CCDs could differ in doping
  x slices       distance from the back Fe-55 strip: steep X-rays near it, grazing far away. With the right slant model every slice
                 must want the same curve; with one average slant the far slices look deeper. This tests the geometry with data.
  y halves, width windows, front cut, eccentricity cut   selection systematics
For each subset and each slant model (single <cos> 0.655 / geometric mixture): chi2 of our default curve, its best depth stretch
(+-1 sigma from chi2_min + 1), the free-curve chi2, and the black points (10/50/90 % apparent depths).
    python vet_split.py build   (conda_dmt; needs ~/work/dmt_fppcc/vet_split/events.npz)
    python vet_split.py fit     [NPROC=4]
"""
import os, sys, json, subprocess
import numpy as np
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__))
W = os.path.expanduser('~/work/dmt_fppcc/vet_split')
SURV = os.path.expandvars('$FE55_SURVEY_DIR')
OFFICIAL = f'{SURV}/results/pcc_fit_cicero_0.15_eff_sat6_occ0.3_spectra.npz'
X0 = 3800.0                                  # Image_5 window: X = 0 is CCD column 3800 (the back strip side; checked per key)
XB = [0, 150, 300, 500, 800, 1280]


class Geo:
    """strip-foil source model, copied verbatim from the detector analysis, round2/geometry.py (its import needs paths we lack)"""
    PX_CM = 15e-4; WS = 2.0 / PX_CM; TAU = 25.0 / 17.8; YP = np.linspace(-10.0, 10.0, 401) / PX_CM

    @staticmethod
    def emission(mu, tau=TAU):
        return mu * (1 - np.exp(-tau / mu)) / (1 - np.exp(-tau))

    @staticmethod
    def rate(x, xc, h, tau=TAU, nxp=30):
        xp = np.linspace(xc - Geo.WS / 2, xc + Geo.WS / 2, nxp)
        dx = (xp[None, :, None] - np.asarray(x)[:, None, None]); dy = Geo.YP[None, None, :]
        r2 = dx ** 2 + dy ** 2 + h ** 2; mu = h / np.sqrt(r2)
        return (Geo.emission(mu, tau) * mu / r2).sum(axis=(1, 2))

    @staticmethod
    def angle_dist(x, xc, h, tau=TAU, nmu=40, nxp=60):
        xp = np.linspace(xc - Geo.WS / 2, xc + Geo.WS / 2, nxp)
        dx = xp[:, None] - x; dy = Geo.YP[None, :]
        r2 = dx ** 2 + dy ** 2 + h ** 2; mu = h / np.sqrt(r2)
        w = Geo.emission(mu, tau) * mu / r2
        hb, ed = np.histogram(mu.ravel(), np.linspace(0, 1, nmu + 1), weights=w.ravel())
        return 0.5 * (ed[1:] + ed[:-1]), hb / hb.sum()



def geometry_fit(X):
    """fit (x_c, h) of the strip-foil model (round2/geometry.py, read-only) to the X profile of back K-alpha events"""
    G = Geo
    from scipy.optimize import minimize
    xb = np.arange(0, 1281, 40.0); h0 = np.histogram(X, xb)[0].astype(float); xc_ = 0.5 * (xb[1:] + xb[:-1]) + X0

    def nll(p):
        xc, lh, ln, fl = p
        r = G.rate(xc_, xc, np.exp(lh)); mdl = np.exp(ln) * r / r.max() + abs(fl)
        return float(np.sum(mdl - h0 * np.log(np.maximum(mdl, 1e-9))))
    best = None
    for xc in (3600., 3700., 3800.):
        for h in (150., 250., 350.):
            r = minimize(nll, [xc, np.log(h), np.log(h0.max()), 1.0], method='Nelder-Mead', options=dict(maxfev=4000, xatol=1e-4, fatol=1e-4))
            best = r if best is None or r.fun < best.fun else best
    xc, lh = best.x[0], best.x[1]
    # profile scan in h for an error
    hs = np.exp(lh) * np.linspace(0.6, 1.6, 41); prof = []
    for h in hs:
        r = minimize(lambda q: nll([q[0], np.log(h), q[1], q[2]]), [xc, best.x[2], best.x[3]], method='Nelder-Mead', options=dict(maxfev=3000))
        prof.append(r.fun)
    prof = np.array(prof) - min(prof); ok = hs[prof < 0.5]
    return G, dict(xc_px=float(xc), h_mm=float(np.exp(lh) * 15e-4 * 10), h_mm_1sigma=[float(ok.min() * 15e-3), float(ok.max() * 15e-3)],
                   flat=float(abs(best.x[3])))


def slant_json(G, xlo, xhi, xc, h_mm, path):
    h = h_mm / 10 / 15e-4; acc = None
    for x in np.arange(xlo + 10, xhi, 20.0) + X0:
        mu, w = G.angle_dist(np.array([x]), xc, h); rx = G.rate(np.array([x]), xc, h)[0]
        acc = w * rx if acc is None else acc + w * rx
    acc = acc / acc.sum()
    json.dump(dict(mu=mu.tolist(), w=acc.tolist(), mean_cos=float((mu * acc).sum()), inv_mean_inv_cos=float(1 / (acc / mu).sum())), open(path, 'w'))
    return float((mu * acc).sum())


def build():
    d = np.load(f'{W}/events.npz'); K = [str(k).split('|') for k in d['keys']]
    E, s, X, Y, key, ecc, npx = d['E'], d['s'], d['X'], d['Y'], d['key'], d['ecc'], d['npix']
    off = np.load(OFFICIAL); EDGES = off['edges']; E_MIN = EDGES[0]
    base = ~((ecc > 0.9) & (npx >= 8)) & (E > E_MIN) & np.isfinite(s) & (s > 0)
    # per-key back width reference, exactly as pcc_forward_fit.spectra (on the base selection)
    sb = np.full(len(E), np.nan); okkey = np.zeros(len(K), bool)
    for i in range(len(K)):
        m = (key == i) & base; ka = m & (E > 5.7) & (E < 6.1)
        if (ka & (s > 0.8)).sum() < 30 or (ka & (s < 0.6)).sum() < 30:
            continue
        okkey[i] = True; sb[key == i] = np.median(s[ka & (s > 0.8) & (s < 2.6)])
    use = base & okkey[key]
    run = np.array([k[0] for k in K])[key]; acm = np.array([k[1] for k in K])[key]; ext = np.array([k[2] for k in K])[key]
    ds = s - sb
    sub = {'all': (use, (-0.15, 0.30), 0.6)}
    for r in sorted(set(run[use])):
        sub[f'run:{r[:10]}{"-CTIy" if "CTIy" in r else ""}'] = (use & (run == r), (-0.15, 0.30), 0.6)
    for a in sorted(set(acm[use])):
        sub[f'acm:{a}'] = (use & (acm == a), (-0.15, 0.30), 0.6)
    for e in sorted(set(ext[use])):
        sub[f'ext:{e}'] = (use & (ext == e), (-0.15, 0.30), 0.6)
    for lo, hi in zip(XB[:-1], XB[1:]):
        sub[f'x:{lo}-{hi}'] = (use & (X >= lo) & (X < hi), (-0.15, 0.30), 0.6)
    sub['y:lower'] = (use & (Y < 240), (-0.15, 0.30), 0.6); sub['y:upper'] = (use & (Y >= 240), (-0.15, 0.30), 0.6)
    for win in ((-0.10, 0.20), (-0.10, 0.30), (-0.15, 0.20), (-0.20, 0.40), (-0.15, 0.50)):
        sub[f'win:{win[0]:+.2f}..{win[1]:+.2f}'] = (use, win, 0.6)
    for fc in (0.5, 0.7):
        sub[f'front:s<{fc}'] = (use, (-0.15, 0.30), fc)
    base2 = (E > E_MIN) & np.isfinite(s) & (s > 0) & okkey[key]
    sub['no ecc/npix cut'] = (base2, (-0.15, 0.30), 0.6)
    os.makedirs(f'{W}/spec', exist_ok=True); meta = {}
    for nm, (m, win, fc) in sub.items():
        Bk = np.histogram(E[m & (ds > win[0]) & (ds < win[1])], EDGES)[0]; Fk = np.histogram(E[m & (s < fc)], EDGES)[0]
        fn = f"{W}/spec/{nm.replace(':', '_').replace('/', '_').replace(' ', '_').replace('<', 'lt')}.npz"
        np.savez(fn, back=Bk, front=Fk, edges=EDGES); meta[nm] = dict(file=fn, n_back=int(Bk.sum()), n_front=int(Fk.sum()))
    a = np.load(meta['all']['file'])
    chk = dict(back_equal=bool(np.array_equal(a['back'], off['back'])), front_equal=bool(np.array_equal(a['front'], off['front'])),
               back_diff=int(np.abs(a['back'] - off['back']).sum()), front_diff=int(np.abs(a['front'] - off['front']).sum()))
    print('reproduces the fold spectra:', chk)
    # geometry from the data: X profile of back K-alpha events (all keys)
    ka = use & (E > 5.7) & (E < 6.1) & (ds > -0.15) & (ds < 0.30)
    G, geo = geometry_fit(X[ka]); print('geometry fit to the back K-alpha X profile:', geo)
    for lo, hi in zip(XB[:-1], XB[1:]):
        for tag, xc, h in (('nom', 3700.0, 4.825), ('fit', geo['xc_px'], geo['h_mm'])):
            mc = slant_json(G, lo, hi, xc, h, f'{W}/spec/slant_x{lo}-{hi}_{tag}.json')
            meta[f'x:{lo}-{hi}'][f'mean_cos_{tag}'] = mc
    for tag, xc, h in (('nom', 3700.0, 4.825), ('fit', geo['xc_px'], geo['h_mm'])):
        meta['all'][f'mean_cos_{tag}'] = slant_json(G, 0, 1280, xc, h, f'{W}/spec/slant_all_{tag}.json')
    json.dump(dict(check=chk, geometry_fit=geo, subsets=meta), open(f'{W}/meta.json', 'w'), indent=1)
    for nm, v in meta.items():
        print(f'{nm:28s} back {v["n_back"]:6d} front {v["n_front"]:6d}', {k: round(x, 3) for k, x in v.items() if k.startswith('mean')})


def one():
    """child: SPECTRA_NPZ and SLANT set in the environment"""
    sys.argv = ['x']
    import chi2_diag as D
    import vet_points as V
    C = np.load(os.path.join(HERE, 'curves_default.npz'))
    ph = np.maximum.accumulate(np.clip(C['phi'][0], 0, 1)); zc = C['z_um']
    c2 = lambda st: float((D.pulls(D.predict(np.interp(D.z * st, zc, ph, left=0, right=1))) ** 2).sum())
    grid = np.linspace(0.6, 1.6, 51); cg = np.array([c2(g) for g in grid]); i = int(np.argmin(cg))
    fine = np.linspace(grid[max(i - 2, 0)], grid[min(i + 2, 50)], 41); cf = np.array([c2(g) for g in fine]); j = int(np.argmin(cf))
    ok = fine[cf < cf[j] + 1]
    rf = D.fit_flex(False)
    z, phi = V.invert(D.B - D.BKG - D.ESC_B)
    print(json.dumps(dict(chi2=c2(1.0), ndf=int(D.tail.sum()), stretch=float(fine[j]), stretch_lo=float(ok.min()), stretch_hi=float(ok.max()),
                          chi2_stretch=float(cf[j]), flex_chi2=float((rf.fun ** 2).sum()),
                          flex_q=V.q3(D.z, D.flex_cce(rf.x)), points_q=V.q3(z, phi))))


def fit():
    meta = json.load(open(f'{W}/meta.json'))['subsets']; jobs = []
    for nm, v in meta.items():
        slants = {'single': ''}
        if nm.startswith('x:'):
            lo, hi = nm[2:].split('-')
            slants.update({'mix_nom': f'mixfile:{W}/spec/slant_x{lo}-{hi}_nom.json', 'mix_fit': f'mixfile:{W}/spec/slant_x{lo}-{hi}_fit.json'})
        else:
            slants.update({'mix_nom': f'mixfile:{W}/spec/slant_all_nom.json', 'mix_fit': f'mixfile:{W}/spec/slant_all_fit.json'})
        for sl, val in slants.items():
            if nm.startswith('x:'):       # background: own front (as the fold) / full-data front scaled by back counts / by area
                lo, hi = map(float, nm[2:].split('-')); fa = meta['all']
                jobs.append((nm, sl + '|bkg_own', v['file'], val, {}))
                jobs.append((nm, sl + '|bkg_backfrac', v['file'], val, dict(FRONT_NPZ=fa['file'], BKG_FAC=str(v['n_back'] / fa['n_back']))))
                jobs.append((nm, sl + '|bkg_area', v['file'], val, dict(FRONT_NPZ=fa['file'], BKG_FAC=str((hi - lo) / 1280))))
            else:
                jobs.append((nm, sl, v['file'], val, {}))

    def run(job):
        nm, sl, f, val, extra = job
        env = {**os.environ, **extra, 'SPECTRA_NPZ': f, 'SLANT': val, 'OMP_NUM_THREADS': '1', 'OPENBLAS_NUM_THREADS': '1', 'MKL_NUM_THREADS': '1'}
        r = subprocess.run([sys.executable, __file__, 'one'], env=env, capture_output=True, text=True, cwd=HERE)
        try:
            d = json.loads(r.stdout.strip().splitlines()[-1])
        except Exception:
            d = dict(error=r.stderr[-500:])
        print(f'{nm:28s} {sl:8s}', {k: (round(x, 3) if isinstance(x, float) else x) for k, x in d.items() if k != 'error'} or d, flush=True)
        return nm, sl, d
    path = os.path.join(HERE, 'results', 'vet_split.json')
    res = json.load(open(path)) if os.path.exists(path) else {}
    jobs = [j for j in jobs if 'chi2' not in res.get(j[0], {}).get(j[1], {})]          # resume: skip finished jobs
    with ThreadPoolExecutor(int(os.environ.get('NPROC', 4))) as ex:
        for nm, sl, d in ex.map(run, jobs):
            res.setdefault(nm, {})[sl] = d
            json.dump(res, open(path, 'w'), indent=1)
    print('SPLIT_DONE')


if __name__ == '__main__':
    {'build': build, 'one': one, 'fit': fit}[sys.argv[1]]()
