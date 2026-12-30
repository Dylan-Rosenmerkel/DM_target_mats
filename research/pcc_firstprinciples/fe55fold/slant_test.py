"""Single average slant (<cos> 0.655) vs the real Image_5 slant mixture: chi2 of our default curve, of the free curve,
and the best depth stretch.  -> results/slant_test.json.   SLANT is set per run below (child processes)."""
import os, sys, json, subprocess
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
if len(sys.argv) > 1 and sys.argv[1] == 'one':
    from scipy.optimize import minimize_scalar
    import chi2_diag as D
    C = np.load(os.path.join(HERE, os.environ.get('CURVES', 'curves_default.npz')))
    ph = np.maximum.accumulate(np.clip(C['phi'][0], 0, 1)); zc = C['z_um']
    c2 = lambda s: float((D.pulls(D.predict(np.interp(D.z * s, zc, ph, left=0, right=1))) ** 2).sum())
    r = minimize_scalar(c2, bounds=(0.6, 1.5), method='bounded')
    rf = D.fit_flex(False)
    phiK = np.interp(D.KN, D.z, D.flex_cce(rf.x))
    print(json.dumps(dict(slant=D.SLANT or 'single', name=str(C['names'][0]), chi2=c2(1.0), best_stretch=float(r.x), chi2_stretch=float(r.fun),
                          flex_chi2=float((rf.fun ** 2).sum()), flex_knots=D.KN.tolist(), flex_phi=phiK.tolist())))
    sys.exit()
out = {}
for sl in ['', 'mix:xc3650_h3.5', 'mix:xc3700_h3.5', 'mix:xc3700_h4.825', 'mix:xc3790_h4.825']:
    r = subprocess.run([sys.executable, __file__, 'one'], env={**os.environ, 'SLANT': sl}, capture_output=True, text=True, cwd=HERE)
    d = json.loads(r.stdout.strip().splitlines()[-1]); out[d['slant']] = d
    print(f"{d['slant']:20s} default chi2 {d['chi2']:7.1f}   best stretch {d['best_stretch']:.3f} -> {d['chi2_stretch']:.1f}   free curve {d['flex_chi2']:.1f}", flush=True)
json.dump(out, open(os.path.join(HERE, 'results', 'slant_test.json'), 'w'), indent=1)
