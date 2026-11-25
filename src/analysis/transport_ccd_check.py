"""CCDarkSens patch 0003 (material-dependent transport) checks, run by queue 21:
  1. regression: the Si light-mediator 1 kg-yr pattern scan with the patched build and no collection length must reproduce the
     2026-11-17 rebuild benchmark (data/benchmarks/integration/cpp_scan_Si_light_rebuild_2026-11-17.json);
  2. response to charge loss: the same scan with collection lengths L = 300, 100, 30, 10, 3 um (Si DAMIC-M diffusion otherwise),
     applied to P(n_e|E) by run_cpp_trial (the pattern analysis uses a precomputed Si efficiency, so the C++ per-carrier loss
     does not run there).
Outputs data/benchmarks/integration/cpp_scan_Si_light_transport_<tag>.json; skips scans whose output exists. Rates are generated once
and shared (symlinked) between the variants.
"""
import copy, json, os, sys
R = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
I = os.path.join(R, 'integrations', 'ccdarksens')
sys.path.insert(0, I)
from run_cpp_trial import run, DE_EV, WORK   # noqa: E402

BASE = 'scan_SrCd2Sb2_heavy_projection_1kgyear.json'
card = os.path.join(I, 'materials', 'Si_dmchain.json')
first = None
for L in (0, 300, 100, 30, 10, 3):
    tag = 'L0' if L == 0 else f'L{L}um'
    out = os.path.join(R, 'data', 'benchmarks', 'integration', f'cpp_scan_Si_light_transport_{tag}.json')
    if os.path.exists(out):
        continue
    tmpl = BASE
    if L:
        s = json.load(open(os.path.join(I, 'configs', BASE)))
        s['response'].setdefault('efficiency_mc', {})['diffusion'] = dict(A_um2=803.25, b_umInv=6.5e-4, alpha=1.0, beta_per_keV=0.0,
                                                                         collection_length_um=float(L))
        tmpl = f'_transport_{tag}.json'
        json.dump(s, open(os.path.join(I, 'configs', tmpl), 'w'), indent=1)
    w = os.path.join(WORK, f'Si_light_transport_{tag}')
    os.makedirs(w, exist_ok=True)
    rates = os.path.join(w, f'rates_dE{DE_EV:g}')
    src = os.path.join(WORK, 'Si_light_transport_L0', f'rates_dE{DE_EV:g}')
    if L and os.path.isdir(src) and not os.path.exists(rates):
        os.symlink(src, rates)
    r = run(card, f'Si_light_transport_{tag}', 'light', tmpl, workdir=w, out_json=out)
    print(tag, json.dumps(r['result'])[:200], flush=True)

# comparison table
ref = json.load(open(os.path.join(R, 'data', 'benchmarks', 'integration', 'cpp_scan_Si_light_rebuild_2026-11-17.json')))['result']
import numpy as np   # noqa: E402
for tag in ('L0', 'L300um', 'L100um', 'L30um', 'L10um', 'L3um'):
    f = os.path.join(R, 'data', 'benchmarks', 'integration', f'cpp_scan_Si_light_transport_{tag}.json')
    if not os.path.exists(f):
        continue
    r = json.load(open(f))['result']
    a, b = np.array(ref['sigma_UL_cm2']), np.array(r['sigma_UL_cm2'])
    ok = np.isfinite(a) & np.isfinite(b) & (a > 0) & (b > 0)
    q = b[ok] / a[ok]
    print(f'{tag:7s} UL / benchmark: median {np.median(q):.4f}, min {q.min():.4f}, max {q.max():.4f} over {ok.sum()} masses')
