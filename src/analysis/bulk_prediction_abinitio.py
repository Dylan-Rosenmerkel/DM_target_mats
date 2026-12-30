"""Assemble the fully ab initio BULK photo-yield prediction (no device: carriers neither escape nor recombine at a surface) at
the Lewis energies/temperatures, with its error budget: MC statistics, bulk-model variant spread (all_X/optical, all_XW/vertical
vs the all_XW/optical central model), and the ab initio gap error (runs at E_g^ab +- 1 sigma, DMT_EG_NSIGMA). Inputs:
data/benchmarks/yield_si_device_abinitio{,_p1,_m1}.json. Output: data/benchmarks/yield_si_bulk_abinitio.json.
The device-level comparison with Lewis et al. (analyze_yield_si_device.py _abinitio) is the validation of this model; its
residual at 7.76 eV (mean yield +0.09..0.14 above data) is quoted alongside as a validation offset, not folded in."""
import json, os
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
B = os.path.join(ROOT, 'data', 'benchmarks', 'yield_si_device_abinitio')
c, p, m = (json.load(open(B + s + '.json'))['bulk'] for s in ('', '_p1', '_m1'))
out = dict(note=__doc__.split('\n')[0], gap=json.load(open(os.path.join(ROOT, 'data', 'si_ionization', 'si_gap_abinitio.json')))['Eg_at'],
           rows={})
for T in c:
    out['rows'][T] = []
    for a, b, d in zip(c[T], p[T], m[T]):
        pa, pp, pm = (np.array(x['p']) for x in (a, b, d))
        g = 0.5 * (np.abs(pp - pa) + np.abs(pm - pa))
        st, ms = np.array(a['stat']), np.array(a['model_sys'])
        tot = np.sqrt(st ** 2 + ms ** 2 + g ** 2)
        n_g = 0.5 * (abs(b['pairs_mean'] - a['pairs_mean']) + abs(d['pairs_mean'] - a['pairs_mean']))
        out['rows'][T].append(dict(E=a['E'], p=pa.tolist(), err_stat=st.tolist(), err_model=ms.tolist(), err_gap=g.tolist(),
                                   err_total=tot.tolist(), pairs_mean=a['pairs_mean'], pairs_mean_err_gap=n_g,
                                   pairs_mean_gap_pm=[b['pairs_mean'], d['pairs_mean']]))
        print(f"{T} {a['E']:.2f} eV: p1 {pa[0]:.3f} p2 {pa[1]:.3f}+-{tot[1]:.3f} p3 {pa[2]:.3f}+-{tot[2]:.3f}  <n> {a['pairs_mean']:.3f} "
              f"(gap +-1s: {b['pairs_mean']:.3f}/{d['pairs_mean']:.3f})")
json.dump(out, open(os.path.join(ROOT, 'data', 'benchmarks', 'yield_si_bulk_abinitio.json'), 'w'), indent=1)
