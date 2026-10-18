"""SrSn2As2 DM reach with the full loss function: k.p (inverted bands + kappa_bg) for w < w_c, GPAW RPA with local fields
for w >= w_c at all momenta (optical limit for |q| below the smallest finite |q+G|, binned W(q+G, w) above).

Inputs: data/calculations/srsn2as2_kp_reach.json (k.p ELF table), dft/SrSn2As2/runs/kappa/eps_r2scan_expt_k8_{x,z}.csv
(optical), dft/SrSn2As2/runs/elfq/elfq_r2scan_expt_k6_*.npz (finite q).
Output: data/calculations/srsn2as2_full_elf_reach.json (+ the binned DFT ELF table, for figures).
"""
import os, sys, glob, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import numpy as np
from dmtargets import constants as C, rates as R, dft_elf as DE
from dmtargets.kp_response import elf_interpolator
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
RUNS = os.path.join(ROOT, 'dft', 'SrSn2As2', 'runs')
OUT = os.environ.get('DMT_OUT', os.path.join(ROOT, 'data', 'calculations'))
RHO, WC = 5.78, 0.3

SFX = '' if os.environ.get('BANDS', 'r2scan') == 'r2scan' else '_' + os.environ['BANDS']   # k.p part from s8 with the same BANDS
kp = json.load(open(os.path.join(OUT, f'srsn2as2_kp_reach{SFX}.json')))
qm, w, tab = np.array(kp['qmags']), np.array(kp['w']), np.array(kp['elf_table'])
eth = kp['gap_min']
opt = DE.optical_elf(*(os.path.join(RUNS, 'kappa', f'eps_r2scan_expt_k8_{d}.csv') for d in 'xz'))
files = sorted(glob.glob(os.path.join(RUNS, 'elfq', 'elfq_r2scan_expt_k6_*.npz')))
qmin = min(np.linalg.norm(np.load(f)['qG_cart'], axis=1).min() for f in files)
dft = DE.DFTELF.from_files(files, qbins=np.geomspace(0.02, 6.0, 33), optical=opt, q_opt=0.6 * qmin)
full = DE.composite_elf_fn(qm, w, tab, dft, w_c=WC)
low = elf_interpolator(qm, w, tab)
print(f'{len(files)} q-points, smallest finite |q+G| = {qmin:.3f} 1/A; bins filled: {int((dft.counts > 0).sum())}/{len(dft.counts)}')

vmax = C.vE + C.vesc
masses = np.array([1.5e4, 2e4, 3e4, 5e4, 1e5, 2e5, 3e5, 5e5, 1e6, 2e6, 3e6, 1e7])
res = {}
for name, fn, wtop in (('kp only (w<w_c)', low, WC), ('full: kp + DFT RPA', full, 15.0)):
    out = {}
    for med in ('light', 'heavy'):
        r = []
        for m in masses:
            wmax = 0.5 * m * vmax ** 2
            if wmax <= eth:
                r.append(np.inf); continue
            wg = np.geomspace(eth * 1.0001, min(wmax, wtop), 400); qg = np.geomspace(eth / vmax * 0.5, 2 * m * vmax, 400)
            r.append(float(R.reach_sigma(R.scatter_rate_per_sigma(fn, m, RHO, med, E_th=eth, q_grid=qg, w_grid=wg))))
        out[med] = r
    res[name] = out
    print(f"{name:22s} light:", ' '.join('%.1e' % x for x in out['light']))
    print(f"{'':22s} heavy:", ' '.join('%.1e' % x for x in out['heavy']))
json.dump(dict(masses=masses.tolist(), res=res, n_q=len(files), qmin=qmin, dft_qc=dft.qc.tolist(), dft_w=dft.w.tolist(),
               dft_table=dft.table.tolist(), dft_counts=dft.counts.tolist()),
          open(os.path.join(OUT, f'srsn2as2_full_elf_reach{SFX}.json'), 'w'))
