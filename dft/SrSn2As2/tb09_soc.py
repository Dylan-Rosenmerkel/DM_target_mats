"""SrSn2As2 with TB09 (mBJ) + SOC at the experimental structure: is the band inversion real?

Calibration (data/benchmarks): TB09+SOC is the only functional tested that gets the band ordering of InSb, InAs, GaSb, PbTe right
(r2SCAN inverts InSb and PbTe). Here: TB09 SCF on the 8^3 grid (live calculator; TB09 gpw files cannot be re-read), SOC on that grid,
gap at Gamma and the Sn-s / As-p orbital character of the band edges at Gamma, compared with r2SCAN+SOC (same analysis).
Usage: mpiexec -n 4 gpaw python tb09_soc.py      -> tb09_srsn2as2.json
"""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '..', '..', 'src'))
import qeio
from gpaw import GPAW
from gpaw.mpi import world
from dftkit.gpaw_gap import robust_scf, soc_gap

z = json.load(open(os.path.join(HERE, 'expt_z.json')))
at = qeio.structure(z['zSn'], z['zAs'])
out = {}
for xc in ('tb09', 'r2scan'):
    calc = robust_scf(at, xc, f'srsn2as2_{xc}_grid.gpw', kpts=(8, 8, 8))
    kb = calc.get_bz_k_points(); ig = int(np.argmin(np.linalg.norm(kb, axis=1)))
    for lab, ch in (('Sn_s', ({'Sn'}, 0)), ('As_p', ({'As'}, 1))):
        r = soc_gap(calc, kb, [str(i) for i in range(len(kb))], char=ch, char_k=ig, on_grid=True)
        out[f'{xc}_{lab}'] = dict(gap_grid=r['indirect'], direct_grid=r['direct'], signed=r['signed_gap'],
                                  weights=r['char']['weights'], energies=r['char']['energies'], nocc=r['char']['nocc'])
    if world.rank == 0:
        print(xc, {k: (round(1e3 * v['gap_grid'], 1), round(1e3 * v['signed'], 1)) for k, v in out.items() if k.startswith(xc)}, flush=True)
if world.rank == 0:
    json.dump(out, open('tb09_srsn2as2.json', 'w'), indent=1)
