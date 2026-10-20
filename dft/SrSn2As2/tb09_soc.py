"""SrSn2As2 with TB09 (mBJ) + SOC at the experimental structure: is the band inversion real?

Calibration (data/benchmarks): TB09+SOC is the only functional tested that gets the band ordering of InSb, InAs, GaSb, PbTe right
(r2SCAN inverts InSb and PbTe). Here: TB09 SCF on the 8^3 grid (live calculator; TB09 gpw files cannot be re-read), SOC on that grid,
gap at Gamma and the Sn-s / As-p orbital character of the band edges at Gamma, compared with r2SCAN+SOC (same analysis).
Usage: mpiexec -n 4 gpaw python tb09_soc.py [XC ...] [TAG]   -> tb09_srsn2as2{TAG}.json   (default XC: tb09 r2scan; TAG e.g. _sc)
Semicore As 3d (plan E6): GPAW_SETUP_PATH=~/opt/gpaw-setups-lda-sc:<gpaw_data/setups> ... tb09_soc.py tb09 _sc
"""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '..', '..', 'src'))
import qeio
from gpaw import GPAW
from gpaw.mpi import world
from dftkit.gpaw_gap import robust_scf, soc_gap, tb09_c, setup_info

z = json.load(open(os.path.join(HERE, 'expt_z.json')))
at = qeio.structure(z['zSn'], z['zAs'])
args = sys.argv[1:]
TAG = args.pop() if args and args[-1].startswith('_') else ''
XCS = args or ['tb09', 'r2scan']
out = {}
for xc in XCS:
    calc = robust_scf(at, xc, f'srsn2as2_{xc}_grid{TAG}.gpw', kpts=(8, 8, 8))
    out[f'{xc}_c'] = tb09_c(calc); out[f'{xc}_setups'] = setup_info(calc)
    kb = calc.get_bz_k_points(); ig = int(np.argmin(np.linalg.norm(kb, axis=1)))
    for lab, ch in (('Sn_s', ({'Sn'}, 0)), ('As_p', ({'As'}, 1))):
        r = soc_gap(calc, kb, [str(i) for i in range(len(kb))], char=ch, char_k=ig, on_grid=True)
        out[f'{xc}_{lab}'] = dict(gap_grid=r['indirect'], direct_grid=r['direct'], signed=r['signed_gap'],
                                  weights=r['char']['weights'], energies=r['char']['energies'], nocc=r['char']['nocc'])
    if world.rank == 0:
        print(xc, {k: (round(1e3 * v['gap_grid'], 1), round(1e3 * v['signed'], 1)) for k, v in out.items() if k.startswith(xc) and isinstance(v, dict) and 'gap_grid' in v}, flush=True)
if world.rank == 0:
    json.dump(out, open(f'tb09_srsn2as2{TAG}.json', 'w'), indent=1)
