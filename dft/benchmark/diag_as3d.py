"""r2SCAN code-discrepancy diagnosis, test 2: does freezing As 3d in GPAW's PBE core explain GPAW-vs-QE r2SCAN differences?

GPAW's standard As setup has 5 valence electrons (3d frozen in a PBE core); QE's PseudoDojo As-d_r has 15. Run with
GPAW_SETUP_PATH pointing at a directory whose As setup includes 3d (gpaw-setup As -f PBE -c "[Ar]", all other elements unchanged).
(a) GaAs PBE and r2SCAN gaps (no SOC) on the gap_benchmark edge k-set;
(b) SrSn2As2 (relaxed z, as the QE r2SCAN run) PBE and r2SCAN SCF on 8^3: band energies at Gamma, L, T, F relative to VB(Gamma)
    (on-grid, no band-structure step), to compare with GPAW (5-e As: r2SCAN CB(L) 0.065 eV) and QE (0.303 eV).
Usage: mpiexec -n 4 gpaw python diag_as3d.py      -> diag_as3d.json (cwd)
"""
import os, sys, json, itertools, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '..', 'SrSn2As2')); sys.path.insert(0, os.path.join(HERE, '..', '..', 'src'))
import qeio
from gap_benchmark import MATERIALS
from gpaw.mpi import world
from dftkit.gpaw_gap import robust_scf, soc_gap

out = dict(setup_path=os.environ.get('GPAW_SETUP_PATH'))
pts = MATERIALS['GaAs'][3]; labels = list(pts); ks = np.array(list(pts.values()), float)
for xc in ('pbe', 'r2scan'):
    robust_scf(MATERIALS['GaAs'][0](), xc, f'gaas_as3d_{xc}.gpw', kpts=(8, 8, 8))
    r = soc_gap(f'gaas_as3d_{xc}.gpw', ks, labels, soc=False, txt=f'gaas_as3d_{xc}_bands.txt')
    out[f'GaAs_{xc}'] = dict(gap=r['indirect'], vbm_at=r['vbm_at'], cbm_at=r['cbm_at'])
    if world.rank == 0:
        print(f'GaAs {xc} (As 3d valence, no SOC): gap {1e3 * r["indirect"]:.0f} meV', flush=True)
z = json.load(open(os.path.join(HERE, '..', 'SrSn2As2', 'relaxed.json')))
at = qeio.structure(z['zSn'], z['zAs'])
for xc in ('pbe', 'r2scan'):
    calc = robust_scf(at, xc, f'srsn2as2_as3d_{xc}.gpw', kpts=(8, 8, 8))
    ibz = calc.get_ibz_k_points(); nv = int(round(calc.get_number_of_electrons())) // 2
    e = np.array([calc.get_eigenvalues(kpt=i) for i in range(len(ibz))])
    g = int(np.argmin(np.linalg.norm(ibz, axis=1))); ref = e[g, nv - 1]
    row = {}
    for lab, k in (('G', [0, 0, 0]), ('L', [0.5, 0, 0]), ('T', [0.5, 0.5, 0.5]), ('F', [0.5, 0.5, 0])):
        best = min(((np.abs(((ibz - np.array(p) + 0.5) % 1) - 0.5).max(1)).min(), int(np.argmin(np.abs(((ibz - np.array(p) + 0.5) % 1) - 0.5).max(1))))
                   for p in set(itertools.permutations(k)))
        j = best[1]; row[lab] = dict(VB=float(e[j, nv - 1] - ref), CB=float(e[j, nv] - ref))
    out[f'SrSn2As2_{xc}'] = row
    if world.rank == 0:
        print(f'SrSn2As2 {xc} (As 3d valence, relaxed z, rel. VB(Gamma)): ' +
              ', '.join(f'{l} VB {v["VB"]:+.3f} CB {v["CB"]:+.3f}' for l, v in row.items()), flush=True)
if world.rank == 0:
    json.dump(out, open('diag_as3d.json', 'w'), indent=1)
