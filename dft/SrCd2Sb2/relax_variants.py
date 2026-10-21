"""Structure relaxations to improve the SrCd2Sb2 structure (no experimental internal z available to us).

(1) Functional test on SrSn2As2, whose experimental z is known (dft/SrSn2As2/expt_z.json): relax z at the experimental lattice with
    PBE / PBEsol / r2SCAN and compare the Cartesian heights (along c) of Sn and As with experiment -> which functional gives the best
    internal coordinates for this Zintl family.
(2) SrCd2Sb2: relax z at the quoted lattice (a = 4.704, c = 7.822 A) with PBEsol and r2SCAN ('z' mode), and relax cell + z ('cell'
    mode, FrechetCellFilter) to test the quoted lattice.
Symmetry is kept (FixSymmetry). GPAW PW (600 eV for z, 800 eV for cell relaxations: stress), FD 0.05 eV.
Usage: mpiexec -n 4 gpaw python relax_variants.py MATERIAL XC MODE   (MATERIAL SrSn2As2|SrCd2Sb2, XC pbe|pbesol|r2scan, MODE z|cell)
       -> relax_<MATERIAL>_<XC>_<MODE>.json (cwd)
"""
import os, sys, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '..', 'SrSn2As2')); sys.path.insert(0, os.path.join(HERE, '..', '..', 'src'))
from ase.constraints import FixSymmetry
from ase.filters import FrechetCellFilter
from ase.optimize import BFGS
from gpaw import GPAW, PW, FermiDirac
from gpaw.mpi import world
from dftkit.gpaw_gap import XC

mat, xc, mode = sys.argv[1:4]
if mat == 'SrSn2As2':
    import qeio
    z = json.load(open(os.path.join(HERE, '..', 'SrSn2As2', 'expt_z.json')))
    at = qeio.structure(z['zSn'], z['zAs']); kpts = (8, 8, 8); ref = at.copy()
else:
    from structure import build, A, C
    at = build(0.633, 0.246); kpts = (8, 8, 5); ref = None
ecut = 800 if mode == 'cell' else 600


def heights(a):
    """Cartesian height (along the hexagonal c axis = cell's 3-fold axis) of each species relative to Sr, folded into [0, c)."""
    cell = a.cell; caxis = np.cross(cell[0], cell[1]) if mat == 'SrCd2Sb2' else cell[0] + cell[1] + cell[2]
    u = caxis / np.linalg.norm(caxis); csym = a.get_chemical_symbols(); p = a.get_positions()
    p0 = p[csym.index('Sr')]; L = abs(np.dot(cell[2], u)) if mat == 'SrCd2Sb2' else np.linalg.norm(cell[0] + cell[1] + cell[2])
    out = {}
    for s in sorted(set(csym) - {'Sr'}):
        h = sorted(((np.dot(p[i] - p0, u)) % L) for i, sy in enumerate(csym) if sy == s)
        out[s] = [float(v) for v in h]
    return out, float(L)


at.calc = GPAW(mode=PW(ecut), xc=XC[xc], kpts={'size': kpts, 'gamma': True}, occupations=FermiDirac(0.05),
               txt=f'relax_{mat}_{xc}_{mode}.txt')
at.set_constraint(FixSymmetry(at))
opt = BFGS(FrechetCellFilter(at) if mode == 'cell' else at, logfile=f'relax_{mat}_{xc}_{mode}.log')
opt.run(fmax=0.005, steps=200)
h, L = heights(at)
res = dict(material=mat, xc=xc, mode=mode, ecut=ecut, kpts=kpts, heights=h, axis_length=L, cellpar=[float(v) for v in at.cell.cellpar()],
           fmax=float(np.abs(at.get_forces()).max()), steps=opt.nsteps, scaled_positions=at.get_scaled_positions().tolist())
if mode == 'cell':
    res['stress'] = at.get_stress().tolist()
if ref is not None:
    hr, _ = heights(ref); res['heights_expt'] = hr
    res['dev_vs_expt_A'] = {s: float(np.max(np.abs(np.array(h[s]) - np.array(hr[s])))) for s in h}
if world.rank == 0:
    json.dump(res, open(f'relax_{mat}_{xc}_{mode}.json', 'w'), indent=1)
    print(mat, xc, mode, 'cellpar', np.round(res['cellpar'][:3], 4), 'heights', {s: np.round(v, 4).tolist() for s, v in h.items()},
          'dev vs expt', res.get('dev_vs_expt_A'), flush=True)
