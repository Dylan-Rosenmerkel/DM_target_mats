"""SrCd2Sb2 band structure with SOC along Gamma-M-K-Gamma-A-L-H-A (P-3m1), from the gap_benchmark ground states
(bench_SrCd2Sb2_<xc>.gpw in cwd; PBE or r2SCAN). For comparison with the JHU r2SCAN plot (docs/ccd_discovery_summary-2) and published
bands. Non-self-consistent band run (fixed density) with buffer bands, then non-self-consistent SOC (as for SrSn2As2).
Usage: gpaw python path_bands.py XC [NPTS]   -> path_SrCd2Sb2_<xc>.json (cwd): x [1/A], labels, SOC + scalar eigenvalues (window around gap)
"""
import os, sys, json, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'src'))
import dftkit.gpaw_gap  # noqa: F401  (patches GPAW's SOC for meta-GGA: xc part of dV/dr from PBE, <=1 meV; needed for r2SCAN)
from gpaw import GPAW
from gpaw.mpi import world
from gpaw.spinorbit import soc_eigenstates

xc = sys.argv[1]; NP = int(sys.argv[2]) if len(sys.argv) > 2 else 160
TAG = os.environ.get('TAG', '')
calc0 = GPAW(f'bench_SrCd2Sb2_{xc}{TAG}.gpw', txt=None)
path = calc0.atoms.cell.bandpath('GMKGALHA', npoints=NP)
nel = int(round(calc0.get_number_of_electrons())); nb = nel // 2 + 12
calc = calc0.fixed_density(kpts=path, symmetry='off', nbands=nb + 8, convergence={'bands': nb}, txt=f'path_SrCd2Sb2_{xc}{TAG}.txt')
e_soc = soc_eigenstates(calc, n1=0, n2=nb).eigenvalues()                 # (nk, 2 nb) spinor bands
e_sc = np.array([calc.get_eigenvalues(kpt=i)[:nb] for i in range(len(path.kpts))])
x, X, lab = path.get_linear_kpoint_axis()
vbm = float(e_soc[:, nel - 1].max())
if world.rank == 0:
    json.dump(dict(xc=xc, x=x.tolist(), X=X.tolist(), labels=lab, nocc_soc=nel, vbm_soc=vbm,
                   gap_soc_path=float(e_soc[:, nel].min() - vbm), e_soc=(e_soc[:, nel - 16:nel + 16] - vbm).tolist(),
                   e_scalar=(e_sc[:, nel // 2 - 8:nel // 2 + 8] - e_sc[:, nel // 2 - 1].max()).tolist()),
              open(f'path_SrCd2Sb2_{xc}{TAG}.json', 'w'))
    print(f'SrCd2Sb2 {xc}+SOC path gap {1e3 * (e_soc[:, nel].min() - vbm):.0f} meV', flush=True)
