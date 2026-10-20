"""HSE06(+SOC) gaps of known semiconductors with exactly the GPAW settings of the SrSn2As2 production run (dft/SrSn2As2/hse_gpaw.py):
self-consistent HSE06, plane waves, Gamma-centred KxKxK k-grid (= exact-exchange q-grid), Fermi-Dirac 0.05 eV, setups with
exact-exchange integrals (GPAW_SETUP_PATH=~/opt/gpaw-setups-exx: Si, Ga/Ge with 3d, As, Sr, Sn), non-self-consistent SOC on the grid.
Validates that setting (plan A2/B3): do K=4, 400 eV hybrids reproduce published HSE06 gaps?

Grid-to-edge correction: the band edges may lie off the K^3 grid (Si: 0.85 X). A PBE run on the same grid gives the PBE grid gap;
the PBE+SOC gap at the true edges comes from the calibration (data/benchmarks/bench_<mat>_pbe.json, signed gap); their difference is
added to the HSE06 grid gap (same correction as qe_hybrid_gap.py). Only Si needs it: the Ge (L, Gamma) and GaAs (Gamma) edges lie
on the Gamma-centred even grid.
Usage: gpaw python gpaw_hse_gap.py MATERIAL [K] [ECUT]   -> hse_gpaw_<MATERIAL>_k<K>.json (cwd)
"""
import os, sys, json, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'src'))
from ase.build import bulk
from gpaw import GPAW, PW, FermiDirac
from gpaw.mpi import world
from gpaw.spinorbit import soc_eigenstates

A = {'Si': ('Si', 'diamond', 5.431, 1.17), 'Ge': ('Ge', 'diamond', 5.658, 0.744), 'GaAs': ('GaAs', 'zincblende', 5.6533, 1.519)}
name = sys.argv[1]; K = int(sys.argv[2]) if len(sys.argv) > 2 else 4; ECUT = float(sys.argv[3]) if len(sys.argv) > 3 else 400.0
f, st, a, eg = A[name]
HERE = os.path.dirname(os.path.abspath(__file__))


def grid_gap(xc):
    at = bulk(f, st, a=a)
    at.calc = GPAW(mode=PW(ECUT), xc=xc, kpts={'size': (K, K, K), 'gamma': True}, occupations=FermiDirac(0.05),
                   convergence={'density': 1e-6, 'eigenstates': 1e-8}, txt=f'{xc.lower()}_{name}_k{K}.txt')
    at.get_potential_energy()
    nel = int(round(at.calc.get_number_of_electrons()))
    e = soc_eigenstates(at.calc).eigenvalues()                     # (nk_bz, spinor bands)
    return float(e[:, nel].min() - e[:, nel - 1].max())


g_hse = grid_gap('HSE06'); g_pbe = grid_gap('PBE')
ref = json.load(open(os.path.join(HERE, '..', '..', 'data', 'benchmarks', f'bench_{name}_pbe.json')))
corr = ref['signed_gap'] - g_pbe if name == 'Si' else 0.0     # Ge (L, Gamma) and GaAs (Gamma) edges are on the K^3 grid; PBE Ge is a metal
res = dict(material=name, K=K, ecut=ECUT, gap_hse_grid=g_hse, gap_pbe_grid=g_pbe, pbe_edges=ref['signed_gap'], grid_corr=corr,
           gap_hse=g_hse + corr, eg_expt=eg)
if world.rank == 0:
    json.dump(res, open(f'hse_gpaw_{name}_k{K}.json', 'w'), indent=1)
    print(f'{name} GPAW HSE06+SOC k{K}: {1e3 * (g_hse + corr):.0f} meV (grid {1e3 * g_hse:.0f}, edge corr {1e3 * corr:+.0f}); expt {1e3 * eg:.0f}', flush=True)
