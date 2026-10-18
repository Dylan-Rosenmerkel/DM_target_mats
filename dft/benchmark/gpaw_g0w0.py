"""G0W0@PBE band gap with GPAW (plane waves, full-frequency, ecut extrapolation), for the regular-semiconductor validation.

Steps: PBE ground state on a Gamma-centred KxKxK grid -> exact diagonalisation (all plane-wave bands) -> G0W0 quasiparticle
energies for the bands around the gap at every IBZ k-point, with the screened-interaction cutoff extrapolated to infinity from
three cutoffs (ECUT*{2/3^1.5...}: GPAW's ecut_extrapolation). The GW run is scalar-relativistic; SOC is added as the PBE SOC shift
of the gap at the same k (GPAW nscSOC; for Si/GaAs/Ge the SOC error of nscSOC is <= 37 meV, Sec. T3 calibration) and off-grid
edges (Si CBM ~0.85 X) by the PBE dispersion correction from gap_benchmark's edge k-set:
    E_g = E_g^GW(grid) + [E_g^PBE(edges) - E_g^PBE(grid)] + [E_g^PBE+SOC - E_g^PBE](edges)
Usage: mpiexec -n N gpaw python gpaw_g0w0.py MATERIAL        Env: K (8), ECUT (200 eV, response), ECUT_GS (400), SMOKE=1
Output: g0w0_<MATERIAL>.json
"""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '..', '..', 'src'))
from gap_benchmark import MATERIALS
from gpaw import GPAW, PW, FermiDirac
from gpaw.mpi import world
from gpaw.response.g0w0 import G0W0
from dftkit.gpaw_gap import soc_gap, kset_around

name = sys.argv[1]
SMOKE = os.environ.get('SMOKE') == '1'
K = int(os.environ.get('K', 3 if SMOKE else 8)); ECUT = float(os.environ.get('ECUT', 50 if SMOKE else 200))
ECUT_GS = float(os.environ.get('ECUT_GS', 250 if SMOKE else 300))
build, eg, note, pts, kg, char, char_lab, compare = MATERIALS[name]
at = build()
gs = f'gw_gs_{name}_k{K}.gpw'
if not os.path.exists(gs):
    at.calc = GPAW(mode=PW(ECUT_GS), xc='PBE', kpts={'size': (K, K, K), 'gamma': True}, occupations=FermiDirac(0.001),
                   convergence={'density': 1e-8}, txt=f'gw_gs_{name}_k{K}.txt')
    at.get_potential_energy()
    at.calc.diagonalize_full_hamiltonian(nbands=int(os.environ.get('NB', 400)))   # all PW bands at 400 eV was killed for memory (5.9 GB)
    at.calc.write(gs, mode='all')
calc = GPAW(gs, txt=None)
nel = int(round(calc.get_number_of_electrons())); nv = nel // 2
gw = G0W0(gs, f'g0w0_{name}_k{K}', bands=(nv - 2, nv + 2), ecut=ECUT, ecut_extrapolation=not SMOKE,
          nblocksmax=True)
r = gw.calculate()
qp = np.asarray(r['qp'])[0]                       # (nk_ibz, nbands) eV, spin 0
e_ks = np.asarray(r['eps'])[0]
g_gw = float(qp[:, 2].min() - qp[:, 1].max()); g_ks = float(e_ks[:, 2].min() - e_ks[:, 1].max())
# PBE corrections on the edge k-set (fixed density from the GW ground state)
lab, k = kset_around(pts, d=0.0, n=0)
r_nosoc = soc_gap(gs, k, lab, soc=False, txt=f'gw_edges_nosoc_{name}.txt')
r_soc = soc_gap(gs, k, lab, soc=True, txt=f'gw_edges_soc_{name}.txt')
disp = r_nosoc['indirect'] - g_ks
dsoc = r_soc['indirect'] - r_nosoc['indirect']
res = dict(material=name, K=K, ecut=ECUT, ecut_gs=ECUT_GS, gap_gw_grid=g_gw, gap_pbe_grid=g_ks, dispersion_corr=disp, soc_corr=dsoc,
           gap_g0w0=g_gw + disp + dsoc, qp=qp.tolist(), eps=e_ks.tolist(), ibzk=calc.get_ibz_k_points().tolist(), eg_expt=eg, smoke=SMOKE)
if world.rank == 0:
    json.dump(res, open(f'g0w0_{name}{"_smoke" if SMOKE else ""}.json', 'w'), indent=1)
    print(f'{name} G0W0@PBE: gap {1e3 * res["gap_g0w0"]:.0f} meV (grid GW {1e3 * g_gw:.0f}, PBE grid {1e3 * g_ks:.0f}, '
          f'dispersion {1e3 * disp:+.0f}, SOC {1e3 * dsoc:+.0f}); expt {1e3 * eg:.0f}', flush=True)
