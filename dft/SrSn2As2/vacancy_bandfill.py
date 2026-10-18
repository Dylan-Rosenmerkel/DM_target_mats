"""Band-filling correction for the neutral V_Sn supercell result (dilute limit).

Problem: one V_Sn in the 40-atom 2x2x2 supercell releases 2 holes into 1091 A^3 (~1.8e21 cm^-3). Those holes fill the host
valence states from the host Fermi level E_F down to E_F', and that filling energy is counted in E(defect) - E(host); in the dilute
limit the holes sit at E_F. Correction (Lany & Zunger style, from the host DOS g(e) per primitive cell):
    find E_F' with  N_cells * int_{E_F'}^{E_F} g de = 2,      dE_bf = N_cells * int_{E_F'}^{E_F} (E_F - e) g(e) de  (> 0)
    E_f(dilute) = E_f(supercell) - dE_bf
Host: same settings as the supercell (GPAW PBE, no SOC, PW 500 eV, FD 0.05 eV), primitive cell, dense k-grid.
Usage: mpiexec -n 4 gpaw python vacancy_bandfill.py      -> vacancy_bandfill.json (in the cwd)
"""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '..', '..', 'src'))
import qeio
from gpaw import GPAW, PW, FermiDirac
from gpaw.mpi import world

z = json.load(open(os.path.join(HERE, 'expt_z.json')))
at = qeio.structure(z['zSn'], z['zAs'])
at.calc = GPAW(mode=PW(500), xc='PBE', kpts={'size': (16, 16, 16), 'gamma': True}, occupations=FermiDirac(0.05),
               convergence={'density': 1e-5}, txt='bandfill_host.txt')
at.get_potential_energy()
ef = at.calc.get_fermi_level()
e = np.concatenate([at.calc.get_eigenvalues(kpt=k) * 1.0 for k in range(len(at.calc.get_ibz_k_points()))])
w = np.concatenate([np.full(len(at.calc.get_eigenvalues(kpt=k)), wk) for k, wk in enumerate(at.calc.get_k_point_weights())])
w = 2.0 * w                                       # spin degeneracy (no SOC); weights sum to 1 per cell -> states per cell
order = np.argsort(e)[::-1]; e, w = e[order], w[order]
below = e <= ef; eb, wb = e[below], w[below]      # occupied states, highest first
ncell = 8; target = 2.0 / ncell                   # electrons removed per primitive cell
cum = np.cumsum(wb); i = int(np.searchsorted(cum, target))
efp = eb[i]
sel = slice(0, i + 1); dE_cell = np.sum(wb[sel] * (ef - eb[sel]))
res = dict(E_F=float(ef), E_F_prime=float(efp), shift_eV=float(ef - efp), dE_bf_eV=float(ncell * dE_cell),
           note='per 40-atom supercell with 2 holes; subtract from E_f(supercell)')
if world.rank == 0:
    json.dump(res, open('vacancy_bandfill.json', 'w'), indent=1); print(res)
