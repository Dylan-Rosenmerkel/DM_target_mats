"""HSE06+SOC eigenvalues of SrSn2As2 on the full Gamma-centred K^3 BZ grid of the hse_gpaw.py SCF, for band-structure comparisons
(same JSON format as tb09_grid_bands.py; plotted as markers at the grid points on the high-symmetry path).

The hybrid bands are only available on the SCF grid (no non-self-consistent hybrid band path here), so like TB09 they enter the
comparison plots as grid-point markers. Non-self-consistent SOC on the HSE06 scalar states, as in hse_gpaw.py.
Usage: gpaw python hse_grid_bands.py [K]      (cwd containing hse_gpaw_k{K}.gpw)  -> hse_grid_bands_k{K}.json
"""
import os, sys, json, numpy as np
from gpaw import GPAW
from gpaw.mpi import world
from gpaw.spinorbit import soc_eigenstates

K = int(sys.argv[1]) if len(sys.argv) > 1 else 4
calc = GPAW(f'hse_gpaw_k{K}.gpw', txt=None)
nel = int(round(calc.get_number_of_electrons()))
bz = soc_eigenstates(calc); e = bz.eigenvalues()                      # (nk_bz, nbands_spinor)
kb = calc.get_bz_k_points()
vbm = float(e[:, nel - 1].max())
lo, hi = nel - 12, nel + 12
if world.rank == 0:
    json.dump(dict(xc='HSE06+SOC', structure='experimental', kgrid=[K, K, K], nocc=nel, lo=lo, vbm=vbm,
                   gap_grid=float(e[:, nel].min() - vbm), k_crystal=kb.tolist(), eig=(e[:, lo:hi] - vbm).tolist()),
              open(f'hse_grid_bands_k{K}.json', 'w'))
    print('HSE06+SOC grid gap %.1f meV' % (1e3 * (e[:, nel].min() - vbm)), flush=True)
