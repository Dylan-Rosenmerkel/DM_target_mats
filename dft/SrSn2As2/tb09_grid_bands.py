"""TB09+SOC eigenvalues of SrSn2As2 on the full Gamma-centred 8^3 BZ grid (experimental structure), for band-structure comparisons.

TB09 bands cannot be computed off the SCF grid in GPAW (fixed_density loses the TB09 potential), so the comparison plots show TB09
as markers at the grid points that lie on the plotted high-symmetry path (Gamma, T, L, F and the n/8 points between them), plus the
shifted-grid line points near Gamma (runs/tb09/tb09_lines.json). Same settings as tb09_soc.py (PW 600 eV, FD 0.05 eV).
Usage: mpiexec -n N gpaw python tb09_grid_bands.py     -> tb09_grid_bands.json (cwd): BZ k (crystal), SOC eigenvalues
                                                          (window of 24 spinor bands around the gap), VBM, nocc.
"""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '..', '..', 'src'))
import qeio
from gpaw.mpi import world
from gpaw.spinorbit import soc_eigenstates
from dftkit.gpaw_gap import robust_scf

z = json.load(open(os.path.join(HERE, 'expt_z.json')))
at = qeio.structure(z['zSn'], z['zAs'])
calc = robust_scf(at, 'tb09', 'srsn2as2_tb09_bands.gpw', kpts=(8, 8, 8))
nel = int(round(calc.get_number_of_electrons()))
bz = soc_eigenstates(calc); e = bz.eigenvalues()                      # (nk_bz, nbands_spinor)
kb = calc.get_bz_k_points()
vbm = float(e[:, nel - 1].max())
lo, hi = nel - 12, nel + 12
if world.rank == 0:
    json.dump(dict(xc='TB09+SOC', structure='experimental', kgrid=[8, 8, 8], nocc=nel, lo=lo, vbm=vbm,
                   gap_grid=float(e[:, nel].min() - vbm), k_crystal=kb.tolist(), eig=(e[:, lo:hi] - vbm).tolist()),
              open('tb09_grid_bands.json', 'w'))
    print('TB09 grid gap %.1f meV' % (1e3 * (e[:, nel].min() - vbm)), flush=True)
if os.path.exists('srsn2as2_tb09_bands.gpw') and world.rank == 0:
    os.remove('srsn2as2_tb09_bands.gpw')
