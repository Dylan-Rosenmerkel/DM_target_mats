"""Direct-DFT band structure of SrSn2As2 along the T3 comparison paths (replaces the Wannier model as the main curves).

Structures: 'expt' (experimental lattice and z, expt_z.json), 'relaxed' (expt lattice, PBE-relaxed z, relaxed.json),
'inzani' (PBE-relaxed z with both lattice constants x1.015 = our PBE equilibrium lattice, the setting that reproduces Inzani's
57 meV PBE+SOC gap: we get 54 meV). Functionals: pbe, r2scan (fixed_density works for r2SCAN; TB09 does not -> tb09_grid_bands.py).
SOC: GPAW non-self-consistent (validated for SrSn2As2 against QE scSOC to 5-9 meV; meta-GGA SOC patch in dftkit.gpaw_gap).
Paths: fig_T3_common.SEEK (Inzani/JHU plots) and GIBSON, ~60 points per 1/A.
Usage: gpaw python path_bands.py XC STRUCT     -> path_<XC>_<STRUCT>.json (cwd): k (crystal), x (1/A), ticks, SOC and scalar
                                                   eigenvalues relative to the respective VBM (window of 24 spinor / 12 scalar bands)
"""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '..', '..', 'src')); sys.path.insert(0, os.path.join(HERE, '..', '..', 'src', 'analysis'))
import qeio
from gpaw import GPAW
from gpaw.mpi import world
from gpaw.spinorbit import soc_eigenstates
from dftkit.gpaw_gap import robust_scf
from fig_T3_common import kpath, SEEK, GIBSON

xc, struct = sys.argv[1], sys.argv[2]
NPA = float(os.environ.get('NPA', 60))
zf = {'expt': 'expt_z.json', 'relaxed': 'relaxed.json', 'inzani': 'relaxed.json'}[struct]
z = json.load(open(os.path.join(HERE, zf)))
s = 1.015 if struct == 'inzani' else 1.0
at = qeio.structure(z['zSn'], z['zAs'], a=qeio.A_HEX * s, c=qeio.C_HEX * s)
gpw = f'path_gs_{xc}_{struct}.gpw'
if not os.path.exists(gpw):
    smoke = os.environ.get('SMOKE') == '1'
    robust_scf(at, xc, gpw, kpts=(2, 2, 2) if smoke else (8, 8, 8), **({'ecut': 300} if smoke else {}))
out = dict(xc=xc, structure=struct, scale=s, zSn=z['zSn'], zAs=z['zAs'], paths={})
calc0 = GPAW(gpw, txt=None)
nel = int(round(calc0.get_number_of_electrons())); nb = nel // 2 + 12
for name, segs in (('SEEK', SEEK), ('GIBSON', GIBSON)):
    k, x, ticks = kpath(segs, n_per_invA=NPA, at=at)
    calc = calc0.fixed_density(kpts=np.asarray(k), symmetry='off', nbands=nb + 8, convergence={'bands': nb}, maxiter=400,
                               txt=f'path_{xc}_{struct}_{name}.txt')
    e0 = np.array([calc.get_eigenvalues(kpt=i)[:nb] for i in range(len(k))])
    bz = soc_eigenstates(calc, n1=0, n2=nb); e = bz.eigenvalues()
    vbm, vbm0 = float(e[:, nel - 1].max()), float(e0[:, nel // 2 - 1].max())
    out['paths'][name] = dict(k=np.asarray(k).tolist(), x=np.asarray(x).tolist(), ticks=[(float(p), l) for p, l in ticks],
                              soc=(e[:, nel - 12:nel + 12] - vbm).tolist(), soc_lo=nel - 12, nocc_soc=nel,
                              scalar=(e0[:, nel // 2 - 6:nel // 2 + 6] - vbm0).tolist(), scalar_lo=nel // 2 - 6, nocc_scalar=nel // 2,
                              gap_soc=float(e[:, nel].min() - vbm), gap_scalar=float(e0[:, nel // 2].min() - vbm0))
    if world.rank == 0:
        print(f'{xc} {struct} {name}: SOC gap on path {1e3 * out["paths"][name]["gap_soc"]:.1f} meV', flush=True)
if world.rank == 0:
    json.dump(out, open(f'path_{xc}_{struct}.json', 'w'))
