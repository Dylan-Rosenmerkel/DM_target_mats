"""SrCd2Sb2 structure (CaAl2Si2 type, P-3m1 No. 164): Sr 1a (0,0,0); Cd 2d (1/3,2/3,z_Cd); Sb 2d (1/3,2/3,z_Sb).

Lattice: a = 4.704, c = 7.822 A, as quoted from an earlier (experimental) reference in J. Solid State Chem. (2023),
https://www.sciencedirect.com/science/article/abs/pii/S0022459623003560 (original source not yet pinned down; ask the JHU/McQueen group
for the CIF of their crystals). The internal z are not available to us, so they are RELAXED with PBE at this fixed lattice (same approach
as the 'relaxed z' SrSn2As2 structure). Starting guess z_Cd = 0.633, z_Sb = 0.246 (typical of CaAl2Si2-type ACd2Sb2; only a start).
Usage: gpaw python structure.py   -> relaxed_z.json (this directory)
"""
import os, json
import numpy as np
from ase.spacegroup import crystal
from ase.constraints import FixSymmetry
from ase.optimize import BFGS
from gpaw import GPAW, PW, FermiDirac
from gpaw.mpi import world

HERE = os.path.dirname(os.path.abspath(__file__))
A, C = 4.704, 7.822


def build(zcd, zsb):
    return crystal(['Sr', 'Cd', 'Sb'], basis=[(0, 0, 0), (1 / 3, 2 / 3, zcd), (1 / 3, 2 / 3, zsb)], spacegroup=164,
                   cellpar=[A, A, C, 90, 90, 120], primitive_cell=True)


def relaxed(variant=None):
    """Structure with relaxed z: relaxed_z.json (PBE, default) or relaxed_z_<variant>.json (r2scan, pbesol; relax_variants.py).
    The variant can also be chosen with the environment variable SRCD2SB2_Z. r2scan is the recommended one (best z on SrSn2As2)."""
    variant = variant or os.environ.get('SRCD2SB2_Z')
    z = json.load(open(os.path.join(HERE, f'relaxed_z_{variant}.json' if variant else 'relaxed_z.json')))
    return build(z['z_Cd'], z['z_Sb'])


if __name__ == '__main__':
    at = build(0.633, 0.246)
    at.calc = GPAW(mode=PW(600), xc='PBE', kpts={'size': (8, 8, 5), 'gamma': True}, occupations=FermiDirac(0.01), txt='relax_pbe.txt')
    at.set_constraint(FixSymmetry(at))                         # keeps P-3m1; the cell is not relaxed (fixed lattice)
    BFGS(at, logfile='relax.log').run(fmax=0.005)
    frac = at.get_scaled_positions()
    sym = at.get_chemical_symbols()
    out = {}                                                   # z of the (1/3, 2/3, z) site of each species
    for s in ('Cd', 'Sb'):
        for i, (p, sy) in enumerate(zip(frac, sym)):
            if sy == s and abs(p[0] - 1 / 3) < 1e-3 and abs(p[1] - 2 / 3) < 1e-3:
                out[f'z_{s}'] = float(p[2] % 1.0)
    out.update(a=A, c=C, xc='PBE', fmax=0.005, forces_max=float(np.abs(at.get_forces()).max()),
               note='lattice fixed at the quoted experimental a, c; z relaxed with PBE (FixSymmetry), PW 600 eV, 8x8x5')
    if world.rank == 0:
        json.dump(out, open(os.path.join(HERE, 'relaxed_z.json'), 'w'), indent=1)
        print('SrCd2Sb2 relaxed z:', out, flush=True)
