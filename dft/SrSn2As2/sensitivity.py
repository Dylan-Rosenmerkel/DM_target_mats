"""Sensitivity of the PBE+SOC band edges of SrSn2As2 to lattice, buckling and k-grid.

For each variant: SCF (PBE+SOC, 80 Ry, k=6^3) then nscf at a short list of diagnostic k-points:
Gamma, in-plane ring points k_x = 0.03..0.08 1/A, the L point and the L-valley point (0.125,0.125,-0.5), and the off-L CB pocket (0.146,0.559,0.142).
"""
import sys, json, numpy as np
import qeio, kpaths
from pipeline import run, ECUT

VARIANTS = {
    'base_k6':    dict(scale=1.000, zSn=None, zAs=None),           # our structure, coarser SCF grid (k-convergence check)
    'latt+1.5':   dict(scale=1.015, zSn=None, zAs=None),           # ~PBE-relaxed lattice (PBE overestimates a,c)
    'latt-1.0':   dict(scale=0.990, zSn=None, zAs=None),           # hydrostatic compression
    'z_initial':  dict(scale=1.000, zSn=0.2102, zAs=0.409),        # unrelaxed (NaSn2As2-like) buckling
    'z_expt':     dict(scale=1.000, zSn=0.20845, zAs=0.40760),     # experimental z (COD 1008468, see expt_z.json)
}


def diag_kpoints(at):
    ring = [kpaths.cart_to_crystal([kx, 0, 0], at) for kx in (0.0, 0.03, 0.045, 0.055, 0.065, 0.08)]
    zb = [np.array([0, 0, -0.5]), np.array([0.125, 0.125, -0.5]), np.array([0.0625, 0.0625, -0.5]),
          np.array([0.1875, 0.1875, -0.5]), np.array([0.25, 0.25, -0.5]),
          # off-L conduction pocket found by Wannier + DFT spotcheck (2026-10-17)
          np.array([0.146, 0.559, 0.142]), np.array([0.146, 0.579, 0.142]), np.array([0.5, 0, 0])]
    return np.array(ring + zb)


z0 = json.load(open('relaxed.json'))
names = sys.argv[1:] or list(VARIANTS)
for name in names:
    v = VARIANTS[name]
    at = qeio.structure(v['zSn'] or z0['zSn'], v['zAs'] or z0['zAs'], a=qeio.A_HEX * v['scale'], c=qeio.C_HEX * v['scale'])
    pre = 'sen_' + name.replace('+', 'p').replace('-', 'm').replace('.', '')
    run(f'{pre}_scf', qeio.pw_input('scf', atoms=at, ecut=ECUT, k=(6, 6, 6), soc=True, prefix=pre, conv='1d-10'))
    run(f'{pre}_diag', qeio.pw_input('bands', atoms=at, ecut=ECUT, soc=True, prefix=pre, nbnd=76,
                                     kpts_list=diag_kpoints(at), conv='1d-10'))
print('sensitivity done', flush=True)
