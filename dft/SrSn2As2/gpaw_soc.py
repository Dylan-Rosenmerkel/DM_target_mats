"""r2SCAN + spin-orbit for SrSn2As2 with GPAW (QE 7.3 cannot do noncollinear meta-GGA).

Method: self-consistent scalar-relativistic SCF (PBE or r2SCAN, PAW, plane waves), then a fixed-density calculation at the
key k-points, then SOC added non-self-consistently (gpaw.spinorbit.soc_eigenstates: second-variational, full Bloch states).
Validation: the PBE run is compared with QE PBE+SOC (self-consistent SOC) at the same k-points; if they agree to ~10-20 meV,
the r2SCAN numbers are trustworthy at that level.

Usage: python gpaw_soc.py pbe|r2scan scf|bands|all|bands_noxc|pocket       env: GPAW_SETUP_PATH (setups generated with `gpaw-setup Sr Sn As -f PBE`)
Outputs: gpaw_<xc>.gpw, gpaw_<xc>_soc.json
"""
import os, sys, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import qeio, kpaths
from gpaw import GPAW, PW, FermiDirac
import gpaw.spinorbit as _gso
from gpaw.spinorbit import soc_eigenstates
from gpaw.xc import XC as _XC

# GPAW cannot build the SOC radial potential dV/dr from a meta-GGA (calculate_spherical not implemented). The SOC strength
# is dominated by the nuclear + Hartree terms near the core, so the xc part of dV/dr is taken from PBE for meta-GGA runs.
# Size of the whole xc contribution is measured on the PBE run (mode 'noxc': ignore_xc_potential=True).
_orig_soc = _gso.soc
_PBE = _XC('PBE')


def _soc_pbe_xc(a, xc, D_sp, ignore_xc_potential=False):
    if getattr(xc, 'type', '') == 'MGGA' or 'MGGA' in getattr(xc, 'name', ''):
        xc = _PBE
    return _orig_soc(a, xc, D_sp, ignore_xc_potential)


_gso.soc = _soc_pbe_xc

XC = {'pbe': 'PBE', 'r2scan': 'MGGA_X_R2SCAN+MGGA_C_R2SCAN'}
NVAL = 48             # valence electrons with these setups (Sr 10, Sn 14, As 5) -> 48 SOC bands occupied
HERE = os.path.dirname(os.path.abspath(__file__))


STRUCT = os.environ.get('STRUCT', 'relaxed')          # 'relaxed' (PBE z) or 'expt' (COD 1008468 z, expt_z.json)
SFX = '' if STRUCT == 'relaxed' else '_' + STRUCT


def atoms():
    f = 'relaxed.json' if STRUCT == 'relaxed' else 'expt_z.json'
    z = json.load(open(os.path.join(HERE, f))); return qeio.structure(z['zSn'], z['zAs'])


def key_kpoints(at):
    lab, pts = [], []
    for kx in np.arange(0, 0.1001, 0.005):
        lab.append(f'kx={kx:.3f}'); pts.append(np.ravel(kpaths.cart_to_crystal([kx, 0, 0], at)))
    for kz in np.arange(0.01, 0.1001, 0.01):
        lab.append(f'kz={kz:.3f}'); pts.append(np.ravel(kpaths.cart_to_crystal([0, 0, kz], at)))
    for name, k in [('VBM_spot', (0.999, 0.039, 0.037)), ('pocket', (0.141, 0.559, 0.142)), ('L', (0.5, 0, 0)),
                    ('T', (0.5, 0.5, 0.5)), ('F', (0.5, 0.5, 0))]:
        lab.append(name); pts.append(np.array(k, float))
    return lab, np.array(pts)


def scf(tag):
    at = atoms()
    at.calc = GPAW(mode=PW(600), xc=XC[tag], kpts={'size': (8, 8, 8), 'gamma': True}, occupations=FermiDirac(0.01),
                   convergence={'density': 1e-6, 'eigenstates': 1e-9}, txt=f'gpaw_{tag}{SFX}_scf.txt')
    at.get_potential_energy(); at.calc.write(f'gpaw_{tag}{SFX}.gpw')


def pocket_cube(c=(0.141, 0.559, 0.142), d=0.02):
    lab, pts = [], []
    for i in (-1, 0, 1):
        for j in (-1, 0, 1):
            for l in (-1, 0, 1):
                lab.append(f'pocket{i:+d}{j:+d}{l:+d}'); pts.append(np.array(c) + d * np.array([i, j, l]))
    lab += ['kx=0.035', 'kx=0.038']; pts += [np.ravel(kpaths.cart_to_crystal([x, 0, 0], atoms())) for x in (0.035, 0.038)]
    return lab, np.array(pts)


def bands(tag, noxc=False, kset='key'):
    at = atoms(); lab, k = key_kpoints(at) if kset == 'key' else pocket_cube()
    calc = GPAW(f'gpaw_{tag}{SFX}.gpw').fixed_density(kpts=k, symmetry='off', nbands=40, convergence={'bands': 32},
                                                  txt=f'gpaw_{tag}{SFX}_bands.txt')
    e0 = np.array([calc.get_eigenvalues(kpt=i) for i in range(len(k))])            # scalar-relativistic, (nk, nb)
    soc = soc_eigenstates(calc, ignore_xc_potential=noxc)
    e = soc.eigenvalues()                                                         # (nk, 2 nb)
    vb, cb = e[:, NVAL - 1], e[:, NVAL]
    res = dict(labels=lab, k_crystal=k.tolist(), vb=vb.tolist(), cb=cb.tolist(),
               vb_nosoc=e0[:, NVAL // 2 - 1].tolist(), cb_nosoc=e0[:, NVAL // 2].tolist(),
               vbm=float(vb.max()), vbm_at=lab[int(np.argmax(vb))], cbm=float(cb.min()), cbm_at=lab[int(np.argmin(cb))],
               gap_indirect=float(cb.min() - vb.max()), gap_direct_min=float(np.min(cb - vb)),
               direct_min_at=lab[int(np.argmin(cb - vb))])
    json.dump(res, open(f'gpaw_{tag}{SFX}{"_noxc" if noxc else ""}{"" if kset == "key" else "_" + kset}_soc.json', 'w'), indent=1)
    print(json.dumps({x: y for x, y in res.items() if not isinstance(y, list)}, indent=1))
    for l, v, c in zip(lab, vb, cb):
        print(f'{l:10s} VB {v - vb.max():+.4f}  CB {c - vb.max():+.4f}  gap {1e3 * (c - v):7.1f} meV')


if __name__ == '__main__':
    tag, st = sys.argv[1], sys.argv[2]
    if st in ('scf', 'all'):
        scf(tag)
    if st in ('bands', 'all'):
        bands(tag)
    if st == 'pocket':              # 3x3x3 cube (+-0.02 crystal) around the PBE pocket minimum + ring VBM points
        bands(tag, kset='pocket')
    if st == 'bands_noxc':          # SOC without the xc part of dV/dr: measures how much the xc choice in SOC matters
        bands(tag, noxc=True)
