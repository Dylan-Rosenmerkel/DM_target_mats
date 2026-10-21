"""Functional calibration: measured band gaps of narrow-gap, strong-SOC semiconductors vs PBE / r2SCAN / TB09(mBJ) + SOC.

Purpose: decide which functional (and which empirical correction) to trust for SrSn2As2-like inverted narrow-gap materials,
instead of choosing one by judgement. Every material uses an EXPERIMENTAL structure and the same settings as SrSn2As2
(GPAW PAW 600 eV, scalar-relativistic SCF, non-self-consistent SOC, see src/dftkit/gpaw_gap.py).

Usage (in a work dir):  mpiexec -n N gpaw python gap_benchmark.py MATERIAL XC [XC ...]
Output: bench_<MATERIAL>_<XC>.json
TB09 always loads LDA setups (gpaw/xc/tb09.py); put ~/opt/gpaw-setups-lda-sc (semicore d in valence for Ga, Ge, As, Se, Te) first in
GPAW_SETUP_PATH for the semicore runs. TB09 jsons record the self-consistent c (tb09_c) and the setups used.
"""
import os, sys, json, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'src'))
from ase.build import bulk
from ase.spacegroup import crystal
from gpaw.mpi import world
from dftkit.gpaw_gap import scf, robust_scf, soc_gap, kset_around, tb09_c, setup_info

FCC = {'G': (0, 0, 0), 'L': (0.5, 0.5, 0.5), 'X': (0.5, 0, 0.5), 'W': (0.5, 0.25, 0.75)}
FCC_SI = dict(FCC, D=(0.425, 0.0, 0.425))      # Si conduction-band minimum on Gamma-X at ~0.85 X
RHOMB = {'G': (0, 0, 0), 'Z': (0.5, 0.5, 0.5), 'L': (0.5, 0, 0), 'F': (0.5, 0.5, 0)}
HEX = {'G': (0, 0, 0), 'M': (0.5, 0, 0), 'K': (1 / 3, 1 / 3, 0), 'A': (0, 0, 0.5), 'L': (0.5, 0, 0.5), 'H': (1 / 3, 1 / 3, 0.5)}


def srcd2sb2():
    # new candidate (JHU crystals): CaAl2Si2 type, expt a, c; PBE-relaxed z (dft/SrCd2Sb2/structure.py -> relaxed_z.json)
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'SrCd2Sb2'))
    from structure import relaxed
    return relaxed()


def bi2se3():
    # COD 9011965 (Nakajima 1963, J. Phys. Chem. Solids): R-3m, a = 4.143, c = 28.636 A, Bi 6c z = 0.4008, Se2 6c z = 0.2117
    at = crystal(['Bi', 'Se', 'Se'], basis=[(0, 0, 0.4008), (0, 0, 0), (0, 0, 0.2117)], spacegroup=166,
                 cellpar=[4.143, 4.143, 28.636, 90, 90, 120], primitive_cell=True)
    return at


# name: (structure builder, measured gap eV, source note, k-points dict, SCF k-grid, CB-edge character, k-label for it, compare)
# compare: 'signed' for normal-ordered semiconductors (a functional that inverts them gives a negative gap),
#          'band' for topological insulators (the measured gap is the positive SOC gap of the inverted bands)
MATERIALS = {
    'InSb': (lambda: bulk('InSb', 'zincblende', a=6.4794), 0.235, 'Vurgaftman et al., JAP 89, 5815 (2001): Eg(0 K); a(300 K)', FCC, (8, 8, 8), ({'In'}, 0), 'G', 'signed'),
    'InAs': (lambda: bulk('InAs', 'zincblende', a=6.0583), 0.417, 'Vurgaftman 2001: Eg(0 K); a(300 K)', FCC, (8, 8, 8), ({'In'}, 0), 'G', 'signed'),
    'GaSb': (lambda: bulk('GaSb', 'zincblende', a=6.0959), 0.812, 'Vurgaftman 2001: Eg(0 K); a(300 K)', FCC, (8, 8, 8), ({'Ga'}, 0), 'G', 'signed'),
    'PbTe': (lambda: bulk('PbTe', 'rocksalt', a=6.462), 0.19, 'Eg(4 K) at L, standard value (citation to verify); a(300 K)', FCC, (8, 8, 8), ({'Pb'}, 1), 'L', 'signed'),
    'SnTe': (lambda: bulk('SnTe', 'rocksalt', a=6.327), 0.18, 'Eg at L, inverted vs PbTe; literature 0.18-0.3 eV (to verify); a(300 K)', FCC, (8, 8, 8), ({'Sn'}, 1), 'L', 'band'),
    # low-T lattice estimates: a(4 K) ~ a(300 K) * (1 - 0.5%) using alpha ~ 2e-5 /K for the rock-salt tellurides (ESTIMATE, to verify)
    'PbTe_lowT': (lambda: bulk('PbTe', 'rocksalt', a=6.462 * 0.995), 0.19, 'Eg(4 K); lattice scaled -0.5% (approx. 4 K, to verify)', FCC, (8, 8, 8), ({'Pb'}, 1), 'L', 'signed'),
    'SnTe_lowT': (lambda: bulk('SnTe', 'rocksalt', a=6.327 * 0.995), 0.18, 'lattice scaled -0.5% (approx. low T, to verify)', FCC, (8, 8, 8), ({'Sn'}, 1), 'L', 'band'),
    # regular semiconductors (pipeline validation, user direction 2026-10-18); measured 0 K gaps INCLUDE zero-point renormalisation
    # (Si -56 to -64, Ge -33 to -53, GaAs ~-57 meV; Cardona & Thewalt RMP 77, 1173 (2005)), DFT static-lattice gaps do not
    'Si': (lambda: bulk('Si', 'diamond', a=5.431), 1.17, 'Eg(0 K) indirect (Delta), standard value; a(300 K)', FCC_SI, (8, 8, 8), ({'Si'}, 0), 'G', 'signed'),
    'Ge': (lambda: bulk('Ge', 'diamond', a=5.658), 0.744, 'Eg(0 K) indirect at L (direct Gamma 0.898); a(300 K); 3d semicore setup for PBE/r2SCAN only (TB09 loads LDA setups: see setups in the json)', FCC, (8, 8, 8), ({'Ge'}, 0), 'G', 'signed'),
    'GaAs': (lambda: bulk('GaAs', 'zincblende', a=5.6533), 1.519, 'Eg(0 K) direct Gamma, Vurgaftman 2001; a(300 K)', FCC, (8, 8, 8), ({'Ga'}, 0), 'G', 'signed'),
    'SrCd2Sb2': (srcd2sb2, 0.63, 'optical gap ~0.63 eV (Chem. Eng. J. 2021, S1385894721021161); JHU r2SCAN 0.56; a, c expt, z PBE-relaxed', HEX, (8, 8, 5), ({'Cd'}, 0), 'G', 'signed'),
    'Bi2Se3': (bi2se3, 0.30, 'ARPES/optics ~0.2-0.35 eV (Xia et al. 2009: 0.3; to verify); COD 9011965 structure', RHOMB, (8, 8, 8), ({'Bi'}, 1), 'G', 'band'),
}

if __name__ == '__main__':
    name = sys.argv[1]; xcs = sys.argv[2:] or ['pbe', 'r2scan', 'tb09']
    build, eg, note, pts, kg, char, char_lab, compare = MATERIALS[name]
    if os.environ.get('KGRID'):                               # e.g. KGRID=8,8,16 (denser grid along an off-grid band edge)
        kg = tuple(int(v) for v in os.environ['KGRID'].split(','))
    at = build()
    lab, k = kset_around(pts, d=0.02, n=1)
    for xc in xcs:
        tag = os.environ.get('TAG', '')
        gpw = f'bench_{name}_{xc}{tag}.gpw'
        grid = xc == 'tb09'
        if grid:
            # TB09 gpw files cannot be re-read (no kinetic-energy density stored): use the live calculator on its own k-grid
            calc = robust_scf(at, xc, gpw, kpts=kg)
            kb = calc.get_bz_k_points()
            target = np.asarray(pts[char_lab], float)
            ic = int(np.argmin(np.linalg.norm((kb - target + 0.5) % 1.0 - 0.5, axis=1)))
            res = soc_gap(calc, kb, [str(i) for i in range(len(kb))], char=char, char_k=ic, on_grid=True)
            res.update(tb09_c=tb09_c(calc), setups=setup_info(calc))     # c and the (LDA) setups actually used
        else:
            if not os.path.exists(gpw):
                robust_scf(at, xc, gpw, kpts=kg)
            res = soc_gap(gpw, k, lab, char=char, char_k=lab.index(char_lab))
        res.update(material=name, xc=xc, eg_expt=eg, compare=compare, source=note, natoms=len(at), formula=at.get_chemical_formula())
        if world.rank == 0:
            res.update(kgrid=list(kg))
            json.dump(res, open(f'bench_{name}_{xc}{tag}.json', 'w'), indent=1)
            print(f"{name:7s} {xc:7s} signed {1e3 * res['signed_gap']:7.1f}  indirect {1e3 * res['indirect']:7.1f} meV  direct {1e3 * res['direct']:7.1f} meV "
                  f"(VBM {res['vbm_at']}, CBM {res['cbm_at']})  expt {1e3 * eg:.0f} meV", flush=True)
