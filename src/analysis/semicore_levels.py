"""Semicore levels from our own DFT (plan item G4b): positions of the Ge/Ga/As 3d, Cd 4d and Sr 4p bands below the VBM in PBE (from the
chain's ionization DOS) and TB09 (this script), calibrated on Ge and GaAs (measured: Ge 3d 29.2, Ga 3d 18.8, As 3d 40.7 eV) and CdTe for 4d shells (Cd 4d 10.1, Te 4d 40.0 eV) to give
SrCd2Sb2 values for the large-q tail (dmtargets.large_q SEMICORE_EB: Cd 4d 10.0, Sr 4p 18.5 eV assumed so far).
TB09 with LDA setups that hold the semicore shells in valence (~/opt/gpaw-setups-lda-sc for Ge/Ga/As).
Usage: python semicore_levels.py [material ...]   Output: data/benchmarks/semicore_levels.json (merged per material)
"""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..'))
    from dmtargets.paths import expand as dmt_expand
import json, os, sys
import numpy as np
from scipy.signal import find_peaks
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), os.path.join(ROOT, 'dft', 'SrCd2Sb2')]
OUT = os.path.join(ROOT, 'data', 'benchmarks', 'semicore_levels.json')
W = dmt_expand('~/work/semicore'); os.makedirs(W, exist_ok=True)


def structures():
    from ase.build import bulk
    from structure import relaxed
    return {'Ge': (bulk('Ge', 'diamond', a=5.658), (8, 8, 8)), 'GaAs': (bulk('GaAs', 'zincblende', a=5.653), (8, 8, 8)),
            'SrCd2Sb2': (relaxed('r2scan'), (6, 6, 4)), 'CdTe': (bulk('CdTe', 'zincblende', a=6.481), (8, 8, 8))}


def pbe_peaks(mat):
    ws = {'Ge': 'Ge/darkelf_recipe_k8', 'GaAs': 'GaAs/yield_check', 'SrCd2Sb2': 'SrCd2Sb2/tb09_k664_r2z'}.get(mat)
    f = dmt_expand(f'~/work/dmchain/{ws}/dos_target.npz') if ws else dmt_expand(f'~/work/yield_univ/{mat}_dos.npz')
    if not os.path.exists(f):
        return None
    d = np.load(f)
    return peaks(d['Ev'], d['gv'])


def peaks(E, g, emin=5.0):
    pk, _ = find_peaks(g, prominence=0.05 * g.max())
    return [[float(E[i]), float(g[i])] for i in pk if E[i] > emin]


def tb09(mat, atoms, kpts):
    from gpaw import GPAW, PW, FermiDirac, setup_paths
    from gpaw.mixer import Mixer
    from dmtargets.ionization import dos_from_gpaw
    setup_paths.insert(0, dmt_expand('~/opt/gpaw-setups-lda-sc'))
    atoms.calc = GPAW(mode=PW(500), xc='TB09', kpts={'size': kpts, 'gamma': True}, occupations=FermiDirac(0.05), nbands='120%',
                      mixer=Mixer(0.05, 5, 50), maxiter=400, txt=os.path.join(W, f'{mat}_tb09.txt'))
    atoms.get_potential_energy()
    Ev, gv, Ec, gc, eg = dos_from_gpaw(atoms.calc, width=0.1, emax=45.0)
    np.savez(os.path.join(W, f'{mat}_tb09_dos.npz'), Ev=Ev, gv=gv, Eg=eg)
    return peaks(Ev, gv), float(eg)


if __name__ == '__main__':
    mats = sys.argv[1:] or ['Ge', 'GaAs', 'SrCd2Sb2']
    res = json.load(open(OUT)) if os.path.exists(OUT) else {}
    st = structures()
    for m in mats:
        at, k = st[m]
        pk, eg = tb09(m, at, k)
        res[m] = dict(pbe_peaks_eV=pbe_peaks(m), tb09_peaks_eV=pk, tb09_gap_eV=eg)
        json.dump(res, open(OUT, 'w'), indent=1)
        print(m, json.dumps(res[m]), flush=True)
