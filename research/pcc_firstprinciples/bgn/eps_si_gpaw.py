"""Static dielectric function eps_M(q) of the Si valence electrons from DFT (GPAW, RPA with local fields, PBE).

Purpose: the band-gap narrowing (bgn_rpa.py) screens every interaction with the valence electrons. Effective-mass theory takes
eps = 11.7 for all q; at q ~ 0.1-0.3 1/A (the screening wavevectors of 1e19-1e20 cm^-3) the valence screening is already
weaker. Resta's Thomas-Fermi model gives that q dependence with eps0 as the only input; this script checks it from DFT.
RPA@PBE overestimates eps0 (too small a gap), so what is used is the SHAPE eps_M(q)/eps_M(0), applied to eps0 = 11.7.

Steps: ground state (PW 400 eV, 8^3 k), non-self-consistent run on a Gamma-centred Nk^3 grid with empty bands, then
eps_M(q, omega = 0) = 1/[eps^-1]_{00}(q) along Gamma-X [100], Gamma-K [110], Gamma-L [111] and [211] for the q vectors of that grid,
and the optical limit. eps_M(q) of a cubic crystal is anisotropic already at order q^2 (the q^2 coefficient is a 4th-rank tensor
contracted with q^4/q^2, like the elastic constants), so the three directions are needed for the angular average.
Usage: python eps_si_gpaw.py NK [NBANDS ECUT_eV]; points already in the output json are skipped.
Writes results/eps_si_gpaw.json. Work files in $DMT_WORK/pcc_fp/gpaw_eps.
"""
import json
import os
import sys
import time

import numpy as np
from ase.build import bulk
from gpaw import GPAW, PW, FermiDirac
from gpaw.response.df import DielectricFunction

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, '..', 'results')
NK = int(sys.argv[1]) if len(sys.argv) > 1 else 16
NB = int(sys.argv[2]) if len(sys.argv) > 2 else 32           # bands in the response sum (4 occupied)
EC = float(sys.argv[3]) if len(sys.argv) > 3 else 60.0       # response plane-wave cutoff (eV), sets the local-field basis
TAG = f'k{NK}_nb{NB}_ec{EC:g}'
A = 5.431


def main():
    work = os.path.join(os.path.expandvars(os.environ.get('DMT_WORK', os.path.expanduser('~/work'))), 'pcc_fp', 'gpaw_eps')
    os.makedirs(work, exist_ok=True)
    os.chdir(work)
    t0 = time.time()
    if not os.path.exists('gs.gpw'):
        si = bulk('Si', 'diamond', a=A)
        si.calc = GPAW(mode=PW(400), xc='PBE', kpts={'size': (8, 8, 8), 'gamma': True}, occupations=FermiDirac(0.001),
                       txt='gs.txt')
        si.get_potential_energy()
        si.calc.write('gs.gpw')
    big = f'si_k{NK}_nb{NB}.gpw'
    if not os.path.exists(big):
        calc = GPAW('gs.gpw').fixed_density(kpts={'size': (NK, NK, NK), 'gamma': True}, nbands=NB + 8,
                                            convergence={'bands': NB}, txt=f'nscf_k{NK}_nb{NB}.txt')
        calc.write(big, 'all')
    print(f'ground state + nscf done {time.time() - t0:.0f}s', flush=True)
    df = DielectricFunction(big, frequencies=[0.0], hilbert=False, ecut=EC, nbands=NB, intraband=False, eta=1e-4,
                            txt=f'df_{TAG}.txt')
    fn = os.path.join(RES, f'eps_si_gpaw_{TAG}.json')
    out = json.load(open(fn)) if os.path.exists(fn) else dict(NK=NK, a=A, ecut_response=EC, nbands=NB, xc='PBE', points=[])
    if 'eps0_LFC' not in out:
        e0 = df.get_macroscopic_dielectric_constant()
        out['eps0_NLFC'], out['eps0_LFC'] = float(e0[0]), float(e0[1])
        print('optical limit', e0, f'{time.time() - t0:.0f}s', flush=True)
    done = {(p['direction'], tuple(np.round(p['q_c'], 8))) for p in out['points']}
    b = 2 * np.pi * np.linalg.inv(bulk('Si', 'diamond', a=A).cell).T            # reciprocal vectors (rows), 1/A
    # reduced directions: (0,1,1) -> Cartesian [100], (1,1,2) -> [110], (1,1,1) -> [111], (2,3,3) -> [211] (a check of the
    # angular average); stay inside the first zone
    for name, d in (('X', np.array([0, 1, 1])), ('L', np.array([1, 1, 1])), ('K', np.array([1, 1, 2])),
                    ('M', np.array([2, 3, 3]))):
        for i in range(1, NK // 2 + 1):
            qc = d * i / NK
            if np.any(qc > 0.5 + 1e-9):
                break
            if (name, tuple(np.round(qc, 8))) in done:
                continue
            q = float(np.linalg.norm(qc @ b))
            nl, lf = df.get_dielectric_function(q_c=qc, filename=None)
            out['points'].append(dict(direction=name, q_c=qc.tolist(), q_invA=q, eps_NLFC=float(np.real(nl[0])),
                                      eps_LFC=float(np.real(lf[0]))))
            print(name, i, f'q {q:.4f} 1/A  eps NLFC {np.real(nl[0]):.3f}  LFC {np.real(lf[0]):.3f}  {time.time() - t0:.0f}s',
                  flush=True)
            json.dump(out, open(fn, 'w'), indent=1)


if __name__ == '__main__':
    main()
