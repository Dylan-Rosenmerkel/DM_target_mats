"""k-mesh convergence of the exact-exchange part of the SrSn2As2 G0W0 correction at Gamma (2026-11-28).

Why: G0W0 stage A (K=4, 100 eV) left the Gamma ordering inverted, stage B (K=6, 150 eV, extrapolated) made it normal (GW+SOC gap 36 meV
with the As-p weight on the valence side). The quantity that decides the order is the differential QP correction between scalar
bands 24 (PBE CB) and 23 (PBE VB): dqp24 - dqp23 = -0.07 eV (A) vs -0.20 eV (B), against a scalar PBE gap of ~0.10 eV.
qp = eps + Z (sigma_c + exx - vxc), and the differential splits into
    d sigma_c   : -0.89 eV (A) -> -0.59 eV (B)         (from the per-q caches; independent of the cutoff extrapolation)
    d (exx-vxc) : +0.80 eV (A) -> +0.33 eV (B)         (inferred from the saved qp, Z, sigma, vxc)
Both pieces move by 0.3-0.5 eV between K=4 and K=6 in opposite directions. This script checks the exchange piece, which is cheap
(occupied bands only), on K = 4, 6, 8, 10: non-self-consistent EXX eigenvalues on PBE wave functions, the same routine GPAW's G0W0
uses. If d(exx-vxc) is still moving at K=8-10, the stage-B verdict is not k-converged.

Memory (2026-11-28): K=8 at 500 eV / 40 bands needs ~6 GB per rank on 2 ranks (all BZ wave functions in real space); hence
ECUT_GS / NB env overrides (output exx_kconv_e<ECUT>_nb<NB>.json).
Output: exx_kconv.json in the working directory (one entry per K, written as each finishes; finished K are skipped on rerun).
"""
import os, sys, json, time
import numpy as np
from gpaw import GPAW, PW, FermiDirac
from gpaw.mpi import world
from gpaw.hybrids.eigenvalues import non_self_consistent_eigenvalues

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..', '..', 'src'))
import qeio                                                   # noqa: E402

KS = [int(k) for k in os.environ.get('KS', '4 6 8 10').split()]
ECUT_GS = float(os.environ.get('ECUT_GS', 500))
NB = int(os.environ.get('NB', 40))                            # bands in the ground state (EXX uses all of them; memory ~ NB x Nk x grid)
tag = '' if (ECUT_GS == 500 and NB == 40) else f'_e{int(ECUT_GS)}_nb{NB}'
out = f'exx_kconv{tag}.json'
res = json.load(open(out)) if os.path.exists(out) else {}


def log(*a):
    if world.rank == 0:
        print(time.strftime('%F %T'), *a, flush=True)


z = json.load(open(os.path.join(HERE, 'expt_z.json')))
for K in KS:
    if str(K) in res:
        continue
    gpw = f'exx_gs_k{K}{tag}.gpw'
    if not os.path.exists(gpw):
        at = qeio.structure(z['zSn'], z['zAs'])
        calc = GPAW(mode=PW(ECUT_GS), xc='PBE', kpts={'size': (K, K, K), 'gamma': True}, occupations=FermiDirac(0.01),
                    nbands=NB, convergence={'density': 1e-6, 'bands': min(32, NB - 2)}, txt=gpw.replace('.gpw', '.txt'), parallel={'domain': 1})
        at.calc = calc
        at.get_potential_energy()
        calc.write(gpw, mode='all')
    calc = GPAW(gpw, txt=None, parallel={'domain': 1})
    ibz = calc.get_ibz_k_points()
    iG = int(np.argmin(np.linalg.norm(ibz, axis=1)))
    nocc = int(round(calc.get_number_of_electrons() / 2))
    t0 = time.time()
    e_dft, v_dft, v_hyb = non_self_consistent_eigenvalues(calc, 'EXX', n1=nocc - 4, n2=nocc + 4, kpt_indices=[iG])
    d = (v_hyb - v_dft)[0, 0]                                 # exx - vxc for bands nocc-4 .. nocc+3 at Gamma (eV)
    res[str(K)] = dict(eps=e_dft[0, 0].tolist(), exx_minus_vxc=d.tolist(), d24_23=float(d[4] - d[3]),
                       vxc=v_dft[0, 0].tolist(), exx=v_hyb[0, 0].tolist(), seconds=time.time() - t0)
    log(f'K={K}: d(exx-vxc) band24-band23 = {d[4] - d[3]:+.3f} eV  ({time.time() - t0:.0f} s)')
    if world.rank == 0:
        json.dump(res, open(out, 'w'), indent=1)
    world.barrier()
log('done')
