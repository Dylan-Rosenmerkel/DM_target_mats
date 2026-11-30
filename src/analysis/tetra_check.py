"""Near-threshold broadening check on Si at a few q points: tetrahedron integration (no Lorentzian tails; scissor applied to the
eigenvalues, gpaw_elf.scissor_eigenvalues) against point integration at eta and 2 eta extrapolated to eta -> 0 (the chain default,
Richardson). The full tetrahedron response over all 29 irreducible q of the 8^3 grid took > 2 h per low-symmetry q (GPAW's
tetrahedron k-point setup), so only Q below are computed. Same ground state as specs/Si.yaml (TB09, 8^3, 70 bands, scissor to 1.11 eV).
Usage: mpiexec -n 4 gpaw python tetra_check.py  ->  data/benchmarks/tetra_check_Si.json (loss vs omega per q and the ratio near threshold)
"""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..'))
    from dmtargets.paths import expand as dmt_expand
import json, os, sys
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'src'))
Q = [[0.125, 0.0, 0.0], [0.25, 0.25, 0.0], [0.5, 0.5, 0.5]]        # small, medium, zone-boundary q (crystal coordinates of the 8^3 grid)
ETA, GAP = 0.05, 1.11

if __name__ == '__main__':
    from ase.build import bulk
    from gpaw.mpi import world, serial_comm
    from dftkit.gpaw_elf import ground_state, elf_at_q, scissor_eigenvalues
    W = dmt_expand('~/work/tetra_check'); os.makedirs(W, exist_ok=True)
    at = bulk('Si', 'diamond', a=5.431)
    calc = ground_state(at, None, xc='tb09', kpts=(8, 8, 8), ecut=500, nbands=70, txt=os.path.join(W, 'gs.txt') if world.rank == 0 else None,
                        communicator=serial_comm)
    nv = int(round(calc.get_number_of_electrons())) // 2
    e = np.array([calc.get_eigenvalues(kpt=i) for i in range(len(calc.get_ibz_k_points()))])
    shift = GAP - float(e[:, nv].min() - e[:, nv - 1].max())
    res = {}
    for eta in (ETA, 2 * ETA):
        res[f'point_eta{eta:g}'] = elf_at_q(calc, Q, ecut=30, eshift=shift, eta=eta, nbands=70, omegamax=30, txt=os.path.join(W, f'pt{eta:g}.txt'))
    scissor_eigenvalues(calc, shift)
    res['tetra'] = elf_at_q(calc, Q, ecut=30, eshift=None, eta=ETA, nbands=70, omegamax=30, txt=os.path.join(W, 'tetra.txt'),
                            integrationmode='tetrahedron integration')
    if world.rank == 0:
        out = {'q': Q, 'gap_eV': GAP, 'per_q': []}
        for i, q in enumerate(Q):
            om = res['tetra'][i]['omega']
            p1, p2, tt = (res[k][i]['elf'][:, 0] for k in (f'point_eta{ETA:g}', f'point_eta{2 * ETA:g}', 'tetra'))   # G = 0 component
            p0 = 2 * p1 - p2                                                                                            # Richardson eta -> 0
            win = {f'{a:g}-{b:g}eV': (lambda m: float(np.trapezoid(tt[m], om[m]) / np.trapezoid(p0[m], om[m])) if np.trapezoid(p0[m], om[m]) else None)(
                (om >= GAP + a) & (om < GAP + b)) for a, b in ((0, 0.5), (0.5, 1), (1, 2), (2, 4), (4, 10))}
            out['per_q'].append(dict(q_c=q, tetra_over_eta0=win, omega=om.tolist(), tetra=tt.tolist(), eta0=p0.tolist()))
            print(q, win, flush=True)
        json.dump(out, open(os.path.join(ROOT, 'data', 'benchmarks', 'tetra_check_Si.json'), 'w'))
