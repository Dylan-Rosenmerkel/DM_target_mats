"""Full-band walk, input 2 (k list): the irreducible k of the Gamma-centred N^3 grid in QE 'crystal' coordinates (ibrav=2 basis),
for the EPW per-state, mode-resolved phonon self-energies (dft/Si_epw/run_si_epw_hot_conv.sh with KLIST=...).
The ASE (fb_ii_states) and QE fcc reciprocal bases differ, so points are converted through Cartesian coordinates; fb_walk.py maps
them back to the grid by Cartesian equality modulo reciprocal lattice vectors.
Usage: python src/analysis/fb_epw_klist.py [N=20]  ->  $DMT_WORK/fullband/fb_klist_N{N}.txt
"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), HERE]
from dmtargets.paths import expand as dmt_expand          # noqa: E402

A = 5.431


def grid(N):
    i = np.array(np.meshgrid(*[np.arange(N)] * 3, indexing='ij')).reshape(3, -1).T
    return ((i + N // 2) % N - N // 2) / N                  # fractional (ASE basis), Gamma-centred


def qe_recip(a=A):
    a1, a2, a3 = np.array([[-1, 0, 1], [0, 1, 1], [-1, 1, 0]]) * a / 2      # QE ibrav=2 direct vectors
    return 2 * np.pi * np.linalg.inv(np.array([a1, a2, a3])).T            # rows b1, b2, b3 (1/A)


def main():
    N = int(dict(t.split('=') for t in sys.argv[1:]).get('N', 20))
    from ase.build import bulk
    import fb_ii_states as F
    kf = grid(N)
    irr, op, perm, Rk = F.fb_symmetry(kf)
    reps = np.unique(irr)
    rec_ase = 2 * np.pi * bulk('Si', 'diamond', a=A).cell.reciprocal()
    kc = kf[reps] @ rec_ase
    kq = kc @ np.linalg.inv(qe_recip())
    back = kq @ qe_recip()
    assert np.abs(back - kc).max() < 1e-10
    od = dmt_expand('$DMT_WORK/fullband'); os.makedirs(od, exist_ok=True)
    p = os.path.join(od, f'fb_klist_N{N}.txt')
    with open(p, 'w') as f:
        f.write(f'{len(kq)} crystal\n')
        for k in kq:
            f.write(f'{k[0]:.12f} {k[1]:.12f} {k[2]:.12f} {1 / len(kq):.10e}\n')
    print(f'{len(kq)} irreducible k of {N}^3 -> {p}')


if __name__ == '__main__':
    main()
