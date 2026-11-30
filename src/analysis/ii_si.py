"""Momentum-conserving impact-ionization suppression for Si from its DFT bands (plan step 2; dmtargets.ii_kspace).
  bands: mpiexec -n 2 gpaw python ii_si.py bands   -> ~/work/ii/Si_bands_N{N}.npz (PBE, a = 5.431 A; full Gamma-centred N^3 grid)
  phase: python ii_si.py phase                     -> data/benchmarks/ii_si.json (r_e, r_h, rate factors, thresholds)
PBE band dispersions (kinetic energies measured from the band edges) with the measured low-T gap E_g = 1.16 eV; the PBE gap error
only shifts the edges (scissor). Literature for comparison: momentum-conserving electron threshold in Si ~1.1-1.8 eV above the CBM
depending on direction (Kane 1967; full-band Monte Carlo studies), versus E_g in the random-k picture.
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
W = dmt_expand('~/work/ii'); os.makedirs(W, exist_ok=True)
N = int(os.environ.get('NK', 24))
EG = 1.16
F = os.path.join(W, f'Si_bands_N{N}.npz')


def bands():
    from ase.build import bulk
    from gpaw import GPAW, PW, FermiDirac
    from gpaw.mpi import world
    at = bulk('Si', 'diamond', a=5.431)
    at.calc = GPAW(mode=PW(400), xc='PBE', kpts={'size': (8, 8, 8), 'gamma': True}, occupations=FermiDirac(0.01),
                   txt=os.path.join(W, 'si_scf.txt'))
    at.get_potential_energy()
    nb = 4 + 16
    c = at.calc.fixed_density(kpts={'size': (N, N, N), 'gamma': True}, nbands=nb + 4, convergence={'bands': nb},
                              txt=os.path.join(W, f'si_nscf_N{N}.txt'))
    e_ibz = np.array([c.get_eigenvalues(kpt=k)[:nb] for k in range(len(c.get_ibz_k_points()))])
    bz = c.get_bz_k_points(); b2i = c.get_bz_to_ibz_map()
    if world.rank == 0:
        idx = np.mod(np.round(bz * N).astype(int), N)
        E = np.zeros((N, N, N, nb))
        E[idx[:, 0], idx[:, 1], idx[:, 2]] = e_ibz[b2i]
        filled = np.zeros((N, N, N), bool); filled[idx[:, 0], idx[:, 1], idx[:, 2]] = True
        assert filled.all(), 'BZ grid not fully covered'
        np.savez(F, E=E, nval=4, N=N)


def phase():
    sys.path.insert(0, os.path.join(ROOT, 'src'))
    from dmtargets.ii_kspace import phase_space, suppression, threshold, rate_factor
    d = np.load(F); E = d['E']; nv = int(d['nval'])
    vbm, cbm = E[..., :nv].max(), E[..., nv:].min()
    Ec = E[..., nv:] - cbm
    Eh = vbm - E[..., :nv]
    ps = phase_space(Ec, Eh, de=0.025, emax=5.0)
    s = suppression(ps, Eg=EG, Emax=EG + 5.0, smooth=0.06)
    f = rate_factor(s)
    res = dict(N=N, Eg_eV=EG, pbe_gap_eV=float(cbm - vbm), E_eV=s['E'].tolist(), r_e=s['r_e'].tolist(), r_h=s['r_h'].tolist(),
               f_e=f[0][1].tolist(), f_h=f[1][1].tolist(),
               threshold_e_eV={str(q): threshold(s['E'], f[0][1], q) for q in (0.02, 0.1, 0.5)},
               threshold_h_eV={str(q): threshold(s['E'], f[1][1], q) for q in (0.02, 0.1, 0.5)},
               note='kinetic energy above the band edge; f = min(r/r_inf, 1) multiplies the cascade ionization rate')
    json.dump(res, open(os.path.join(ROOT, 'data', 'benchmarks', 'ii_si.json'), 'w'), indent=1)
    print('thresholds e', res['threshold_e_eV'], 'h', res['threshold_h_eV'])


if __name__ == '__main__':
    {'bands': bands, 'phase': phase}[sys.argv[1]]()
