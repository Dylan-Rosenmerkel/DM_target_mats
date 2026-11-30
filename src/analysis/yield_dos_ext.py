"""High-energy DOS for the charge-yield model (plan item Y4). The earlier DOS files stopped where the computed bands stop (16 empty
bands: Si/Ge/GaAs/C ~25 eV, CdTe ~20 eV, SrCd2Sb2 only ~9 eV above the CBM), while the cascade is evaluated at 50 eV deposits; above
that the energy sharing fell back to a uniform split. Here: PBE (GPAW) with enough bands to be complete to E_COMPLETE above the CBM
(free-electron estimate x 1.5), recording where the bands are complete; the conduction DOS is continued above with a matched
free-electron sqrt(E) tail (dmtargets.ionization.extend_dos) by the users of these files.
Usage: mpiexec -n 3 gpaw python yield_dos_ext.py [material ...]   ->  ~/work/yield_univ/<material>_dosx.npz
"""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..'))
    from dmtargets.paths import expand as dmt_expand
import os, sys
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), os.path.join(ROOT, 'dft', 'SrCd2Sb2')]
W = dmt_expand('~/work/yield_univ'); os.makedirs(W, exist_ok=True)
E_COMPLETE = 35.0                      # eV above the CBM


def structures():
    from ase.build import bulk
    out = {'Si': (bulk('Si', 'diamond', a=5.431), (16, 16, 16)), 'Ge': (bulk('Ge', 'diamond', a=5.658), (16, 16, 16)),
           'GaAs': (bulk('GaAs', 'zincblende', a=5.653), (16, 16, 16)), 'C': (bulk('C', 'diamond', a=3.567), (16, 16, 16)),
           'CdTe': (bulk('CdTe', 'zincblende', a=6.481), (16, 16, 16))}
    return out


def nbands_for(atoms, nv, E):
    """Bands needed to reach E (eV) above the CBM: occupied + free-electron count per spin V k^3 / (6 pi^2), x 2 (the conduction
    band starts below the free-electron zero and the bands are not free-electron-like at low energy). Si: 68 bands -> complete to 60 eV."""
    k = np.sqrt(E / 3.80998)                                   # hbar^2/2m = 3.80998 eV A^2
    return int(nv + 2.0 * atoms.get_volume() * k ** 3 / (6 * np.pi ** 2)) + 8


def run(name, atoms, kpts):
    from gpaw import GPAW, PW, FermiDirac
    from gpaw.mpi import world
    from dmtargets.ionization import dos_from_gpaw_ext
    f = os.path.join(W, f'{name}_dosx.npz')
    if os.path.exists(f):
        return
    atoms.calc = GPAW(mode=PW(500), xc='PBE', kpts={'size': kpts, 'gamma': True}, occupations=FermiDirac(0.01),
                      txt=os.path.join(W, f'{name}_x.txt'))
    atoms.get_potential_energy()
    nv = int(round(atoms.calc.get_number_of_electrons())) // 2
    nb = nbands_for(atoms, nv, E_COMPLETE)
    calc = atoms.calc.fixed_density(nbands=nb, convergence={'bands': nb - 8}, txt=os.path.join(W, f'{name}_x_bands.txt'))
    d = dos_from_gpaw_ext(calc, width=0.1, emax=60.0)
    if world.rank == 0:
        np.savez(f, nbands=nb, volume_A3=atoms.get_volume(), **d)
        print(name, 'nbands', nb, 'complete to', round(d['e_complete_c'], 1), 'eV above the CBM', flush=True)


if __name__ == '__main__':
    st = structures()
    for m in sys.argv[1:] or list(st) + ['SrCd2Sb2']:
        if m == 'SrCd2Sb2':
            from structure import relaxed
            run(m, relaxed('r2scan'), (12, 12, 8))
        else:
            run(m, *st[m])
