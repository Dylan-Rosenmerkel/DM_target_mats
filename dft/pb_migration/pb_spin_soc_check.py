"""Audit O1: does spin polarization or spin-orbit coupling change the Pb barriers? 2026-11-27.
The barriers (pb_barriers.py) were computed spin-restricted and without SOC. Pb has a 6p spin-orbit splitting of ~1.75 eV, so both matter for
a weakly bound, atom-like Pb. Check on the decisive path, the ring-window hop in quartz (quartz_x, barrier 1.96 eV):
take the relaxed geometries of the path minimum (point 1) and the window (point 4), and recompute
  (a) spin-polarized (initial moment 2 on Pb, free to relax);
  (b) spin-orbit coupling non-self-consistently (gpaw.spinorbit.soc_eigenstates) on the non-polarized ground state: the SOC energy
      correction is approximated by the change in the occupied band-energy sum (first order).
The barrier corrections are Delta(window - minimum). Usage: mpiexec -n 3 gpaw python pb_spin_soc_check.py
Output: data/benchmarks/pb_spin_soc_check.json
"""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../src'))
    from dmtargets.paths import expand as dmt_expand
import json, os
import numpy as np
from ase.io import read
from ase.parallel import parprint, world
R = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
W = dmt_expand('~/work/pb_migration')
OUT = os.path.join(R, 'data', 'benchmarks', 'pb_spin_soc_check.json')


def calc(txt, spin):
    from gpaw import GPAW, LCAO
    return GPAW(mode=LCAO(), basis='dzp', xc='PBE', kpts=(1, 1, 1), spinpol=spin, occupations={'name': 'fermi-dirac', 'width': 0.05},
                txt=os.path.join(W, txt), symmetry='off', convergence={'density': 1e-5})


def main():
    from gpaw.spinorbit import soc_eigenstates
    res = json.load(open(OUT)) if os.path.exists(OUT) else {}
    for lab, i in (('minimum', 1), ('window', 4)):
        if lab in res:
            continue
        at = read(os.path.join(W, f'quartz_x_{i}.traj'), index=-1); at.set_constraint()
        at.calc = calc(f'spinsoc_{lab}_nsp.txt', False); e0 = at.get_potential_energy()
        soc = soc_eigenstates(at.calc)
        eps0 = at.calc.get_eigenvalues(kpt=0, spin=0); f0 = at.calc.get_occupation_numbers(kpt=0, spin=0)
        e_band0 = float(np.sum(eps0 * f0))                        # spin-degenerate: occupations already 0..2
        es = soc.eigenvalues()[0]; fs = soc.occupation_numbers()[0] if hasattr(soc, 'occupation_numbers') else None
        if fs is None:
            ne = float(np.sum(f0)); n_occ = int(round(ne)); e_band_soc = float(np.sort(es)[:n_occ].sum())
        else:
            e_band_soc = float(np.sum(es * fs))
        at2 = at.copy(); mag = np.zeros(len(at2)); mag[-1] = 2.0; at2.set_initial_magnetic_moments(mag)
        at2.calc = calc(f'spinsoc_{lab}_sp.txt', True); e1 = at2.get_potential_energy(); m = float(at2.calc.get_magnetic_moment())
        res[lab] = dict(E_nonspin=float(e0), E_spin=float(e1), moment=m, E_band_nonspin=e_band0, E_band_soc=e_band_soc,
                        dE_soc_first_order=e_band_soc - e_band0)
        if world.rank == 0:
            json.dump(res, open(OUT, 'w'), indent=1)
        parprint(lab, res[lab], flush=True)
    if 'minimum' in res and 'window' in res:
        a, b = res['minimum'], res['window']
        res['barrier'] = dict(nonspin=b['E_nonspin'] - a['E_nonspin'], spin=b['E_spin'] - a['E_spin'],
                              soc_shift=b['dE_soc_first_order'] - a['dE_soc_first_order'])
        res['barrier']['nonspin_plus_soc'] = res['barrier']['nonspin'] + res['barrier']['soc_shift']
        if world.rank == 0:
            json.dump(res, open(OUT, 'w'), indent=1)
        parprint('barrier', res['barrier'], flush=True)


if __name__ == '__main__':
    main()
