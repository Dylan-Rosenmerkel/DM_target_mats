"""One expensive calculation, or several cheap ones added up?

    mpirun -np 4 gpaw python speed/composite.py [cutoff_and_k] [spin_orbit] [hybrid]

The cost of a DFT run is a product (plane waves x k-points x functional), while the errors of a coarse setting are, to a
good approximation, a sum. So the expensive corner of the table can be estimated from its cheap edges:

    X(high, dense)  ~  X(low, dense) + X(high, coarse) - X(low, coarse)

This script tests that for the gap and the total energy of three crystals with GPAW, in three forms:

cutoff_and_k   high and low plane-wave cutoff, dense and coarse k-grid
spin_orbit     spin-orbit splitting taken from the coarse grid
hybrid         HSE06 minus PBE taken from a coarse grid, PBE on the dense one

Results: speed/results/composite.json (errors against the expensive run, and both times)
"""

import argparse
import json
import pathlib
import time

import numpy as np
from ase.build import bulk

HERE = pathlib.Path(__file__).resolve().parent
CRYSTALS = {
    'Si': lambda: bulk('Si', 'diamond', a=5.431),
    'GaAs': lambda: bulk('GaAs', 'zincblende', a=5.653),
    'SnTe': lambda: bulk('SnTe', 'rocksalt', a=6.31),
}


def edges(eig, nocc):
    """Direct gap at Gamma (eV). Every k-grid used here contains Gamma, so the same states are compared."""
    return float(eig[nocc] - eig[nocc - 1])


def scf(at, ecut, k, xc='PBE'):
    """-> total energy and direct gap at Gamma (eV), without and with spin-orbit coupling, and seconds."""
    from gpaw.new.ase_interface import GPAW
    from gpaw.spinorbit import soc_eigenstates

    at = at.copy()
    t = time.time()
    at.calc = GPAW(
        mode={'name': 'pw', 'ecut': ecut},
        xc=xc,
        kpts={'size': (k, k, k), 'gamma': True},
        nbands='nao' if xc == 'PBE' else -8,
        convergence={'bands': -4, 'density': 1e-5},
        occupations={'name': 'fermi-dirac', 'width': 0.01},
        txt=None,
    )
    energy = float(at.get_potential_energy())
    seconds = time.time() - t
    nocc = round(at.calc.get_number_of_electrons() / 2)
    gamma = int(np.argmin(np.linalg.norm(at.calc.get_ibz_k_points(), axis=1)))
    plain = edges(np.sort(at.calc.get_eigenvalues(kpt=gamma)), nocc)
    out = {'energy_eV': energy, 'gap_eV': plain, 'seconds': seconds}
    if xc == 'PBE':
        soc = soc_eigenstates(at.calc).eigenvalues()
        bz = int(np.argmin(np.linalg.norm(at.calc.get_bz_k_points(), axis=1)))
        out['gap_soc_eV'] = edges(np.sort(soc[bz]), 2 * nocc)
    return out


def additive(low_dense, high_coarse, low_coarse, high_dense, natoms):
    """Compare the sum of the three cheap runs with the expensive one."""
    cheap = [low_dense, high_coarse, low_coarse]
    guess = {k: low_dense[k] + high_coarse[k] - low_coarse[k] for k in ('energy_eV', 'gap_eV')}
    return {
        'gap_error_meV': 1e3 * (guess['gap_eV'] - high_dense['gap_eV']),
        'gap_error_low_meV': 1e3 * (low_dense['gap_eV'] - high_dense['gap_eV']),
        'gap_error_coarse_meV': 1e3 * (high_coarse['gap_eV'] - high_dense['gap_eV']),
        'energy_error_meV_per_atom': 1e3 * (guess['energy_eV'] - high_dense['energy_eV']) / natoms,
        'energy_error_low_meV_per_atom': 1e3 * (low_dense['energy_eV'] - high_dense['energy_eV']) / natoms,
        'energy_error_coarse_meV_per_atom': 1e3
        * (high_coarse['energy_eV'] - high_dense['energy_eV'])
        / natoms,
        'seconds_sum': round(sum(r['seconds'] for r in cheap), 1),
        'seconds_direct': round(high_dense['seconds'], 1),
    }


def cutoff_and_k(low=350, high=700, coarse=4, dense=10):
    rows = {'low_eV': low, 'high_eV': high, 'coarse': coarse, 'dense': dense, 'crystals': {}}
    for name, build in CRYSTALS.items():
        at = build()
        r = additive(
            scf(at, low, dense), scf(at, high, coarse), scf(at, low, coarse), scf(at, high, dense), len(at)
        )
        rows['crystals'][name] = r
        print(name, json.dumps(r), flush=True)
    return rows


def spin_orbit(ecut=400, coarse=4, dense=10):
    rows = {'coarse': coarse, 'dense': dense, 'crystals': {}}
    for name, build in CRYSTALS.items():
        c, d = scf(build(), ecut, coarse), scf(build(), ecut, dense)
        guess = d['gap_eV'] + c['gap_soc_eV'] - c['gap_eV']
        rows['crystals'][name] = {
            'shift_eV': d['gap_soc_eV'] - d['gap_eV'],
            'error_meV': 1e3 * (guess - d['gap_soc_eV']),
        }
        print(name, json.dumps(rows['crystals'][name]), flush=True)
    return rows


def hybrid(ecut=350, coarse=(2, 3), dense=4):
    rows = {'ecut_eV': ecut, 'dense': dense, 'crystals': {}}
    for name in ('Si', 'GaAs'):
        at = CRYSTALS[name]()
        full = scf(at, ecut, dense, 'HSE06')
        pbe = scf(at, ecut, dense)
        r = {'direct_gap_eV': full['gap_eV'], 'seconds_direct': round(full['seconds'], 1), 'coarse': {}}
        for k in coarse:
            h, p = scf(at, ecut, k, 'HSE06'), scf(at, ecut, k)
            r['coarse'][k] = {
                'error_meV': 1e3 * (pbe['gap_eV'] + h['gap_eV'] - p['gap_eV'] - full['gap_eV']),
                'error_plain_meV': 1e3 * (h['gap_eV'] - full['gap_eV']),
                'seconds': round(h['seconds'] + p['seconds'] + pbe['seconds'], 1),
            }
        rows['crystals'][name] = r
        print(name, json.dumps(r), flush=True)
    return rows


TESTS = {'cutoff_and_k': cutoff_and_k, 'spin_orbit': spin_orbit, 'hybrid': hybrid}


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('tests', nargs='*', default=[], metavar='|'.join(TESTS))
    a = ap.parse_args()
    from ase.parallel import world

    path = HERE / 'results' / 'composite.json'
    path.parent.mkdir(exist_ok=True)
    data = json.loads(path.read_text()) if path.exists() else {}
    for t in a.tests or TESTS:
        data[t] = TESTS[t]()
        if world.rank == 0:
            path.write_text(json.dumps(data, indent=1) + '\n')


if __name__ == '__main__':
    main()
