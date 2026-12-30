"""Does the ZORA form of GPAW's spin-orbit operator remove the large error for heavy elements found earlier in this project?

Background. data/benchmarks/soc_correction.json: GPAW adds spin-orbit coupling (SOC) after a scalar-relativistic SCF. Against Quantum
ESPRESSO with fully relativistic pseudopotentials it was right to ~40 meV for In, Ga, As, Sb, Sn but wrong by +281 meV for PbTe. The
operator used there is (1/r) dV/dr L.S with the bare nuclear-like potential, which diverges as 1/r^3 near a heavy nucleus. ZORA
(zeroth-order regular approximation) multiplies it by [1 - V(r)/2mc^2]^-2, which switches it off where the electron is relativistic.
GPAW >= 26.11 offers both (zora=False/True). Same SCF, same k-point, so any difference is the operator alone.

    mpirun -n 2 gpaw python soc_zora.py InSb PbTe SnTe ...      -> results/soc_zora.json   (1-3 min per material)
Gap definition: at the k-point named in K, highest occupied to lowest empty state of the spin-orbit spectrum (unsigned).
"""

import fcntl
import json
import os
import sys

import numpy as np
from ase.build import bulk
from ase.spacegroup import crystal
from gpaw import GPAW, PW, FermiDirac
from gpaw.mpi import world
from gpaw.spinorbit import soc_eigenstates

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, 'results', 'soc_zora.json')
L, G = [0.5, 0.5, 0.5], [0, 0, 0]
S = {
    'InSb': ('zincblende', 6.479, G),
    'GaSb': ('zincblende', 6.096, G),
    'Ge': ('diamond', 5.658, G),
    'InAs': ('zincblende', 6.058, G),
    'GaAs': ('zincblende', 5.653, G),
    'CdTe': ('zincblende', 6.481, G),
    'PbTe': ('rocksalt', 6.462, L),
    'PbSe': ('rocksalt', 6.124, L),
    'PbS': ('rocksalt', 5.936, L),
    'SnTe': ('rocksalt', 6.327, L),
}


def atoms(m):
    if m == 'Bi2Se3':
        return crystal(
            ['Bi', 'Se', 'Se'],
            [(0, 0, 0.4000), (0, 0, 0), (0, 0, 0.2110)],
            spacegroup=166,
            cellpar=[4.143, 4.143, 28.636, 90, 90, 120],
            primitive_cell=True,
        ), G
    if m == 'Bi':
        return crystal(
            ['Bi'],
            [(0, 0, 0.2339)],
            spacegroup=166,
            cellpar=[4.546, 4.546, 11.862, 90, 90, 120],
            primitive_cell=True,
        ), L
    p, a, k = S[m]
    return bulk(m, p, a), k


EXTRA = (12, 40, 100, 160)
for m in sys.argv[1:]:
    at, k = atoms(m)
    K = 6
    at.calc = GPAW(
        mode=PW(350),
        xc='PBE',
        kpts={'size': (K, K, K), 'gamma': True},
        occupations=FermiDirac(0.02),
        txt=None,
        convergence={'density': 1e-6},
    )
    at.get_potential_energy()
    n = int(round(at.calc.get_number_of_electrons()))
    r = {'nelec': n, 'k': k}
    b = at.calc.fixed_density(
        kpts=np.array([k, [0.1, 0.23, 0.37]]),
        symmetry='off',
        nbands=n // 2 + EXTRA[-1] + 12,
        convergence={'bands': n // 2 + EXTRA[-1]},
        txt=None,
    )
    sc = b.get_eigenvalues(kpt=0)
    r['scalar'] = float(sc[n // 2] - sc[n // 2 - 1])

    def gap(z, extra, scale=1.0, b=b, n=n):
        e = np.sort(np.ravel(soc_eigenstates(b, n2=n // 2 + extra, zora=z, scale=scale).eigenvalues()[0]))
        return float(e[n] - e[n - 1]), e

    for z in (False, True):
        r[f'zora={z}'] = {
            str(x): round(gap(z, x)[0], 5) for x in EXTRA
        }  # against the number of empty bands in the spin-orbit step
        path = [[round(float(t), 3), round(gap(z, EXTRA[-1], t)[0], 5)] for t in np.linspace(0, 1, 21)]
        g = np.array([p[1] for p in path])
        i = int(np.argmin(g))
        # the gap at fixed k closes linearly when it inverts: a kink to (almost) zero inside the interval means a change of sign
        r[f'path zora={z}'] = path
        r[f'inverts zora={z}'] = (
            bool(0 < i < 20 and g[i] < 0.06 and g[-1] > g[i] + 0.005) if r['scalar'] > 0.05 else None
        )
        r[f'levels zora={z}'] = np.round(gap(z, EXTRA[-1])[1][n - 8 : n + 4], 4).tolist()
    if world.rank == 0:
        with open(RES + '.lock', 'w') as lock:  # several materials may run side by side
            fcntl.flock(lock, fcntl.LOCK_EX)
            results = {}
            if os.path.exists(RES):
                with open(RES) as f:
                    results = json.load(f)
            results[m] = r
            with open(RES, 'w') as f:
                json.dump(results, f, indent=1)
        print(m, {k: v for k, v in r.items() if 'path' not in k}, flush=True)
