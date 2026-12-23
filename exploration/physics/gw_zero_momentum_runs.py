"""The calculations behind gw_zero_momentum.py (GPAW 26.11). Every stage can be interrupted and started again.

    python gw_zero_momentum_runs.py overlaps [PART OF]          O_23(Q) and O_24(Q) at all momenta; about 1.5 core hours, PART OF splits them
    python gw_zero_momentum_runs.py screening K                 static dielectric constant at small momenta on the K x K x K grid
    mpirun -n 4 python gw_zero_momentum_runs.py gw K HOW ECUT   G0W0 at Gamma; HOW = consistent or sphere, ECUT in eV
    python gw_zero_momentum_runs.py collect                     everything that is finished -> results/gw_zero_momentum_input.json

Files go to $DMT_WORK/gw_zero_momentum. Ground state and GW settings are those of dft/SrSn2As2/gw_run.py: PBE, 500 eV, measured structure,
bands 20 to 27 at Gamma, plasmon-pole model."""

import json
import os
import pathlib
import pickle
import sys
import warnings

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(HERE), str(ROOT / 'src'), str(ROOT / 'dft' / 'SrSn2As2')]
import gw_zero_momentum as study

from dmtargets.paths import work

WORK = pathlib.Path(work('gw_zero_momentum'))
BANDS = (23, 24)  # counted from 0: the highest filled and the lowest empty band at Gamma
FILLED = 24  # bands 0 to 23
SCREENING_CUTOFF = 50.0  # eV
SCHEME = {'consistent': 'WS', 'sphere': 'sphere'}  # the names GPAW uses
LINE = [0, 0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.085, 0.1, 0.12, 0.14, 0.17, 0.2, 0.24, 0.28]


def crystal():
    import qeio

    z = json.loads((ROOT / 'dft' / 'SrSn2As2' / 'expt_z.json').read_text())
    return qeio.structure(z['zSn'], z['zAs'])


def rotations(atoms):
    """Cartesian rotations of the crystal, with Q -> -Q (time reversal) added."""
    import spglib

    A = atoms.cell[:]
    found = spglib.get_symmetry((A, atoms.get_scaled_positions(), atoms.numbers), symprec=1e-3)['rotations']
    R = [np.round(A.T @ r @ np.linalg.inv(A.T), 8) for r in found]
    return np.unique(np.round(np.array(R + [-r for r in R]), 8) + 0.0, axis=0)


def ground_state(K, cutoff=None):
    """File with the ground state on a K x K x K grid; with a cutoff (eV), including all the empty bands that a response up to it needs."""
    from gpaw import GPAW, PW, FermiDirac

    small = WORK / f'gs{K}.gpw'
    if not small.exists():
        atoms = crystal()
        atoms.calc = GPAW(
            mode=PW(500),
            xc='PBE',
            kpts={'size': (K,) * 3, 'gamma': True},
            occupations=FermiDirac(0.01),
            nbands=56,
            convergence={'density': 1e-6, 'bands': 46},
            parallel={'domain': 1},
            txt=str(WORK / f'gs{K}.txt'),
        )
        atoms.get_potential_energy()
        atoms.calc.write(str(small), 'all')
    if cutoff is None:
        return small
    big = WORK / f'gs{K}_e{cutoff:g}.gpw'
    if not big.exists():
        calc = GPAW(str(small), txt=None, parallel={'domain': 1})
        waves = calc.atoms.get_volume() * (cutoff / 3.80998212) ** 1.5 / (6 * np.pi**2)
        calc.diagonalize_full_hamiltonian(nbands=int(1.15 * waves) + 4)
        calc.write(str(big), 'all')
    return big


# ---------------------------------------------------------------- overlaps
def lines(cell):
    """Momenta in the plane (towards the middle of the zone face) and along the threefold axis."""
    b = study.reciprocal(cell)
    x = (b[0] + b[1]) * [1, 1, 0]
    x /= np.linalg.norm(x)
    return {
        'plane': np.outer(LINE, x),
        'axis': np.outer(LINE, [0, 0, 1.0]),
    }


def momenta(atoms):
    """One of each set of equivalent momenta that the study needs, shortest first."""
    R = rotations(atoms)
    want = {}
    Q = [study.grid(atoms.cell[:], K)[1] for K in study.GRIDS] + [
        study.ball()[0],
        *lines(atoms.cell[:]).values(),
    ]
    for q in np.vstack(Q):
        want.setdefault(study.representative(q, R), q)
    return sorted(want.values(), key=np.linalg.norm)


def wave_functions(calc, k, bands):
    """Lattice-periodic parts and projections, one array per atom, of the given bands."""
    U = np.array([calc.get_pseudo_wave_function(band=n, kpt=k, periodic=True) for n in bands])
    P = calc.wfs.collect_projections(k, 0)
    if P.shape[0] != calc.get_number_of_bands():
        P = P.T
    ends = np.cumsum([s.ni for s in calc.setups])[:-1]
    return U, np.split(P[list(bands)], ends, axis=1)


def overlaps(part=0, of=1, batch=20):
    from gpaw import GPAW

    atoms = crystal()
    source = str(ground_state(4))
    todo = np.array(momenta(atoms))
    known = finished_overlaps()
    if len(known):
        todo = todo[study.Finder(known, rotations(atoms)).missing(todo)]
    todo = todo[part::of]
    file = WORK / f'overlaps_{part}of{of}.npy'
    done = [np.load(file)] if file.exists() else []
    for s in range(0, len(todo), batch):
        Q = todo[s : s + batch]
        k = np.vstack([np.zeros(3), Q]) @ atoms.cell[:].T / (2 * np.pi)
        calc = GPAW(source, txt=None).fixed_density(
            kpts=k,
            symmetry='off',
            nbands=FILLED + 4,
            convergence={'bands': FILLED},
            txt=None,
            parallel={'domain': 1},
        )
        U0, P0 = wave_functions(calc, 0, BANDS)
        dv = atoms.get_volume() / U0[0].size
        rows = []
        for i, q in enumerate(Q):
            U, P = wave_functions(calc, i + 1, range(FILLED))
            M = np.einsum('nxyz,mxyz->nm', U0.conj(), U) * dv
            for a, setup in enumerate(
                calc.setups
            ):  # inside the atomic spheres, with exp(-iQr) taken at the nucleus
                M += np.exp(-1j * q @ atoms.positions[a]) * (P0[a].conj() @ setup.dO_ii @ P[a].T)
            rows.append([*q, *(abs(M) ** 2).sum(1)])
        done.append(np.array(rows))
        np.save(file, np.vstack(done))
        print(f'{s + len(Q)} of {len(todo)}', flush=True)


def finished_overlaps():
    files = sorted(WORK.glob('overlaps_*.npy'))
    return np.vstack([np.load(f) for f in files]) if files else np.empty((0, 5))


# ---------------------------------------------------------------- screening
def screening(K):
    from gpaw.response.df import DielectricFunction

    df = DielectricFunction(
        str(ground_state(K, SCREENING_CUTOFF)),
        ecut=SCREENING_CUTOFF,
        frequencies=np.array([0.0]),
        eta=1e-3,
        hilbert=False,
        nbands=109,
        intraband=False,
        txt=str(WORK / f'screening{K}.txt'),
    )
    b = study.reciprocal(crystal().cell[:]) / K
    out = []
    points = [([0, 0, 0], 'x'), ([0, 0, 0], 'z')]
    if K > 2:
        points += [([1, 1, 1], None), ([2, 2, 2], None), ([1, 0, 0], None), ([1, 1, 0], None)]
    for n, direction in points:
        kw = {'direction': direction} if direction else {}
        eps = df.get_dielectric_function(q_c=np.array(n) / K, filename=None, **kw)[1]
        axis = direction == 'z' or n[0] == n[1] == n[2] != 0
        out.append(
            {'K': K, 'n': n, 'axis': axis, 'Q': float(np.linalg.norm(n @ b)), 'eps': float(np.real(eps[0]))}
        )
        print(out[-1], flush=True)
        (WORK / f'screening{K}.json').write_text(json.dumps(out))


# ---------------------------------------------------------------- GW
def gw(K, treatment, cutoff):
    from gpaw import GPAW
    from gpaw.mpi import world
    from gpaw.response.g0w0 import G0W0, EXXVXCCalculator

    big = str(ground_state(K, cutoff))
    small = str(ground_state(K))
    k = GPAW(small, txt=None, parallel={'domain': 1}).get_ibz_k_points()
    name = f'gw_k{K}_e{cutoff:g}_{treatment}'
    os.chdir(WORK)  # GPAW puts its cache, from which an interrupted run goes on, into a folder below this one
    run = G0W0(
        big,
        filename=name,
        bands=(FILLED - 4, FILLED + 4),
        kpts=[int(np.linalg.norm(k, axis=1).argmin())],  # Gamma
        ecut=cutoff,
        ecut_extrapolation=False,
        integrate_gamma=SCHEME[treatment],
        ppa=True,
    )
    # exchange from the file with few bands: the same result with much less memory
    run.exx_vxc_calculator = EXXVXCCalculator(small, world=world, snapshotfile_prefix=name + '_x')
    run.calculate()


def finished_gw():
    """Per run the shift d of band 24 against band 23, its exchange part, and the weight Z of the quasiparticles."""
    out = []
    for f in sorted(WORK.glob('gw_k*_results_GW.pckl')):
        k, e, how = f.name.removesuffix('_results_GW.pckl').split('_')[1:]
        with f.open('rb') as file:
            r = pickle.load(file)  # written by GPAW in our own work folder
        of = lambda x: np.asarray(r[x])[0, 0, 3:5]  # noqa: B023, E731
        shift, exchange = of('qp') - of('eps'), of('exx') - of('vxc')
        out.append(
            {
                'K': int(k[1:]),
                'treatment': how,
                'cutoff': float(e[1:]),
                'd': round(float(np.diff(shift)[0]), 5),
                'd_x': round(float(np.diff(exchange)[0]), 5),
                'Z': round(float(of('Z').mean()), 4),
            }
        )
    return sorted(out, key=lambda r: (r['treatment'], r['cutoff'], r['K']))


def collect():
    atoms = crystal()
    cell = atoms.cell[:]
    table = finished_overlaps()
    runs = finished_gw()
    exchange = {str(r['K']): r['d_x'] for r in runs}
    # 8 x 8 x 8 exchange from the project; its values at 4 and 6 agree with ours
    project = json.loads((study.PROJECT / 'gw' / 'exx_kconv_e300_nb28.json').read_text())
    for K, r in project.items():
        exchange.setdefault(K, round(r['d24_23'], 5))
    find = study.Finder(table, rotations(atoms))
    data = {
        'cell': cell.tolist(),
        'rotations': rotations(atoms).tolist(),
        'overlaps': [[round(float(x), 6) for x in row] for row in table],
        'lines': {
            key: [[round(float(np.linalg.norm(q)), 6), *map(float, o)] for q, o in zip(Q, find(Q))]
            for key, Q in lines(cell).items()
        },
        'eps': [x for f in sorted(WORK.glob('screening*.json')) for x in json.loads(f.read_text())],
        'exchange': dict(sorted(exchange.items())),
        'gw': runs,
        'Z': round(float(np.mean([r['Z'] for r in runs if r['K'] >= 4])), 4),
    }
    text = json.dumps(data).replace('], [', '],\n[')
    study.INPUT.write_text(text + '\n')
    print(f'{len(table)} momenta, {len(data["eps"])} dielectric constants, {len(runs)} GW runs')


if __name__ == '__main__':
    warnings.filterwarnings('ignore')
    stage, *rest = sys.argv[1:] or ['']
    if stage == 'overlaps':
        overlaps(*map(int, rest))
    elif stage == 'screening':
        screening(int(rest[0]))
    elif stage == 'gw':
        gw(int(rest[0]), rest[1], float(rest[2]))
    elif stage == 'collect':
        collect()
    else:
        sys.exit(__doc__)
