"""Migration barriers of Pb in the CCD backside materials from DFT (GPAW LCAO dzp, PBE). 2026-11-26.

Question: can 210Pb implanted ~30 nm into the outer oxide of the 3.3 um dead stack (radon recoil implantation,
analysis/pb210_recoil_implant.py) migrate into the Si within the detector's life? At room temperature (or 135 K) a diffusion length
of 1 um in ~3 yr needs D > 1e-16 cm^2/s, i.e. a migration barrier below ~0.8 eV (D0 ~ 1e-3 cm^2/s). Barriers well above that rule
migration out; a few tenths of an eV would allow it.

Method: the "drag" method. The Pb is held at points along a migration coordinate (its coordinate along the path is fixed, its
transverse coordinates and all host atoms relax); the energy profile E(s) gives the barrier max - min. Each point is checkpointed
(json), so the run resumes after a container reset.
Paths:
  si_int   : interstitial Pb in Si (64-atom cubic supercell, a = 5.431 A), T site -> H site along [111] (the T-H-T path is symmetric)
  quartz   : interstitial Pb in alpha-quartz (2x2x2, 72 atoms), along the open c-axis channel over one lattice constant c
  si_subv  : substitutional Pb next to a vacancy in Si (63 Si + Pb): the Pb hops into the vacancy (vacancy-mediated diffusion; the
             activation energy adds the vacancy formation energy, so this is a lower bound on the barrier for bulk diffusion); computed
             to the midpoint of the symmetric hop
Amorphous SiO2 and Si3N4 have smaller rings than the quartz channel, so the quartz barrier is a LOWER bound for the real stack.
Usage: mpiexec -n 4 gpaw python pb_barriers.py <path>        Output: data/benchmarks/pb_migration.json (merged per path)
"""
import json, os, sys
import numpy as np
from ase import Atoms
from ase.build import bulk
from ase.constraints import FixedLine, FixedPlane, FixAtoms
from ase.optimize import BFGS
from ase.parallel import parprint, world

R = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
OUT = os.path.join(R, 'data', 'benchmarks', 'pb_migration.json')
WORK = os.path.expanduser('~/work/pb_migration')
FMAX = float(os.environ.get('FMAX', 0.08))
NPTS = int(os.environ.get('NPTS', 5))
KP = int(os.environ.get('KPTS', 1))          # Gamma only by default (64-73 atoms; barrier differences to ~0.1 eV)


def calc(name, kpts):
    from gpaw import GPAW, LCAO
    return GPAW(mode=LCAO(), basis='dzp', xc='PBE', kpts=kpts, occupations={'name': 'fermi-dirac', 'width': 0.05},
                txt=os.path.join(WORK, f'{name}.txt'), symmetry='off', convergence={'density': 1e-5})


def si64():
    return bulk('Si', 'diamond', a=5.431, cubic=True).repeat(2)


def quartz():
    a, c = 4.916, 5.405
    u, x, y, z = 0.4697, 0.4135, 0.2669, 0.1191
    cell = [[a, 0, 0], [-a / 2, a * np.sqrt(3) / 2, 0], [0, 0, c]]
    si = [(u, 0, 2 / 3), (0, u, 1 / 3), (-u, -u, 0)]
    o = [(x, y, z + 2 / 3), (-y, x - y, z + 1 / 3), (y - x, -x, z), (y, x, -z), (-x, y - x, 1 / 3 - z), (x - y, -y, 2 / 3 - z)]
    q = Atoms('Si3O6', scaled_positions=[s for s in si] + [p for p in o], cell=cell, pbc=True)
    q.wrap()
    return q.repeat((2, 2, 2))


def path_points(name):
    """(atoms with Pb as the last atom, list of Pb positions along the path, unit path direction)."""
    if name == 'si_int':
        at = si64(); a = 5.431
        T = np.array([0.5, 0.5, 0.5]) * a                                          # tetrahedral interstitial site
        d = np.array([1, 1, 1]) / np.sqrt(3)
        H = T + d * (a * np.sqrt(3) / 8)                                           # hexagonal site, halfway to the next T site
        pts = [T + (H - T) * f for f in np.linspace(0, 1, NPTS)]                   # T -> H (T -> H -> T' is symmetric)
        return at, pts, d, (KP, KP, KP)
    if name == 'quartz':
        at = quartz(); c = at.cell[2, 2] / 2
        # channel centre: the point of the (a, b) plane farthest from every atom projected along c (the open c-axis channel)
        P = at.get_scaled_positions()[:, :2]
        best = (-1, None)
        for fx in np.linspace(0, 0.5, 51):
            for fy in np.linspace(0, 0.5, 51):
                dd = (P - [fx, fy] + 0.5) % 1 - 0.5
                r = np.linalg.norm(dd @ at.cell[:2, :2], axis=1).min()
                if r > best[0]:
                    best = (r, (fx, fy))
        cen = best[1][0] * at.cell[0] + best[1][1] * at.cell[1]
        d = np.array([0, 0, 1.0])
        pts = [cen + d * (c * f) for f in np.linspace(0, 1, 2 * NPTS - 1)]      # one full period of the channel
        return at, pts, d, (KP, KP, KP)
    if name == 'si_subv':
        at = si64(); a = 5.431
        i_pb = 0; nb = [j for j in range(1, len(at)) if abs(at.get_distance(0, j, mic=True) - a * np.sqrt(3) / 4) < 0.1][0]
        p0, p1 = at.positions[i_pb].copy(), at.positions[nb].copy()
        dd = at.get_distance(0, nb, mic=True, vector=True)
        del at[[0, nb]]                                                            # Pb will be added back; one vacancy remains
        d = dd / np.linalg.norm(dd)
        pts = [p0 + dd * f for f in np.linspace(0, 0.5, NPTS)]                   # to the midpoint (the hop is symmetric)
        return at, pts, d, (KP, KP, KP)
    raise SystemExit(f'unknown path {name}')


def main():
    name = sys.argv[1]
    os.makedirs(WORK, exist_ok=True)
    ck = os.path.join(WORK, f'{name}.json')
    done = json.load(open(ck)) if os.path.exists(ck) else {}
    host, pts, d, kpts = path_points(name)
    for i, p in enumerate(pts):
        if str(i) in done:
            continue
        at = host.copy(); at += Atoms('Pb', positions=[p]); ipb = len(at) - 1
        cons = [FixedPlane(ipb, d)]                                                 # Pb free only perpendicular to the path
        # pin one far host atom to remove rigid translation along the path
        far = int(np.argmax([at.get_distance(ipb, j, mic=True) for j in range(ipb)]))
        cons.append(FixAtoms(indices=[far]))
        at.set_constraint(cons)
        at.calc = calc(f'{name}_{i}', kpts)
        BFGS(at, logfile=os.path.join(WORK, f'{name}_{i}.log'), trajectory=os.path.join(WORK, f'{name}_{i}.traj')).run(fmax=FMAX, steps=150)
        e = float(at.get_potential_energy())
        done[str(i)] = dict(s=float(np.dot(p - pts[0], d)), E=e, pos_pb=at.positions[ipb].tolist())
        if world.rank == 0:
            json.dump(done, open(ck, 'w'), indent=1)
        parprint(f'{name} point {i}: s = {done[str(i)]["s"]:.3f} A, E = {e:.4f} eV', flush=True)
    E = np.array([done[str(i)]['E'] for i in range(len(pts))]); s = np.array([done[str(i)]['s'] for i in range(len(pts))])
    res = dict(s_A=s.tolist(), E_eV=(E - E.min()).tolist(), barrier_eV=float(E.max() - E.min()), method='drag, LCAO dzp PBE',
               kpts=list(kpts), fmax=FMAX)
    if world.rank == 0:
        allr = json.load(open(OUT)) if os.path.exists(OUT) else dict(doc=__doc__.split('Usage')[0].strip(), paths={})
        allr['paths'][name] = res
        json.dump(allr, open(OUT, 'w'), indent=1)
    parprint(f'{name}: barrier {res["barrier_eV"]:.3f} eV', flush=True)


if __name__ == '__main__':
    main()
