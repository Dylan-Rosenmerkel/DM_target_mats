"""Is the band shift of an Al-P layer proportional to its coverage? Unrelaxed stacks (7 + 5 planes), one SCF each, in the a x a cell (coverage 1/2), the 2x1 cell (1/2 in rows) and the 3x1 cell
(1/3, 2/3), with a coarse, a finer and, where germanium still moved, a third k-point grid. Silicon on both sides needs no reference; for germanium the stack without a layer is the zero.

    python coverage_check.py --np 4       -> ../results/coverage_check.json"""
import argparse
import json
import os
import shutil

import qe_dipole001 as C

RES = os.path.join(C.HERE, '..', 'results', 'coverage_check.json')
WD = os.path.join(str(C.paths.WORK), 'interfaces', 'coverage_check')
GRID = {'axa': ((2, 2, 1, 1, 1, 0), (3, 3, 1, 1, 1, 0), (4, 4, 1, 1, 1, 0)), '2x1': ((2, 3, 1, 1, 1, 0), (2, 5, 1, 1, 1, 0), (3, 6, 1, 1, 1, 0)), '3x1': ((1, 3, 1, 1, 1, 0), (2, 4, 1, 1, 1, 0), (2, 6, 1, 1, 1, 0))}
RUNS = [('Si', 'axa', 1, 0), ('Si', '3x1', 1, 0), ('Si', '3x1', 1, 1), ('Si', 'axa', 1, 1), ('Si', '2x1', 1, 0), ('Ge', 'axa', 1, 0), ('Ge', '3x1', 0, 0), ('Ge', 'axa', 0, 0), ('Ge', '3x1', 1, 0),
        ('Ge', '3x1', 1, 1), ('Ge', '3x1', 0, 1), ('Ge', 'axa', 1, 1), ('Ge', 'axa', 0, 1), ('Ge', '2x1', 1, 0), ('Ge', '2x1', 1, 1),
        ('Ge', '2x1', 1, 2), ('Ge', '3x1', 2, 1), ('Ge', '3x1', 2, 2), ('Ge', 'axa', 1, 2)]
START = {k: getattr(C, k) for k in ('SITES', 'KSCF', 'KRELAX', 'AB', 'PER')}


def use(shape):
    for k, v in START.items():
        setattr(C, k, v)
    {'axa': lambda: None, '2x1': C.use_2x1, '3x1': C.use_3x1}[shape]()


def main(np_):
    os.makedirs(WD, exist_ok=True); r = json.load(open(RES)) if os.path.exists(RES) else {}
    for X, shape, cov, fine in RUNS:
        use(shape); t = f'{X}_{shape}_{cov}_k{fine}'
        if t in r:
            continue
        c, sym, frac, host = C.cell(X, 'Al', 'P', cov, na=7, nb=5); C.pw(t, t, WD, np_, c, sym, frac, GRID[shape][fine], C.ecut(sym)); V, L = C.Q.potential_cube(t, WD)
        s = C.step(V.mean(axis=(0, 1)), L[2], frac, host, X); r[t] = dict(coverage=cov / C.PER, **s); json.dump(r, open(RES, 'w'), indent=1); shutil.rmtree(os.path.join(WD, 'tmp_' + t), ignore_errors=True)
        print(f'{t}: coverage {cov / C.PER:.2f}, step {s["step"]:+.3f} eV, flat within {1e3 * max(s["flat_Si"], s["flat_X"]):.0f} meV', flush=True)


if __name__ == '__main__':
    q = argparse.ArgumentParser(); q.add_argument('--np', type=int, default=4); main(q.parse_args().np)
