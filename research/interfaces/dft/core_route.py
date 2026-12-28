"""Second route to a mixed001 line-up: relaxed-film value from the potential at the atoms instead of the mean potential.

[Ev - Vsite] of the unstrained bulk crystal + Vsite of the middle planes in the stack. Vsite (potential in a 0.5 A sphere around each atom, qe_offset.site_potentials)
follows the atoms when the crystal is strained, so the result is the line-up of the RELAXED film, to be compared with the (110) values in results/dft_offsets.json.
Bulk and stack must have the same plane-wave cutoff: for GaAs Ev - Vsite is 60.58 eV at 60 Ry and 60.13 eV at 80 Ry (Ev - Vbar agrees to 1 meV), a mistake of 0.45 eV if mixed.

    python core_route.py --np 2          (finished mixed001 runs; bulk runs of ~1 min, cached)
"""
import argparse
import json
import os

import numpy as np

import strain_refs as S

C, Q, M, W = S.C, S.Q, S.M, S.W
HERE = os.path.dirname(os.path.abspath(__file__))
OFF = os.path.join(HERE, '..', 'results', 'dft_offsets.json')


def a_eq(X):
    for o in json.load(open(OFF)):
        for s in 'AB':
            if o[s] == X:
                return o['a_' + s]
    return json.load(open(os.path.join(W, 'contact001', X, 'bulk.json')))['a']           # films without a (110) run (AlSb)


def sites(wd, tag):
    from ase.io.cube import read_cube_data
    pot, at = read_cube_data(os.path.join(wd, tag + '.cube'))
    return Q.site_potentials(pot * Q.RY, at), at.positions[:, 2]


def bulk(X, ec, np_):
    """Ev - Vsite (mean of both sublattices) of the unstrained crystal at cutoff ec."""
    wd = os.path.join(W, 'strain_refs'); a = a_eq(X); tag = 'core_%s_%d_%d' % (X, ec, round(1e4 * a)); f = os.path.join(wd, tag + '.json')
    if os.path.exists(f):
        return json.load(open(f))
    cell = Q.tet_cell(X, a, a); nocc = sum(C.ZV[s] for s in cell[1]) // 2
    Q.run_pw(tag, Q.pw_input(tag, *cell, (8, 8, 6), ec, extra_sys=', nbnd=%d' % (nocc + 4)), np_, wd); Q.potential_cube(tag, wd)
    r = float(np.mean(C.gamma_top(wd, tag, nocc)[:3]) - sites(wd, tag)[0].mean())
    json.dump(r, open(f, 'w')); return r


def middle(v, first, n):
    """Mean over both sublattices in the middle three planes of a layer with an odd number of planes n (v: one value per plane)."""
    m = first + n // 2
    return float(0.5 * v[m] + 0.25 * (v[m - 1] + v[m + 1]))


def main(np_, na=9, nb=9):
    for tag, r in json.load(open(S.RES('mixed001'))).items():
        wd = os.path.join(W, 'mixed001', tag)
        if not os.path.exists(os.path.join(wd, 'relax.cube')):
            continue
        v, _ = sites(wd, 'relax'); v = v.reshape(-1, 2).mean(1)
        e = bulk(r['X'], M.ECUT, np_) + middle(v, na + 1, nb) - bulk('Si', M.ECUT, np_) - middle(v, 0, na)
        a = json.load(open(S.RES('mixed001'))); a[tag]['dEv_relaxed_film'] = e; json.dump(a, open(S.RES('mixed001'), 'w'), indent=1)
        print('%-14s Ev(X) - Ev(Si), relaxed film, core route: %+.3f eV' % (tag, e), flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(); p.add_argument('--np', type=int, default=2); main(p.parse_args().np)
