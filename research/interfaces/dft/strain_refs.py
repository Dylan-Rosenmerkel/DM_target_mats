"""Correct a contact line-up for the strain left in its two layers after relaxation at fixed cell height.

A line-up reads  Ev(X) = [Ev - Vbar] of bulk X + potential in the middle of the X layer.  The bulk number belongs to one plane spacing. If the start height of the
cell was off, both layers end up stretched, and Vbar moves by several eV per unit strain. This script measures the relaxed spacing in the middle of
each layer, recomputes both bulk numbers there, and corrects the line-up. What remains is the true strain shift of Ev, ~1-2 eV x (tr eps_X - tr eps_Si).

    python strain_refs.py --np 2          (every finished run of mixed001 and dipole001; bulk runs of ~1 min, cached)
"""
import argparse
import json
import os
import re

import numpy as np

import qe_mixed001 as M

C, K, Q, W = M.C, M.K, M.Q, os.path.join(str(M.paths.WORK), 'interfaces')
RES = lambda kind: os.path.join(M.HERE, '..', 'results', kind + '.json')          # noqa: E731


def per_plane(name):
    """Atoms per plane of a finished stack."""
    return 3 if '_3x1' in name else 2


def spacings(wd):
    """Mean spacing of the planes in the middle of the silicon and film layers (A). Middle = the planes at least 2 away from a contact."""
    inp = open(os.path.join(wd, 'relax.in')).read(); m = re.search(r'CELL_PARAMETERS.*\n(?:.+\n){2}\s*\S+\s+\S+\s+(\S+)', inp); H = float(m.group(1))
    nat = int(re.search(r'nat\s*=\s*(\d+)', inp).group(1)); frac = Q.last_positions(open(os.path.join(wd, 'relax.out')).read(), nat)
    z = np.array([p[2] for p in frac]).reshape(-1, per_plane(os.path.basename(wd))).mean(1) * H
    return z, H


def middle(z, first, n):
    q = z[first + 2:first + n - 2]
    return float((q[-1] - q[0]) / (len(q) - 1))


def bulk_ev(X, d, ec, np_):
    """Mean of the three top valence states minus the mean potential, bulk X on silicon's in-plane lattice with plane spacing d."""
    wd = os.path.join(W, 'strain_refs'); os.makedirs(wd, exist_ok=True); tag = '%s_%d_%d' % (X, ec, round(1e4 * d)); f = os.path.join(wd, tag + '.json')
    if os.path.exists(f):
        return json.load(open(f))
    cell = Q.tet_cell(X, C.A_SI, 4 * d); nocc = sum(C.ZV[s] for s in cell[1]) // 2
    Q.run_pw(tag, Q.pw_input(tag, *cell, (8, 8, 6), ec, extra_sys=(', nbnd=%d' % (nocc + 4)) + (", occupations='smearing', smearing='gauss', degauss=0.001" if X == 'Ge' else '')), np_, wd)
    t = C.gamma_top(wd, tag, nocc); r = float(np.mean(t[:3])) - float(Q.potential_cube(tag, wd)[0].mean())
    json.dump(r, open(f, 'w')); return r


def main(np_):
    for kind in ('mixed001', 'dipole001'):
        a = json.load(open(RES(kind)))
        for tag, r in a.items():
            wd = os.path.join(W, kind, tag)
            if r['X'] == 'Si' or not os.path.exists(os.path.join(wd, 'relax.done')):
                continue
            z, H = spacings(wd); n = len(z)
            na, nb = (9, 9) if kind == 'mixed001' else (9, 7)
            first = na + 1 if kind == 'mixed001' else na + 2
            ds, dx = middle(z, 0, na), middle(z, first, nb); ec = M.ECUT if kind == 'mixed001' else C.ecut(['Si', r['X'], r['p'], r['n']])
            d0 = json.load(open(os.path.join(W, 'contact001', r['X'], 'bulk.json')))['c'] / 4 if kind == 'mixed001' else C.D[r['X']]
            corr = [bulk_ev(r['X'], dx, ec, np_) - bulk_ev(r['X'], d0, ec, np_), bulk_ev('Si', ds, ec, np_) - bulk_ev('Si', C.D['Si'], ec, np_)]
            r['strain'] = dict(d_Si=ds, d_X=dx, eps_Si=ds / C.D['Si'] - 1, eps_X=dx / d0 - 1, corr=corr[0] - corr[1], dEv_av=r['relaxed']['dEv_av'] + corr[0] - corr[1])
            print('%-14s n=%d  strain along z: Si %+.4f, film %+.4f; correction %+.3f (film %+.3f, Si %+.3f); Ev(X) - Ev(Si) %+.3f -> %+.3f eV' % (
                tag, n, r['strain']['eps_Si'], r['strain']['eps_X'], corr[0] - corr[1], *corr, r['relaxed']['dEv_av'], r['strain']['dEv_av']), flush=True)
        b = json.load(open(RES(kind)))                       # the queue may have added results meanwhile
        for tag, r in a.items():
            if 'strain' in r:
                b[tag]['strain'] = r['strain']
        json.dump(b, open(RES(kind), 'w'), indent=1)


if __name__ == '__main__':
    q = argparse.ArgumentParser(); q.add_argument('--np', type=int, default=2); main(q.parse_args().np)
