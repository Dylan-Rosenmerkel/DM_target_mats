"""Total energies of contacts with the same atoms in a different arrangement (checkerboard / 2x1 rows / boron one plane deeper), on dense k-meshes.

The relaxations use two special k-points. That is enough for forces and line-ups, not for comparing cells of different shape: in bulk silicon the a x a mesh lies 28 meV per
atom too high and the 2x1 mesh 54 meV too low, a false 3.3 eV per 40 atoms. With 4x4 and 3x6 (shifted) the two agree to 3 meV per atom in silicon and 2 in GaP.
One SCF per structure at its relaxed positions. The leftover strain of the fixed cell height is removed with 1/2 C11 V eps^2 (C11 ~ 0.92 eV/A^3).

    python order_energy.py --np 4 GaP_BP_III GaP_BP_III_2x1 GaP_BP_III_sub
"""
import argparse
import json
import os

import strain_refs as S

C, M, Q = S.C, S.M, S.Q
RES = os.path.join(M.HERE, '..', 'results', 'order_energy.json')
MESH = {False: (4, 4, 1, 1, 1, 0), True: (3, 6, 1, 1, 1, 0)}


def strain_energy(r, V):
    """Elastic energy (eV) of the leftover strain; r = 'strain' entry of mixed001.json, V = cell volume (A^3), half silicon, half film."""
    return 0.5 * 0.92 * V * 0.5 * (r['eps_Si']**2 + r['eps_X']**2)


def main(tags, np_):
    base = C.SITES, C.KSCF, C.KRELAX, C.AB; d = json.load(open(RES)) if os.path.exists(RES) else {}
    for tag in tags:
        if tag in d:
            continue
        C.SITES, C.KSCF, C.KRELAX, C.AB = base; rows = tag.endswith('_2x1'); r = json.load(open(S.RES('mixed001')))[tag]
        C.SMEAR = M.SMEAR if r.get('smear') else ''
        if rows:
            C.use_2x1()
        wd = os.path.join(S.W, 'mixed001', tag); txt = open(os.path.join(wd, 'relax.in')).read(); H = S.spacings(wd)[1]; nat = r['nat']
        sym = [q.split()[0] for q in txt.split('ATOMIC_POSITIONS')[1].split('\n')[1:1 + nat]]; frac = Q.last_positions(open(os.path.join(wd, 'relax.out')).read(), nat)
        c = C.lattice(H); E = Q.energy(C.pw('dense', 'dense', wd, np_, c, sym, frac, MESH[rows], M.ECUT)); V = c[0][0] * c[1][1] * H
        d[tag] = dict(E=E, strain=strain_energy(r['strain'], V), atoms={s: sym.count(s) for s in sorted(set(sym))}); json.dump(d, open(RES, 'w'), indent=1)
    show(d)


def show(d):
    """Structures with the same atoms, each group against its first member."""
    first = {}
    for t, r in d.items():
        f = first.setdefault(json.dumps(r['atoms'], sort_keys=True), t); a = d[f]
        if t != f:
            print('%-16s E - E(%s) %+.2f eV per cell, without the leftover strain %+.2f eV; the moved plane holds 2 foreign atoms' % (t, f, r['E'] - a['E'], r['E'] - r['strain'] - a['E'] + a['strain']))


if __name__ == '__main__':
    p = argparse.ArgumentParser(); p.add_argument('tags', nargs='+'); p.add_argument('--np', type=int, default=4); a = p.parse_args(); main(a.tags, a.np)
