"""III-V films on Si(001) through the two NEUTRAL contacts nature offers: one half-mixed plane, no foreign atoms.

A flat III-V|Si(001) contact is charged (Si-P bonds hold 2.25 electrons, Si-Ga bonds 1.75). One mixed plane repairs it, in two ways:

    group-III contact:   ... Si Si (Si+Ga) | P Ga P ...        half of the last silicon plane replaced by the group-III atom
    group-V contact:     ... Si Si (Si+P)  | Ga P Ga ...       half of it replaced by the group-V atom

Count one charge unit per atom (P, As: +1 against Si; Ga, In: -1). After the mixed plane the field alternates between +1/2 and -1/2 unit and averages to
zero, but the mean potential in the film sits 1/4 of a full Al-P dipole (D = 1.38 eV at eps = 12, qe_dipole001.ideal_step) below or above silicon's.
So the two contacts differ by D/2 ~ 0.6-0.7 eV around the value for the non-polar (110) face; the group-III contact moves the film's bands DOWN, the
group-V contact UP. Known from experiment for GaAs/Ge/GaAs(001) and ZnSe/GaAs(001) ('microscopic capacitors', Biasiol et al., PRL 69, 1283 (1992)).

Use: InAs lies +0.07 eV above silicon through the (110) face and must come down by ~0.10 eV. GaP matches silicon's lattice and has a real PBE gap, so it
measures the contact term cleanly; the term transfers to InAs and InAsSb with 1/(eps a).

    python qe_mixed001.py --X GaP --side III --np 4
    python qe_mixed001.py --summary
"""
import argparse
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import qe_dipole001 as C                                     # noqa: E402
import qe_contact001 as K                                    # noqa: E402  (strained bulk film)
Q, paths = C.Q, C.paths
K.ZV.update(P=5, Al=3, In=13, Sb=15)

RES = os.path.join(HERE, '..', 'results', 'mixed001.json')
A_SI, ECUT, D_SI = C.A_SI, 60, C.A_SI / 4
EPS = dict(Si=11.7, GaP=11.1, AlP=9.8, InAs=15.2, GaAs=12.9)   # static, experiment


def planes(X, side, na, nb):
    three, five = Q.SPECIES[X]
    mix, first, second = (three, five, three) if side == 'III' else (five, three, five)
    return [('Si', 'Si')] * na + [('Si', mix)] + [(first, first) if i % 2 == 0 else (second, second) for i in range(nb)] + [('Si', mix)]


def cell(X, side, c_x, na=9, nb=9):
    """a x a, two atoms per plane; na and nb odd, na + nb + 2 a multiple of 4. Both interfaces are the same."""
    pl = planes(X, side, na, nb)
    assert na % 2 and nb % 2 and len(pl) % 4 == 0
    d = [D_SI] * na + [0.5 * (D_SI + c_x / 4)] + [c_x / 4] * (nb - 1) + [0.5 * (D_SI + c_x / 4), D_SI]
    z, H = np.concatenate([[0], np.cumsum(d)[:-1]]), float(np.sum(d))
    sym, frac = [], []
    for i, q in enumerate(pl):
        for s, (x, y) in zip(q, C.SITES[i % 4]):
            sym.append(s); frac.append((x, y, z[i] / H))
    return [[A_SI, 0, 0], [0, A_SI, 0], [0, 0, H]], sym, frac


def ideal(X, side):
    """Classical shift of the film's bands against the (110) value (eV), quarter of a full dipole."""
    s = 0.25 * C.ideal_step(2, eps=0.5 * (EPS['Si'] + EPS[X]))
    return -s if side == 'III' else s


def step(v, Lz, frac, na, nb, c_x):
    vm = Q.macro_average(v, Lz, [D_SI, c_x / 2]); z = np.arange(len(vm)) * Lz / len(vm)
    zp = np.array([p[2] for p in frac]).reshape(-1, 2).mean(axis=1) * Lz
    m = {}
    for k, q in (('Si', zp[:na]), ('X', zp[na + 1:na + 1 + nb])):
        w = np.abs(z - 0.5 * (q.min() + q.max())) < 1.4; m[k], m['flat_' + k] = float(vm[w].mean()), float(np.ptp(vm[w]))
    return dict(step=m['X'] - m['Si'], flat_Si=m['flat_Si'], flat_X=m['flat_X'])


def run(X, side, np_, na=9, nb=9):
    tag = X + '_' + side; wd = os.path.join(str(paths.WORK), 'interfaces', 'mixed001', tag); os.makedirs(wd, exist_ok=True)
    b = K.bulk(X, np_); c, sym, frac0 = cell(X, side, b['c'], na, nb); frac = frac0
    nocc = sum(C.ZV[s] for s in sym) // 2; bands = ', nbnd=%d' % (nocc + 4)
    Q.run_pw('first', Q.pw_input('first', c, sym, frac, C.KSCF, ECUT, extra_sys=bands), np_, wd)
    vb, cb = Q.edges(wd, 'first', nocc); print('gap before relaxation: %.3f eV' % (cb - vb), flush=True)
    if cb - vb < 0.03:
        print('no gap: fixed occupations are not valid for %s' % tag); sys.exit(3)
    out = os.path.join(wd, 'relax.out')
    if not os.path.exists(os.path.join(wd, 'relax.done')) and os.path.exists(out):       # container reset: go on from the last step
        frac = Q.last_positions(open(out).read(), len(sym)) or frac
    Q.FTHR, Q.NK = '1d-3', 2
    Q.run_pw('relax', Q.pw_input('relax', c, sym, frac, C.KRELAX, ECUT, calc='relax', ions=True), np_, wd)
    Q.NK = None; frac = Q.last_positions(open(out).read(), len(sym))
    Q.run_pw('scf', Q.pw_input('scf', c, sym, frac, C.KSCF, ECUT, extra_sys=bands), np_, wd)
    s = C.reference('Si', ECUT, np_); r = {}
    for t, f in (('first', frac0), ('scf', frac)):
        vb, cb = Q.edges(wd, t, nocc); pot, L = Q.potential_cube(t, wd)
        q = step(pot.mean(axis=(0, 1)), L[2], f, na, nb, b['c']); r[t] = dict(gap=float(cb - vb), dEv_av=q['step'] + b['Ev_av'] - s['av'], **q)
    a = json.load(open(RES)) if os.path.exists(RES) else {}
    a[tag] = dict(X=X, side=side, nat=len(sym), tr_eps=b['tr_eps'], ideal=ideal(X, side), rigid=r['first'], relaxed=r['scf'])
    json.dump(a, open(RES, 'w'), indent=1); print(a[tag])


def summary():
    a = json.load(open(RES))
    print('| film | contact | Ev(X) - Ev(Si) before spin-orbit (eV), rigid / relaxed | point-charge shift against (110) | stack gap |\n|---|---|---|---|---|')
    for r in a.values():
        print('| %s | group-%s | %+.2f / %+.2f | %+.2f | %.2f |' % (r['X'], r['side'], r['rigid']['dEv_av'], r['relaxed']['dEv_av'], r['ideal'], r['relaxed']['gap']))
    for X in sorted({r['X'] for r in a.values()}):
        if X + '_III' in a and X + '_V' in a:
            v = [[a[X + '_' + s][k]['dEv_av'] for s in ('III', 'V')] for k in ('rigid', 'relaxed')]
            print('%s: V minus III %.2f / %.2f eV (point charges %.2f); mean = estimate of the (110) value %+.2f / %+.2f eV' % (X, *[q[1] - q[0] for q in v], 2 * a[X + '_V']['ideal'], *[sum(q) / 2 for q in v]))


if __name__ == '__main__':
    q = argparse.ArgumentParser(); q.add_argument('--X', default='GaP'); q.add_argument('--side', choices=['III', 'V']); q.add_argument('--np', type=int, default=4)
    q.add_argument('--na', type=int, default=9); q.add_argument('--nb', type=int, default=9); q.add_argument('--summary', action='store_true')
    a = q.parse_args()
    summary() if a.summary else run(a.X, a.side, a.np, a.na, a.nb)
