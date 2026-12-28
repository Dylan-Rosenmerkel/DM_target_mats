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
Result 2026-12-23 (relaxed): -0.62 / 0.00 eV, difference 0.61 eV (point charges 0.73).
--wet InAs: the same film, but the mixed plane and the film's first plane are In and As, as they would be under InAs. An InAs film itself cannot be
done this way (11.5 % mismatch, no PBE gap); this tests whether the contact term survives the real contact atoms.

--wet BP: boron in the mixed plane, then P. Half a layer of boron is what Si(100) takes up in order (2x1) and fully active, so it is the contact a silicon lab can make;
boron is also silicon's shallowest group-III acceptor (45 meV; Al 69, Ga 73, In 155), so its contact level may be the shallowest.

    python qe_mixed001.py --X GaP --side III --np 4
    python qe_mixed001.py --X GaP --side III --wet InAs --np 4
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
K.ZV.update(P=5, Al=3, In=13, Sb=15, B=3)
Q.SPECIES.setdefault('AlSb', ('Al', 'Sb')); Q.A_EXP.setdefault('AlSb', 6.136)     # antimonide test film: same anion as GaInSb, but keeps a PBE gap
Q.SPECIES.setdefault('BP', ('B', 'P')); Q.MASS.setdefault('B', 10.81)

RES = os.path.join(HERE, '..', 'results', 'mixed001.json')
A_SI, ECUT, D_SI = C.A_SI, 60, C.A_SI / 4
K.BOND.update({('In', 'Si'): 2.51, ('As', 'In'): 2.62, ('As', 'Ga'): 2.47, ('As', 'Si'): 2.41, ('In', 'P'): 2.55, ('Ga', 'P'): 2.39, ('P', 'Si'): 2.32})   # A, relaxed GaP_InAs_III
K.BOND.update({('B', 'Si'): 2.12, ('B', 'P'): 2.18, ('Al', 'Si'): 2.44, ('Al', 'P'): 2.38})     # start values; boron: they give the relaxed plane spacings of GaP_BP_III (true bonds 2.09)
EPS = dict(Si=11.7, GaP=11.1, AlP=9.8, InAs=15.2, GaAs=12.9, AlSb=12.0, GaSb=15.7, InSb=16.8, InP=12.5)   # static, experiment

SMEAR = ", occupations='smearing', smearing='mv', degauss=0.005"


def planes(X, side, na, nb, wet=None, sub=False, start=None, half=False, ns=1, after=None):
    """sub: the foreign atoms of the mixed plane sit one plane deeper in the silicon (Si | Si/B | Si | P ...).
    start: the first cation plane of the film belongs to this material (GaP under InP: ... Si/Ga | P | Ga | P | In | P ...); half: only every second atom of it.
    ns: so many cation planes of it, with its own anions between them (ns = 2, GaP under InAs: ... Si/Ga | P | Ga | P | Ga | As | In ...), a thin spacer that fits silicon.
    after: the anion plane right after those belongs to this material (InAs under InP: ... Ga | As | In | P ...): the neighbours of an InAs film, the valence top of InP."""
    pick = (lambda m: Q.SPECIES[m]) if side == 'III' else (lambda m: Q.SPECIES[m][::-1])          # noqa: E731
    (second, first), (mix, touch) = pick(X), pick(wet or X)
    film = [(first, first) if i % 2 == 0 else (second, second) for i in range(nb)]; film[0] = film[-1] = (touch, touch)
    if start:
        assert nb > 4 * ns and not (half and ns > 1)
        for i in range(1, 2 * ns):
            film[i] = film[-1 - i] = (pick(start)[i % 2 == 0],) * 2
        if half:
            film[1] = film[-2] = (pick(start)[0], second)
        if after:
            film[2 * ns] = film[-1 - 2 * ns] = (pick(after)[1],) * 2
    pl = [('Si', 'Si')] * na + [('Si', mix)] + film + [('Si', mix)]
    if sub:
        pl[na - 1], pl[na], pl[-1], pl[0] = pl[na], pl[na - 1], pl[0], pl[-1]
    return pl


def cell(X, side, c_x, na=9, nb=9, wet=None, sub=False, start=None, half=False, ns=1, after=None):
    """a x a, two atoms per plane; na and nb odd, na + nb + 2 a multiple of 4. Both interfaces are the same."""
    pl = planes(X, side, na, nb, wet, sub, start, half, ns, after)
    assert na % 2 and nb % 2 and len(pl) % 4 == 0
    d = [D_SI] * na + [0.5 * (D_SI + c_x / 4)] + [c_x / 4] * (nb - 1) + [0.5 * (D_SI + c_x / 4), D_SI]
    if wet:                                                  # contact spacings from bond lengths, averaged over the bonds between two planes
        h = lambda i: float(np.mean([K.spacing(p, q) for p in pl[i] for q in pl[(i + 1) % len(pl)]]))          # noqa: E731
        sp = tuple(i for k in range(2, 2 * ns + 1 + bool(after)) for i in (na + k, na + nb - k)) if start else ()
        for i in (na - 1, na, na + 1, na + nb - 1, na + nb, na + nb + 1) + (na - 2, 0) * sub + sp:
            d[i] = h(i)
    z, H = np.concatenate([[0], np.cumsum(d)[:-1]]), float(np.sum(d))
    sym, frac = [], []
    for i, q in enumerate(pl):
        for s, (x, y) in zip(q, C.SITES[i % 4]):
            sym.append(s); frac.append((x, y, z[i] / H))
    return C.lattice(H), sym, frac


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


def run(X, side, np_, na=9, nb=9, wet=None, sub=False, rows=False, start=None, half=False, after=None, ns=1):
    tag = '_'.join([X] + [wet] * bool(wet) + [side] + ['sub'] * sub + ['2x1'] * rows + ['on' + str(start) + str(ns) * (ns > 1)] * bool(start) + ['half'] * half + ['after' + str(after)] * bool(after) + ['nb%d' % nb] * (nb != 9)); C.use_2x1() if rows else None; wd = os.path.join(str(paths.WORK), 'interfaces', 'mixed001', tag); os.makedirs(wd, exist_ok=True)
    b = K.bulk(X, np_); c, sym, frac = cell(X, side, b['c'], na, nb, wet, sub, start, half, ns, after); s, r = C.reference('Si', ECUT, np_), []
    for f, v, H, g in C.slab(tag, wd, c, sym, frac, ECUT, sum(C.ZV[x] for x in sym) // 2, np_):
        q = step(v, H, f, na, nb, b['c']); r.append(dict(gap=g, dEv_av=q['step'] + b['Ev_av'] - s['av'], **q))
    a = json.load(open(RES)) if os.path.exists(RES) else {}
    a[tag] = dict(X=X, side=side, wet=wet, sub=sub, rows=rows, start=start, half=half, after=after, ns=ns, nb=nb, smear=bool(C.SMEAR), nat=len(sym), tr_eps=b['tr_eps'], ideal=ideal(X, side), rigid=r[0], relaxed=r[1])
    json.dump(a, open(RES, 'w'), indent=1); print(a[tag])


def best(r):
    return r.get('strain', r['relaxed'])['dEv_av']


def summary():
    a = json.load(open(RES))
    print('| film | contact | Ev(X) - Ev(Si) before spin-orbit (eV), rigid / relaxed / corrected for leftover strain (strain_refs.py) | point-charge shift against (110) | stack gap |\n|---|---|---|---|---|')
    for r in a.values():
        print('| %s | group-%s | %+.2f / %+.2f / %s | %+.2f | %.2f |' % (r['X'] + (' (%s at the contact%s)' % (r['wet'], ', buried' * bool(r.get('sub')) + ', 2x1 rows' * bool(r.get('rows'))) if r.get('wet') else ''), r['side'], r['rigid']['dEv_av'], r['relaxed']['dEv_av'], '%+.2f' % r['strain']['dEv_av'] if 'strain' in r else 'to do', r['ideal'], r['relaxed']['gap']))
    for X in sorted({k.rsplit('_', 1)[0] for k in a}):
        if X + '_III' in a and X + '_V' in a:
            v = [[best(a[X + '_' + s]) if k == 'relaxed' else a[X + '_' + s][k]['dEv_av'] for s in ('III', 'V')] for k in ('rigid', 'relaxed')]
            print('%s: V minus III %.2f / %.2f eV (point charges %.2f); mean = estimate of the (110) value %+.2f / %+.2f eV' % (X, *[q[1] - q[0] for q in v], 2 * a[X + '_V']['ideal'], *[sum(q) / 2 for q in v]))


FILMS = {'InAs': (0.415, 0.07, 15.2, 6.058), 'InAs0.8Sb0.2': (0.30, 0.19, 15.5, 6.14), 'InAs0.7Sb0.3': (0.25, 0.25, 15.7, 6.18), 'InSb': (0.235, 0.66, 16.8, 6.479)}


def transfer(goal=1.39e-5):
    """Contact term measured on GaP carried over to larger films with 1/(eps a); a between silicon's and the film's own lattice.
    FILMS: gap, Ev(X) - Ev(Si) through (110) (+-0.1), eps, a. T: where hole emission across Ec(X) - Ev(Si) meets the dark goal (holes/pixel/day)."""
    from scipy.optimize import brentq
    sys.path.insert(0, os.path.join(HERE, '..', 'ifx')); import lowT
    a = json.load(open(RES)); half = 0.5 * (best(a['GaP_V']) - best(a['GaP_III']))
    print('\nindium contact, contact term %.3f eV on GaP\n| film | gap | Ev through (110) | shift | Ev(X) - Ev(Si) | Ec(X) - Ev(Si) | T max of the contact (K) |\n|---|---|---|---|---|---|---|' % half)
    for X, (eg, dv, eps, al) in FILMS.items():
        s = half * (EPS['Si'] + EPS['GaP']) / (EPS['Si'] + eps); r = [-s, -s * A_SI / al]; e = [eg + dv + q for q in r]
        T = [brentq(lambda t: lowT.phi_min(t, goal) - min(q, eg), 3, 300) for q in e]
        print('| %s | %.2f | %+.2f | %.2f to %.2f | %+.2f to %+.2f | %.2f to %.2f | %.0f to %.0f |' % (X, eg, dv, *r, dv + r[0], dv + r[1], *e, *T))


if __name__ == '__main__':
    q = argparse.ArgumentParser(); q.add_argument('--X', default='GaP'); q.add_argument('--side', choices=['III', 'V']); q.add_argument('--np', type=int, default=4)
    q.add_argument('--na', type=int, default=9); q.add_argument('--nb', type=int, default=9); q.add_argument('--wet'); q.add_argument('--sub', action='store_true', help='foreign atoms one plane deeper in the silicon'); q.add_argument('--min-gap', type=float, default=C.MINGAP, help='eV, smallest gap of the start structure that is still relaxed'); q.add_argument('--smear', action='store_true', help='no PBE gap: relax with 5 mRy smearing, for total energies'); q.add_argument('--rows', action='store_true', help='2x1 order in the mixed plane'); q.add_argument('--start', help='material whose cation fills the first cation plane of the film'); q.add_argument('--half', action='store_true', help='only every second atom of that plane'); q.add_argument('--ns', type=int, default=1, help='cation planes of the --start material'); q.add_argument('--after', help='material whose anion fills the plane after that'); q.add_argument('--summary', action='store_true')
    a = q.parse_args(); C.MINGAP = a.min_gap; C.SMEAR = SMEAR if a.smear else ''
    (summary(), transfer()) if a.summary else run(a.X, a.side, a.np, a.na, a.nb, a.wet, a.sub, a.rows, a.start, a.half, a.after, a.ns)
