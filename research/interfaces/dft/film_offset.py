"""Valence-band step between two III-V films that share an atom (GaP|InP share P), without silicon and without a dipole layer.

A (001) stack of two such films is neutral: the plane between them belongs to both. Same potentials, cutoff and k-mesh as the mixed001 stacks, so
Ev(B) - Ev(A) from here can be compared with the difference of the two films on the same contact on silicon. If they agree, the contact shift does not depend on the film.

    planes:  X  a X a X a X  a | X  b X b X b X  b |      X: shared atom, 16 planes, one atom each (a, b: the atoms that differ)

Relaxed-film value (atom route, core_route.py): [Ev - Vsite] of the unstrained crystals + Vsite in the middle of each half.
In-plane lattice: silicon's (--apar si, as in the contact stacks) or the mean of both films (--apar mean, less strain).

    python film_offset.py                 (adds the volume strains of finished stacks to the results)
    python film_offset.py --A GaP --B InP --np 4 ; python film_offset.py --A AlSb --B InSb --apar mean --np 4
"""
import argparse
import json
import os
import xml.etree.ElementTree as ET

import numpy as np

import core_route as R

Q, M, W = R.Q, R.M, R.W
RES = os.path.join(R.HERE, '..', 'results', 'film_offset.json')
Q.SPECIES.setdefault('InSb', ('In', 'Sb')); Q.A_EXP.setdefault('InSb', 6.479)
Q.C12_C11.update(AlSb=0.5, InSb=0.5)                          # start value of the E(c) scan only
SMEAR = ", occupations='smearing', smearing='mv', degauss=0.002"
GAPLESS = ('InAs', 'InSb', 'GaSb', 'Ge')                            # no or hardly any PBE gap


def shared(A, B):
    """(shared atom, atom only in A, atom only in B)."""
    (a, x), (b, y) = Q.SPECIES[A], Q.SPECIES[B]
    assert (a == b) != (x == y), 'the films must share exactly one atom'
    return (x, a, b) if x == y else (a, x, y)


def height(X, apar, a_own, np_):
    """Cubic cell height of film X squeezed or stretched to apar: contact001's value on silicon's lattice, else an E(c) scan (a guess from elasticity left the
    AlSb and InSb halves 1.6 % off, which cost 15 relaxation steps)."""
    if apar == M.A_SI:
        return json.load(open(os.path.join(W, 'contact001', X, 'bulk.json')))['c']
    wd = os.path.join(W, 'film_offset', 'heights', '%s_%d' % (X, round(1e4 * apar))); os.makedirs(wd, exist_ok=True)
    return Q.scan_c(X, apar, wd, M.ECUT, np_, a_own)


def cell(A, B, apar, cA, cB, n=8):
    x, a, b = shared(A, B)
    sym = [x, a] * (n // 2) + [x, b] * (n // 2); d = [cA / 4] * n + [cB / 4] * n
    z = np.r_[0, np.cumsum(d)[:-1]]; H = float(np.sum(d)); s = apar / np.sqrt(2)
    return [[s, 0, 0], [0, s, 0], [0, 0, H]], sym, [(*Q.TET[i % 4], z[i] / H) for i in range(2 * n)]


def a_eq(X, np_):
    f = os.path.join(W, 'contact001', X, 'bulk.json')
    if os.path.exists(f):
        return json.load(open(f))['a']
    wd = os.path.join(W, 'contact001', X); os.makedirs(wd, exist_ok=True); return float(Q.scan_a(X, wd, M.ECUT, np_))


def ev_site(X, a, np_):
    """Ev - Vsite of the unstrained crystal; like core_route.bulk, with smearing for films without a gap."""
    wd = os.path.join(W, 'strain_refs'); tag = 'core_%s_%d_%d' % (X, M.ECUT, round(1e4 * a)); f = os.path.join(wd, tag + '.json')
    if not os.path.exists(f):
        c = Q.tet_cell(X, a, a); nocc = sum(R.C.ZV[s] for s in c[1]) // 2
        Q.run_pw(tag, Q.pw_input(tag, *c, (8, 8, 6), M.ECUT, extra_sys=', nbnd=%d' % (nocc + 4) + (SMEAR if X in GAPLESS else '')), np_, wd); Q.potential_cube(tag, wd)
        json.dump(top(gamma_levels(wd, tag)[nocc - 5:nocc + 2]) - float(R.sites(wd, tag)[0].mean()), open(f, 'w'))
    return json.load(open(f))


def gamma_levels(wd, tag):
    x = ET.parse(os.path.join(wd, 'tmp_' + tag, tag + '.save', 'data-file-schema.xml')).getroot()
    k = [k for k in x.iter('ks_energies') if np.allclose(np.array(k.find('k_point').text.split(), float), 0, atol=1e-8)][0]
    return np.array(k.find('eigenvalues').text.split(), float) * 2 * Q.RY


def top(e):
    """Threefold valence-band top among levels around the gap at Gamma: the three closest neighbouring levels (an s level may lie above or below them)."""
    e = np.sort(e); i = int(np.argmin(e[2:] - e[:-2])); return float(e[i:i + 3].mean())


def start_positions(wd, frac):
    """Positions to begin the relaxation from: those of the last step of a run that a container reset cut off (kept in sl_start.json), else the ideal ones."""
    out, st = os.path.join(wd, 'sl.out'), os.path.join(wd, 'sl_start.json')
    if not os.path.exists(os.path.join(wd, 'sl.done')):
        old = Q.last_positions(open(out).read(), len(frac)) if os.path.exists(out) else None
        if old and len(old) == len(frac) and all(len(q) == 3 for q in old):
            frac = old
        elif os.path.exists(st):
            frac = json.load(open(st))
        with open(st + '.new', 'w') as f:
            json.dump(frac, f)
        os.replace(st + '.new', st)
    return frac


def run(A, B, apar, np_):
    aA, aB = a_eq(A, np_), a_eq(B, np_); ap = M.A_SI if apar == 'si' else 0.5 * (aA + aB)
    tag = '%s_%s_%s' % (A, B, apar); wd = os.path.join(W, 'film_offset', tag); os.makedirs(wd, exist_ok=True)
    h = [height(X, ap, a, np_) for X, a in ((A, aA), (B, aB))]
    extra = SMEAR if {A, B} & set(GAPLESS) else ''
    c, sym, frac = cell(A, B, ap, *h)
    Q.run_pw('sl', Q.pw_input('sl', c, sym, start_positions(wd, frac), (8, 8, 1), M.ECUT, calc='relax', ions=True, extra_sys=extra), np_, wd); Q.potential_cube('sl', wd)
    v, _ = R.sites(wd, 'sl'); mid = lambda m: float(0.5 * v[m] + 0.25 * (v[m - 1] + v[m + 1]))          # noqa: E731
    e = ev_site(B, aB, np_) + mid(12) - ev_site(A, aA, np_) - mid(4)
    r = dict(A=A, B=B, apar=ap, a_A=aA, a_B=aB, dEv_relaxed_film=e, flat_A=float(v[2] - v[4]), flat_B=float(v[10] - v[12]))
    d = json.load(open(RES)) if os.path.exists(RES) else {}
    d[tag] = r; json.dump(d, open(RES, 'w'), indent=1); print('Ev(%s) - Ev(%s) = %+.3f eV, relaxed films, no spin-orbit (potential flat to %.3f / %.3f eV)' % (B, A, e, r['flat_A'], r['flat_B']))


def volume_strain(tag, r):
    """tr(eps) (as ln V/V0) in the middle of both halves of a finished stack, from its relaxed planes."""
    wd = os.path.join(W, 'film_offset', tag); t = open(os.path.join(wd, 'sl.in')).read().split('CELL_PARAMETERS')[1].splitlines(); H = float(t[3].split()[2])
    z = np.array([q[2] for q in Q.last_positions(open(os.path.join(wd, 'sl.out')).read(), 16)]) * H
    return [float(2 * np.log(r['apar'] / a) + np.log((z[m + 4] - z[m]) / a)) for a, m in ((r['a_A'], 2), (r['a_B'], 10))]


if __name__ == '__main__':
    p = argparse.ArgumentParser(); p.add_argument('--A'); p.add_argument('--B'); p.add_argument('--apar', choices=['si', 'mean'], default='si'); p.add_argument('--np', type=int, default=4)
    a = p.parse_args()
    if a.A:
        run(a.A, a.B, a.apar, a.np)
    d = json.load(open(RES))
    for k, r in d.items():                                    # volume strain of both films, for the correction in scripts/boron_films.py
        if 'tr_A' not in r and os.path.exists(os.path.join(W, 'film_offset', k, 'sl.done')):
            r['tr_A'], r['tr_B'] = volume_strain(k, r)
    json.dump(d, open(RES, 'w'), indent=1)
