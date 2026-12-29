"""Atomic dipole layers at Si(001) interfaces: move the band line-up by chemistry, not by a field.

Problem. Most good narrow-gap absorbers fail on silicon for one reason: their valence band lies above silicon's, so holes stay in them. A doping
dipole (two doped sheets some nm apart) cannot repair that: the step stays, and at fields silicon survives no hole tunnels through (README, 3e).

Idea. Put the two charged sheets on NEIGHBOURING atomic planes: acceptor atoms (Al, Ga: one electron short) in the last silicon plane and donor
atoms (P, As: one too many) in the first plane of the film. The electrons pair up in the Al-P bonds, so there are no free carriers. The potential jumps by
    D = e sigma d / (eps0 eps)       (sigma = coverage x 6.7e14 per cm2, d = 0.137 nm, eps ~ 12)   ~ 1.4 eV x coverage
over 0.14 nm, thin enough to be transparent to holes. The film's bands move DOWN with the acceptor plane on the silicon side ('pn'), UP in the reverse
order ('np'). Known from experiment for Si-P-Al-Si and Ge-Ga-As-Ge (0.3-0.5 eV; Margaritondo's and Franciosi's groups, 1991-92).

Cell: a x a (two atoms per plane), half or full coverage, both interfaces of the stack equivalent (no net field). Si on both sides measures D itself.
    Ev(X) - Ev(Si) = Vmacro_X + [Ev_av - Vbar]_X - Vmacro_Si - [Ev - Vbar]_Si

    python qe_dipole001.py --X Ge --p Al --n P --cov 1 --np 4      cov = atoms per plane of 2 (0: no dipole; 1: half; 2: full)
    python qe_dipole001.py --summary
"""
import argparse
import glob
import json
import os
import shutil
import sys
import xml.etree.ElementTree as ET

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '..', '..', '..', 'src'))
import qe_offset as Q                                        # noqa: E402
from dmtargets import paths                                  # noqa: E402

RES = os.path.join(HERE, '..', 'results', 'dipole001.json')
A_SI = 5.469                                                 # A, PBE
D = dict(Si=A_SI / 4, Ge=1.480)                              # plane spacing; Ge strained to Si (start value of sige_well.py)
ZV = dict(Si=4, Ge=14, Al=3, P=5, Ga=13, As=15, B=3, In=13, Sb=15)
VAL = dict(Si=4, Ge=4, Al=3, B=3, Ga=3, In=3, P=5, As=5, Sb=5)
SITES = [((0, 0), (.5, .5)), ((.25, .25), (.75, .75)), ((0, .5), (.5, 0)), ((.25, .75), (.75, .25))]    # diamond (001) planes, a x a
DSO = dict(Si=0.044, Ge=0.296)
KSCF, KRELAX = (3, 3, 1), (2, 2, 1, 1, 1, 0)                 # bands / density. Two shifted points against 4x4x1 on Si|Al-P: step -0.675 / -0.684 eV, forces within 8e-4 Ry/bohr
MINGAP = 0.03                                                # eV; below it fixed occupations are unsafe (runs may lower it when relaxation is known to open the gap)
SMEAR = ''                                                   # set to a smearing string for contacts without a PBE gap: positions and energies are fine, line-ups then include charge that flowed
FINE = ''                                                    # '_fine': results with a 3x3x1 shifted grid in the a x a cell are kept under their own name
PER = 2                                                      # atoms per plane
AB = None                                                    # in-plane cell edges; None: a x a. use_2x1() switches cell, sites and k-points together


def use_2x1():
    """Same area and atom count, atoms of a mixed plane in rows (2x1) instead of a checkerboard. Edges along [110]: 2 a/sqrt2 x a/sqrt2.
    At one contact each film atom then has two equal neighbours in the mixed plane, at the other one of each kind; vice versa for the silicon below."""
    global SITES, KSCF, KRELAX, AB
    AB = (A_SI * 2**0.5, A_SI / 2**0.5); KSCF, KRELAX = (2, 4, 1), (2, 3, 1, 1, 1, 0)
    SITES = [((x / 2, y), (x / 2 + .5, y)) for x, y in Q.TET]


def use_3x1():
    """Three atoms per plane in rows, 3 a/sqrt2 x a/sqrt2: coverages 1/3 and 2/3 (--cov counts atoms per plane of 3)."""
    global SITES, KSCF, KRELAX, AB, PER, MINGAP                # 1x3x1 shifted points are too few: germanium's step was off by 0.05 eV (coverage_check.py)
    AB = (A_SI * 3 / 2**0.5, A_SI / 2**0.5); KSCF, KRELAX, PER, MINGAP = (2, 4, 1), (2, 4, 1, 1, 1, 0), 3, -0.1      # relaxation opens the gap of these stacks by 0.03 to 0.07 eV
    SITES = [tuple(((x + i) / 3, y) for i in range(3)) for x, y in Q.TET]


def lattice(H):
    a, b = AB or (A_SI, A_SI); return [[a, 0, 0], [0, b, 0], [0, 0, H]]


def ecut(sp):
    return 60 if set(sp) & {'Ge', 'Ga', 'As', 'In', 'Sb'} else 45


def planes(X, p, n, cov, order='pn', na=11, nb=9):
    """List of planes, each a pair of atoms. Stack: A = Si (na planes), sheet, sheet, X (nb planes), mirrored sheets."""
    s1, s2 = (p, n) if order == 'pn' else (n, p)
    sheet = lambda host, x: tuple(x if i < cov else host for i in range(PER))      # noqa: E731
    a, b = [('Si',) * PER] * na, [(X,) * PER] * nb
    return a + [sheet('Si', s1), sheet(X, s2)] + b + [sheet(X, s2), sheet('Si', s1)]


def cell(X, p, n, cov, order='pn', na=11, nb=9):
    pl = planes(X, p, n, cov, order, na, nb)
    assert len(pl) % 4 == 0
    host = ['Si'] * (na + 1) + [X] * (nb + 2) + ['Si']
    d = [0.5 * (D[a] + D[b]) for a, b in zip(host, host[1:] + host[:1])]
    z, H = np.concatenate([[0], np.cumsum(d)[:-1]]), float(np.sum(d))
    sym, frac = [], []
    for i, q in enumerate(pl):
        for s, (x, y) in zip(q, SITES[i % 4]):
            sym.append(s); frac.append((x, y, z[i] / H))
    return lattice(H), sym, frac, host


def ideal_step(cov, eps=12.0):
    """Classical estimate of |D| (eV)."""
    return 180.95 * cov / A_SI**2 * (A_SI / 4) / eps


def gamma_top(wd, tag, nocc):
    x = ET.parse(os.path.join(wd, f'tmp_{tag}', f'{tag}.save', 'data-file-schema.xml')).getroot()
    ks = [k for k in x.iter('ks_energies') if np.allclose(np.array(k.find('k_point').text.split(), float), 0, atol=1e-8)][0]
    return np.array(ks.find('eigenvalues').text.split(), float)[nocc - 3:nocc + 1] * 2 * Q.RY


def reference(X, ec, np_):
    """Bulk X strained to Si: [Ev_av - Vbar] (mean of the three top valence bands at Gamma) and [Ev_top - Vbar]."""
    wd = os.path.join(str(paths.WORK), 'interfaces', 'dipole001', 'bulk_%s_%d' % (X, ec)); os.makedirs(wd, exist_ok=True)
    c, s, f = Q.tet_cell(X, A_SI, 4 * D[X]); nocc = sum(ZV[i] for i in s) // 2
    Q.run_pw('ref', Q.pw_input('ref', c, s, f, (8, 8, 6), ec, extra_sys=", nbnd=%d, occupations='smearing', smearing='gauss', degauss=0.001" % (nocc + 4)), np_, wd)
    t = gamma_top(wd, 'ref', nocc); V = float(Q.potential_cube('ref', wd)[0].mean())
    return dict(av=float(t[:3].mean()) - V, top=float(t[2]) - V)


def name(X, p, n, cov, order):
    return (X if not cov else '%s_%s%s%d_%s' % (X, p, n, cov, order)) + ('_3x1' if PER == 3 else '_2x1' if AB else '') + FINE


def pw(tag, prefix, wd, np_, *a, calc='scf', start=None, **k):
    """pw.x with two k-points in two pools (bands: one pool per rank); start = prefix whose density to begin from."""
    k['extra_sys'] = k.get('extra_sys', '') + SMEAR
    txt = Q.pw_input(prefix, *a, calc=calc, **k).replace('conv_thr=1d-9', 'conv_thr=1d-8')
    d = lambda q: os.path.join(wd, 'tmp_' + q, q + '.save')  # noqa: E731
    if start and not os.path.exists(os.path.join(wd, tag + '.done')):
        os.makedirs(d(prefix), exist_ok=True); new = os.path.join(d(prefix), 'charge-density.dat')
        if not os.path.exists(new):
            shutil.copy(os.path.join(d(start), 'charge-density.dat'), new)
        txt = txt.replace('&electrons\n', "&electrons\n  startingpot='file',\n")
    Q.NK = None if calc == 'nscf' else 2
    o = Q.run_pw(tag, txt, np_, wd); Q.NK = None
    for f in glob.glob(os.path.join(d(prefix), 'wfc*')) + glob.glob(os.path.join(wd, 'tmp_' + prefix, prefix + '.wfc*')):
        os.remove(f)
    return o


def gap(prefix, wd, np_, c, sym, frac, ec, nocc):
    """Smallest gap on 3x3x1 (with Gamma) in the density of a finished run; its potential must have been read before."""
    if not os.path.exists(os.path.join(wd, 'gap_%s.json' % prefix)):
        pw('gap_' + prefix, prefix, wd, np_, c, sym, frac, KSCF, ec, calc='nscf', extra_sys=', nbnd=%d' % (nocc + 4))
        vb, cb = Q.edges(wd, prefix, nocc); json.dump(float(cb - vb), open(os.path.join(wd, 'gap_%s.json' % prefix), 'w'))
    return json.load(open(os.path.join(wd, 'gap_%s.json' % prefix)))


def slab(tag, wd, c, sym, frac, ec, nocc, np_):
    """SCF at the ideal positions, gap check (exit 3), relaxation. Returns [(positions, potential along z in eV, height, gap)] before and after."""
    pw('first', 'first', wd, np_, c, sym, frac, KRELAX, ec); V, L = Q.potential_cube('first', wd); g = gap('first', wd, np_, c, sym, frac, ec, nocc)
    res = [(frac, V.mean(axis=(0, 1)), L[2], g)]; print('gap before relaxation: %.3f eV' % g, flush=True)
    if g < MINGAP and not SMEAR:
        print('no gap: fixed occupations are not valid for %s' % tag); sys.exit(3)
    out, st = os.path.join(wd, 'relax.out'), os.path.join(wd, 'relax_start.json')
    if not os.path.exists(os.path.join(wd, 'relax.done')):   # after a container reset: go on from the last step
        old = Q.last_positions(open(out).read(), len(sym)) if os.path.exists(out) else None
        frac = old or (json.load(open(st)) if os.path.exists(st) else frac); json.dump(frac, open(st, 'w'))
    Q.FTHR = '1d-3'
    pw('relax', 'relax', wd, np_, c, sym, frac, KRELAX, ec, calc='relax', ions=True, start='first')
    frac = Q.last_positions(open(out).read(), len(sym)); V, L = Q.potential_cube('relax', wd)
    return res + [(frac, V.mean(axis=(0, 1)), L[2], gap('relax', wd, np_, c, sym, frac, ec, nocc))]


def run(X, p, n, cov, order, np_, na=9, nb=7):
    tag = name(X, p, n, cov, order); wd = os.path.join(str(paths.WORK), 'interfaces', 'dipole001', tag); os.makedirs(wd, exist_ok=True)
    c, sym, frac, host = cell(X, p, n, cov, order, na, nb); ec, nocc = ecut(sym), sum(ZV[s] for s in sym) // 2
    r = [dict(gap=g, **step(v, H, f, host, X)) for f, v, H, g in slab(tag, wd, c, sym, frac, ec, nocc, np_)]
    s, x = reference('Si', ec, np_), reference(X, ec, np_)
    for q in r:
        q.update(dEv_av=q['step'] + x['av'] - s['av'], dEv_top=q['step'] + x['top'] - s['top'])
    a = json.load(open(RES)) if os.path.exists(RES) else {}
    a[tag] = dict(X=X, p=p, n=n, cov=cov, order=order, nat=len(sym), ideal=float(ideal_step(2 * cov / PER)), per=PER, rigid=r[0], relaxed=r[1])
    json.dump(a, open(RES, 'w'), indent=1); print(a[tag])


def step(v, Lz, frac, host, X):
    """Vmacro(middle of X) - Vmacro(middle of Si), and the residual ripple in both."""
    vm = Q.macro_average(v, Lz, [D['Si'], D[X]]); z = np.arange(len(vm)) * Lz / len(vm)
    zp = np.array([p[2] for p in frac]).reshape(-1, PER).mean(axis=1) * Lz
    na = (host.index(X, len(frac) // (2 * PER)) if X == 'Si' else host.index(X))
    zs, zx = zp[:na - 1], zp[na + 1:-2]                      # inner Si planes and inner X planes, without the sheets
    m = {}
    for k, q in (('Si', zs), ('X', zx)):
        w = np.abs(z - 0.5 * (q.min() + q.max())) < 1.5; m[k], m['flat_' + k] = float(vm[w].mean()), float(np.ptp(vm[w]))
    return dict(step=m['X'] - m['Si'], flat_Si=m['flat_Si'], flat_X=m['flat_X'])


def summary():
    a = json.load(open(RES))
    print('| film on Si(001) | sheets | coverage | potential step (eV), rigid / relaxed | point-charge estimate, eps 12 | Ev(X) - Ev(Si), PBE with spin-orbit | stack gap |\n|---|---|---|---|---|---|---|')
    for r in a.values():
        q = r['relaxed']; so = (DSO[r['X']] - DSO['Si']) / 3
        print('| %s | %s | %s | %.2f / %.2f | %.2f | %+.2f | %.2f |' % (r['X'], '-' if not r['cov'] else (r['p'] + ' then ' + r['n'] if r['order'] == 'pn' else r['n'] + ' then ' + r['p']),
              '%g' % (r['cov'] / r.get('per', 2)), r['rigid']['step'], q['step'], r['ideal'], q['dEv_top'] + so, q['gap']))


if __name__ == '__main__':
    q = argparse.ArgumentParser(); q.add_argument('--X', default='Si'); q.add_argument('--p', default='Al'); q.add_argument('--n', default='P')
    q.add_argument('--cov', type=int, default=1); q.add_argument('--order', default='pn'); q.add_argument('--np', type=int, default=4); q.add_argument('--na', type=int, default=9); q.add_argument('--nb', type=int, default=7); q.add_argument('--summary', action='store_true'); q.add_argument('--per3', action='store_true', help='3x1 cell, --cov of 3 atoms per plane')
    q.add_argument('--fine', action='store_true', help='a x a cell with a 3x3x1 shifted grid'); q.add_argument('--rows', action='store_true', help='2x1 cell: half coverage in rows instead of a checkerboard')
    q.add_argument('--smear', action='store_true', help='for stacks without a PBE gap')
    a = q.parse_args()
    if a.per3:
        use_3x1()
    if a.rows:
        use_2x1()
    if a.fine:
        KRELAX, FINE = (3, 3, 1, 1, 1, 0), '_fine'
    if a.smear:
        SMEAR = ", occupations='smearing', smearing='gauss', degauss=0.002"
    summary() if a.summary else run(a.X, a.p, a.n, a.cov, a.order, a.np, a.na, a.nb)
