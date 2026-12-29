"""Selenium in CuFeS2: CuFe(S(1-x)Se(x))2. Two wishes at once: a lattice closer to silicon (CuFeS2 is 2.6 % too small) and a higher valence top (CuFeS2 sits ~0.2 eV too deep on the neutral contact).

Measured (Materials 18, 1366, 2025): CuFeS2 a 5.292, c 10.438 A; CuFeSe2 5.525, 11.041 A; one single phase up to x = 0.2, n-type; two phases between x = 0.4 and 0.6 in pressed powder. Gaps 0.53 and 0.16 eV (cited there).
Calculated here with the PBE+U of cufes2.py, cells of 16 atoms (4 metal planes along [001]) at x = 0, 1/4, 1/2:
  lat   : lattice constant (90 Ry, c/a as measured in CuFeS2), atoms relaxed; gap at that lattice, scaled so that x = 0 has the measured cell
  stack : CuFeS2 | CuFeSSe on the silicon spacing, 4 + 4 metal planes, 32 atoms: change of the valence top from x = 0 to 1/2, read at the Cu, Fe and S sites separately
  optics: dielectric function at x = 1/2 on its own lattice (epsilon.x, no local fields, no excitons), as cufes2.py --stage optics

    python cufesse.py --stage lat|stack|optics --np 4 --nk 4       -> ../results/dft_cufesse.json
"""
import argparse
import glob
import json
import os
import shutil

import numpy as np

import cufes2 as C
from cufes2 import Q

RES = os.path.join(C.HERE, '..', 'results', 'dft_cufesse.json')
WORK = os.path.join(os.path.dirname(C.WORK), 'cufesse')
PAIR = {0: (['S', 'S'],) * 4, .25: (['S', 'Se'], ['S', 'S']) * 2, .5: (['S', 'Se'],) * 4}      # anions of the 4 planes
SCALES = {0: (.98, 1., 1.02), .25: (1., 1.015, 1.03), .5: (1.01, 1.03, 1.05)}
H_OWN = C.C_OWN / (2 * C.A_OWN)


def load():
    return json.load(open(RES)) if os.path.exists(RES) else {}


def save(r):
    json.dump(r, open(RES, 'w'), indent=1)


def bulk(x, a, h):
    """16 atoms: in-plane lattice constant a (A), spacing of the metal planes h * a / 2."""
    cell, sym, frac, _ = C.layers001([('M', p) for p in PAIR[x]], [h] * 4); return cell * a / C.A_SI, sym, frac


def kinds(sym):
    return np.array([s.rstrip('12') for s in sym])


def by_kind(V, sym, keep=None):
    k = kinds(sym); keep = np.ones(len(k), bool) if keep is None else keep
    return {e: float(np.mean(np.array(V)[(k == e) & keep])) for e in sorted(set(k[keep]))}


def relax(t, cell, sym, start, k, ecut, U, np_, wd):
    out = Q.run_pw(t, C.text(t, cell, sym, C.resume(t, wd, len(sym), start), k, ecut, U, 'relax', nstep=60), np_, wd)
    return Q.energy(out), np.array(Q.last_positions(out, len(sym))).tolist()


def reference(t, cell, sym, frac, U, np_, wd):
    """Band edges, and the site potentials averaged per element."""
    Q.run_pw(t, C.text(t, cell, sym, frac, (4, 4, 2), 60, U), np_, wd); Ev, Ec = C.edges(t, wd); pot, at = Q.potential_and_atoms(t, wd)
    return dict(Ev=float(Ev), gap=float(Ec - Ev), V=by_kind(C.site_potentials(pot, at), sym), mag=C.moment(os.path.join(wd, t + '.out')))


def stage_lat(np_, wd):
    r = load(); U = C.load()['U']; r['U'] = U; lat = r.setdefault('lat', {})
    for x in (0, .25, .5):
        d = lat.setdefault(str(x), {'E': {}}); start = None
        for s in SCALES[x]:
            if str(s) not in d['E']:
                cell, sym, frac = bulk(x, s * C.A_OWN, H_OWN); d['E'][str(s)] = relax(f'lat_{x}_{s}', cell, sym, start or frac, (3, 3, 2), 90, U, np_, wd); save(r); print(x, s, d['E'][str(s)][0], flush=True)
            start = d['E'][str(s)][1]
        d['scale'] = C.minimum({k: v[0] for k, v in d['E'].items()}, SCALES[x][0] - .02, SCALES[x][-1] + .02); f = d['scale'] / lat['0']['scale']
        if 'own' not in d:
            near = min(d['E'], key=lambda k: abs(float(k) - d['scale'])); cell, sym, _ = bulk(x, f * C.A_OWN, H_OWN)
            d['own'] = reference(f'own_{x}', cell, sym, d['E'][near][1], U, np_, wd)
        d['a'] = 5.292 * f; save(r); print('x', x, 'lattice constant %.3f A' % d['a'], d['own'], flush=True)


def stack(hA, hB):
    """4 planes CuFeS2 (spacing hA) | 4 planes CuFeSSe (hB); the contact anion planes are one mixed, one sulfur: both contacts alike in charge."""
    an = [['S', 'S']] * 3 + [['S', 'Se']] * 4 + [['S', 'S']]; m = (hA + hB) / 2
    return C.layers001([('M', p) for p in an], [hA] * 3 + [m] + [hB] * 3 + [m])


def step(sl, A, B):
    """Ev(B) - Ev(A) from the middle planes, at each element that both sides have."""
    p, sym = np.array(sl['plane']), sl['sym']; a = by_kind(sl['V'], sym, (p >= 1) & (p <= 2)); b = by_kind(sl['V'], sym, (p >= 5) & (p <= 6))
    return {e: B['Ev'] + b[e] - B['V'][e] - (A['Ev'] + a[e] - A['V'][e]) for e in ('Cu', 'Fe', 'S')}


def stage_stack(np_, wd):
    r = load(); U = r['U']; s = r.setdefault('si', {})
    for x, hs in ((0, None), (.5, (.94, .97, 1.))):
        d = s.setdefault(str(x), {'E': {}}); start = r['lat'][str(x)]['E'][str(SCALES[x][1])][1]
        for h in hs or ():
            if str(h) not in d['E']:
                cell, sym, _ = bulk(x, C.A_SI, h); d['E'][str(h)] = relax(f'si_{x}_{h}', cell, sym, start, (3, 3, 2), 90, U, np_, wd); save(r); print('on silicon', x, h, d['E'][str(h)][0], flush=True)
            start = d['E'][str(h)][1]
        d['h'] = C.minimum({k: v[0] for k, v in d['E'].items()}, .92, 1.02) if hs else C.load()['c001']['squeeze']
        if 'ref' not in d:
            cell, sym, _ = bulk(x, C.A_SI, d['h']); d['frac'] = relax(f'si_{x}_rlx', cell, sym, start, (3, 3, 2), 60, U, np_, wd)[1]
            d['ref'] = reference(f'si_{x}_ref', cell, sym, d['frac'], U, np_, wd); save(r); print('on silicon', x, d['h'], d['ref'], flush=True)
    if 'sl' not in r:
        cell, sym, frac, plane = stack(s['0']['h'], s['0.5']['h']); pos = relax('sl', cell, sym, frac, (2, 2, 1), 60, U, np_, wd)[1]
        r['sl'] = C.stack('sl', sym, np.array(pos), plane, wd); save(r)
    d = step(r['sl'], s['0']['ref'], s['0.5']['ref']); own = {}
    for x in ('0', '0.5'):                                          # from the silicon spacing to the own lattice, through the same sites
        o, q = r['lat'][x]['own'], s[x]['ref']; own[x] = np.mean([(o['Ev'] - o['V'][e]) - (q['Ev'] - q['V'][e]) for e in ('Cu', 'Fe', 'S')])
    m = float(np.mean(list(d.values()))); r['step'] = dict(by_site=d, on_silicon=m, own=float(m + own['0.5'] - own['0']), gap=r['sl']['gap']); save(r); print(r['step'], flush=True)


def optics_inputs(x, scale, frac, U, nbnd=170, k=(5, 5, 3)):
    """pw.x (full uniform grid, wavefunctions kept) and epsilon.x inputs."""
    cell, sym, _ = bulk(x, scale * C.A_OWN, H_OWN); t = C.text('optics', cell, sym, frac, k, 60, U, 'nscf').replace(' tprnfor=.true.,', '')
    nel = sum(C.ZVAL[s] for s in sym); a = f'nbnd={nel // 2 + 12}'; assert a in t
    return t.replace(a, f'nbnd={nbnd}, nosym=.true., noinv=.true.'), C.optics_inputs(U)[1]


def stage_optics(np_, wd, x='0.5'):
    r = load(); d = r['lat'][x]; near = min(d['E'], key=lambda k: abs(float(k) - d['scale'])); dst = os.path.join(wd, 'tmp_optics', 'optics.save')
    a, b = optics_inputs(float(x), d['scale'] / r['lat']['0']['scale'], d['E'][near][1], r['U'])
    if not os.path.exists(os.path.join(wd, 'optics_nscf.done')):
        shutil.rmtree(dst, ignore_errors=True); shutil.copytree(os.path.join(wd, f'tmp_own_{x}', f'own_{x}.save'), dst)
    Q.run_pw('optics_nscf', a, np_, wd); Q.run_pw('optics_eps', b, 1, wd, prog='epsilon.x', nk=False)
    er, ei = (np.loadtxt(os.path.join(wd, f'{n}_optics.dat'), comments='#') for n in ('epsr', 'epsi'))
    for f in glob.glob(os.path.join(dst, 'wfc*.dat')) + glob.glob(os.path.join(wd, 'tmp_optics', 'optics.wfc*')):
        os.remove(f)
    r['optics'] = dict(E=er[::2, 0].tolist(), e1=er[::2, 1:4].mean(1).round(4).tolist(), e2=ei[::2, 1:4].mean(1).round(4).tolist(), gap=d['own']['gap']); save(r)
    print('eps1(0) %.1f' % er[1, 1:4].mean(), 'absorption (1/cm) at 0.6 / 0.8 / 1.0 / 1.5 eV:', ['%.1e' % C.absorption(r['optics'], e, d['own']['gap']) for e in (.6, .8, 1., 1.5)], flush=True)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--stage', choices=['lat', 'stack', 'optics'], required=True); ap.add_argument('--np', type=int, default=4); ap.add_argument('--nk', type=int); a = ap.parse_args()
    Q.NK = a.nk; os.makedirs(WORK, exist_ok=True); dict(lat=stage_lat, stack=stage_stack, optics=stage_optics)[a.stage](a.np, WORK)
