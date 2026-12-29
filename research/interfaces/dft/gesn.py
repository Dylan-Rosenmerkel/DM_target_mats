"""Germanium with 12.5 % tin: valence top against germanium, and gap. With ge_line_up.py (relaxed Ge on Si(001) with an Al-P half layer: -0.02 eV) this gives the place of a relaxed GeSn film on silicon.

Bulk: Ge7Sn, 8 atoms, body-centred cell (a,0,0), (0,a,0), (a/2,a/2,a), one Sn as far from its copies as possible; Ge8 in the same cell. Lattice: PBE Ge times the measured ratio (Vegard, 5.658 -> 5.762 A).
Line-up: superlattice of 8 planes Ge and 8 planes Ge7Sn along [001], 32 atoms, in-plane lattice half way between the two, atoms relaxed; site potentials of the middle planes, corrected for the
strain with a_site (site_deform.py) as in ge_line_up.py. Then HSE06 - PBE of both valence tops, and a third of the difference of the spin-orbit splittings.

    python gesn.py --np 4 --nk 4         -> ../results/dft_gesn.json"""
import argparse
import json
import os
import shutil

import numpy as np

import cufes2 as C
from cufes2 import Q, hybrid

RES = os.path.join(C.HERE, '..', 'results', 'dft_gesn.json')
WORK = os.path.join(os.path.dirname(C.WORK), 'gesn')
X, A_GE, A_SN = .125, 5.658, 6.489
RATIO = 1 + X * (A_SN / A_GE - 1)
D_SO = X * (.80 - .29)                                           # difference of the spin-orbit splittings, linear in x (eV)
SITES = [[(0, 0), (.5, .5)], [(.25, .25), (.75, .75)], [(.5, 0), (0, .5)], [(.75, .25), (.25, .75)]]      # diamond, planes a/4 apart
C12_C11 = .37                                                    # germanium


def bulk(tin, a):
    cell = a * np.array([[1, 0, 0], [0, 1, 0], [.5, .5, 1.]]); fcc = [(0, 0, 0), (.5, .5, 0), (.5, 0, .5), (0, .5, .5)]
    r = np.array([np.add(f, d) for f in fcc for d in ((0, 0, 0), (.25, .25, .25))]); return cell, ['Sn' if tin else 'Ge'] + ['Ge'] * 7, a * r @ np.linalg.inv(cell) % 1


def height(a_free, a_in):
    """Lattice constant along [001] of a cubic film stretched in the plane from a_free to a_in."""
    return a_free * (1 - 2 * C12_C11 * (a_in / a_free - 1))


def superlattice(a, n=8):
    """n planes Ge, n planes Ge7Sn (Sn in the 3rd and 7th). Returns cell, elements, crystal coordinates, plane numbers."""
    b = a * RATIO; m = (a + b) / 2; h = [height(a, m) / 4] * n + [height(b, m) / 4] * n; h[n - 1] = h[-1] = (h[0] + h[n]) / 2
    z = np.concatenate([[0], np.cumsum(h)]); sym, cart, plane = [], [], []
    for p in range(2 * n):
        for j, (x, y) in enumerate(SITES[p % 4]):
            sym.append('Sn' if (p, j) in ((n + 2, 0), (n + 6, 1)) else 'Ge'); cart.append([x * m, y * m, z[p]]); plane.append(p)
    cell = np.diag([m, m, z[-1]]); return cell, sym, np.array(cart) @ np.linalg.inv(cell), np.array(plane)


def equal(cell, frac):
    """The same crystal with three lattice vectors of equal length, (-a/2,a/2,a), (a/2,-a/2,a), (a/2,a/2,-a): the exchange grid of the hybrid run then has all symmetries (with the vectors of
    `bulk` pw.x stops with 'incompatible FFT grid'). A 4x4x4 grid holds the same k points in both."""
    M = np.array([[-1, 0, 1], [0, -1, 1], [1, 1, -1]]); return M @ cell, np.array(frac) @ np.linalg.inv(M) % 1


def traces(cell, frac, plane, a, n=8):
    """tr(strain) of the two layers from the relaxed plane distances: four planes of each side (one period of the alloy)."""
    z = np.array([np.mean(np.array(frac)[plane == p, 2]) for p in range(2 * n)]) * cell[2, 2]; z = np.unwrap(z, period=cell[2, 2]); m = cell[0, 0]
    return [float(2 * np.log(m / x) + np.log((z[i + 4] - z[i]) / x)) for i, x in ((2, a), (n + 2, a * RATIO))]


def by_element(V, sym, keep=None):
    s = np.array(sym); keep = np.ones(len(s), bool) if keep is None else keep; return {e: float(np.mean(np.array(V)[(s == e) & keep])) for e in sorted(set(s[keep]))}


def line_up(r, site, n=8):
    """Ev(Ge7Sn) - Ev(Ge), both unstrained: read at the germanium sites, and at all sites of the alloy."""
    p, sym, V = np.array(r['sl']['plane']), r['sl']['sym'], r['sl']['V']; g = by_element(V, sym, (p >= 2) & (p < 6)); t = by_element(V, sym, (p >= n + 2) & (p < n + 6)); a, b = r['Ge'], r['GeSn']
    d = {e: (b['Ev'] - b['V'][e] + t[e]) - (a['Ev'] - a['V']['Ge'] + g['Ge']) - site * (r['tr'][1] - r['tr'][0]) for e in ('Ge', 'Sn')}
    return dict(pbe=d['Ge'], at_sn=d['Sn'], strain_term=-site * (r['tr'][1] - r['tr'][0]))


def main(np_, wd):
    import film_offset as F
    r = json.load(open(RES)) if os.path.exists(RES) else {}; a = F.R.a_eq('Ge'); site = json.load(open(os.path.join(C.HERE, '..', 'results', 'site_deform.json')))['Ge']['a_site']

    def keep(k, v):
        r[k] = v; json.dump(r, open(RES, 'w'), indent=1); print(k, {x: y for x, y in v.items() if not isinstance(y, list)} if isinstance(v, dict) else v, flush=True)

    keep('a', a)
    for n, tin in (('Ge', False), ('GeSn', True)):
        cell, sym, f = bulk(tin, a * (RATIO if tin else 1))
        if n not in r:
            if tin:
                f = np.array(Q.last_positions(Q.run_pw('rlx', C.text('rlx', cell, sym, f, (4, 4, 4), 60, 0, 'relax'), np_, wd), 8))
            Q.run_pw(n, C.text(n, cell, sym, f, (6, 6, 6), 60, 0), np_, wd); Ev, Ec = C.edges(n, wd); pot, at = Q.potential_and_atoms(n, wd)
            keep(n, dict(Ev=float(Ev), gap=float(Ec - Ev), V=by_element(C.site_potentials(pot, at), sym), frac=np.array(f).tolist()))
    if 'sl' not in r:
        cell, sym, f, plane = superlattice(a); out = Q.run_pw('sl', C.text('sl', cell, sym, C.resume('sl', wd, len(sym), f), (4, 4, 1), 60, 0, 'relax'), np_, wd)
        pos = np.array(Q.last_positions(out, len(sym))); r['tr'] = traces(cell, pos, plane, a); keep('sl', C.stack('sl', sym, pos, plane, wd))
    keep('line_up', line_up(r, site))
    for n, tin in (('Ge', False), ('GeSn', True)):
        cell, sym, _ = bulk(tin, a * (RATIO if tin else 1))
        for x in ('pbe', 'hse'):
            t = f'{n}_eq_{x}'
            if t not in r:
                c2, f2 = equal(cell, r[n]['frac']); inp = C.text(t, c2, sym, f2, (4, 4, 4), 60, 0)
                if x == 'hse':                                   # starts from the PBE density
                    p, q = (os.path.join(wd, f'tmp_{n}_eq_{y}', f'{n}_eq_{y}.save') for y in ('pbe', 'hse')); os.makedirs(q, exist_ok=True)
                    for f in (f for f in os.listdir(p) if f.startswith('charge-density')):
                        shutil.copy(os.path.join(p, f), q)
                    inp = hybrid(inp, 2, 120.0)
                nk, Q.NK = Q.NK, 1 if x == 'hse' else Q.NK       # hybrid: every k-point group holds all 64 k points x 58 bands of the exchange grid (6 GB); four groups ran out of memory
                Q.run_pw(t, inp, np_, wd); Q.NK = nk; Ev, Ec = C.edges(t, wd); keep(t, dict(Ev=float(Ev - Q.potential_and_atoms(t, wd)[0].mean()), gap=float(Ec - Ev)))
    h = r['GeSn_eq_hse']['Ev'] - r['GeSn_eq_pbe']['Ev'] - r['Ge_eq_hse']['Ev'] + r['Ge_eq_pbe']['Ev']; keep('summary', dict(step=r['line_up']['pbe'] + h + D_SO / 3, hse_part=h, so_part=D_SO / 3, gap_Ge=r['Ge_eq_hse']['gap'], gap_GeSn=r['GeSn_eq_hse']['gap'] - D_SO / 3))


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); ap.add_argument('--np', type=int, default=4); ap.add_argument('--nk', type=int); a = ap.parse_args()
    Q.NK = a.nk; os.makedirs(WORK, exist_ok=True); main(a.np, WORK)
