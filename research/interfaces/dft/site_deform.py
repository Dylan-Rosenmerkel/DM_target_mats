"""How far does the potential at the atoms move when a film is squeezed? (absolute deformation potential of the reference used by core_route.py and film_offset.py)

Both scripts take Ev - Vsite from the unstrained crystal and Vsite from the squeezed film in the stack. That is only the relaxed film's line-up if Vsite itself does
not move with the volume. Here it is measured: a (001) stack of ONE material, 8 planes stretched and 8 squeezed along z at the same in-plane lattice (no foreign atoms, no
dipole by symmetry). The step of Vsite between the halves, divided by the step in ln(volume), is a_site. A relaxed-film value then gets - a_site * tr(eps) of the film.

Check against the literature: a_v = a_site + d(Ev - Vsite)/dln(volume), to compare with Van de Walle, PRB 39, 1871 (1989): GaP 1.70, GaAs 1.16, InP 1.27, AlSb 1.38 eV.

    python site_deform.py --X GaAs --np 4            at the own lattice constant
    python site_deform.py --X AlSb --on-si --np 4    on silicon's lattice, around the height the film has there
"""
import argparse
import json
import os

import numpy as np

import film_offset as F

R, Q, M, W = F.R, F.Q, F.M, F.W
RES = os.path.join(R.HERE, '..', 'results', 'site_deform.json')


def cell(X, apar, c, e, n=8):
    a, x = Q.SPECIES[X]; sym = [x, a] * n; d = [c * np.exp(e) / 4] * n + [c * np.exp(-e) / 4] * n
    z = np.r_[0, np.cumsum(d)[:-1]]; H = float(np.sum(d)); s = apar / np.sqrt(2)
    return [[s, 0, 0], [0, s, 0], [0, 0, H]], sym, [(*Q.TET[i % 4], z[i] / H) for i in range(2 * n)]


def mid(v, m):
    return float(0.5 * v[m] + 0.25 * (v[m - 1] + v[m + 1]))


def bulk_top(X, apar, c, wd, np_):
    """Mean of the three top valence levels minus Vsite in the homogeneous crystal (films with a PBE gap)."""
    tag = 'b_%d_%d' % (round(1e4 * apar), round(1e4 * c)); f = os.path.join(wd, tag + '.json')
    if not os.path.exists(f):
        k = Q.tet_cell(X, apar, c); nocc = sum(R.C.ZV[s] for s in k[1]) // 2
        Q.run_pw(tag, Q.pw_input(tag, *k, (8, 8, 6), M.ECUT, extra_sys=', nbnd=%d' % (nocc + 4)), np_, wd); Q.potential_cube(tag, wd)
        json.dump(float(np.mean(R.C.gamma_top(wd, tag, nocc)[:3]) - R.sites(wd, tag)[0].mean()), open(f, 'w'))
    return json.load(open(f))


def run(X, on_si, e, np_):
    a = R.a_eq(X) if X == 'Ge' else F.a_eq(X, np_); apar, c = (M.A_SI, F.height(X, M.A_SI, a, np_)) if on_si else (a, a)
    key = X + ('_on_si' if on_si else ''); wd = os.path.join(W, 'site_deform', key); os.makedirs(wd, exist_ok=True)
    Q.run_pw('sl', Q.pw_input('sl', *cell(X, apar, c, e), (8, 8, 1), M.ECUT, extra_sys=F.SMEAR if X in F.GAPLESS else ''), np_, wd); Q.potential_cube('sl', wd)
    v, _ = R.sites(wd, 'sl'); r = dict(X=X, apar=apar, c=c, e=e, a_site=(mid(v, 4) - mid(v, 12)) / (2 * e), flat=[float(v[2] - v[4]), float(v[10] - v[12])])
    if X not in F.GAPLESS:
        r['a_v'] = r['a_site'] + (bulk_top(X, apar, c * np.exp(e), wd, np_) - bulk_top(X, apar, c * np.exp(-e), wd, np_)) / (2 * e)
    d = json.load(open(RES)) if os.path.exists(RES) else {}
    d[key] = r; json.dump(d, open(RES, 'w'), indent=1)
    print('%s: a_site %+.2f eV per unit volume strain%s, potential flat to %.3f / %.3f eV' % (key, r['a_site'], ', a_v %+.2f' % r['a_v'] if 'a_v' in r else '', *r['flat']))


if __name__ == '__main__':
    p = argparse.ArgumentParser(); p.add_argument('--X', required=True); p.add_argument('--on-si', action='store_true'); p.add_argument('--e', type=float, default=0.02); p.add_argument('--np', type=int, default=4)
    a = p.parse_args(); run(a.X, a.on_si, a.e, a.np)
