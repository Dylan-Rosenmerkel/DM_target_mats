"""Where do the bands of cubic VFeAs sit on Si(001)? PBE, no spin.

VFeAs (half-Heusler, 18 electrons): Fe and As form a zincblende lattice that continues silicon's, V fills the octahedral holes. +0.6 % against silicon, PBE gap 0.36 eV (top at L, bottom at X).
Counting electrons (Fe keeps a full d shell, i.e. gives -2; V 5, As 5, Si 4; two per bond): a VAs plane carries +6 per surface site pair and a full Fe plane -6, so the film may only touch silicon with half a plane.
Contact used here: half of the last Fe plane is replaced by Si. The whole stack then has closed shells and no field.
    ref    film strained to silicon in the plane, c relaxed (90 Ry); valence top and conduction bottom against the mean potential (60 Ry)
    stack  7 planes Si | Fe + Si | VAs Fe VAs Fe VAs Fe VAs | Fe + Si, a x a, 40 atoms, relaxed at 60 Ry; line-up from the potential
Limits: PBE; a magnetic moment on the contact iron is not allowed for; iron next to silicon would diffuse in a real device (as for CuFeS2, a GaP layer could keep it away).

    python vfeas.py --np 4       -> ../results/dft_vfeas.json"""
import argparse
import json
import os

import numpy as np

import qe_dipole001 as D
import si_lattice_screen as S

Q, C = S.Q, S.C
RES = os.path.join(C.HERE, '..', 'results', 'dft_vfeas.json')
WD = os.path.join(os.path.dirname(C.WORK), 'vfeas')
A = D.A_SI
NSI, NF = 7, 7                                                    # planes of silicon; planes of the film between the two contacts


def film_cell(c):
    """Tetragonal cell of the strained film, 2 formula units."""
    u = A / 2 ** .5; return np.diag([u, u, c]), ['V', 'V', 'Fe', 'Fe', 'As', 'As'], np.array([(0, 0, 0), (.5, .5, .5), (.5, 0, .25), (0, .5, .75), (0, 0, .5), (.5, .5, 0)])


def stack(c):
    """cell, symbols, fractional positions, plane number of each atom."""
    n = NSI + NF + 2; assert n % 4 == 0; gap = [A / 4] * NSI + [c / 4] * (NF + 1) + [A / 4]; z = np.concatenate([[0], np.cumsum(gap)[:-1]]); H = float(np.sum(gap)); sym, frac, plane = [], [], []
    for i in range(n):
        xy = D.SITES[i % 4]; k = i - NSI                            # k = 0 and NF + 1: contacts; odd k: VAs
        q = [('Si', xy[0]), ('Si', xy[1])] if k < 0 else [('Fe', xy[0]), ('Si', xy[1])] if k in (0, NF + 1) else [('Fe', p) for p in xy] if k % 2 == 0 else [('As', p) for p in xy] + [('V', p) for p in D.SITES[(i + 2) % 4]]
        for s, p in q:
            sym.append(s); frac.append((*p, z[i] / H)); plane.append(i)
    return np.diag([A, A, H]), sym, np.array(frac), plane


def flat(v, H, zc, w=1.2):
    z = np.arange(len(v)) * H / len(v); m = np.abs((z - zc + H / 2) % H - H / 2) < w; return float(v[m].mean()), float(np.ptp(v[m]))


def pot(tag, wd):
    V, L = Q.potential_cube(tag, wd); return V.mean(axis=(0, 1)), float(L[2]), float(V.mean())


def main(np_):
    os.makedirs(WD, exist_ok=True); r = json.load(open(RES)) if os.path.exists(RES) else {}
    save = lambda: json.dump(r, open(RES, 'w'), indent=1)                                            # noqa: E731
    if 'ref' not in r:
        cell, sym, frac = film_cell(5.52); Q.NK = 4
        t = S.text('film_vc', cell, sym, frac, 1, 'vc-relax').replace(' 1 1 1 0 0 0', ' 8 8 6 0 0 0').replace('press_conv_thr=0.3', "press_conv_thr=0.3, cell_dofree='z'")
        out = Q.run_pw('film_vc', t, np_, WD); cell = S.final_cell(out); frac = Q.last_positions(out, len(sym))
        Q.run_pw('film', S.text('film', cell, sym, frac, 1, 'scf', ecut=60).replace(' 1 1 1 0 0 0', ' 8 8 6 0 0 0'), np_, WD); Ev, Ec = C.edges('film', WD); V = pot('film', WD)[2]
        si = D.reference('Si', 60, np_); r['ref'] = dict(c=float(cell[2, 2]), Ev=float(Ev - V), Ec=float(Ec - V), Si=si); save(); print('ref', r['ref'], flush=True)
    if 'stack' not in r:
        Q.NK = 2; cell, sym, frac, plane = stack(r['ref']['c']); o = os.path.join(WD, 'stack.out')
        if os.path.exists(o) and not os.path.exists(os.path.join(WD, 'stack.done')):
            frac = Q.last_positions(open(o).read(), len(sym)) or frac
        t = S.text('stack', cell, sym, frac, 1, 'relax', ecut=60).replace(' 1 1 1 0 0 0', ' 2 2 1 1 1 0').replace('conv_thr=1d-9, mixing_beta=0.3', "conv_thr=1d-7, mixing_beta=0.2, mixing_mode='local-TF'").replace('forc_conv_thr=1d-3', 'forc_conv_thr=2d-3')
        out = Q.run_pw('stack', t, np_, WD); f = np.array(Q.last_positions(out, len(sym))); v, H, _ = pot('stack', WD); m = Q.macro_average(v, H, [A / 4, r['ref']['c'] / 2])
        pl = np.array(plane); mid = lambda i: float(f[pl == i, 2].mean() % 1 * H)                    # noqa: E731
        (a, fa), (b, fb) = flat(m, H, mid(NSI // 2)), flat(m, H, mid(NSI + (NF + 1) // 2)); Ev, Ec = C.edges('stack', WD); s = r['ref']
        r['stack'] = dict(step=b - a, flat_Si=fa, flat_film=fb, gap=float(Ec - Ev), Ev=b - a + s['Ev'] - s['Si']['top'], Ec=b - a + s['Ec'] - s['Si']['top'], z=(f[:, 2] * H).round(3).tolist(), plane=plane, settled='bfgs converged' in out); save()
        print(f'VFeAs on Si(001), PBE: valence top {r["stack"]["Ev"]:+.3f} eV, conduction bottom {r["stack"]["Ec"]:+.3f} eV against the valence top of silicon; gap of the stack {r["stack"]["gap"]:+.2f} eV; flat within {1e3 * max(fa, fb):.0f} meV', flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(); p.add_argument('--np', type=int, default=4); main(p.parse_args().np)
