"""Do phosphorus and aluminium float up while germanium grows over the Al-P half layer? Slab with a free, dimerised Ge(001) surface.

misplaced.py shows that buried atoms stay in their planes. During growth the last plane is a surface whose atoms lack a bond; group III and V atoms need only three, so they may gain by going there.
Slab (2x1 cell, two atoms per plane, rows): H | 6 planes Si | Si + Al | Ge + P | n planes Ge, top one paired into tilted dimers | vacuum, with the dipole correction. n = 1 and 3 (same dimer direction).
    ideal    both atoms in their planes
    P_top    phosphorus trades places with a germanium atom of the dimer
    Al_top   aluminium does
    both     both do: an Al-P dimer
E < 0 against `ideal` means that the atom wants to leave its plane; the layer then survives only if the atoms cannot move (cold growth). Total energies only: no barriers, no rates.

--pair puts other atoms in: III V. Boron makes short, strong bonds and rarely floats; gallium and arsenic should float more easily. One covering plane only, unless --planes 3 (then just ideal and both).

    python surface_float.py --np 4 [--pair B P | Ga As]       -> ../results/surface_float.json  (keys ideal_1 ... for Al-P, BP_ideal_1 ... for the others)"""
import argparse
import json
import os
import re

import numpy as np

import qe_dipole001 as C

Q = C.Q
RES = os.path.join(C.HERE, '..', 'results', 'surface_float.json')
WD = os.path.join(str(C.paths.WORK), 'interfaces', 'surface_float')
CASES, NSI, VAC, BOT = ('ideal', 'P_top', 'Al_top', 'both'), 6, 11., 1.5
U = C.A_SI / 2 ** .5


def slab(case, n, pair=('Al', 'P')):
    """cell, symbols, positions (A), free to move? Dimers and the up bonds of the top plane point along the long edge x."""
    host = ['Si'] * (NSI + 1) + ['Ge'] * (n + 1); N = len(host); z = np.concatenate([[0], np.cumsum([.5 * (C.D[a] + C.D[b]) for a, b in zip(host, host[1:])])])
    xy = np.array(Q.TET)                                                                         # four planes of the tetragonal cell, units of U
    up = lambda i: np.abs((xy[(i + 1) % 4] - xy[i % 4]) % 1)      # noqa: E731  (0.5, 0): up bonds along x
    i0 = next(i for i in range(4) if up(i + N - 1)[0] == .5)
    sym, r, p = [], [], []
    for i, h in enumerate(host):
        for j in (0, 1):
            x, y = xy[(i + i0) % 4]; sym.append(h); r.append([(x + j) * U, y * U, z[i]]); p.append(i)
    al, ph, top = 2 * NSI, 2 * NSI + 2, 2 * N - 2; sym[al], sym[ph] = pair
    a, b = top, top + 1                                                                          # the two atoms of the dimer: a sits 0.7 A higher
    if case == 'P_top':
        sym[ph], sym[a] = sym[a], sym[ph]
    if case == 'Al_top':
        sym[al], sym[b] = sym[b], sym[al]
    if case == 'both':
        sym[ph], sym[a] = sym[a], sym[ph]; sym[al], sym[b] = sym[b], sym[al]
    r = np.array(r); r[a] += (.70, 0, .05); r[b] += (-.70, 0, -.65)                             # 2.5 A bond; group V up, group III down
    h = []
    for j in (0, 1):
        d = 0 if up(i0 - 1)[0] == .5 else 1                                                     # direction of the missing bonds below
        for s in (1, -1):
            v = np.zeros(3); v[d] = s * 1.48 * (2 / 3) ** .5; v[2] = -1.48 / 3 ** .5; h.append(r[j] + v)
    r = np.vstack([r, h]); sym += ['H'] * 4; free = [q > 1 for q in p] + [False] * 4; r[:, 2] += BOT - r[:, 2].min(); H = r[:, 2].max() + VAC
    return np.diag([2 * U, U, H]), sym, r, free


def text(tag, cell, sym, r, free, ecut=60):
    els = sorted(set(sym), key=sym.index); H = cell[2, 2]
    return (f"&control\n calculation='relax', prefix='{tag}', outdir='./tmp_{tag}', pseudo_dir='{Q.env()[2]}', disk_io='low', forc_conv_thr=1.5d-3, etot_conv_thr=1d-4, nstep=60, tefield=.true., dipfield=.true.\n/\n"
            f"&system\n ibrav=0, nat={len(sym)}, ntyp={len(els)}, ecutwfc={ecut}, occupations='smearing', smearing='gauss', degauss=0.003, edir=3, emaxpos={(H - 5.) / H:.4f}, eopreg={3. / H:.4f}, eamp=0\n/\n"
            "&electrons\n conv_thr=1d-8, mixing_beta=0.25, electron_maxstep=150\n/\n&ions\n/\nATOMIC_SPECIES\n" + ''.join(f' {e} 30.0 {e}.upf\n' for e in els) +
            'CELL_PARAMETERS angstrom\n' + ''.join(' %.9f %.9f %.9f\n' % tuple(v) for v in cell) +
            'ATOMIC_POSITIONS crystal\n' + ''.join(' %s %.9f %.9f %.9f %s\n' % (s, *(x @ np.linalg.inv(cell)), '' if f else '0 0 0') for s, x, f in zip(sym, r, free)) + 'K_POINTS automatic\n 2 4 1 1 1 0\n')


def main(np_, pair=('Al', 'P'), planes=1):
    os.makedirs(WD, exist_ok=True); res = json.load(open(RES)) if os.path.exists(RES) else {}; Q.NK = np_
    pre = '' if tuple(pair) == ('Al', 'P') else ''.join(pair) + '_'
    for n in (1, 3) if not pre else (planes,):
        for case in CASES if not pre or n == 1 else ('ideal', 'both'):
            t = f'{pre}{case}_{n}'
            if t in res:
                continue
            cell, sym, r, free = slab(case, n, pair); o = os.path.join(WD, t + '.out')
            if os.path.exists(o) and not os.path.exists(os.path.join(WD, t + '.done')):          # stopped half-way: go on from the last positions
                f = Q.last_positions(open(o).read(), len(sym)); r = np.array(f) @ cell if f else r
            out = Q.run_pw(t, text(t, cell, sym, r, free), np_, WD); f = np.array(Q.last_positions(out, len(sym))) @ cell; k = 2 * (NSI + n + 2) - 2; d = f[k] - f[k + 1]; d[0] -= 2 * U * round(d[0] / (2 * U))
            res[t] = dict(E=float(re.findall(r'^!\s+total energy\s+=\s+(\S+)', out, re.M)[-1]) * Q.RY, dimer=[sym[k], sym[k + 1]], bond=float(np.linalg.norm(d)), tilt=float(d[2]), done='bfgs converged' in out); json.dump(res, open(RES, 'w'), indent=1)
            print(f'{t}: {res[t]["E"] - res[f"{pre}ideal_{n}"]["E"]:+.3f} eV, dimer {sym[k]}-{sym[k + 1]} {res[t]["bond"]:.2f} A, {sym[k]} {res[t]["tilt"]:+.2f} A higher' + ('' if res[t]['done'] else ' (not settled)'), flush=True)


if __name__ == '__main__':
    q = argparse.ArgumentParser(); q.add_argument('--np', type=int, default=4); q.add_argument('--pair', nargs=2, default=('Al', 'P')); q.add_argument('--planes', type=int, default=1, choices=(1, 3)); a = q.parse_args(); main(a.np, a.pair, a.planes)
