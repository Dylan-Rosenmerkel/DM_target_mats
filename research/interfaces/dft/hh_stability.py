"""Would the small half-Heusler compounds that fit silicon (si_lattice_screen.py) exist as such? Energy against the two structures that small ABX compounds usually take:
    TiNiSi type (Pnma, 4 formula units) and ZrNiAl / ordered Fe2P type (P-62m, 3 formula units); the large metal in the pyramids, the small one in the tetrahedra.
E(half-Heusler) - E(best other) per atom. Below ~0: stable. Up to ~0.05 to 0.1 eV per atom a film held by a fitting substrate has a chance; above that it is not credible.
The other structures are metals and may be magnetic, so their energy is also taken with free spins (lower of the two). Control: VFeAs against the published 0.11 (Pnma) and 0.14 eV per atom (P-62m) in favour of the cubic form.
Not checked: decay into two or more other compounds.

    python hh_stability.py --np 4 --nk 4       -> ../results/hh_stability.json"""
import argparse
import json
import os
import re

import numpy as np

import si_lattice_screen as S

Q, C = S.Q, S.C
RES = os.path.join(C.HERE, '..', 'results', 'hh_stability.json')
WD = os.path.join(os.path.dirname(C.WORK), 'hh_stability')
LIST = ('VFeAs', 'ScCoS', 'NbFeP')                                 # the others: Ma et al., PRB 95, 024411 (same functional): VCoGe stable, VCoSi, VFeP, TiNiSi not
K = dict(hh=((8, 8, 8), (14, 14, 14)), pnma=((4, 6, 4), (6, 8, 6)), fe2p=((4, 4, 8), (6, 6, 10)))


def structure(kind, el, v):
    """cell (A), symbols, fractional positions; v = volume per formula unit (A3)."""
    if kind == 'hh':
        a = (4 * v) ** (1 / 3); return a * S.FCC, list(el), np.array([(0, 0, 0), (.25,) * 3, (.5,) * 3])
    if kind == 'pnma':
        abc = np.array([6.148, 3.670, 7.017]); abc *= (4 * v / abc.prod()) ** (1 / 3); f = []
        for x, z in ((.0212, .1803), (.1420, .5609), (.7651, .6229)):
            f += [(x, .25, z), (.5 - x, .75, z + .5), (-x, .75, -z), (x + .5, .25, .5 - z)]
        return np.diag(abc), [e for e in el for _ in range(4)], np.array(f) % 1
    a = (3 * v / (.589 * 3 ** .5 / 2)) ** (1 / 3); cell = np.array([[a, 0, 0], [-a / 2, a * 3 ** .5 / 2, 0], [0, 0, .589 * a]])
    tri = lambda x, z: [(x, 0, z), (0, x, z), (-x, -x, z)]                                        # noqa: E731
    return cell, [el[0]] * 3 + [el[1]] * 3 + [el[2]] * 3, np.array(tri(.5946, .5) + tri(.2568, 0) + [(0, 0, .5), (1 / 3, 2 / 3, 0), (2 / 3, 1 / 3, 0)]) % 1


def text(tag, cell, sym, frac, k, calc, spin=False):
    t = S.text(tag, cell, sym, frac, 1, calc).replace(' 1 1 1 0 0 0', ' %d %d %d 0 0 0' % k).replace("smearing='gauss', degauss=0.002", "smearing='mv', degauss=0.01").replace('conv_thr=1d-9', 'conv_thr=1d-8')
    if spin:
        els = sorted(set(sym), key=sym.index); t = t.replace("smearing='mv'", "nspin=2, " + ''.join(f'starting_magnetization({i + 1})={dict(V=.3, Fe=.3, Co=.2).get(e, 0.)}, ' for i, e in enumerate(els)) + "smearing='mv'")
    return t


def energy(out):
    return float(re.findall(r'^!\s+total energy\s+=\s+(\S+)', out, re.M)[-1]) * Q.RY


def main(np_):
    os.makedirs(WD, exist_ok=True); r = json.load(open(RES)) if os.path.exists(RES) else {}; screen = json.load(open(S.RES))
    for n in LIST:
        el = S.LIST[n][1]; a = screen[n]['a']; q = r.setdefault(n, {})
        for kind in ('hh', 'pnma', 'fe2p'):
            if kind in q:
                continue
            t = f'{n}_{kind}'
            try:
                cell, sym, frac = structure(kind, el, a ** 3 / 4 * (1 if kind == 'hh' else .9)); nf = len(sym) // 3
                out = Q.run_pw(t + '_vc', text(t + '_vc', cell, sym, frac, K[kind][0], 'vc-relax'), np_, WD); cell, frac = S.final_cell(out), Q.last_positions(out, len(sym))
                e = energy(Q.run_pw(t, text(t, cell, sym, frac, K[kind][1], 'scf'), np_, WD)) / nf; m = 0.
                if kind != 'hh' and set(el) & {'V', 'Fe', 'Co'}:
                    o = Q.run_pw(t + '_spin', text(t + '_spin', cell, sym, frac, K[kind][1], 'scf', spin=True), np_, WD); es = energy(o) / nf
                    if es < e:
                        e, m = es, float(re.findall(r'absolute magnetization\s+=\s+(\S+)', o)[-1]) / nf
                q[kind] = dict(E=e, volume=float(abs(np.linalg.det(cell))) / nf, moment=m, cell=np.linalg.norm(cell, axis=1).tolist())
            except Exception as x:                                                                # noqa: BLE001  one failed structure must not stop the list
                q[kind] = dict(error=str(x)[:200])
            json.dump(r, open(RES, 'w'), indent=1)
        o = [k for k in ('pnma', 'fe2p') if 'E' in q[k]]
        if 'E' in q['hh'] and o:
            b = min(o, key=lambda k: q[k]['E']); q['above'] = (q['hh']['E'] - q[b]['E']) / 3; json.dump(r, open(RES, 'w'), indent=1)
            print(f'{n}: half-Heusler {q["above"]:+.3f} eV per atom against {b} (moment {q[b]["moment"]:.2f} per formula unit); others ' + ', '.join(f'{k} {(q["hh"]["E"] - q[k]["E"]) / 3:+.3f}' for k in o), flush=True)
        else:
            print(n, 'FAILED', {k: v.get('error') for k, v in q.items() if isinstance(v, dict)}, flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(); p.add_argument('--np', type=int, default=4); p.add_argument('--nk', type=int); a = p.parse_args(); Q.NK = a.nk; main(a.np)
