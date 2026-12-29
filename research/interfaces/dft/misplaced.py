"""Do the atoms of an Al-P half layer stay in their planes? Germanium on Si(001), relaxed stacks of the same 32 atoms:
    ideal     aluminium in the last silicon plane, phosphorus in the first germanium plane
    P_up      phosphorus one plane further into the germanium
    Al_down   aluminium one plane deeper in the silicon
    swapped   phosphorus in the silicon plane, aluminium in the germanium plane (the dipole points the wrong way)
Energy per moved atom (per pair for `swapped`; two contacts in the cell) against `ideal`, and the potential step. Cost E > 0 leaves a share of about exp(-E / kT) of the atoms in the wrong plane if they can move at
the growth temperature. Smearing in all four, because moved atoms can close the PBE gap. Not included: the surface during growth, where phosphorus likes to float up.

    python misplaced.py --np 4       -> ../results/misplaced.json"""
import argparse
import json
import os
import re

import numpy as np

import qe_dipole001 as C

RES = os.path.join(C.HERE, '..', 'results', 'misplaced.json')
WD = os.path.join(str(C.paths.WORK), 'interfaces', 'misplaced')
CASES = ('ideal', 'P_up', 'Al_down', 'swapped')
NA, NB = 7, 5


def cell(case, X='Ge', p='Al', n='P'):
    """The ideal stack with the foreign atoms of both contacts moved. Moved atoms trade places with a host atom."""
    c, sym, frac, host = C.cell(X, p, n, 1, na=NA, nb=NB); q = np.array(sym).reshape(-1, 2).tolist(); N = len(q)
    A, B, D, E = NA, NA + 1, N - 2, N - 1                       # planes: p, n (first contact), n, p (second contact)
    if case == 'P_up':
        for i, j in ((B, B + 1), (D, D - 1)):
            q[i][0], q[j][0] = q[j][0], q[i][0]
    if case == 'Al_down':
        for i, j in ((A, A - 1), (E, 0)):                      # the plane behind the last one is plane 0 of the next cell
            q[i][0], q[j][0] = q[j][0], q[i][0]
    if case == 'swapped':
        for i, j in ((A, B), (E, D)):
            q[i][0], q[j][0] = q[j][0], q[i][0]
    return c, [s for x in q for s in x], frac, host


def main(np_):
    os.makedirs(WD, exist_ok=True); r = json.load(open(RES)) if os.path.exists(RES) else {}; C.SMEAR = ", occupations='smearing', smearing='gauss', degauss=0.002"; C.Q.FTHR = '1d-3'
    for case in CASES:
        if case in r:
            continue
        c, sym, frac, host = cell(case); st = os.path.join(WD, case + '.out')
        if os.path.exists(st) and not os.path.exists(os.path.join(WD, case + '.done')):
            frac = C.Q.last_positions(open(st).read(), len(sym)) or frac
        out = C.pw(case, case, WD, np_, c, sym, frac, C.KRELAX, C.ecut(sym), calc='relax', ions=True); frac = C.Q.last_positions(out, len(sym)); V, L = C.Q.potential_cube(case, WD)
        s = C.step(V.mean(axis=(0, 1)), L[2], frac, host, 'Ge'); r[case] = dict(E=float(re.findall(r'^!\s+total energy\s+=\s+(\S+)', out, re.M)[-1]) * C.Q.RY, **s); json.dump(r, open(RES, 'w'), indent=1)
        print(f'{case}: {(r[case]["E"] - r["ideal"]["E"]) / 2:+.3f} eV per {"pair" if case == "swapped" else "atom"}, step {s["step"]:+.3f} eV, flat within {1e3 * max(s["flat_Si"], s["flat_X"]):.0f} meV', flush=True)


if __name__ == '__main__':
    q = argparse.ArgumentParser(); q.add_argument('--np', type=int, default=4); main(q.parse_args().np)
