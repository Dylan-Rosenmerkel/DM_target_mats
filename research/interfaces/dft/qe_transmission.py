"""Ballistic transmission T(E, k_par) across an A|B (001) interface with QE pwcond.x (Landauer-Buttiker; Choi-Ihm/Smogunov method).

What it adds to the band offset: an offset tells whether a carrier has the ENERGY to cross; T(E, k_par) also asks whether there is
a state with the same in-plane momentum k_par and a compatible symmetry on the other side. Example: Si's conduction minimum is
in six Delta valleys; on a (001) interface only the two valleys along [001] project onto k_par = 0, so a material whose conduction
states sit at Gamma couples only to those two (unless the interface scatters k_par, which a coincidence cell does by folding).

How (single-calculation route, pwcond prefixt): the relaxed superlattice of qe_offset.py (nA ML of A | nB ML of B, periodic) is
shifted so an A plane sits at z = 0 (pwcond requires it); pwcond then takes
    left lead      = one bulk period of A from the middle of the A slab   (0 .. bdl)
    scatt. region  = the rest of A, the interface, the start of B       (bdl .. bds)
    right lead     = one bulk period of B from the middle of the B slab   (bds .. bdr)
from the SAME self-consistent potential, so the two leads are automatically lined up (separate lead calculations would each have an
arbitrary potential zero, which is wrong for a heterojunction). Leads cut from an 8+8 ML superlattice are only approximately bulk:
a convergence check with thicker slabs is part of the validation.

Energies are relative to the Fermi level of the cell (Gaussian smearing 0.002 Ry puts it in the gap). The output tran_file has
T(E) summed over the k_par list; we also keep per-k values (pwcond prints them).

Usage (after qe_offset.py has finished in the same --work directory):
    python qe_transmission.py --A Si --B Ge --work ~/work/interfaces/SiGe001 --np 2
"""
from __future__ import annotations

import argparse
import json
import math
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qe_offset import run_pw, pw_input, BOHR   # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.join(os.path.dirname(HERE), 'results')


def relaxed_sl(wd):
    """Cell (A) and final crystal positions of the superlattice from sl.out (relax) or sl.in (scf)."""
    txt = open(os.path.join(wd, 'sl.in')).read()
    cell = [list(map(float, l.split())) for l in txt.split('CELL_PARAMETERS angstrom\n')[1].splitlines()[:3]]
    out = open(os.path.join(wd, 'sl.out')).read()
    blocks = out.split('ATOMIC_POSITIONS (crystal)')
    src = blocks[-1] if len(blocks) > 1 else txt.split('ATOMIC_POSITIONS crystal')[1]
    sym, frac = [], []
    for l in src.strip().splitlines():
        p = l.split()
        if len(p) < 4 or not re.match(r'^[A-Z][a-z]?$', p[0]):
            break
        sym.append(p[0]); frac.append([float(x) for x in p[1:4]])
    return np.array(cell), sym, np.array(frac)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--A', default='Si')
    ap.add_argument('--B', default='Ge')
    ap.add_argument('--work', required=True)
    ap.add_argument('--np', type=int, default=2)
    ap.add_argument('--ecut', type=float, default=80.0)
    ap.add_argument('--emin', type=float, default=-1.5)
    ap.add_argument('--emax', type=float, default=1.5)
    ap.add_argument('--de', type=float, default=0.1)
    ap.add_argument('--nk', type=int, default=4, help='k_par grid nk x nk (full zone), reduced to its C4v wedge')
    ap.add_argument('--gamma', action='store_true', help='unshifted grid (contains Gamma-bar, where 2 of the 6 Si Delta valleys project)')
    ap.add_argument('--suffix', default='', help='suffix for output files (keeps earlier runs)')
    a = ap.parse_args()
    wd = os.path.expanduser(a.work)
    off = json.load(open(os.path.join(wd, 'offset.json')))
    nA, nB = off['nA'], off['nB']
    cell, sym, frac = relaxed_sl(wd)
    Lz = cell[2, 2]
    z = frac[:, 2] * Lz
    order = np.argsort(z)
    zA = np.sort(z[:nA]); zB = np.sort(z[nA:])
    # shift: A plane 1 to z = 0 exactly (pwcond's init_cond requires an atom on the z = 0 plane), and every
    # boundary on an atomic plane so that each lead is exactly one bulk period (4 planes along (001))
    z0 = zA[1]
    zs = ((z - z0 + 1e-6) % Lz) - 1e-6                  # wrap without pushing the z=0 atom to Lz
    zs[np.abs(zs) < 1e-6] = 0.0
    frac2 = frac.copy(); frac2[:, 2] = zs / Lz
    alat = np.linalg.norm(cell[0])                      # pwcond lengths are in units of alat = |a1|
    zA_s = np.sort(zs[:nA]); zB_s = np.sort(zs[nA:])
    bdl = zA_s[4]                                        # left lead: A planes 0..3 (one bulk period)
    jb = (nB - 4) // 2                                   # right lead: 4 B planes centred in the B slab
    b_lo = zB_s[jb]
    b_hi = zB_s[jb + 4] if jb + 4 < nB else Lz + zA_s[0]
    tag = 'tr'
    extra = ", occupations='smearing', smearing='gaussian', degauss=0.002, nbnd=" + str(int(1.3 * len(sym) * 4 + 20))
    run_pw(tag, pw_input(tag, cell.tolist(), sym, frac2.tolist(), (8, 8, max(1, int(round(8 * cell[0, 0] * math.sqrt(2) / Lz)))),
                         a.ecut, extra_sys=extra), a.np, wd)
    # k_par list (units 2pi/alat, square in-plane cell)
    # irreducible wedge of the square in-plane zone (C4v: sign flips and x<->y), weights = star size
    sh = 0.0 if a.gamma else 0.5
    full = [((i + sh) / a.nk - 0.5, (j + sh) / a.nk - 0.5) for i in range(a.nk) for j in range(a.nk)]
    star = {}
    for kx, ky in full:
        key = tuple(sorted((round(abs(kx), 6), round(abs(ky), 6)), reverse=True))
        star[key] = star.get(key, 0) + 1
    ks = sorted(star); wk = [star[k] / len(full) for k in ks]
    nE = int(round((a.emax - a.emin) / a.de)) + 1
    _, _, pseudo = __import__('qe_offset').env()
    inp = (f"&inputcond\n  outdir='./tmp_{tag}', prefixt='{tag}', tran_file='trans{a.suffix}.dat', ikind=2, iofspin=1,\n"
           f"  bdl={bdl / alat:.6f}, bds={b_lo / alat:.6f}, bdr={b_hi / alat:.6f}, nz1=11,\n"
           f"  energy0={a.emax}, denergy={-a.de}, ewind=1.0, epsproj=1.d-3\n/\n"
           f"{len(ks)}\n" + ''.join(f'  {kx:.6f} {ky:.6f} {w:.6f}\n' for (kx, ky), w in zip(ks, wk)) + f"{nE}\n")
    out = run_pw('cond' + a.suffix, inp, a.np, wd, prog='pwcond.x', nk=False)
    tr = np.loadtxt(os.path.join(wd, f'trans{a.suffix}.dat'))
    # propagating channels per (k_par, E) in the left (A) and right (B) leads, in pwcond's loop order (k outer, E inner)
    txt = open(os.path.join(wd, f'cond{a.suffix}.out')).read().splitlines()
    nl = [int(l.split('=')[1]) for l in txt if 'Nchannels of the left' in l]
    nr = [int(l.split('=')[1]) for l in txt if 'Nchannels of the right' in l]
    res = dict(A=a.A, B=a.B, nA=nA, nB=nB, nk=a.nk, gamma=a.gamma, kpar=[list(k) for k in ks], wk=wk,
               channels_left=nl, channels_right=nr, bdl=bdl, bds=b_lo, bdr=b_hi, alat_A=alat,
               note='T(E): k_par-weighted sum over channels (C4v star weights); E relative to the supercell Fermi level; channels_* listed k-major',
               E=tr[:, 0].tolist(), T=tr[:, 1].tolist())
    json.dump(res, open(os.path.join(wd, f'transmission{a.suffix}.json'), 'w'), indent=1)
    os.makedirs(RESULTS, exist_ok=True)
    json.dump(res, open(os.path.join(RESULTS, f'transmission_{a.A}{a.B}001{a.suffix}.json'), 'w'), indent=1)
    print('T(E) written:', os.path.join(RESULTS, f'transmission_{a.A}{a.B}001{a.suffix}.json'))


if __name__ == '__main__':
    main()
