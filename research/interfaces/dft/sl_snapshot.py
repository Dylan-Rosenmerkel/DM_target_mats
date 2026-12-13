"""Lineup of a (110) superlattice from a snapshot of its running relaxation (qe_offset.py --orientation 110 --apar mean).

Use: watch how the band offset converges with the relaxation, without waiting for (or stopping) the run.
    python sl_snapshot.py --A Si --B AlAs [--work $DMT_WORK/interfaces/SiAlAs110_mean] [--tag s12]

It copies tmp_sl/sl.save (density + xml) into <work>/snap_<tag>, runs pp.x (1 process) on the copy and applies the same lineup
as qe_offset.main110, reusing the finished bulk references in <work>.

The trap it avoids: during a relax, pw.x writes the NEXT BFGS positions into data-file-schema.xml right after an SCF, while
charge-density.dat still holds the density of the PREVIOUS positions. A lineup from that copy pairs ions and electrons from
different steps, which creates a dipole of 4 pi e^2 Z delta / A, about 2 eV for a 0.01 A shift of an InAs slab. Our first Si|InAs
and Si|AlAs snapshots (+2.33, -0.21, -0.26 eV, with curved macroscopic profiles) were wrong this way. Here the xml positions are
reset to those of the last completed SCF (the printed ATOMIC_POSITIONS block before it, or the input for SCF 1).
"""
from __future__ import annotations

import argparse
import json
import math
import os
import re
import shutil
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import qe_offset as q          # noqa: E402


def density_positions(out_txt, in_txt, nat):
    """Fractional positions of the last completed SCF in a pw.x relax output (the density on disk belongs to them)."""
    n_scf = len(re.findall(r'^!', out_txt, re.M))
    blocks = [m.start() for m in re.finditer('ATOMIC_POSITIONS', out_txt)]
    if n_scf >= 2 and len(blocks) >= n_scf - 1:
        src = out_txt[blocks[n_scf - 2]:]            # block k is printed after SCF k and is used by SCF k+1
    else:
        src = in_txt[in_txt.index('ATOMIC_POSITIONS'):]
    lines = src.splitlines()[1:nat + 1]
    return np.array([[float(v) for v in l.split()[1:4]] for l in lines]), n_scf


def reset_positions(xml_path, frac):
    """Overwrite the <output> atomic positions (bohr) of a QE xml with the given fractional positions."""
    xs = open(xml_path).read()
    i0 = xs.index('<output>')
    cellm = re.search(r'<cell>(.*?)</cell>', xs[i0:], re.S).group(1)
    cell = np.array([list(map(float, re.search(f'<{a}>(.*?)</{a}>', cellm, re.S).group(1).split())) for a in ('a1', 'a2', 'a3')])
    cart = frac @ cell
    k = [0]

    def sub(m):
        r = m.group(1) + ' '.join(f'{v:.15e}' for v in cart[k[0]]) + m.group(3)
        k[0] += 1
        return r
    out = re.sub(r'(<atom name="[^"]+" index="\d+">)([^<]*)(</atom>)', sub, xs[i0:])
    if k[0] != len(frac):
        raise RuntimeError(f'{xml_path}: replaced {k[0]} positions, expected {len(frac)}')
    open(xml_path, 'w').write(xs[:i0] + out)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--A', required=True)
    ap.add_argument('--B', required=True)
    ap.add_argument('--nA', type=int, default=4)
    ap.add_argument('--nB', type=int, default=4)
    ap.add_argument('--ecut', type=float, default=80.0)
    ap.add_argument('--work')
    ap.add_argument('--tag', help='snapshot name (default: s<number of completed SCFs>)')
    ap.add_argument('--keep', action='store_true', help='keep the copied density and the potential files')
    a = ap.parse_args()
    q.ORIENT = '110'
    A, B = a.A, a.B
    wd = os.path.expanduser(a.work or os.path.join(os.environ.get('DMT_WORK', os.path.expanduser('~/work')), 'interfaces',
                                                   f'{A}{B}110_mean'))
    out_txt, in_txt = open(os.path.join(wd, 'sl.out')).read(), open(os.path.join(wd, 'sl.in')).read()
    nat = int(re.search(r'nat=(\d+)', in_txt).group(1))
    frac, n_scf = density_positions(out_txt, in_txt, nat)
    snap = os.path.join(wd, 'snap_' + (a.tag or f's{n_scf}'))
    os.makedirs(os.path.join(snap, 'tmp_sl', 'sl.save'), exist_ok=True)
    for f in ('charge-density.dat', 'data-file-schema.xml'):
        shutil.copy(os.path.join(wd, 'tmp_sl', 'sl.save', f), os.path.join(snap, 'tmp_sl', 'sl.save', f))
    reset_positions(os.path.join(snap, 'tmp_sl', 'sl.save', 'data-file-schema.xml'), frac)
    for f in ('pp_sl.done', 'sl.cube'):                  # a reused tag must not skip pp.x
        if os.path.exists(os.path.join(snap, f)):
            os.remove(os.path.join(snap, f))

    np_ = 1        # every reference below is finished, so nothing but pp.x runs
    aA = q.scan_a(A, wd, a.ecut, np_)
    aB = q.scan_a(B, wd, a.ecut, np_) if B != A else aA
    apar = 0.5 * (aA + aB)
    cA, cB = q.scan_c(A, apar, wd, a.ecut, np_, aA), q.scan_c(B, apar, wd, a.ecut, np_, aB)
    ref = {}
    for role, mat, aeq, c in (('A', A, aA, cA), ('B', B, aB, cB)):
        r = dict(eq=q.bulk_ref(mat, aeq, aeq, f'bulk_{mat}_eq', a.ecut, np_, wd, relax=False))
        r['strained'] = q.bulk_ref(mat, apar, c, f'bulk_{role}_s', a.ecut, np_, wd, relax=True)
        r['Delta'] = r['eq']['Ev_minus_Vsite'] - r['strained']['Ev_minus_Vsite']
        ref[role] = r
    sA, sB = cA / math.sqrt(8), cB / math.sqrt(8)
    _, _, _, z, mat_of = q.sl110(A, B, a.nA, a.nB, apar, cA, cB)
    pot, atoms = q.potential_and_atoms('sl', snap)
    planar = pot.mean(axis=(0, 1))
    Lz = atoms.cell.lengths()[2]
    mac = q.macro_average(planar, Lz, [sA, sB])
    zs = np.arange(len(planar)) * Lz / len(planar)
    zlA = sorted(set(round(zz, 6) for zz, m in zip(z, mat_of) if m == 'A'))
    zlB = sorted(set(round(zz, 6) for zz, m in zip(z, mat_of) if m == 'B'))
    zA, zB = 0.5 * (zlA[0] + zlA[-1]), 0.5 * (zlB[0] + zlB[-1])
    pick = lambda z0: float(mac[np.argmin(np.abs(zs - z0))])
    VA, VB = pick(zA), pick(zB)
    dS = (ref['B']['strained']['Ev_minus_Vbar'] + VB) - (ref['A']['strained']['Ev_minus_Vbar'] + VA)
    vs = q.site_potentials(pot, atoms)
    zr = atoms.positions[:, 2]
    cen = lambda zm, s: np.abs(zr - zm) < 1.01 * s
    vA, vB = float(vs[cen(zA, sA)].mean()), float(vs[cen(zB, sB)].mean())
    flat = lambda z0, d: float(np.ptp(mac[np.abs(zs - z0) < d]))
    _, ov = q.band_overlap(ref, VA, VB)
    res = dict(A=A, B=B, scf_step=n_scf, dV=VB - VA, dEv_strained=dS, dEv=dS + ref['B']['Delta'] - ref['A']['Delta'],
               dEv_core_route=(ref['B']['eq']['Ev_minus_Vsite'] + vB) - (ref['A']['eq']['Ev_minus_Vsite'] + vA),
               flat_A=flat(zA, sA), flat_B=flat(zB, sB), band_overlap=ov, Delta_A=ref['A']['Delta'], Delta_B=ref['B']['Delta'])
    np.savetxt(os.path.join(snap, 'potential_profile.dat'), np.c_[zs, planar, mac],
               header=f'z(A) planar(eV) macro(eV); slab middles {zA:.3f} / {zB:.3f} A')
    json.dump(res, open(os.path.join(snap, 'snap.json'), 'w'), indent=1)
    if not a.keep:
        shutil.rmtree(os.path.join(snap, 'tmp_sl'))
        for f in ('sl.pot', 'sl.cube'):
            if os.path.exists(os.path.join(snap, f)):
                os.remove(os.path.join(snap, f))
    print(json.dumps(res, indent=1))


if __name__ == '__main__':
    main()
