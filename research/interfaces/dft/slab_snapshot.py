"""Ev vs vacuum of a slab from a snapshot of its running relaxation (qe_slab_ip.py), without waiting for or stopping the run.

    python slab_snapshot.py --key Si_001 [--mat Si --surface 001] [--work $DMT_WORK/interfaces/ip] [--tag s7]

Copies tmp_slab/slab.save (density + xml) into <work>/<key>/snap_<tag>, resets the xml positions to those the density belongs
to (sl_snapshot.density_positions: pw.x writes the NEXT BFGS positions before the density), runs pp.x (1 process) and applies
the lineup of qe_slab_ip.main with the finished bulk references of the same directory:
    Ev_vac = [Ev - Vbar]_bulk_sr + Vmacro_mid(slab) - V_vac(slab) + dSOC_VBM.
Use: watch Ev_vac converge along the relaxation; a relax can be capped once it is stable. Writes snap.json.
"""
from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import qe_slab_ip as S          # noqa: E402
from sl_snapshot import density_positions, reset_positions  # noqa: E402


def bulk_ref(wd, tag, soc):
    from ase.io.cube import read_cube_data
    v, _ = read_cube_data(os.path.join(wd, f'{tag}.cube'))
    vb, cb = S.edges(wd, tag, soc)
    return float(vb - (v * S.RY).mean()), float(cb - vb)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--key', required=True, help='result key / work subdirectory, e.g. Si_001')
    ap.add_argument('--mat', help='material (default: key up to the first underscore)')
    ap.add_argument('--surface', choices=['111', '001'])
    ap.add_argument('--work', default=os.path.join(os.environ.get('DMT_WORK', os.path.expanduser('~/work')), 'interfaces', 'ip'))
    ap.add_argument('--tag')
    a = ap.parse_args()
    mat = a.mat or a.key.split('_')[0]
    S.SURF = a.surface or ('001' if a.key.endswith('_001') else None)
    wd = os.path.join(os.path.expanduser(a.work), a.key)
    out_txt, in_txt = open(os.path.join(wd, 'slab.out')).read(), open(os.path.join(wd, 'slab.in')).read()
    nat = int(re.search(r'nat=(\d+)', in_txt).group(1))
    pos, n_scf = density_positions(out_txt, in_txt, nat)
    if re.search(r'ATOMIC_POSITIONS\s*\(?angstrom', in_txt):        # qe_slab_ip writes Angstrom positions and cell
        i = in_txt.index('CELL_PARAMETERS')
        cell = np.array([[float(v) for v in l.split()[:3]] for l in in_txt[i:].splitlines()[1:4]])
        frac = pos @ np.linalg.inv(cell)
    else:
        frac = pos
    snap = os.path.join(wd, 'snap_' + (a.tag or f's{n_scf}'))
    sv = os.path.join(snap, 'tmp_slab', 'slab.save')
    os.makedirs(sv, exist_ok=True)
    for f in ('charge-density.dat', 'data-file-schema.xml'):
        shutil.copy(os.path.join(wd, 'tmp_slab', 'slab.save', f), os.path.join(sv, f))
    reset_positions(os.path.join(sv, 'data-file-schema.xml'), frac)
    for f in ('pp_slab.done', 'slab.cube'):
        if os.path.exists(os.path.join(snap, f)):
            os.remove(os.path.join(snap, f))

    ev_sr, gap_sr = bulk_ref(wd, 'bulk_sr', False)
    ev_fr = bulk_ref(wd, 'bulk_fr', True)[0] if os.path.exists(os.path.join(wd, 'bulk_fr.cube')) else ev_sr   # --sr runs: no FR bulk (dSOC 0)
    _, windows = S.slab_cell(mat)
    v, atoms = S.potential(snap, 'slab')
    L = atoms.cell.lengths()[2]
    planar = v.mean(axis=(0, 1))
    n = len(planar); z = np.arange(n) * L / n
    zat = np.sort(atoms.positions[:, 2] % L)
    zmin, zmax = zat.min(), zat.max()
    vac_mid = (zmax + (zmin + L)) / 2.0
    dist = np.abs(((z - vac_mid + L / 2) % L) - L / 2)
    in_vac = dist < 0.25 * (L - (zmax - zmin))
    side_hi = in_vac & (((z - vac_mid) % L) < L / 2)
    V_hi, V_lo = float(planar[side_hi].mean()), float(planar[in_vac & ~side_hi].mean())
    mac = S.macro(planar, L, windows)
    zc = 0.5 * (zmin + zmax)
    Vmid = float(np.interp(zc, z, mac))
    res = dict(key=a.key, scf_step=n_scf, bulk_sr_Ev_minus_Vbar=ev_sr, dSOC_VBM=ev_fr - ev_sr, V_vac_hi=V_hi, V_vac_lo=V_lo,
               Vmacro_mid=Vmid, macro_flatness_eV=float(np.ptp(np.interp(zc + np.linspace(-1, 1, 9) * 0.15 * (zmax - zmin), z, mac))),
               Ev_vac_SR=ev_sr + Vmid - 0.5 * (V_hi + V_lo))
    res['Ev_vac'] = res['Ev_vac_SR'] + res['dSOC_VBM']
    # Macro window = the actual mean spacing of the interior atomic planes (outer two planes per side excluded). A slab whose
    # in-plane cell is fixed at the experimental lattice constant expands along z when PBE wants a larger lattice (CdSe: interior
    # (110) planes 2.149 -> ~2.18 A), and the bulk-spacing window then ripples (macro_flatness 0.15 eV, 2026-12-21).
    zp = []
    for zz in zat:
        if not zp or zz - zp[-1][-1] > 0.3:
            zp.append([zz])
        else:
            zp[-1].append(zz)
    zp = [float(np.mean(g)) for g in zp]
    if len(zp) >= 6:
        w = (zp[-3] - zp[2]) / (len(zp) - 5)
        mac2 = S.macro(planar, L, [w])
        res.update(window_auto=w, Vmacro_mid_auto=float(np.interp(zc, z, mac2)),
                   macro_flatness_auto_eV=float(np.ptp(np.interp(zc + np.linspace(-1, 1, 9) * 0.15 * (zmax - zmin), z, mac2))))
        res['Ev_vac_auto'] = ev_sr + res['Vmacro_mid_auto'] - 0.5 * (V_hi + V_lo) + res['dSOC_VBM']
    json.dump(res, open(os.path.join(snap, 'snap.json'), 'w'), indent=1)
    shutil.rmtree(os.path.join(snap, 'tmp_slab'))
    for f in ('slab.pot', 'slab.cube'):
        if os.path.exists(os.path.join(snap, f)):
            os.remove(os.path.join(snap, f))
    print(json.dumps(res, indent=1))


if __name__ == '__main__':
    main()
