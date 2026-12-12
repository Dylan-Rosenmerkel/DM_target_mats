"""Explicit Si(111)-H | layered absorber interface: interface dipole and band offset (Quantum ESPRESSO, PBE + D3).

Basic idea
----------
qe_slab_ip.py aligns each material to vacuum separately (the "natural" offset). A real interface adds a dipole D (charge
transfer, bond polarisation) that shifts every band of one side relative to the other. D comes out of three calculations in one
and the same cell and geometry:
    INT : Si slab (H on both faces) + absorber slab, relaxed with D3 van der Waals (Si frozen, absorber free)
    X   : the absorber slab alone (Si removed)
    SI  : the Si slab alone (absorber removed)
With Vm = macroscopic-average potential at the middle of a slab and Vvac = vacuum level of a single-slab run,
    D = (Vm_X - Vm_Si)_INT - [(Vm_X - Vvac)_X - (Vm_Si - Vvac)_SI]
The bulk references cancel, so D needs no strained bulk calculation. D is the difference between the explicit lineup and the
vacuum lineup of the same strained slabs. Assuming it barely depends on the coincidence strain (1-3 %), the best offset is
    Ev(X) - Ev(Si) = [Ev_vac(X) - Ev_vac(Si)]_qe_slab_ip  +  D          (D > 0 raises the absorber bands)

Cells: coincidence supercells of the absorber hexagonal net on Si(111) 1x1 (a_s = 3.840 A). The absorber takes the strain:
    Bi2Te3  sqrt3 x sqrt3 on Si 2x2   (+1.1 %)
    Bi2Se3  1x1 on Si 1x1             (-7.3 %, cheap first look; flagged)
    Sb2Te3  sqrt7 x sqrt7 on Si 3x3   (+2.1 %, large)

Usage: python qe_vdw_interface.py --mat Bi2Te3 --work $DMT_WORK/interfaces/vdw --np 4
Result: <work>/<mat>/dipole.json, merged into research/interfaces/results/dft_interface_dipoles.json.
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
import os

import numpy as np
from ase import Atoms
from ase.build import bulk, make_supercell, surface
from ase.io import read

import qe_slab_ip as Q

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.join(os.path.dirname(HERE), 'results', 'dft_interface_dipoles.json')
A_SI_SURF = 5.431 / math.sqrt(2)
CELLS = {'Bi2Te3': (2, 3, 2), 'Bi2Se3': (1, 1, 3), 'Sb2Te3': (3, 7, 2)}   # (Si n x n, absorber sqrt(m), number of QL)
GAP0 = 2.7            # initial H...X vertical distance (A); D3 relaxation sets the final one


def si_slab(n_sup, bilayers):
    s = surface(bulk('Si', 'diamond', a=5.431), (1, 1, 1), bilayers + 1, vacuum=8.0)
    s = Q.passivate_H(s, 'Si', 5.431 * math.sqrt(3) / 4, 1.48)
    return s.repeat((n_sup, n_sup, 1))


def supercell_matrix(cell2, m, target_angle):
    """Integer 2x2 matrix P (det = m) whose rows give two vectors of length sqrt(m) a at the target angle (60 or 120 deg)."""
    a = np.linalg.norm(cell2[0])
    for P in itertools.product(range(-3, 4), repeat=4):
        P = np.array(P).reshape(2, 2)
        if round(abs(np.linalg.det(P))) != m:
            continue
        v = P @ cell2[:, :2]
        l = np.linalg.norm(v, axis=1)
        if not np.allclose(l, math.sqrt(m) * a, rtol=1e-6):
            continue
        ang = np.degrees(np.arccos(np.dot(v[0], v[1]) / l[0] / l[1]))
        if abs(ang - target_angle) < 0.5 and np.linalg.det(P) > 0:
            M3 = np.eye(3, dtype=int); M3[:2, :2] = P
            return M3
    raise ValueError(m)


def absorber_slab(mat, m, nql, target_cell):
    conv = Q.tetradymite(mat)
    c = Q.TETRADYMITE[mat][3]
    s = Q.layer_cut(conv, nql, c / 3)
    cell = np.array(target_cell, float)
    ang_t = np.degrees(np.arccos(np.dot(cell[0], cell[1]) / np.linalg.norm(cell[0]) / np.linalg.norm(cell[1])))
    s = make_supercell(s, supercell_matrix(np.array(s.cell[:2]), m, ang_t))
    # map onto the Si supercell in-plane cell (absorber strained in-plane); keep z in A
    z = s.positions[:, 2].copy()
    frac = s.get_scaled_positions()
    pos = frac[:, 0:1] * cell[0] + frac[:, 1:2] * cell[1]
    pos[:, 2] = z
    strain = np.linalg.norm(cell[0]) / np.linalg.norm(s.cell[0]) - 1.0
    return Atoms(s.get_chemical_symbols(), positions=pos), float(strain)


def build(mat, bilayers=5, gap=None, shift=(0.0, 0.0)):
    n, m, nql = CELLS[mat]
    si = si_slab(n, bilayers)
    X, strain = absorber_slab(mat, m, nql, si.cell[:2])
    X.positions += shift[0] * si.cell[0] + shift[1] * si.cell[1]          # lateral registry (fractions of the Si supercell)
    top = si.positions[:, 2].max()                    # top H layer
    X.positions[:, 2] += top + (gap or GAP0) - X.positions[:, 2].min()
    both = si + X
    L = both.positions[:, 2].max() - both.positions[:, 2].min() + Q.VAC
    cell = np.array(si.cell); cell[2] = [0, 0, L]
    both.set_cell(cell); both.pbc = True
    both.positions[:, 2] += Q.VAC / 2 - both.positions[:, 2].min()
    nsi = len(si)
    return both, nsi, strain


def lineup(wd, tag, region_sets, windows):
    """Macro-average potential at the centre of each region (list of z-ranges) and the vacuum level (mean planar potential in
    the middle half of the vacuum, both sides)."""
    v, atoms = Q.potential(wd, tag)
    L = atoms.cell.lengths()[2]
    planar = v.mean(axis=(0, 1)); nz = len(planar); z = np.arange(nz) * L / nz
    out = {}
    for name, (z0, z1), w in zip(('A', 'B'), region_sets, windows):
        if z0 is None:
            continue
        mac = Q.macro(planar, L, [w])
        out[name] = float(np.interp(0.5 * (z0 + z1), z, mac))
    zat = atoms.positions[:, 2]
    zmin, zmax = zat.min(), zat.max()
    vac = (L - (zmax - zmin))
    zc = (zmax + vac / 2) % L
    d = np.abs(((z - zc + L / 2) % L) - L / 2)
    out['vac'] = float(planar[d < 0.25 * vac].mean())
    out['vac_spread'] = float(np.ptp(planar[d < 0.25 * vac]))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--mat', required=True, choices=sorted(CELLS))
    ap.add_argument('--work', default=os.path.join(os.environ.get('DMT_WORK', os.path.expanduser('~/work')), 'interfaces', 'vdw'))
    ap.add_argument('--np', type=int, default=4)
    ap.add_argument('--bilayers', type=int, default=5)
    ap.add_argument('--gap', type=float, default=None, help='fixed H...X vertical distance (A) instead of a D3 relaxation')
    ap.add_argument('--shift', type=float, nargs=2, default=(0.0, 0.0),
                    help='lateral shift of the absorber, fractions of the Si supercell vectors (registry scan)')
    ap.add_argument('--label', help='result key suffix for a geometry variant (own work dir), e.g. Bi2Se3_reg1')
    a = ap.parse_args()
    key = a.mat + (f'_{a.label}' if a.label else '')
    wd = os.path.join(a.work, key); os.makedirs(wd, exist_ok=True)
    both, nsi, strain = build(a.mat, a.bilayers, a.gap, a.shift)
    k = Q.kgrid(both, 26.0, slab=True)
    d3 = ", vdw_corr='dft-d3'"
    # 1. relax the absorber on the frozen Si slab
    fixed = [i < nsi for i in range(len(both))]
    if a.gap is None:
        both = Q.resume_positions(wd, 'int_relax', both)
        Q.run('int_relax', Q.pw_text('int_relax', both, k, slab=True, relax=True, extra_sys=d3, fixed=fixed), a.np, wd)
        rel = read(os.path.join(wd, 'int_relax.out'), format='espresso-out', index=-1)
        Q.clean(wd, 'int_relax')
    else:                     # large cells: rigid bulk-like absorber at a fixed distance (taken from the relaxed small cell)
        rel = both
    si, X = rel[:nsi], rel[nsi:]
    # 2. SCF of interface, absorber alone, Si alone (same cell)
    for tag, at in (('int', rel), ('x', X), ('si', si)):
        at = at.copy(); at.set_cell(rel.cell); at.pbc = True
        Q.run(tag, Q.pw_text(tag, at, k, slab=True, extra_sys=d3), a.np, wd)
    zs, zx = si.positions[:, 2], X.positions[:, 2]
    w_si = 5.431 / math.sqrt(3)
    c = Q.TETRADYMITE[a.mat][3]
    # absorber period from the relaxed cation layers: QL thickness + vdW gap
    cat = Q.TETRADYMITE[a.mat][0]
    zc = np.sort(np.unique(np.round([p[2] for p, s in zip(X.positions, X.get_chemical_symbols()) if s == cat], 2)))
    w_x = float(np.mean(zc[2:] - zc[:-2])) if len(zc) >= 4 else c / 3
    rs = ((zs.min(), zs.max()), (zx.min(), zx.max()))
    INT = lineup(wd, 'int', rs, (w_si, w_x))
    XX = lineup(wd, 'x', (None, rs[1]), (w_si, w_x))
    SS = lineup(wd, 'si', (rs[0], None), (w_si, w_x))
    for t in ('int', 'x', 'si'):
        Q.clean(wd, t)
    D = (INT['B'] - INT['A']) - ((XX['B'] - XX['vac']) - (SS['A'] - SS['vac']))
    dz = float(zx.min() - zs.max())
    res = dict(mat=key, shift=list(a.shift), cell=CELLS[a.mat], absorber_strain=strain, natoms=len(rel), gap_H_to_X_A=dz, window_x_A=w_x,
               INT=INT, X=XX, SI=SS, dipole_D_eV=float(D),
               note='Ev(X)-Ev(Si) = natural (qe_slab_ip) + D; D > 0 raises the absorber bands relative to Si')
    json.dump(res, open(os.path.join(wd, 'dipole.json'), 'w'), indent=1)
    allr = json.load(open(RESULTS)) if os.path.exists(RESULTS) else {}
    allr[key] = res
    json.dump(allr, open(RESULTS, 'w'), indent=1)
    print(json.dumps(res, indent=1))


if __name__ == '__main__':
    main()
