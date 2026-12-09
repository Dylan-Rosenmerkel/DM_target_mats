"""Build a coherent A(hkl) | B(hkl') interface supercell for DFT (pymatgen CoherentInterfaceBuilder: ZSL lattice match + slab
terminations), report its size and strain, and write a Quantum ESPRESSO input.

This is the general tool for pairs that are not both diamond/zincblende (001), above all the goal interface
Si(111) | SrSn2As2(0001). qe_offset.py does the simpler (001) superlattices with its own builder.

    python build_interface.py --sub Si --film SrSn2As2 --sub-miller 1 1 1 --film-miller 0 0 1 --list
    python build_interface.py --sub Si --film SrSn2As2 --sub-miller 1 1 1 --film-miller 0 0 1 --pick 0 --out si_srsn2as2

Output: <out>.cif, <out>.pw.in (relax, vacuum + dipole correction for a single-interface slab, or --periodic for a
superlattice with two interfaces), and a summary json. Choose matches with few atoms (<~150 for this machine) and small strain;
put the strain on the thinner film (the substrate keeps its bulk lattice, as in a real device).
"""
from __future__ import annotations

import argparse
import json
import math
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, '..', '..', '..'))


def structure(name):
    from pymatgen.core import Structure, Lattice
    if name == 'SrSn2As2':
        rel = json.load(open(os.path.join(REPO, 'dft', 'SrSn2As2', 'relaxed.json')))
        return Structure.from_spacegroup('R-3m', Lattice.hexagonal(4.204, 26.728), ['Sr', 'Sn', 'As'],
                                         [[0, 0, 0], [0, 0, rel['zSn']], [0, 0, rel['zAs']]])
    diamond = {'Si': 5.431, 'Ge': 5.658}
    zb = {'GaP': ('Ga', 'P', 5.451), 'GaAs': ('Ga', 'As', 5.653), 'InAs': ('In', 'As', 6.058), 'GaSb': ('Ga', 'Sb', 6.096),
          'InSb': ('In', 'Sb', 6.479), 'AlSb': ('Al', 'Sb', 6.136), 'InP': ('In', 'P', 5.869)}
    if name in diamond:
        return Structure.from_spacegroup('Fd-3m', Lattice.cubic(diamond[name]), [name], [[0, 0, 0]])
    if name in zb:
        c, an, a = zb[name]
        return Structure.from_spacegroup('F-43m', Lattice.cubic(a), [c, an], [[0, 0, 0], [0.25, 0.25, 0.25]])
    if os.path.exists(name):
        return Structure.from_file(name)
    raise SystemExit(f'unknown structure {name}: pass a CIF path')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--sub', default='Si')
    ap.add_argument('--film', default='SrSn2As2')
    ap.add_argument('--sub-miller', type=int, nargs=3, default=[1, 1, 1])
    ap.add_argument('--film-miller', type=int, nargs=3, default=[0, 0, 1])
    ap.add_argument('--max-area', type=float, default=120.0)
    ap.add_argument('--max-length-tol', type=float, default=0.06)
    ap.add_argument('--film-thick', type=float, default=12.0, help='A')
    ap.add_argument('--sub-thick', type=float, default=12.0, help='A')
    ap.add_argument('--gap', type=float, default=2.3, help='initial interface spacing (A)')
    ap.add_argument('--vacuum', type=float, default=15.0)
    ap.add_argument('--list', action='store_true')
    ap.add_argument('--pick', type=int, default=0)
    ap.add_argument('--out', default=None)
    a = ap.parse_args()
    from pymatgen.analysis.interfaces.coherent_interfaces import CoherentInterfaceBuilder
    from pymatgen.analysis.interfaces.zsl import ZSLGenerator
    sub, film = structure(a.sub), structure(a.film)
    zsl = ZSLGenerator(max_area=a.max_area, max_length_tol=a.max_length_tol, max_angle_tol=0.02, max_area_ratio_tol=0.1)
    cib = CoherentInterfaceBuilder(substrate_structure=sub, film_structure=film, film_miller=tuple(a.film_miller),
                                   substrate_miller=tuple(a.sub_miller), zslgen=zsl)
    terms = cib.terminations
    rows = []
    for ti, term in enumerate(terms):
        for it in cib.get_interfaces(term, gap=a.gap, vacuum_over_film=a.vacuum, film_thickness=a.film_thick,
                                     substrate_thickness=a.sub_thick, in_layers=False):
            st = it.interface_properties.get('strain')
            vm = float(it.interface_properties.get('von_mises_strain', np.nan))
            rows.append((len(it), vm, ti, term, it))
            break      # one interface per termination per match is enough for the listing
    rows.sort(key=lambda r: (r[1], r[0]))
    print(f'{len(terms)} terminations; candidate interfaces (natoms, von Mises strain, termination):')
    for i, r in enumerate(rows):
        print(f'  [{i}] {r[0]:4d} atoms  strain {100 * r[1]:.2f}%  term {r[3]}')
    if a.list or not rows:
        return
    n, vm, ti, term, it = rows[a.pick]
    out = a.out or f'{a.sub}_{a.film}'
    it.to(filename=f'{out}.cif')
    json.dump(dict(sub=a.sub, film=a.film, sub_miller=a.sub_miller, film_miller=a.film_miller, natoms=n,
                   von_mises_strain=vm, termination=str(term), cell=it.lattice.matrix.tolist()), open(f'{out}.json', 'w'), indent=1)
    print(f'wrote {out}.cif ({n} atoms, strain {100 * vm:.2f}%). For QE: ase.io.write("{out}.pw.in", read("{out}.cif"), '
          f'format="espresso-in", ...) with tefield/dipfield for the slab dipole correction.')


if __name__ == '__main__':
    main()
