"""Build data/library.json: the offline materials library of DFT Studio.

Three sources, always labelled in the interface:
  curated    measured (room temperature unless noted) lattice constants of well-known compounds, typed in here by prototype. These are
             standard textbook/handbook values entered from memory of the usual compilations, then machine-checked (tests/test_library.py:
             bond lengths against covalent/ionic radii, elements against ASE's reference table, overlaps with research/interfaces/data).
             Good starting structures; look up the original reference before quoting one in a paper.
  project    structures and gaps already used in this repository (CIF files, materials_seed.json, type2/wide-screen lists).
  prototype  AFLOW Library of Crystallographic Prototypes (Mehl et al., Comput. Mater. Sci. 136, S1 (2017)), as shipped in pymatgen
             (MIT licence). One real compound per structure type: useful as templates (swap the elements in the editor).
Run (needs ase, spglib, pymatgen; only to rebuild the file):  python data/make_library.py
"""

import gzip
import json
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
sys.path.insert(0, os.path.dirname(HERE))
from studio import structures as S

H = 1 / 3
T = 2 / 3


# prototype -> (space group, cell builder(a, b, c), [(role, x, y, z)], description)
def cub(a, *_):
    return [a, a, a, 90, 90, 90]


def hexa(a, c, *_):
    return [a, a, c, 90, 90, 120]


def tet(a, c, *_):
    return [a, a, c, 90, 90, 90]


def ort(a, b, c, *_):
    return [a, b, c, 90, 90, 90]


P = {
    'diamond': (227, cub, lambda p: [('A', 0, 0, 0)], 'Diamond'),  # origin choice 1: an atom at the corner
    'zincblende': (216, cub, lambda p: [('A', 0, 0, 0), ('B', 0.25, 0.25, 0.25)], 'Zincblende'),
    'rocksalt': (225, cub, lambda p: [('A', 0, 0, 0), ('B', 0.5, 0.5, 0.5)], 'Rock salt'),
    'cscl': (221, cub, lambda p: [('A', 0, 0, 0), ('B', 0.5, 0.5, 0.5)], 'Caesium chloride'),
    'fluorite': (
        225,
        cub,
        lambda p: [('A', 0, 0, 0), ('B', 0.25, 0.25, 0.25)],
        'Fluorite (A B2); antifluorite if A is the anion',
    ),
    'perovskite': (
        221,
        cub,
        lambda p: [('A', 0, 0, 0), ('B', 0.5, 0.5, 0.5), ('C', 0.5, 0.5, 0)],
        'Cubic perovskite A B C3',
    ),
    'halfheusler': (
        216,
        cub,
        lambda p: [('A', 0.5, 0.5, 0.5), ('B', 0.25, 0.25, 0.25), ('C', 0, 0, 0)],
        'Half-Heusler (B on the fourfold site between A and C)',
    ),
    'heusler': (
        225,
        cub,
        lambda p: [('A', 0.25, 0.25, 0.25), ('B', 0.5, 0.5, 0.5), ('C', 0, 0, 0)],
        'Full Heusler A2 B C',
    ),
    'fcc': (225, cub, lambda p: [('A', 0, 0, 0)], 'fcc'),
    'bcc': (229, cub, lambda p: [('A', 0, 0, 0)], 'bcc'),
    'a15': (223, cub, lambda p: [('A', 0.25, 0, 0.5), ('B', 0, 0, 0)], 'A15 (A3 B)'),
    'pyrite': (205, cub, lambda p: [('A', 0, 0, 0), ('B', p, p, p)], 'Pyrite (A B2)'),
    'skutterudite': (
        204,
        cub,
        lambda p: [('A', 0.25, 0.25, 0.25), ('B', 0, p[0], p[1])],
        'Skutterudite (A B3)',
    ),
    'spinel': (
        227,
        cub,
        lambda p: [('A', 0.125, 0.125, 0.125), ('B', 0.5, 0.5, 0.5), ('C', p, p, p)],
        'Spinel A B2 C4',
    ),
    'hcp': (194, hexa, lambda p: [('A', H, T, 0.25)], 'hcp'),
    'wurtzite': (186, hexa, lambda p: [('A', H, T, 0), ('B', H, T, p or 0.376)], 'Wurtzite'),
    'nias': (194, hexa, lambda p: [('A', 0, 0, 0), ('B', H, T, 0.25)], 'Nickel arsenide'),
    'hbn': (194, hexa, lambda p: [('A', H, T, 0.25), ('B', H, T, 0.75)], 'Hexagonal BN'),
    'graphite': (194, hexa, lambda p: [('A', 0, 0, 0.25), ('A', H, T, 0.25)], 'Graphite'),
    '2H': (194, hexa, lambda p: [('A', H, T, 0.25), ('B', H, T, p)], '2H transition-metal dichalcogenide'),
    '1T': (164, hexa, lambda p: [('A', 0, 0, 0), ('B', H, T, p)], '1T (CdI2) layered dichalcogenide'),
    'tetradymite': (
        166,
        hexa,
        lambda p: [('A', 0, 0, p[0]), ('B', 0, 0, 0), ('B', 0, 0, p[1])],
        'Tetradymite A2 B3 (quintuple layers)',
    ),
    'a7': (166, hexa, lambda p: [('A', 0, 0, p)], 'Rhombohedral A7 (Bi, Sb, As)'),
    'caal2si2': (
        164,
        hexa,
        lambda p: [('A', 0, 0, 0), ('B', H, T, p[0]), ('C', H, T, p[1])],
        'CaAl2Si2-type Zintl A B2 C2',
    ),
    'alb2': (191, hexa, lambda p: [('A', 0, 0, 0), ('B', H, T, 0.5)], 'AlB2'),
    'corundum': (167, hexa, lambda p: [('A', 0, 0, p[0]), ('B', p[1], 0, 0.25)], 'Corundum A2 B3'),
    'trigonalSe': (152, hexa, lambda p: [('A', p, 0, H)], 'Trigonal chains (Se, Te)'),
    'rutile': (136, tet, lambda p: [('A', 0, 0, 0), ('B', p, p, 0)], 'Rutile'),
    'anatase': (141, tet, lambda p: [('A', 0, 0.75, 0.125), ('B', 0, 0.75, 0.125 + p)], 'Anatase'),
    'chalcopyrite': (
        122,
        tet,
        lambda p: [('A', 0, 0, 0), ('B', 0, 0, 0.5), ('C', p, 0.25, 0.125)],
        'Chalcopyrite A B C2',
    ),
    'pbo': (129, tet, lambda p: [('A', 0.75, 0.25, 0), ('B', 0.25, 0.25, p)], 'PbO-type layers (FeSe)'),
    'thcr2si2': (
        139,
        tet,
        lambda p: [('A', 0, 0, 0), ('B', 0, 0.5, 0.25), ('C', 0, 0, p)],
        'ThCr2Si2 (122 compounds) A B2 C2',
    ),
    'betaSn': (141, tet, lambda p: [('A', 0, 0.75, 0.125)], 'beta-Sn'),
    'blackp': (64, ort, lambda p: [('A', 0, p[0], p[1])], 'Black phosphorus'),
    'ges': (
        62,
        ort,
        lambda p: [('A', p[0], 0.25, p[1]), ('B', p[2], 0.25, p[3])],
        'GeS-type layers (SnSe, SnS), Pnma',
    ),
    'stibnite': (
        62,
        ort,
        lambda p: [
            ('A', p[0], 0.25, p[1]),
            ('A', p[2], 0.25, p[3]),
            ('B', p[4], 0.25, p[5]),
            ('B', p[6], 0.25, p[7]),
            ('B', p[8], 0.25, p[9]),
        ],
        'Stibnite A2 B3, Pnma',
    ),
    'taas': (109, tet, lambda p: [('A', 0, 0, 0), ('B', 0, 0, p)], 'TaAs (Weyl semimetals)'),
    'kagome135': (
        191,
        hexa,
        lambda p: [('A', 0, 0, 0), ('B', 0.5, 0, 0.5), ('C', 0, 0, 0.5), ('C', H, T, p)],
        'CsV3Sb5 (kagome metals) A B3 C5',
    ),
    'elpasolite': (
        225,
        cub,
        lambda p: [('A', 0.25, 0.25, 0.25), ('B', 0, 0, 0), ('C', 0.5, 0.5, 0.5), ('D', p, 0, 0)],
        'Double perovskite (elpasolite) A2 B C D6',
    ),
    'h3s': (229, cub, lambda p: [('A', 0, 0.5, 0.5), ('B', 0, 0, 0)], 'H3S (superhydride) A3 B'),
    'lah10': (
        225,
        cub,
        lambda p: [('A', 0.5, 0.5, 0.5), ('B', 0.25, 0.25, 0.25), ('B', p, p, p)],
        'LaH10 (superhydride) A B10',
    ),
    'max211': (
        194,
        hexa,
        lambda p: [('A', H, T, p), ('B', H, T, 0.75), ('C', 0, 0, 0)],
        'MAX phase A2 B C (Cr2AlC)',
    ),
    'zrcusias': (
        129,
        tet,
        lambda p: [
            ('A', 0.25, 0.25, p[0]),
            ('B', 0.75, 0.25, 0.5),
            ('C', 0.25, 0.25, p[1]),
            ('D', 0.75, 0.25, 0),
        ],
        'ZrCuSiAs (1111 compounds) A B C D',
    ),
    'rp327': (
        139,
        tet,
        lambda p: [
            ('A', 0, 0, 0.5),
            ('A', 0, 0, p[0]),
            ('B', 0, 0, p[1]),
            ('C', 0, 0, 0),
            ('C', 0, 0, p[2]),
            ('C', 0, 0.5, p[3]),
        ],
        'Ruddlesden-Popper A3 B2 C7',
    ),
    'mnbi2te4': (
        166,
        hexa,
        lambda p: [('A', 0, 0, 0), ('B', 0, 0, p[0]), ('C', 0, 0, p[1]), ('C', 0, 0, p[2])],
        'MnBi2Te4 (septuple layers) A B2 C4',
    ),
}
# rows: prototype | entries "A-B-C a [b] [c]; ..."  optional /param  optional gap: g=value (eV, d|i|m) ; m = metal or semimetal
D = """
diamond | Si 5.431 g=1.17i; Ge 5.658 g=0.744i; C 3.567 g=5.48i; Sn 6.489 g=0m
zincblende | Ga-As 5.653 g=1.519d; In-As 6.058 g=0.417d; In-Sb 6.479 g=0.235d; Ga-Sb 6.096 g=0.812d; In-P 5.869 g=1.424d; Ga-P 5.451 g=2.35i; Al-As 5.661 g=2.23i; Al-P 5.464 g=2.5i; Al-Sb 6.136 g=1.69i; B-N 3.616 g=6.2i; B-P 4.538 g=2.1i; B-As 4.777 g=1.8i; Zn-S 5.409 g=3.8d; Zn-Se 5.668 g=2.82d; Zn-Te 6.104 g=2.39d; Cd-S 5.818 g=2.5d; Cd-Se 6.077 g=1.74d; Cd-Te 6.481 g=1.606d; Hg-Te 6.461 g=0m; Hg-Se 6.085 g=0m; Cu-Cl 5.416 g=3.4d; Cu-Br 5.691 g=3.07d; Cu-I 6.054 g=3.1d; Ag-I 6.495 g=2.9d; Si-C 4.360 g=2.42i; Be-S 4.870 g=5.5i; Be-Se 5.139 g=4.0i; Be-Te 5.626 g=2.8i; Ga-N 4.50 g=3.3d; In-N 4.98 g=0.6d; Al-N 4.38 g=5.3i
wurtzite | Ga-N 3.189 5.185 g=3.50d; Al-N 3.112 4.982 /0.382 g=6.2d; In-N 3.545 5.703 g=0.7d; Zn-O 3.250 5.207 /0.382 g=3.44d; Zn-S 3.823 6.261 g=3.9d; Cd-S 4.136 6.714 g=2.58d; Cd-Se 4.299 7.010 g=1.83d; Be-O 2.698 4.377 /0.378 g=10.6d; Ag-I 4.592 7.510 g=3.0d
rocksalt | Pb-S 5.936 g=0.286d; Pb-Se 6.124 g=0.165d; Pb-Te 6.462 g=0.19d; Sn-Te 6.327 g=0.2d; Na-Cl 5.640 g=8.5d; Li-F 4.027 g=14.2d; Na-F 4.634 g=11.5d; K-Cl 6.293 g=8.7d; K-Br 6.600 g=7.4d; K-I 7.066 g=6.3d; Na-Br 5.977 g=7.1d; Na-I 6.473 g=5.9d; K-F 5.347 g=10.8d; Li-Cl 5.130 g=9.4d; Li-Br 5.501 g=7.6d; Rb-Cl 6.581 g=8.5d; Rb-I 7.342 g=6.3d; Rb-Br 6.854 g=7.2d; Li-H 4.083 g=5.0d; Mg-O 4.212 g=7.8d; Ca-O 4.811 g=7.0d; Sr-O 5.160 g=5.9d; Ba-O 5.539 g=4.2d; Cd-O 4.695 g=0.9i; Mn-O 4.445 g=3.9d; Ni-O 4.177 g=4.3d; Co-O 4.260 g=2.6d; Fe-O 4.31 g=2.4d; Mg-S 5.201 g=4.6i; Ca-S 5.695 g=4.4i; Ca-Se 5.924 g=3.9i; Sr-S 6.020 g=4.3i; Sr-Se 6.246 g=3.8i; Ba-S 6.389 g=3.9i; Ba-Se 6.595 g=3.6i; Ba-Te 7.007 g=3.1i; Eu-O 5.144 g=1.12d; Eu-S 5.968 g=1.65i; Ag-Cl 5.549 g=3.2i; Ag-Br 5.775 g=2.7i; Ti-C 4.328 g=0m; Ti-N 4.241 g=0m; V-N 4.139 g=0m; Zr-N 4.578 g=0m; Zr-C 4.698 g=0m; Hf-N 4.525 g=0m; Hf-C 4.638 g=0m; Nb-N 4.392 g=0m; Nb-C 4.470 g=0m; Ta-C 4.455 g=0m; Sc-N 4.501 g=0.9i; La-N 5.301; Y-N 4.894; La-Sb 6.488 g=0m; La-Bi 6.578 g=0m; La-As 6.137 g=0m; Sc-As 5.487 g=0m; Er-As 5.743 g=0m; Sn-As 5.7221 g=0m
cscl | Cs-Cl 4.123 g=8.3d; Cs-Br 4.286 g=7.3d; Cs-I 4.567 g=6.2d; Tl-Cl 3.834 g=3.4i; Tl-Br 3.985 g=3.0i; Ni-Al 2.887 g=0m; Fe-Al 2.909 g=0m; Co-Al 2.862 g=0m; Cu-Zn 2.950 g=0m; Fe-Rh 2.987 g=0m; Ag-Mg 3.314 g=0m; Ni-Ti 3.015 g=0m; Au-Zn 3.149 g=0m
fluorite | Ca-F 5.463 g=11.8i; Sr-F 5.800 g=11.2i; Ba-F 6.200 g=11.0i; Cd-F 5.388 g=8.4i; Ce-O 5.411 g=3.2d; Th-O 5.597 g=5.8d; U-O 5.471 g=2.1i; Pb-F 5.942 g=5.8i; Eu-F 5.843; Si-Mg 6.351 g=0.77i; Ge-Mg 6.388 g=0.74i; Sn-Mg 6.765 g=0.36i; Pb-Mg 6.836 g=0m; O-Li 4.619 g=8.0d; O-Na 5.55 g=4.8d; O-K 6.436 g=4.0d; S-Li 5.710; S-Na 6.526 g=2.4d; Si-Co 5.365 g=0m; Si-Ni 5.406 g=0m; Al-Au 5.997 g=0m
perovskite | Sr-Ti-O 3.905 g=3.25i; Ba-Ti-O 4.000 g=3.2i; K-Ta-O 3.988 g=3.6i; Ba-Zr-O 4.193 g=5.3i; Ba-Sn-O 4.116 g=3.1i; Cs-Pb-I 6.289 g=1.73d; Cs-Pb-Br 5.874 g=2.3d; Cs-Pb-Cl 5.605 g=3.0d; Cs-Sn-I 6.219 g=1.3d; K-Mg-F 3.989 g=10.2; K-Mn-F 4.182; Cs-Ca-F 4.523; Ba-Li-F 3.995 g=9.5; Sr-V-O 3.843 g=0m; Pb-Ti-O 3.970 g=3.4i; Sr-Hf-O 4.114; Sr-Fe-O 3.850 g=0m
halfheusler | Ti-Ni-Sn 5.94 g=0.12i; Zr-Ni-Sn 6.110 g=0.18i; Hf-Ni-Sn 6.080 g=0.2i; Ti-Co-Sb 5.884 g=1.0i; Zr-Co-Sb 6.068; Nb-Fe-Sb 5.950 g=0.5i; Li-Zn-As 5.940 g=1.5d; Li-Zn-P 5.765 g=2.0d; Li-Cd-As 6.260; Lu-Pt-Bi 6.574 g=0m; Y-Pt-Bi 6.640 g=0m; La-Pt-Bi 6.829 g=0m; La-Au-Sn 6.565; Lu-Pt-Sb 6.457; Y-Pd-Bi 6.640; Lu-Pd-Bi 6.566; Ti-Fe-Sb 5.96; Mn-Ni-Sb 5.927 g=0m
heusler | Co-Mn-Si 5.654 g=0m; Fe-V-Al 5.761 g=0m; Ni-Mn-Ga 5.825 g=0m; Cu-Mn-Al 5.95 g=0m; Co-Ti-Sn 6.073 g=0m
fcc | Al 4.050 g=0m; Cu 3.615 g=0m; Ag 4.085 g=0m; Au 4.078 g=0m; Ni 3.524 g=0m; Pd 3.891 g=0m; Pt 3.924 g=0m; Pb 4.951 g=0m; Ir 3.839 g=0m; Rh 3.803 g=0m; Ca 5.588 g=0m; Sr 6.085 g=0m; Yb 5.485 g=0m; Ar 5.256 g=14.2d; Kr 5.706 g=11.6d; Xe 6.197 g=9.3d; Ne 4.429 g=21.5d
bcc | Li 3.51 g=0m; Na 4.29 g=0m; K 5.33 g=0m; Rb 5.70 g=0m; Cs 6.14 g=0m; Fe 2.866 g=0m; Cr 2.885 g=0m; V 3.024 g=0m; Nb 3.301 g=0m; Ta 3.303 g=0m; Mo 3.147 g=0m; W 3.165 g=0m; Ba 5.02 g=0m; Eu 4.58 g=0m
hcp | Mg 3.209 5.211 g=0m; Zn 2.665 4.947 g=0m; Cd 2.979 5.618 g=0m; Ti 2.951 4.684 g=0m; Zr 3.232 5.147 g=0m; Hf 3.195 5.051 g=0m; Co 2.507 4.069 g=0m; Ru 2.706 4.282 g=0m; Re 2.761 4.458 g=0m; Os 2.734 4.319 g=0m; Be 2.286 3.584 g=0m; Sc 3.309 5.268 g=0m; Y 3.648 5.732 g=0m; Tl 3.456 5.525 g=0m
a15 | Nb-Sn 5.289 g=0m; V-Si 4.725 g=0m; Nb-Al 5.187 g=0m; V-Ga 4.817 g=0m; Nb-Ge 5.14 g=0m
pyrite | Fe-S 5.418 /0.3848 g=0.95i; Mn-S 6.102 /0.4012; Co-S 5.538 /0.3898 g=0m; Ni-S 5.687 /0.3945 g=0.3i; Ru-S 5.610 /0.3879 g=1.3i; Pt-As 5.967 /0.383; Pt-Sb 6.440 /0.3753 g=0.11i; Au-Sb 6.658 /0.3760 g=0m
skutterudite | Co-Sb 9.036 /0.3351,0.1602 g=0.05d; Ir-Sb 9.250 /0.3407,0.1538 g=0.14d; Rh-Sb 9.232 /0.3420,0.1517; Co-As 8.205 /0.3442,0.1514
spinel | Mg-Al-O 8.083 /0.2624 g=7.8d; Zn-Al-O 8.086 /0.2636 g=3.9d; Zn-Ga-O 8.334 /0.2617 g=4.6d; Co-Al-O 8.103 /0.2640; Cd-Cr-Se 10.735 /0.2650; Zn-Fe-O 8.441 /0.2604
nias | Ni-As 3.619 5.034 g=0m; Mn-As 3.72 5.71 g=0m; Fe-S 3.45 5.88; Cr-Te 3.98 6.21 g=0m; Mn-Te 4.148 6.711 g=1.3i; Ni-Sb 3.94 5.14 g=0m; Co-Sb 3.87 5.19 g=0m; Au-Sn 4.322 5.523 g=0m; Cr-Sb 4.12 5.47 g=0m
hbn | B-N 2.504 6.661 g=6.0i
graphite | C 2.461 6.708 g=0m
2H | Mo-S 3.160 12.294 /0.621 g=1.29i; Mo-Se 3.289 12.927 /0.621 g=1.1i; W-S 3.153 12.323 /0.6225 g=1.35i; W-Se 3.282 12.960 /0.6211 g=1.2i; Mo-Te 3.519 13.964 /0.621 g=1.0i; Nb-Se 3.445 12.550 /0.6172 g=0m; Nb-S 3.324 11.950 /0.617 g=0m; Ta-S 3.316 12.070 /0.618 g=0m; Ta-Se 3.434 12.696 /0.618 g=0m
1T | Ti-Se 3.540 6.008 /0.2550 g=0m; Ti-S 3.407 5.695 /0.2501 g=0.3i; Zr-S 3.662 5.813 /0.2590 g=1.7i; Zr-Se 3.770 6.138 /0.2570 g=1.2i; Hf-S 3.635 5.837 /0.2500 g=2.0i; Hf-Se 3.748 6.159 /0.2550 g=1.1i; Sn-S 3.648 5.899 /0.2500 g=2.2i; Sn-Se 3.811 6.137 /0.2500 g=1.0i; Pt-S 3.543 5.039 /0.2270 g=0.8i; Pt-Se 3.728 5.081 /0.2550 g=0m; Pt-Te 4.026 5.221 /0.2540 g=0m; Cd-I 4.244 6.835 /0.2492 g=3.2i; Pb-I 4.557 6.979 /0.2675 g=2.5d; Mg-Br 3.810 6.260 /0.2500; Ni-Te 3.843 5.265 /0.2500 g=0m; Co-Te 3.804 5.417 /0.2500 g=0m; Ti-Te 3.777 6.498 /0.2628 g=0m; Ta-S 3.365 5.853 /0.2500 g=0m; V-Se 3.352 6.104 /0.2500 g=0m
tetradymite | Bi-Se 4.143 28.636 /0.4000,0.2110 g=0.3i; Bi-Te 4.386 30.497 /0.4000,0.2097 g=0.15i; Sb-Te 4.264 30.458 /0.3988,0.2128 g=0.21i
a7 | Bi 4.546 11.862 /0.2339 g=0m; Sb 4.307 11.273 /0.2335 g=0m; As 3.760 10.547 /0.2271 g=0m
caal2si2 | Ca-Al-Si 4.130 7.145 /0.630,0.270 g=0m; Mg-Mg-Sb 4.568 7.229 /0.634,0.228 g=0.5i; Mg-Mg-Bi 4.671 7.403 /0.630,0.226 g=0m; Ca-Zn-Sb 4.441 7.464 /0.631,0.256; Ca-Cd-Sb 4.649 7.597 /0.6322,0.2371; Eu-Cd-As 4.440 7.328 /0.6333,0.2463; Eu-Cd-Sb 4.698 7.723 /0.633,0.240; Yb-Zn-Sb 4.446 7.426 /0.631,0.258; Yb-Cd-Sb 4.647 7.569 /0.632,0.236; Sr-Zn-Sb 4.500 7.716 /0.632,0.264
alb2 | Mg-B 3.086 3.524 g=0m; Al-B 3.005 3.254 g=0m; Ti-B 3.028 3.228 g=0m; Zr-B 3.169 3.530 g=0m; Hf-B 3.141 3.470 g=0m; Ta-B 3.098 3.227 g=0m
corundum | Al-O 4.759 12.991 /0.3522,0.3063 g=8.8d; Cr-O 4.959 13.594 /0.3475,0.3057 g=3.4i; Fe-O 5.035 13.747 /0.3553,0.3059 g=2.1i; Ti-O 5.158 13.611 /0.3447,0.3128 g=0.1; V-O 4.952 14.003 /0.3463,0.3118 g=0m; Ga-O 4.983 13.433 /0.3554,0.3049 g=5.3i
trigonalSe | Se 4.366 4.954 /0.2254 g=1.85d; Te 4.457 5.929 /0.2633 g=0.33d
rutile | Ti-O 4.594 2.959 /0.3049 g=3.03d; Sn-O 4.737 3.186 /0.3056 g=3.6d; Ru-O 4.492 3.107 /0.3058 g=0m; Ir-O 4.505 3.159 /0.3077 g=0m; Mn-O 4.398 2.873 /0.3046; Ge-O 4.395 2.860 /0.3060 g=4.7d; Pb-O 4.957 3.388 /0.3067 g=0.6; Mg-F 4.621 3.052 /0.3029 g=10.8; Zn-F 4.703 3.134 /0.3030 g=7.8; V-O 4.555 2.851 /0.3001 g=0m; Fe-F 4.697 3.309 /0.3010; Mn-F 4.873 3.310 /0.3050
anatase | Ti-O 3.785 9.514 /0.2081 g=3.2i
chalcopyrite | Cu-Fe-S 5.289 10.423 /0.2574 g=0.5; Cu-In-Se 5.782 11.619 /0.2350 g=1.04d; Cu-Ga-Se 5.614 11.022 /0.2590 g=1.68d; Cu-In-S 5.523 11.133 /0.2290 g=1.53d; Cu-Ga-S 5.351 10.484 /0.2539 g=2.43d; Ag-Ga-S 5.757 10.304 /0.2908 g=2.7d; Ag-Ga-Se 5.992 10.886 /0.2760 g=1.83d; Ag-In-Se 6.104 11.713 /0.2580 g=1.24d; Zn-Ge-P 5.463 10.710 /0.2582 g=2.05i; Zn-Sn-P 5.651 11.302 /0.2390 g=1.66d; Cd-Ge-As 5.945 11.216 /0.2785 g=0.57d; Zn-Ge-As 5.672 11.153 /0.2500 g=1.15d; Cd-Sn-As 6.094 11.918 /0.2620 g=0.26d; Cd-Sn-P 5.901 11.514 /0.2650 g=1.17d; Zn-Si-P 5.400 10.441 /0.2691 g=2.1i; Cu-In-Te 6.179 12.360 /0.2250 g=1.0d
pbo | Fe-Se 3.773 5.526 /0.2670 g=0m; Fe-Te 3.822 6.277 /0.2800 g=0m
thcr2si2 | Ba-Fe-As 3.963 13.017 /0.3545 g=0m; Sr-Fe-As 3.924 12.364 /0.3600 g=0m; Ca-Fe-As 3.887 11.758 /0.3665 g=0m; Ce-Cu-Si 4.105 9.933 /0.3780 g=0m; Ba-Mn-As 4.169 13.473 /0.3613 g=0.03i; U-Ru-Si 4.128 9.574 /0.3710 g=0m
betaSn | Sn 5.832 3.182 g=0m
blackp | P 3.314 10.478 4.376 /0.1034,0.0806 g=0.33d
ges | Sn-Se 11.501 4.153 4.445 /0.1180,0.1035,0.8548,0.4793 g=0.86i; Sn-S 11.200 3.987 4.334 /0.1194,0.1198,0.8508,0.4793 g=1.1i; Ge-S 10.470 3.641 4.299 /0.1218,0.1064,0.8507,0.5023 g=1.65i; Ge-Se 10.840 3.834 4.390 /0.1210,0.1060,0.8540,0.5000 g=1.1i
stibnite | Sb-S 11.311 3.836 11.229 /0.0293,0.6741,0.3505,0.4642,0.0499,0.1234,0.3753,0.0614,0.2078,0.8083 g=1.7i
taas | Ta-As 3.4348 11.641 /0.417 g=0m; Ta-P 3.318 11.363 /0.417 g=0m; Nb-As 3.452 11.679 /0.417 g=0m; Nb-P 3.334 11.376 /0.417 g=0m
kagome135 | Cs-V-Sb 5.4949 9.3085 /0.7421 g=0m; K-V-Sb 5.4818 8.9477 /0.7532 g=0m; Rb-V-Sb 5.4715 9.0733 /0.7498 g=0m
elpasolite | Cs-Ag-Bi-Br 11.25 /0.2510 g=2.2i; Cs-Ag-Bi-Cl 10.777 /0.2513 g=2.8i
h3s | H-S 3.089 g=0m
lah10 | La-H 5.102 /0.120 g=0m
max211 | Cr-Al-C 2.857 12.81 /0.086 g=0m; Ti-Al-C 3.04 13.60 /0.084 g=0m
zrcusias | La-Fe-As-O 4.0353 8.7409 /0.1415,0.6512 g=0m
rp327 | Sr-Ti-O 3.900 20.37 /0.316,0.098,0.1945,0.0956 g=3.2i
mnbi2te4 | Mn-Bi-Te 4.334 40.93 /0.4249,0.1333,0.2944 g=0.2d
"""
STOICH = {
    'fluorite': (1, 2),
    'perovskite': (1, 1, 3),
    'heusler': (2, 1, 1),
    'a15': (3, 1),
    'pyrite': (1, 2),
    'skutterudite': (1, 3),
    'spinel': (1, 2, 4),
    '2H': (1, 2),
    '1T': (1, 2),
    'tetradymite': (2, 3),
    'caal2si2': (1, 2, 2),
    'alb2': (1, 2),
    'corundum': (2, 3),
    'rutile': (1, 2),
    'anatase': (1, 2),
    'chalcopyrite': (1, 1, 2),
    'thcr2si2': (1, 2, 2),
    'stibnite': (2, 3),
    'kagome135': (1, 3, 5),
    'elpasolite': (2, 1, 1, 6),
    'h3s': (3, 1),
    'lah10': (1, 10),
    'max211': (2, 1, 1),
    'rp327': (3, 2, 7),
    'mnbi2te4': (1, 2, 4),
}
NOTE = {
    'h3s': 'Lattice at about 150 GPa. It is stable only under pressure.',
    'lah10': 'Lattice at about 150 GPa. It is stable only under pressure.',
}
# Measured magnetic order: kind, ordering temperature (K), ordered moment (Bohr magnetons per magnetic atom) and, where it is simple, the
# pattern as magnetism.orders() writes it. Literature values, rounded; sources differ by a few kelvin.
FERRO, ANTI = 'ferromagnet', 'antiferromagnet'
MAGNET = {
    'Fe-bcc': (FERRO, 1043, 2.2),
    'Co-hcp': (FERRO, 1388, 1.7),
    'Ni-fcc': (FERRO, 627, 0.6),
    'EuO-rocksalt': (FERRO, 69, 7),
    'EuS-rocksalt': (FERRO, 16.5, 7),
    'MnAs-nias': (FERRO, 318, 3.4),
    'CoS2-pyrite': (FERRO, 120, 0.9),
    'CdCr2Se4-spinel': (FERRO, 130, 3),
    'MnNiSb-halfheusler': (FERRO, 730, 4),
    'Co2MnSi-heusler': (FERRO, 985, None),
    'Co2TiSn-heusler': (FERRO, 355, None),
    'Ni2MnGa-heusler': (FERRO, 376, None),
    'Cu2MnAl-heusler': (FERRO, 630, None),
    'MnO-rocksalt': (ANTI, 118, 4.6, '[1 1 1] ↑↓'),
    'FeO-rocksalt': (ANTI, 198, None, '[1 1 1] ↑↓'),
    'CoO-rocksalt': (ANTI, 291, 3.8, '[1 1 1] ↑↓'),
    'NiO-rocksalt': (ANTI, 525, 1.9, '[1 1 1] ↑↓'),
    'KMnF3-perovskite': (ANTI, 88, None, '[1 1 1] ↑↓'),
    'MnF2-rutile': (ANTI, 67, 5, '[1 0 0] ↑↓'),
    'FeF2-rutile': (ANTI, 78, 3.8, '[1 0 0] ↑↓'),
    'MnTe-nias': (ANTI, 307, None, '[0 0 1] ↑↓'),
    'CrSb-nias': (ANTI, 705, 3, '[0 0 1] ↑↓'),
    'Cr2O3-corundum': (ANTI, 307, None),
    'Fe2O3-corundum': (ANTI, 955, None),
    'CuFeS2-chalcopyrite': (ANTI, 823, 3.9),
    'BaMn2As2-thcr2si2': (ANTI, 625, 3.9),
    'BaFe2As2-thcr2si2': (ANTI, 140, 0.9),
    'EuCd2As2-caal2si2': (ANTI, 9.5, None, '[0 0 1] ↑↓'),
    'EuCd2Sb2-caal2si2': (ANTI, 7.4, None, '[0 0 1] ↑↓'),
    'MnBi2Te4-mnbi2te4': (ANTI, 24, None, '[0 0 1] ↑↓'),
    'UO2-fluorite': (ANTI, 30.8, 1.7),
    'Cr-bcc': ('antiferromagnet (spin-density wave)', 311, None),
}
# Crystals of the table D that the project has with a measured structure file, or that were typed twice. Old links lead to the other one.
DOUBLES = {'cur-Mg2Si-fluorite', 'cur-FeS2-pyrite', 'cur-MoTe2-2H'}


def magnet(key):
    m = MAGNET.get(key)
    return {'magnet': {k: v for k, v in zip(('order', 'T', 'moment', 'pattern'), m) if v}} if m else {}


def curated():
    out = []
    for line in D.strip().splitlines():
        proto, body = [x.strip() for x in line.split('|')]
        sg, cellf, sitef, desc = P[proto]
        for ent in body.split(';'):
            m = re.match(r'(\S+)\s+([\d. ]+?)\s*(?:/([\d.,]+))?\s*(?:g=([\d.]+)([dim]?))?$', ent.strip())
            assert m, ent
            els = m[1].split('-')
            lat = [float(x) for x in m[2].split()]
            par = [float(x) for x in m[3].split(',')] if m[3] else None
            par = par[0] if par and len(par) == 1 else par
            role = dict(zip('ABCD', els))
            sites = [[role[r], *[round(v, 6) for v in (x, y, z)]] for r, x, y, z in sitef(par)]
            st = STOICH.get(proto, (1,) * len(els))
            cnt = {}
            for e, n in zip(els, st):
                cnt[e] = cnt.get(e, 0) + n
            f = ''.join(e + (str(n) if n > 1 else '') for e, n in cnt.items())
            if (
                proto == 'fluorite' and els[1] in ('Li', 'Na', 'K', 'Mg') and els[0] not in ('Ca',)
            ):  # antifluorite: cation first
                f = els[1] + '2' + els[0]
            out.append(
                {
                    'id': f'cur-{f}-{proto}',
                    'name': f,
                    'formula': f,
                    'source': 'curated',
                    'proto': proto,
                    'proto_name': desc,
                    'spacegroup': sg,
                    **({'setting': 1} if proto == 'diamond' else {}),
                    'cellpar': cellf(*lat),
                    'sites': sites,
                    'gap_exp': float(m[4]) if m[4] else None,
                    'gap_type': {'d': 'direct', 'i': 'indirect', 'm': 'metal or semimetal', '': None}[
                        m[5] or ''
                    ],
                    **magnet(f'{f}-{proto}'),
                    **({'note': NOTE[proto]} if proto in NOTE else {}),
                }
            )
    missing = set(MAGNET) - {r['id'][4:] for r in out}
    assert not missing, missing
    return [r for r in out if r['id'] not in DOUBLES]


def full_cell(at):
    return {
        'cell': [[round(x, 8) for x in v] for v in at.cell.tolist()],
        'atoms': [
            [s, *[round(float(x) % 1.0, 8) for x in p]]
            for s, p in zip(at.get_chemical_symbols(), at.get_scaled_positions())
        ],
    }


def project():
    from ase.io import read

    F = [
        (
            'dft/SrSn2As2/COD_1008468.cif',
            'SrSn2As2',
            0.039,
            'direct-ish (r2SCAN+SOC of this project; no measured value)',
            'Measured structure, COD 1008468, with the inversion symmetry that the refinement left open: the atoms move by 0.01 Å, as much as the error of the measurement. The main target material of this project.',
            False,
        ),
        (
            'data/structures/SrSn2Sb2_start.cif',
            'SrSn2Sb2',
            None,
            None,
            'Starting structure of the project chain (computed, not measured).',
            False,
        ),
        (
            'data/structures/SrCd2As2_start.cif',
            'SrCd2As2',
            None,
            None,
            'Starting structure of the project chain (computed, not measured).',
            False,
        ),
        ('dft/ZrTe5/ZrTe5_expt.cif', 'ZrTe5', 0.025, None, 'Measured structure used by the project.', True),
        ('research/interfaces/data/cod/CrSi2_1532201.cif', 'CrSi2', 0.35, 'indirect', 'COD 1532201', True),
        (
            'research/interfaces/data/cod/FeS2_pyrite_5000115.cif',
            'FeS2 (pyrite)',
            0.95,
            'indirect',
            'COD 5000115',
            True,
        ),
        (
            'research/interfaces/data/cod/FeSi2_beta_2106045.cif',
            'beta-FeSi2',
            0.85,
            None,
            'COD 2106045',
            True,
        ),
        ('research/interfaces/data/cod/Mg2Si_1010412.cif', 'Mg2Si', 0.77, 'indirect', 'COD 1010412', True),
        (
            'research/interfaces/data/cod/MoTe2_2H_2310465.cif',
            '2H-MoTe2',
            0.88,
            'indirect',
            'COD 2310465',
            True,
        ),
    ]
    out = []
    for f, name, g, gt, note, meas in F:
        at = read(os.path.join(REPO, f))
        more = S.nearly(at)
        at = more['atoms'] if more else at
        out.append(
            dict(
                id='prj-' + re.sub(r'\W', '', name),
                name=name,
                formula=S.formula(at),
                source='project',
                proto_name='Project structure',
                gap_exp=g if meas else None,
                gap_note=None if meas else (f'{g} eV, {gt}' if g else None),
                gap_type=gt if meas else None,
                note=note,
                file=f,
                **full_cell(at),
            )
        )
    sys.path.insert(0, os.path.join(REPO, 'dft', 'SrCd2Sb2'))
    try:
        import structure as repository_structure

        at = repository_structure.relaxed('r2scan')
        out.append(
            dict(
                id='prj-SrCd2Sb2',
                name='SrCd2Sb2',
                formula='SrCd2Sb2',
                source='project',
                proto_name='Project structure',
                gap_exp=None,
                note='dft/SrCd2Sb2/structure.py, the second target material of this project.',
                file='dft/SrCd2Sb2/structure.py',
                **full_cell(at),
            )
        )
    except Exception as e:  # noqa: BLE001
        print('SrCd2Sb2 builder:', e)
    return out


# The collection of prototypes has mistakes. Found by comparing every bond with the sizes of its atoms and every volume with the other
# crystals of the shelf. Repaired where the measured lattice constants settle it, left out where the positions of the atoms are wrong.
def _cell(*cellpar):
    return lambda at: at.set_cell(cellpar, scale_atoms=True)


def _bct(a, c):
    return lambda at: at.set_cell(np.array([[-a, a, c], [a, -a, c], [a, a, -c]]) / 2, scale_atoms=True)


def _volume(per_atom):
    return lambda at: at.set_cell(
        at.cell[:] * (per_atom * len(at) / at.get_volume()) ** (1 / 3), scale_atoms=True
    )


def _swap(a, b):
    def f(at):
        at.symbols = [{a: b, b: a}.get(e, e) for e in at.symbols]

    return f


REPAIR = {
    'A2B_oP24_61_2c_c': _cell(5.449, 5.138, 9.174, 90, 90, 90),  # brookite: 3.449 was a slip of the pen
    'A_cI16_206_c': _bct(6.636, 6.636),  # Si III
    'A_tI2_139_a-287': _bct(3.2523, 4.9461),  # In: axes of the face-centred cell in a body-centred one
    'AB_tP4_131_c_e': _cell(3.47, 3.47, 6.11, 90, 90, 90),  # PtS: the same
    'AB_hR2_166_a_b': _volume(3.79**3 / 4),  # CuPt: bonds of 3.1 A instead of 2.7
    'ABC_oP6_59_a_a_a': _swap('C', 'Cl'),  # ClCN: chlorine sat in the middle
}
WRONG = {
    'ABC_cP12_198_a_a_a': 'Ni-Sb 1.03 A',
    'sigma_tP30_136_bf2ij': 'a made-up composition, with atoms 1.26 A apart',
    'AB_mP4_11_e_e': 'Ti-Ni 1.45 A',
    'AB2_hP24_194_ef_fgh': 'Mg-Mg 1.46 A',
    'AB2_oF72_43_ab_3b': 'S-S 1.28 A',
    'A5B2_hR7_166_a2c_c': 'Mo-B 1.57 A',
    'A2B_hP18_180_fi_bd': 'Mg-Mg 2.05 A',
    'AB_oP8_62_c_c-73': 'Fe-B 1.67 A',
    'A2B_oP12_19_2a_a': 'Ag-Se 2.07 A',
    'A2B_mC48_15_ae3f_2f': 'O-O 1.97 A in coesite, where 2.6 is usual',
    'A2B_oC12_36_2a_a': 'Br-Br 2.49 A in HgBr2',
}


def prototypes():
    import pymatgen.analysis.prototypes as pr
    from pymatgen.core import Structure

    d = pr.__path__[0] if hasattr(pr, '__path__') else os.path.dirname(pr.__file__)
    with gzip.open(os.path.join(d, 'aflow_prototypes.json.gz')) as f:
        raw = json.load(f)
    out, seen = [], set()
    for r in raw:
        s = r.get('snl', r)
        st = (
            Structure.from_dict(
                {k: v for k, v in s.items() if k in ('lattice', 'sites', '@module', '@class', 'charge')}
            )
            if isinstance(s, dict)
            else s.structure
        )
        if not st.is_ordered or len(st) > 120:
            continue
        from ase import Atoms

        at = Atoms(
            [x.specie.symbol for x in st], scaled_positions=st.frac_coords, cell=st.lattice.matrix, pbc=True
        )
        tag = r['tags']
        i = f'aflow-{tag["aflow"]}'
        if i in seen:
            i += f'-{len(seen)}'
        seen.add(i)
        key = i.removeprefix('aflow-')
        if key in WRONG:
            continue
        if key in REPAIR:
            REPAIR[key](at)
        name = tag.get('mineral') or st.composition.reduced_formula
        out.append(
            dict(
                id=i,
                name=f'{st.composition.reduced_formula}'
                + (f' ({name})' if name != st.composition.reduced_formula else ''),
                formula=st.composition.reduced_formula,
                source='prototype',
                proto_name=f'AFLOW {tag["aflow"]}'
                + (f', {tag["strukturbericht"]}' if tag.get('strukturbericht') not in (None, 'None') else ''),
                gap_exp=None,
                **full_cell(at),
            )
        )
    return out


def fold(own, types):
    """Leaves out structure types that show a crystal which is there already, and notes their names under `also` of that entry."""

    def key(r):
        at = S.primitive(S.from_dict(r))
        return (S.analyse(at)['spacegroup'], *sorted(at.get_chemical_symbols())), at.get_volume()

    mine = [(*key(r), r) for r in own]
    rest = []
    for r in types:
        k, v = key(r)
        twin = next((x for q, w, x in mine if q == k and 1 / 1.3 < v / w < 1.3), None)
        if twin:
            twin.setdefault('also', []).append(r['id'])
        else:
            rest.append(r)
    return own + rest


if __name__ == '__main__':
    lib = fold(curated() + project(), prototypes())
    ids = [x['id'] for x in lib]
    assert len(set(ids)) == len(ids), [i for i in ids if ids.count(i) > 1]
    with open(os.path.join(HERE, 'library.json'), 'w') as f:
        f.write('[\n' + ',\n'.join(json.dumps(x, separators=(',', ':')) for x in lib) + '\n]\n')
    print(
        {s: sum(x['source'] == s for x in lib) for s in ('curated', 'project', 'prototype')},
        os.path.getsize(os.path.join(HERE, 'library.json')) // 1024,
        'kB',
    )
