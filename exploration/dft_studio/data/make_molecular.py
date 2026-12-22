"""Build data/molecular.json: organic and molecular crystals, and single molecules in a box.

Organic crystals. The files of the usual databases may not be redistributed, so these are rebuilt from published cell constants:
  1. the molecule: idealised rings, optimised as an isolated molecule with GFN2-xTB (package tblite);
  2. the packing: centrosymmetric molecules sit on inversion centres in these crystals, so only their orientation is unknown. It is found by
     minimising the Williams exp-6 lattice energy (D. E. Williams, J. Chem. Phys. 47, 4680 (1967), set IV) from 300 random starts.
The result is a starting structure: relax the atoms with a van der Waals functional before computing properties. Agreement with the measured
herringbone angles is recorded with each entry. Urea, solid CO2, NH3 and polyethylene use the measured atomic positions; C60 is written with all
molecules in one orientation (real C60 rotates at room temperature). Run (only to rebuild): python data/make_molecular.py"""

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import numpy as np
from ase import Atoms
from ase.build import molecule
from ase.collections import g2
from ase.geometry import cellpar_to_cell
from ase.optimize import BFGS
from scipy.optimize import minimize
from scipy.spatial.transform import Rotation as Ro

from studio import structures as S
from studio.files import read_json, write_json

W = {
    ('C', 'C'): (349908.0, 3.60, 2376.5),
    ('C', 'H'): (36677.0, 3.67, 523.0),
    ('H', 'H'): (11104.0, 3.74, 114.2),
}  # kJ/mol, 1/A, kJ/mol A^6
OUT = []


def acene(n):
    """n fused rings in the xy plane, centred on the origin, long axis x; optimised with GFN2-xTB."""
    d = 1.40
    h = d * np.sqrt(3)
    C = []
    for r in range(n):
        x0 = (r - (n - 1) / 2) * h
        for a in np.arange(6) * np.pi / 3 + np.pi / 6:
            C.append([x0 + d * np.cos(a), d * np.sin(a), 0])
    C = np.array(C)
    keep = [i for i in range(len(C)) if all(np.linalg.norm(C[i] - C[j]) > 0.1 for j in range(i))]
    C = C[keep]
    H = []
    for c in C:
        nb = [x for x in C if 0.1 < np.linalg.norm(x - c) < 1.6]
        if len(nb) == 2:
            v = 2 * c - nb[0] - nb[1]
            H.append(c + 1.087 * v / np.linalg.norm(v))
    m = Atoms('C' * len(C) + 'H' * len(H), positions=np.vstack([C, H]))
    from tblite.ase import TBLite

    m.calc = TBLite(method='GFN2-xTB', verbosity=0)
    BFGS(m, logfile=None).run(fmax=0.005)
    m.positions -= m.get_center_of_mass()
    m.calc = None
    p = m.positions
    i = [int(np.argmin(np.linalg.norm(p + x, axis=1))) for x in p]
    m.positions = (p - p[i]) / 2  # exactly centrosymmetric
    return m


def pack(name, mol, cellpar, ops, centres, nfree, ref, angle_ref=None):
    """ops: symmetry copies (R fractional, t) of each independent molecule; centres: fractional centre of each independent molecule."""
    cell = cellpar_to_cell(cellpar)
    inv = np.linalg.inv(cell)
    el = mol.get_chemical_symbols()
    len(el)
    np.array(el)
    par = np.array([[W[tuple(sorted((a, b)))] for b in el] for a in el])
    T = np.array([[i, j, k] for i in range(-2, 3) for j in range(-2, 3) for k in range(-2, 3)]) @ cell

    def build(q):
        P, own = [], []
        for m in range(nfree):
            x = (Ro.from_rotvec(q[3 * m : 3 * m + 3]).apply(mol.positions)) @ inv + centres[m]
            for R, t in ops:
                P.append((x @ np.array(R).T + t) @ cell)
                own.append(m)
        return P, own

    def E(q):
        P, own = build(q)
        e = 0.0
        for a in range(len(P)):
            if own.index(own[a]) != a:
                continue  # one reference molecule per independent set
            for b in range(len(P)):
                c = P[b].mean(0) + T - P[a].mean(0)
                near = np.linalg.norm(c, axis=1) < 17
                if a == b:
                    near &= np.linalg.norm(T, axis=1) > 0.1
                D = P[b][None, None] + T[near][:, None, None] - P[a][None, :, None]
                r = np.maximum(np.linalg.norm(D, axis=-1), 1.0)
                e += 0.5 * (par[..., 0] * np.exp(-par[..., 1] * r) - par[..., 2] / r**6).sum()
        return e / nfree

    rng = np.random.default_rng(1)
    st = [
        np.concatenate([Ro.random(random_state=int(rng.integers(1 << 30))).as_rotvec() for _ in range(nfree)])
        for _ in range(300 if nfree == 1 else 600)
    ]
    e0 = np.array([E(q) for q in st])
    best = None
    for i in np.argsort(e0)[: 12 if nfree == 1 else 30]:
        r = minimize(
            E,
            st[i],
            method='Nelder-Mead' if nfree == 1 else 'Powell',
            options={'maxiter': 400, 'xatol': 1e-3, 'fatol': 1e-3} if nfree == 1 else {'maxiter': 12},
        )
        if best is None or r.fun < best.fun:
            best = r
    P, own = build(best.x)
    at = Atoms(el * len(P), positions=np.vstack(P), cell=cell, pbc=True)
    at.wrap()
    nrm = [np.linalg.svd(p - p.mean(0))[2][2] for p in P]
    ang = [np.degrees(np.arccos(min(1, abs(nrm[0] @ x)))) for x in nrm[1:]]
    keep = [
        i
        for i in range(len(at))
        if all(
            np.linalg.norm((lambda d: (d - np.round(d)) @ cell)((at.positions[i] - at.positions[j]) @ inv))
            > 0.3
            for j in range(i)
        )
    ]
    at = at[keep]
    print(
        f'{name}: E = {best.fun:.1f} kJ/mol, angles between molecular planes {np.round(sorted(set(np.round(ang, 1))), 1)} (published {angle_ref}), {len(at)} atoms, min {S.min_distance(at)["ratio"]:.2f}',
        flush=True,
    )
    return at, float(best.fun), max(ang) if ang else 0.0


def add(id, name, at, kind, ref, note='', gap=None, **k):
    d = S.to_dict(at)
    d['cell'] = np.round(d['cell'], 5).tolist()
    d['atoms'] = [[a[0], *[round(x, 5) for x in a[1:]]] for a in d['atoms']]
    sg = S.analyse(at)['spacegroup'] if kind != 'Molecule' else None
    OUT.append(
        dict(
            id='mol-' + id,
            name=name,
            formula=at.get_chemical_formula('hill', empirical=kind != 'Molecule'),
            source='molecular',
            proto_name=kind,
            spacegroup=sg,
            natoms=len(at),
            ref=ref,
            note=note,
            **({'gap_exp': gap} if gap else {}),
            **k,
            **d,
        )
    )


I3 = np.eye(3)
cr = 'Organic crystal'
note = 'Cell measured; molecular orientation found here by a lattice-energy search. Relax the atoms with a van der Waals functional first.'
pbca = [
    (I3, [0, 0, 0]),
    (np.diag([-1, -1, 1]), [0.5, 0, 0.5]),
    (np.diag([-1, 1, -1]), [0, 0.5, 0.5]),
    (np.diag([1, -1, -1]), [0.5, 0.5, 0]),
]
p21a = [(I3, [0, 0, 0]), (np.diag([-1, 1, -1]), [0.5, 0.5, 0])]
C = [
    (
        'benzene',
        'Benzene',
        1,
        [7.384, 9.424, 6.7585, 90, 90, 90],
        pbca,
        [[0, 0, 0]],
        1,
        'cell at 4 K: David et al., Physica B 180, 597 (1992)',
        '~90',
    ),
    (
        'naphthalene',
        'Naphthalene',
        2,
        [8.098, 5.953, 8.652, 90, 124.4, 90],
        p21a,
        [[0, 0, 0]],
        1,
        'cell at 92 K region: Brock, Dunitz, Acta Cryst. B 38, 2218 (1982)',
        '~52',
    ),
    (
        'anthracene',
        'Anthracene',
        3,
        [8.553, 6.016, 11.172, 90, 124.6, 90],
        p21a,
        [[0, 0, 0]],
        1,
        'cell: Brock, Dunitz, Acta Cryst. B 46, 795 (1990)',
        '~52',
    ),
    (
        'tetracene',
        'Tetracene',
        4,
        [6.0565, 7.8376, 13.0104, 77.127, 72.118, 85.792],
        [(I3, [0, 0, 0])],
        [[0, 0, 0], [0.5, 0.5, 0]],
        2,
        'cell: Holmes et al., Chem. Eur. J. 5, 3399 (1999)',
        '~51',
    ),
    (
        'pentacene',
        'Pentacene',
        5,
        [6.266, 7.775, 14.530, 76.475, 87.682, 84.684],
        [(I3, [0, 0, 0])],
        [[0, 0, 0], [0.5, 0.5, 0]],
        2,
        'cell: Mattheus et al., Acta Cryst. C 57, 939 (2001)',
        '~52',
    ),
]
which = sys.argv[1:] or [c[0] for c in C]
tmp = os.environ.get('STUDIO_TMP', HERE)
for id, nm, n, par, ops, cen, nf, ref, ang in C:
    fn = os.path.join(tmp, f'_pack_{id}.json')
    if id in which and not os.path.exists(fn):
        at, e, a = pack(nm, acene(n), par, ops, cen, nf, ref, ang)
        write_json(fn, dict(S.to_dict(at), E=e, angle=a))
if sys.argv[1:]:
    sys.exit()
for id, nm, _, _, _, _, _, ref, ang in C:
    d = read_json(os.path.join(tmp, f'_pack_{id}.json'))
    at = S.from_dict(d)
    add(
        id,
        nm,
        at,
        cr,
        ref,
        note
        + (
            f' Computed angle between neighbouring molecular planes {d["angle"]:.0f} deg (published {ang} deg).'
            if ang
            else ''
        ),
    )
from ase.spacegroup import crystal

add(
    'urea',
    'Urea',
    crystal(
        ['C', 'O', 'N', 'H', 'H'],
        [
            (0, 0.5, 0.3260),
            (0, 0.5, 0.5953),
            (0.1459, 0.6459, 0.1766),
            (0.2575, 0.7575, 0.2827),
            (0.1441, 0.6441, -0.0380),
        ],
        spacegroup=113,
        cellpar=[5.565, 5.565, 4.684, 90, 90, 90],
    ),
    cr,
    'neutron diffraction at 12 K: Swaminathan, Craven, McMullan, Acta Cryst. B 40, 300 (1984)',
)
add(
    'dry-ice',
    'Dry ice (CO2)',
    crystal(
        ['C', 'O'],
        [(0, 0, 0), (0.1185, 0.1185, 0.1185)],
        spacegroup=205,
        cellpar=[5.624, 5.624, 5.624, 90, 90, 90],
    ),
    'Molecular crystal',
    'Simon, Peters, Acta Cryst. B 36, 2750 (1980)',
)
add(
    'polyethylene',
    'Polyethylene',
    crystal(
        ['C', 'H', 'H'],
        [(0.044, 0.059, 0.25), (0.186, 0.060, 0.25), (0.011, 0.277, 0.25)],
        spacegroup=62,
        setting=1,
        cellpar=[7.40, 4.93, 2.534, 90, 90, 90],
    )
    if False
    else Atoms(
        'C4H8',
        scaled_positions=[
            (x, y, z)
            for q in ((0.044, 0.059), (0.186, 0.060), (0.011, 0.277))
            for x, y, z in (
                (q[0], q[1], 0.25),
                (-q[0], -q[1], 0.75),
                (0.5 - q[0], 0.5 + q[1], 0.75),
                (0.5 + q[0], 0.5 - q[1], 0.25),
            )
        ],
        cell=[7.40, 4.93, 2.534],
        pbc=True,
    ),
    'Polymer crystal',
    'Bunn, Trans. Faraday Soc. 35, 482 (1939)',
    note='X-ray structure of 1939: relax the atoms first.',
)
c60 = molecule('C60')
x = c60.positions - c60.get_center_of_mass()
mid = np.array([(x[i] + x[j]) / 2 for i in range(60) for j in range(i) if np.linalg.norm(x[i] - x[j]) < 1.42])
mid /= np.linalg.norm(mid, axis=1)[:, None]
b = mid[np.argmin(np.abs(mid @ mid[0]))]
c60.positions = x @ np.array([mid[0], b, np.cross(mid[0], b)]).T  # twofold axes along the cube edges
add(
    'c60',
    'C60 fullerene (fcc)',
    Atoms(
        c60.symbols,
        positions=c60.positions - c60.get_center_of_mass(),
        cell=14.17 / 2 * np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]]),
        pbc=True,
    ),
    'Molecular crystal',
    'cell at 300 K: Heiney et al., Phys. Rev. Lett. 66, 2911 (1991)',
    note='All molecules in one orientation; real C60 molecules rotate at room temperature.',
    gap=2.3,
)
OPEN = {
    'O2',
    'NO',
    'NO2',
    'OH',
    'CH',
    'CN',
    'NH',
    'NH2',
    'CH3',
    'C2H',
    'C2H3',
    'C2H5',
    'SH',
    'ClO',
    'SO',
    'S2',
    'Si2',
    'CCH',
    'HCO',
    'CH3O',
    'H2COH',
    'CH3CO',
    'CH3CH2O',
    'CH3S',
    'H3CNH2',
    'SiH3',
    'PH2',
    'CH2_s3B1d',
    'SiH2_s3B1d',
    'isobutene',
    'bicyclobutane',
}
for n in g2.names:
    m = molecule(n)
    if len(m) == 1:
        continue
    m.center(vacuum=5.0)
    m.pbc = True
    mom = float(np.sum(m.get_initial_magnetic_moments()))
    add(
        'g2-' + n.lower(),
        n.replace('_', ' '),
        m,
        'Molecule',
        'G2 test set geometry, MP2/6-31G(d): Curtiss et al., J. Chem. Phys. 106, 1063 (1997); from ASE',
        note='One molecule in a box with 5 A of empty space on each side. Use a single k-point.',
        magnetic=mom > 0 or None,
    )
write_json(os.path.join(HERE, 'molecular.json'), OUT, indent=None, separators=(',', ':'))
print(len(OUT), os.path.getsize(os.path.join(HERE, 'molecular.json')))
for r in OUT[:9]:
    at = S.from_dict(r)
    an = S.analyse(at)
    print(
        r['name'],
        r['formula'],
        len(at),
        an.get('sg_symbol'),
        round(an['density_g_cm3'], 3),
        an['min_distance'],
        an['warnings'],
    )
