"""In-plane lattice matching between two materials.

Each crystalline material offers a few low-index growth facets, each a 2D lattice (two in-plane vectors). Two facets match
when a supercell of one coincides with a supercell of the other up to a small strain (the Zur-McGill / ZSL construction,
pymatgen ZSLGenerator). The strain of a match is read from the 2x2 map T taking the film supercell onto the substrate supercell:
its singular values s1, s2 are the principal stretches, and strain = max |s_i - 1|.

Report per pair: the best 1:1 (pseudomorphic) strain and the best coincidence match with area <= max_area. Small-cell
coincidence (domain-matching epitaxy, e.g. 10:11) is physical for large mismatch; huge cells are not, so the score penalizes area.
van der Waals layered materials (struct hex-layered / R-3m-layered with a vdW gap) relax the matching requirement; amorphous
layers have no in-plane lattice (no epitaxy: match() returns None).
"""
from __future__ import annotations

import math
from functools import lru_cache

import numpy as np

S2 = math.sqrt(2.0)
S3 = math.sqrt(3.0)


def _hex(a):
    return np.array([[a, 0.0, 0.0], [0.5 * a, 0.5 * S3 * a, 0.0]])


def _sq(a):
    return np.array([[a, 0.0, 0.0], [0.0, a, 0.0]])


def _rect(a, b):
    return np.array([[a, 0.0, 0.0], [0.0, b, 0.0]])


def facets(m) -> dict[str, np.ndarray]:
    """2D surface lattices {facet: 2x3 vectors} of the material's common growth facets (bulk-terminated, unreconstructed)."""
    s, a = m.struct, m.a
    if s in ('diamond', 'zincblende', 'rocksalt', 'fluorite'):            # fcc Bravais lattice
        return {'(001)': _sq(a / S2), '(111)': _hex(a / S2), '(110)': _rect(a / S2, a)}
    if s == 'perovskite':                                                   # simple cubic
        return {'(001)': _sq(a), '(111)': _hex(a * S2), '(110)': _rect(a, a * S2)}
    if s in ('wurtzite', 'R-3m-layered', 'hex-layered'):
        return {'(0001)': _hex(a)}
    return {}


def _strain(film_sl, sub_sl):
    F = np.asarray(film_sl)[:, :2]
    S = np.asarray(sub_sl)[:, :2]
    T = np.linalg.solve(F, S)          # rows: F @ T = S  (film vectors mapped onto substrate vectors)
    sv = np.linalg.svd(T, compute_uv=False)
    return float(np.max(np.abs(sv - 1.0)))


@lru_cache(maxsize=None)
def _match_vectors(fa: tuple, sa: tuple, max_area: float, length_tol: float):
    from pymatgen.analysis.interfaces.zsl import ZSLGenerator
    fv = np.array(fa).reshape(2, 3)
    sv = np.array(sa).reshape(2, 3)
    zsl = ZSLGenerator(max_area_ratio_tol=length_tol * 3, max_area=max_area, max_length_tol=length_tol,
                       max_angle_tol=0.02, bidirectional=True)
    best = None
    try:
        for mt in zsl(fv, sv):
            st = _strain(mt.film_sl_vectors, mt.substrate_sl_vectors)
            area = float(mt.match_area)
            if best is None or (st, area) < (best[0], best[1]):
                best = (st, area)
    except Exception:
        return None
    return best


@lru_cache(maxsize=None)
def _direct(fa: tuple, sa: tuple):
    return _strain(np.array(fa).reshape(2, 3), np.array(sa).reshape(2, 3))


FACET_SYMMETRY = {'(001)': 'square', '(111)': 'hexagonal', '(0001)': 'hexagonal', '(110)': 'rectangular'}


def match(A, B, max_area=80.0, length_tol=0.06, only=None, same_symmetry=False):
    """Best lattice match of A on B over all facet pairs. Returns dict(facetA, facetB, strain_1to1, strain, area) or None
    when either material has no in-plane lattice (or no facet in `only`). strain: best coincidence strain within max_area (A^2) and length_tol;
    falls back to the 1:1 strain when no coincidence cell is found.
    same_symmetry: growth-compatibility filter for covalent/ionic (non-vdW) epitaxy. Only facets with the same in-plane point
    symmetry may pair (square-square, hexagonal-hexagonal, rectangular-rectangular). A coincidence cell can match a
    hexagonal net to a square one in area and lengths, but the film then nucleates in several rotational domains (e.g. GaN(0001)
    on Si(001): two domains 90 degrees apart, with a high density of domain boundaries), so such a pair is not a single-crystal
    interface. vdW epitaxy is exempt: the film's orientation is set by its own layers."""
    fA, fB = facets(A), facets(B)
    if only:                       # orientation constraint, e.g. {'(001)', '(0001)'}: keep only these facets
        fA = {k: v for k, v in fA.items() if k in only}
        fB = {k: v for k, v in fB.items() if k in only}
    if not fA or not fB:
        return None
    best = None
    for na, va in fA.items():
        for nb, vb in fB.items():
            if same_symmetry and FACET_SYMMETRY.get(na) != FACET_SYMMETRY.get(nb):
                continue
            ta, tb = tuple(va.ravel()), tuple(vb.ravel())
            s11 = _direct(ta, tb) if abs(np.linalg.det(va[:, :2]) / np.linalg.det(vb[:, :2]) - 1) < 0.3 else 9.9
            # only compare 1:1 between same-symmetry nets
            cm = _match_vectors(ta, tb, max_area, length_tol)
            st, area = (cm if cm else (s11, abs(np.linalg.det(vb[:, :2]))))
            st = min(st, s11)
            cell_b = abs(np.linalg.det(vb[:, :2]))
            # score: strain + small penalty per extra unit cell of the coincidence lattice
            score = st + 0.002 * max(0.0, area / cell_b - 1)
            row = dict(facetA=na, facetB=nb, strain_1to1=s11, strain=st, area=area, score=score)
            if best is None or score < best['score']:
                best = row
    return best
