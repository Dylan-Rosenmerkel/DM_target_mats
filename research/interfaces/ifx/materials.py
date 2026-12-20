"""Material records for interface screening: load the curated seed (and an optional Materials Project extension), expand alloy
families into discrete compositions, and fill in unknown electron affinities.

Band edges on an absolute (vacuum) scale come from the electron affinity chi:  Ec = -chi,  Ev = -(chi + Eg).
Where chi is unknown it is estimated from the Butler-Ginley rule: the mid-gap energy sits at minus the geometric mean of the
atoms' Mulliken electronegativities, chi_M = (IE1 + EA)/2 (J. Electrochem. Soc. 125, 228 (1978)). The raw rule is biased, so
estimate_chi() calibrates it on every row that has a literature chi (one additive offset) and reports the residual spread as the
uncertainty. The estimate is good to a few tenths of an eV: enough to rank candidates, not to design a stack; DFT offsets
(dft/qe_offset.py) override it pair by pair.
"""
from __future__ import annotations

import json
import math
import os
from dataclasses import dataclass, field, asdict

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(os.path.dirname(HERE), 'data')


@dataclass
class Material:
    name: str
    formula: str
    struct: str                 # diamond, zincblende, rocksalt, fluorite, perovskite, wurtzite, R-3m-layered, hex-layered, amorphous
    Eg: float                   # eV
    a: float | None = None      # Angstrom
    c: float | None = None
    gap: str = 'ind'
    chi: float | None = None    # electron affinity, eV
    chi_unc: float | None = None
    chi_source: str = 'lit'
    eps: float = 10.0
    me: float = 0.3
    mh: float = 0.5
    mu_e: float = 100.0
    mu_h: float = 100.0
    note: str = ''
    alloy_of: tuple | None = None   # (A, B, x)
    mp_id: str | None = None
    vdw: bool = False           # van der Waals layered: weak interlayer bonding relaxes epitaxial matching

    @property
    def Ec(self) -> float:
        return -self.chi

    @property
    def Ev(self) -> float:
        return -(self.chi + self.Eg)

    def to_dict(self):
        return asdict(self)


def mulliken_chi(formula: str) -> float:
    """Geometric-mean Mulliken electronegativity (eV) of a formula (pymatgen element data: first ionization energy and
    electron affinity)."""
    from pymatgen.core import Composition
    comp = Composition(formula)
    s, n = 0.0, 0.0
    for el, amt in comp.items():
        ie = el.ionization_energies[0]
        ea = el.electron_affinity or 0.0
        s += amt * math.log(0.5 * (ie + ea))
        n += amt
    return math.exp(s / n)


def _seed():
    with open(os.path.join(DATA, 'materials_seed.json')) as f:
        return json.load(f)


def _row(d):
    keys = Material.__dataclass_fields__.keys()
    return Material(**{k: v for k, v in d.items() if k in keys})


def _eg_sige(x):
    # Weber & Alonso (1989), 296 K: X-like (x < 0.85) and L-like (x > 0.85) branches; the minimum is the gap
    return min(1.155 - 0.43 * x + 0.0206 * x * x, 2.010 - 1.270 * x) - 0.035   # -0.035 shifts Si to the 1.12 eV used here


def _eg_gaasp(x):
    gamma = 1.424 * (1 - x) + 2.776 * x - 0.19 * x * (1 - x)
    xval = 1.90 * (1 - x) + 2.26 * x - 0.24 * x * (1 - x)
    return min(gamma, xval)


def _eg_gesn(x):
    gamma = 0.80 * (1 - x) - 0.41 * x - 2.1 * x * (1 - x)
    lval = 0.66 * (1 - x) + 0.14 * x - 0.68 * x * (1 - x)
    return max(0.0, min(gamma, lval))


def expand_alloys(base: dict[str, Material], alloys: list[dict], xs=None) -> list[Material]:
    """Discrete compositions of each alloy family (x = 0.1 ... 0.9 by default). a: Vegard (+ bowing for SiGe); Eg: bowing or
    the named model; chi: linear (the electron-affinity rule then makes both band edges bow like Eg, split evenly)."""
    xs = xs if xs is not None else [round(0.1 * i, 1) for i in range(1, 10)]
    out = []
    for al in alloys:
        A, B = base[al['A']], base[al['B']]
        for x in (al.get('xs') or xs):
            a = A.a * (1 - x) + B.a * x
            if al['name'].startswith('Si(1-x)'):
                a = 5.431 + 0.2 * x + 0.027 * x * x
            c = (A.c * (1 - x) + B.c * x) if (A.c and B.c) else None
            model = al.get('Eg_model')
            if al.get('a_bow') and not al['name'].startswith('Si(1-x)'):
                a += al['a_bow'] * x * (1 - x)
            if model == 'GeSn_gamma_L':
                Eg = _eg_gesn(x)
            elif model == 'SiGe_weber_alonso':
                Eg = _eg_sige(x)
            elif model == 'GaAsP_gamma_X':
                Eg = _eg_gaasp(x)
            else:
                Eg = A.Eg * (1 - x) + B.Eg * x - al.get('Eg_bow', 0.0) * x * (1 - x)
            # band edges: linear Ec and Ev, then split the gap bowing evenly between them
            Ec_lin = A.Ec * (1 - x) + B.Ec * x
            Ev_lin = A.Ev * (1 - x) + B.Ev * x
            bow = (Ec_lin - Ev_lin) - Eg
            Ec = Ec_lin - 0.5 * bow
            if model == 'GeSn_gamma_L':
                Ec = Ev_lin + Eg                     # literature: Ev ~ linear in x, the gap bowing sits in the conduction band
            chi = -Ec
            unc = math.hypot(A.chi_unc or 0.3, B.chi_unc or 0.3) / math.sqrt(2)
            lerp = lambda p, q: p * (1 - x) + q * x
            nd = 2 if al.get('xs') else 1
            name = al['name'].replace('(1-x)', f'{1 - x:.{nd}f}').replace('(x)', f'{x:.{nd}f}')
            out.append(Material(name=name, formula=name, struct=A.struct, Eg=Eg, a=a, c=c, gap=A.gap, chi=chi, chi_unc=unc,
                                chi_source='alloy', vdw=A.vdw and B.vdw, eps=lerp(A.eps, B.eps), me=lerp(A.me, B.me), mh=lerp(A.mh, B.mh),
                                mu_e=min(A.mu_e, B.mu_e), mu_h=min(A.mu_h, B.mu_h), note=al.get('note', ''),
                                alloy_of=(A.name, B.name, x)))
    return out


def calibrate_butler_ginley(mats: list[Material]):
    """Offset and spread of the Butler-Ginley mid-gap estimate against the literature chi rows (crystalline, Eg < 4 eV, where
    the rule is meant to work). Returns (offset, rms, table)."""
    rows = []
    for m in mats:
        if m.chi is None or m.chi_source != 'lit' or m.struct == 'amorphous' or m.Eg > 4.0:
            continue
        mid_est = -mulliken_chi(m.formula)
        mid_lit = -(m.chi + 0.5 * m.Eg)
        rows.append((m.name, mid_lit, mid_est))
    d = [r[1] - r[2] for r in rows]
    off = sum(d) / len(d)
    rms = math.sqrt(sum((x - off) ** 2 for x in d) / max(1, len(d) - 1))
    return off, rms, rows


def estimate_chi(mats: list[Material]):
    off, rms, _ = calibrate_butler_ginley(mats)
    for m in mats:
        if m.chi is None:
            mid = -mulliken_chi(m.formula) + off
            m.chi = -(mid + 0.5 * m.Eg)
            m.chi_unc = rms
            m.chi_source = 'butler-ginley'
    return off, rms


def load(with_alloys=True, extra_json: str | list | None = None) -> list[Material]:
    """Seed + (optional) Materials Project rows from scripts/build_db.py + alloy compositions, with chi filled in."""
    seed = _seed()
    mats = [_row(d) for d in seed['materials']]
    if extra_json is None:
        p = os.path.join(DATA, 'mp_candidates.json')
        extra_json = p if os.path.exists(p) else None
    for path in ([extra_json] if isinstance(extra_json, str) else (extra_json or [])):
        names = {m.name for m in mats}
        with open(path) as f:
            for d in json.load(f)['materials']:
                if d['name'] not in names:
                    mats.append(_row(d))
    estimate_chi(mats)
    if with_alloys:
        base = {m.name: m for m in mats}
        mats += expand_alloys(base, seed['alloys'])
    return mats


def by_name(mats):
    return {m.name: m for m in mats}


def families(mats_by_name, name):
    """Alloy families (frozenset of the two end members) that material `name` belongs to; an end-member compound belongs to
    every family it ends."""
    m = mats_by_name[name]
    if m.alloy_of:
        return {frozenset(m.alloy_of[:2])}
    return {frozenset(x.alloy_of[:2]) for x in mats_by_name.values() if x.alloy_of and name in x.alloy_of[:2]}


def same_family(mats_by_name, a, b):
    """True if a and b can be joined by a continuous compositional grade (one alloy family contains both)."""
    return bool(families(mats_by_name, a) & families(mats_by_name, b))
