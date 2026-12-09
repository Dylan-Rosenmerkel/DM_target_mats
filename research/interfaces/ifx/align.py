"""Band alignment between two materials.

Tier 0 uses the electron-affinity (Anderson) rule: both band edges are placed on the vacuum scale and subtracted,
    dEc = Ec(B) - Ec(A) = chi(A) - chi(B),      dEv = Ev(B) - Ev(A).
It ignores the interface dipole (charge transfer across the bonds at the interface), which is what explicit DFT adds
(dft/qe_offset.py); an `overrides` table of DFT (or measured) valence offsets replaces the rule pair by pair.

Sign conventions: energies are electron energies (up = higher). For a carrier moving from A to B:
    electron barrier = max(0, dEc)      (electrons roll down in Ec)
    hole barrier     = max(0, -dEv)     (holes float up in Ev; a hole needs energy to go to a LOWER Ev)
Alignment types: I (straddling: B's gap inside A's or vice versa), II (staggered), III (broken gap).
"""
from __future__ import annotations

from dataclasses import dataclass

# DFT / experimental valence-band offsets that replace the electron-affinity rule: {(A, B): Ev(B) - Ev(A)} in eV.
# Filled from dft/qe_offset.py results (results/dft_offsets.json) by load_overrides().
OVERRIDES: dict[tuple[str, str], float] = {}


def load_overrides(path):
    import json, os
    if not os.path.exists(path):
        return
    with open(path) as f:
        for row in json.load(f):
            OVERRIDES[(row['A'], row['B'])] = row['dEv']


@dataclass
class Offset:
    A: str
    B: str
    dEc: float
    dEv: float
    kind: str
    unc: float
    source: str

    def barrier(self, carrier: str) -> float:
        """Energy a carrier of type 'e' or 'h' must gain to go from A to B (0 if downhill)."""
        return max(0.0, self.dEc) if carrier == 'e' else max(0.0, -self.dEv)

    def drop(self, carrier: str) -> float:
        """Energy released going downhill from A to B (0 if uphill); large drops make hot carriers."""
        return max(0.0, -self.dEc) if carrier == 'e' else max(0.0, self.dEv)


def offset(A, B) -> Offset:
    """Band offsets from material A to material B (ifx.materials.Material)."""
    src = 'EA-rule'
    if (A.name, B.name) in OVERRIDES:
        dEv = OVERRIDES[(A.name, B.name)]
        src = 'DFT'
    elif (B.name, A.name) in OVERRIDES:
        dEv = -OVERRIDES[(B.name, A.name)]
        src = 'DFT'
    else:
        dEv = B.Ev - A.Ev
    dEc = dEv + (B.Eg - A.Eg)
    unc = 0.1 if src == 'DFT' else ((A.chi_unc or 0.3) ** 2 + (B.chi_unc or 0.3) ** 2) ** 0.5
    # type: compare edges
    Ec_a, Ev_a = A.Ec, A.Ec - A.Eg
    Ec_b, Ev_b = Ec_a + dEc, Ev_a + dEv
    if Ec_b <= Ev_a or Ec_a <= Ev_b:
        kind = 'III'
    elif (Ec_b >= Ec_a and Ev_b <= Ev_a) or (Ec_b <= Ec_a and Ev_b >= Ev_a):
        kind = 'I'
    else:
        kind = 'II'
    return Offset(A.name, B.name, dEc, dEv, kind, unc, src)
