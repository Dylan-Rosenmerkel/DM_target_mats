"""Intrinsic (primordial, long-lived) radioactivity of target compositions.

Only naturally-occurring long-lived isotopes of the elements themselves are
included (no U/Th/K contamination, no cosmogenics, no 210Pb in non-ancient lead).
Half-lives / abundances from NUBASE2020 / IUPAC (rounded).
"""
import re
import numpy as np

YEAR_S = 3.15576e7
N_A = 6.02214076e23
# element: list of (isotope label, atom fraction, half-life [yr], decay, Q [keV])
ISOTOPES = {
    "K":  [("40K", 1.17e-4, 1.248e9, "beta-/EC", 1311)],
    "Rb": [("87Rb", 0.2783, 4.97e10, "beta-", 283)],
    "Cd": [("113Cd", 0.1222, 8.04e15, "beta-", 324)],
    "In": [("115In", 0.9571, 4.41e14, "beta-", 497)],
    "La": [("138La", 8.9e-4, 1.03e11, "EC/beta-", 1738)],
    "Sm": [("147Sm", 0.1499, 1.06e11, "alpha", 2311)],
    "Nd": [("144Nd", 0.238, 2.29e15, "alpha", 1905)],
    "Gd": [("152Gd", 0.0020, 1.08e14, "alpha", 2205)],
    "Lu": [("176Lu", 0.0259, 3.76e10, "beta-", 1194)],
    "Hf": [("174Hf", 0.0016, 2.0e15, "alpha", 2497)],
    "Re": [("187Re", 0.626, 4.12e10, "beta-", 2.5)],
    "Pt": [("190Pt", 1.2e-4, 4.8e11, "alpha", 3269)],
    "Os": [("186Os", 0.0159, 2.0e15, "alpha", 2822)],
    "V":  [("50V", 0.0025, 2.65e17, "EC/beta-", 2208)],
    "Bi": [("209Bi", 1.0, 2.01e19, "alpha", 3137)],
    "Eu": [("151Eu", 0.4781, 4.6e18, "alpha", 1964)],
    "W":  [("180W", 0.0012, 1.8e18, "alpha", 2516)],
    "Te": [("128Te", 0.3174, 2.2e24, "2beta", 867), ("130Te", 0.3408, 7.9e20, "2beta", 2527)],
    "Ca": [("48Ca", 0.00187, 5.6e19, "2beta", 4268)],
}
MASS = dict(H=1.008, Li=6.94, Be=9.012, B=10.81, C=12.011, N=14.007, O=15.999, F=18.998, Na=22.99,
            Mg=24.305, Al=26.982, Si=28.085, P=30.974, S=32.06, Cl=35.45, K=39.098, Ca=40.078,
            Ti=47.867, V=50.942, Cr=51.996, Mn=54.938, Fe=55.845, Co=58.933, Ni=58.693, Cu=63.546,
            Zn=65.38, Ga=69.723, Ge=72.63, As=74.922, Se=78.971, Br=79.904, Rb=85.468, Sr=87.62,
            Y=88.906, Zr=91.224, Nb=92.906, Mo=95.95, Ag=107.87, Cd=112.41, In=114.82, Sn=118.71,
            Sb=121.76, Te=127.6, I=126.9, Cs=132.91, Ba=137.33, La=138.91, Nd=144.24, Sm=150.36,
            Eu=151.96, Gd=157.25, Yb=173.05, Lu=174.97, Hf=178.49, Ta=180.95, W=183.84, Re=186.21,
            Os=190.23, Pt=195.08, Au=196.97, Hg=200.59, Tl=204.38, Pb=207.2, Bi=208.98)


def parse(formula):
    out = {}
    for el, n in re.findall(r"([A-Z][a-z]?)([0-9.]*)", formula):
        out[el] = out.get(el, 0) + (float(n) if n else 1.0)
    return out


def specific_activity(formula):
    """Return (total Bq/kg, list of contributions) for a compound formula."""
    comp = parse(formula)
    M = sum(MASS[e] * n for e, n in comp.items())
    tot, contrib = 0.0, []
    for e, n in comp.items():
        for lab, ab, thalf, mode, Q in ISOTOPES.get(e, []):
            atoms_per_kg = 1000.0 / M * n * ab * N_A
            A = atoms_per_kg * np.log(2) / (thalf * YEAR_S)
            tot += A
            contrib.append((lab, A, mode, Q))
    return tot, contrib
