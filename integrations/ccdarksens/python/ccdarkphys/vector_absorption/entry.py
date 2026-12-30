"""Absorption of vector DM coupled to the electron current: dark photon (coupling e*kappa), B-L or L_e gauge boson (g_e).

Physics (report Sec. 6; Mitridate, Trickle, Zhang & Zurek 2106.12586): q ~ m v ~ 0, so the rate follows the optical response, and an
in-medium vector coupled to the electron current is screened exactly like the photon:
    R = (g_e/e)^2 * rho_chi / rho_T * Im[-1/eps(omega = m)]        [events / kg / yr]
The coupling axis is kappa = g_e / e (the dark-photon epsilon), so every dark-photon limit is a limit on these models. A B-L vector
also decays to neutrinos, Gamma = 3 g^2 m / (24 pi): requiring tau > 150 Gyr gives g < 5.9e-17 (m/eV)^-1/2 (not a detector input).
Optical constants: measured Si data at 130 K (data/Si_eps_optical_130K_v2.dat in ldm_common; report Sec. 2.2).

The deposit is a line at E = m, written as a triangle of total area R and half-width half_width_eV (keep it at least the analysis
bin width, as for the stock darkphoton backend).

CCDarkSens: model.type = "dark_photon" (axes mA_eV, epsilon = kappa; rate scales as kappa^2, so epsilon_ref works), rate files
from utils/ldm_generate_grid.py with backend "vector_absorption".

Public:
    compute_dRdE(material, mA_eV, epsilon, half_width_eV=0.05) -> dict(E_eV, dRdE_kg_year_eV, meta)
CLI:
    PYTHONPATH=python python3 -m ccdarkphys.vector_absorption.entry --mA_eV 16 --epsilon 1e-16 --out_csv out.csv
"""
from __future__ import annotations

import argparse

from ccdarkphys.ldm_common import absorption as AB, contract as K


def compute_dRdE(material: str = "Si", mA_eV: float = 10.0, epsilon: float = 1.0, half_width_eV: float = 0.05, **_ignored):
    rate = AB.rate_vector(float(mA_eV), float(epsilon))
    E, R = K.line(float(mA_eV), rate, half_width_eV)
    meta = dict(model="vector_absorption", material=material, mA_eV=float(mA_eV), coupling="kappa = g_e/e", epsilon=epsilon,
                total_rate_kg_yr=rate, optical="Si 130 K measured (v2)")
    return K.pack(E, R, 1.11, meta)


def _cli():
    ap = argparse.ArgumentParser(description="Vector (dark photon / B-L / L_e) absorption line in Si")
    ap.add_argument("--mA_eV", type=float, required=True); ap.add_argument("--epsilon", type=float, default=1e-16)
    ap.add_argument("--half_width_eV", type=float, default=0.05); ap.add_argument("--out_csv", required=True)
    a = ap.parse_args()
    K.write(a.out_csv, compute_dRdE("Si", a.mA_eV, a.epsilon, a.half_width_eV), "vector_absorption"); print(f"wrote {a.out_csv}")


if __name__ == "__main__":
    _cli()
