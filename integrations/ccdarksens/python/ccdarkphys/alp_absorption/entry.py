"""Absorption of axion-like-particle DM on electrons, L = -i g_aee a e-bar gamma^5 e (the axio-electric effect).

Physics (report Sec. 6; Mitridate et al. 2106.12586 Eqs. 39-40): the pseudoscalar couples to the electron spin, which is not screened,
    R = (g_aee / e)^2 * (rho_chi / rho_T) * (3 m^2 / (4 m_e^2)) * Im eps(omega = m)        [events / kg / yr]
with the measured Si optical constants at 130 K (ldm_common.absorption.rate_pseudoscalar). The rate scales as g_aee^2.

The deposit is a line at E = m (triangle of total area R, half-width half_width_eV).

CCDarkSens: model.type = "dark_photon" with the coupling axis "epsilon" holding g_aee (rate ~ g_aee^2, so epsilon_ref works), rate
files from utils/ldm_generate_grid.py with backend "alp_absorption".

Public:
    compute_dRdE(material, mA_eV, epsilon=g_aee, half_width_eV=0.05)
CLI:
    PYTHONPATH=python python3 -m ccdarkphys.alp_absorption.entry --mA_eV 10 --epsilon 1e-12 --out_csv out.csv
"""
from __future__ import annotations

import argparse

from ccdarkphys.ldm_common import absorption as AB, contract as K


def compute_dRdE(material: str = "Si", mA_eV: float = 10.0, epsilon: float = 1.0, half_width_eV: float = 0.05, **_ignored):
    rate = AB.rate_pseudoscalar(float(mA_eV), float(epsilon))
    E, R = K.line(float(mA_eV), rate, half_width_eV)
    meta = dict(model="alp_absorption", material=material, mA_eV=float(mA_eV), coupling="g_aee", epsilon=epsilon,
                total_rate_kg_yr=rate, optical="Si 130 K measured (v2)")
    return K.pack(E, R, 1.11, meta)


def _cli():
    ap = argparse.ArgumentParser(description="ALP absorption line in Si")
    ap.add_argument("--mA_eV", type=float, required=True); ap.add_argument("--epsilon", type=float, default=1e-12, help="g_aee")
    ap.add_argument("--half_width_eV", type=float, default=0.05); ap.add_argument("--out_csv", required=True)
    a = ap.parse_args()
    K.write(a.out_csv, compute_dRdE("Si", a.mA_eV, a.epsilon, a.half_width_eV), "alp_absorption"); print(f"wrote {a.out_csv}")


if __name__ == "__main__":
    _cli()
