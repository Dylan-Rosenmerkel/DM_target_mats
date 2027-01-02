"""Inelastic (pseudo-Dirac) DM: two states chi_1, chi_2 split by delta, coupled off-diagonally to a dark photon.

Physics (report Sec. 4, App. C):
    dR/domega = rho_chi f / (rho_T m_chi) * sigma_e / (8 pi^2 alpha mu^2) * int dq q^3 |F(q)|^2 Im[-1/eps(q, omega)] eta(v_min),
    v_min = (omega + delta)/q + q/(2 m_chi)
delta < 0 (exothermic, chi_2 e -> chi_1 e): the splitting is released, a line-like feature near |delta| and no kinematic mass
threshold; delta > 0 (endothermic): a higher threshold. f = fraction of the halo in the initial state; the limit is on f * sigma_e-bar
(reference sigma_e-bar at q0 = alpha m_e), linear. Heavy mediator by default (m_med_eV = inf).

CCDarkSens: model.type = "dm_electron" (coupling axis sigma_e_cm2 = f * sigma_e-bar; mediator tag e.g. "idm_exo10"), rate files
from utils/ldm_generate_grid.py with backend "inelastic" and options {"delta_eV": -10}.

Public:
    compute_dRdE(material, mchi_eV, sigma_e_cm2, delta_eV, halo=None, m_med_eV=inf, binsize_eV=0.01, Emax_eV=50, epsilon_h5=None)
CLI:
    PYTHONPATH=python python3 -m ccdarkphys.inelastic.entry --mchi_MeV 10 --delta_eV -10 --sigma_e_cm2 1e-40 --out_csv out.csv
"""
from __future__ import annotations

import argparse

import numpy as np

from ccdarkphys.ldm_common import inelastic as I, contract as K


def compute_dRdE(material: str = "Si", mchi_eV: float = 1e7, sigma_e_cm2: float = 1.0, delta_eV: float = -10.0,
                 halo: dict | None = None, m_med_eV: float = np.inf, binsize_eV: float = 0.01, Emax_eV: float = 50.0,
                 epsilon_h5: str | None = None, **_ignored):
    resp = K.response(epsilon_h5)
    hk = K.halo_kms(halo)
    E, R = I.spectrum(resp, float(mchi_eV), float(delta_eV), m_med_eV=m_med_eV, dE=binsize_eV, Emax=Emax_eV, halo=hk)
    meta = dict(model="inelastic", material=material, mchi_eV=float(mchi_eV), delta_eV=float(delta_eV),
                coupling="f*sigma_e_bar [cm^2]", sigma_e_cm2=sigma_e_cm2, m_med_eV=m_med_eV, halo_kms=hk, response="QCDark2 Si")
    return K.pack(E, R * float(sigma_e_cm2), resp['E_gap_eV'], meta)


def _cli():
    ap = argparse.ArgumentParser(description="Inelastic DM-electron dR/dE in Si")
    ap.add_argument("--mchi_MeV", type=float, required=True); ap.add_argument("--delta_eV", type=float, required=True)
    ap.add_argument("--sigma_e_cm2", type=float, default=1e-40); ap.add_argument("--m_med_eV", type=float, default=np.inf)
    ap.add_argument("--binsize_eV", type=float, default=0.01)
    K.add_common_cli(ap)
    a = ap.parse_args()
    res = compute_dRdE("Si", a.mchi_MeV * 1e6, a.sigma_e_cm2, a.delta_eV, K.halo_from_cli(a), a.m_med_eV, a.binsize_eV, a.Emax_eV,
                       a.epsilon_h5)
    K.write(a.out_csv, res, "inelastic"); print(f"wrote {a.out_csv}")


if __name__ == "__main__":
    _cli()
