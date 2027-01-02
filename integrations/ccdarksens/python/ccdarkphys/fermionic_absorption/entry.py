"""Fermionic absorption chi e -> nu e (Dror, Elor & McGehee 1905.12635, 2011.01940), vector operator
    O_V = (1/Lambda^2) (chi-bar gamma^mu P_R nu)(e-bar gamma_mu e),      sigma_e = m_chi^2 / (4 pi Lambda^4).

Physics (report Sec. 7, App. C.3): the neutrino momentum is fixed by the deposit, q = m_chi - omega, so the halo velocity drops out:
    dR/domega = rho_chi / (m_chi rho_T) * sigma_e q^4 Im[-1/eps(q, omega)] / (4 pi^2 alpha m_chi^2)
For keV masses the line q = m_chi - omega crosses the Si plasmon, which pulls the deposit to 17-23 eV. Linear in sigma_e. Free-electron
limit Gamma = n_e sigma_e / (1 + q/m_e) reproduced to 2 %.

CCDarkSens: model.type = "dm_electron" (mass axis mchi_MeV, keV masses are distinct at six decimals; coupling sigma_e_cm2; mediator
tag e.g. "fabs"), rate files from utils/ldm_generate_grid.py with backend "fermionic_absorption".

Public:
    compute_dRdE(material, mchi_eV, sigma_e_cm2, binsize_eV=0.01, Emax_eV=50, epsilon_h5=None)
CLI:
    PYTHONPATH=python python3 -m ccdarkphys.fermionic_absorption.entry --mchi_keV 2.5 --sigma_e_cm2 1e-48 --out_csv out.csv
"""
from __future__ import annotations

import argparse

from ccdarkphys.ldm_common import fermionic_absorption as FA, contract as K


def compute_dRdE(material: str = "Si", mchi_eV: float = 2.5e3, sigma_e_cm2: float = 1.0, binsize_eV: float = 0.01,
                 Emax_eV: float = 50.0, epsilon_h5: str | None = None, **_ignored):
    resp = K.response(epsilon_h5)
    E, R = FA.spectrum(resp, float(mchi_eV), 1.0, dE=binsize_eV, Emax=Emax_eV)
    meta = dict(model="fermionic_absorption", material=material, mchi_eV=float(mchi_eV), coupling="sigma_e = m^2/(4 pi Lambda^4) [cm^2]",
                sigma_e_cm2=sigma_e_cm2, response="QCDark2 Si")
    return K.pack(E, R * float(sigma_e_cm2), resp['E_gap_eV'], meta)


def _cli():
    ap = argparse.ArgumentParser(description="Fermionic absorption chi e -> nu e, dR/dE in Si")
    ap.add_argument("--mchi_keV", type=float, required=True); ap.add_argument("--sigma_e_cm2", type=float, default=1e-48)
    ap.add_argument("--binsize_eV", type=float, default=0.01); ap.add_argument("--epsilon_h5", default=None)
    ap.add_argument("--Emax_eV", type=float, default=50.0); ap.add_argument("--out_csv", required=True)
    a = ap.parse_args()
    res = compute_dRdE("Si", a.mchi_keV * 1e3, a.sigma_e_cm2, a.binsize_eV, a.Emax_eV, a.epsilon_h5)
    K.write(a.out_csv, res, "fermionic_absorption"); print(f"wrote {a.out_csv}")


if __name__ == "__main__":
    _cli()
