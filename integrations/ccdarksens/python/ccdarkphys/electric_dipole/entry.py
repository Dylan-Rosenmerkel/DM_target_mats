"""Electric-dipole DM: a Dirac fermion with an electric dipole moment D, L = -(i/2) D chi-bar sigma^{mu nu} gamma^5 chi F_{mu nu}.

Physics (report Sec. 5): photon exchange gives |M|^2 ~ e^2 D^2 / q^2, i.e. the standard loss-function rate with
|F_DM(q)|^2 = (alpha m_e / q)^2, halfway between the heavy-mediator (F = 1) and ultralight ((alpha m_e/q)^4) benchmarks:
    dR/domega = rho_chi / (rho_T m_chi) * sigma_e-bar / (8 pi^2 alpha mu^2) * int dq q^3 (q0/q)^2 Im[-1/eps(q, omega)] eta(v_min)
The limit is on sigma_e-bar = 4 mu^2 D^2 / (alpha m_e^2) = 5.0e-41 cm^2 (D / 1e-21 e cm)^2 (mu/m_e)^2 (D including the
charge, natural units; report Eq. (edm)); D_from_sigma converts a limit to D in e cm.

CCDarkSens: model.type = "dm_electron" (coupling axis sigma_e_cm2 = sigma_e-bar; mediator tag e.g. "edm"), rate files from
utils/ldm_generate_grid.py with backend "electric_dipole".

Public:
    compute_dRdE(material, mchi_eV, sigma_e_cm2, halo=None, binsize_eV=0.01, Emax_eV=50, epsilon_h5=None)
CLI:
    PYTHONPATH=python python3 -m ccdarkphys.electric_dipole.entry --mchi_MeV 10 --sigma_e_cm2 1e-41 --out_csv out.csv
"""
from __future__ import annotations

import argparse

import numpy as np

from ccdarkphys.ldm_common import core, contract as K


def sigma_from_D(D_ecm, m_eV):
    """sigma_e-bar [cm^2] for a dipole D [e cm]: 4 mu^2 D^2 / (alpha m_e^2), D -> e D in natural units."""
    mu = m_eV * core.ME / (m_eV + core.ME)
    D = np.sqrt(4 * np.pi * core.ALPHA) * D_ecm / core.HBARC_EV_CM
    return 4 * mu ** 2 * D ** 2 / (core.ALPHA * core.ME ** 2) * core.HBARC_EV_CM ** 2


def D_from_sigma(sig_cm2, m_eV):
    """Dipole moment [e cm] for a limit on sigma_e-bar."""
    return 1e-21 * np.sqrt(sig_cm2 / sigma_from_D(1e-21, m_eV))


def compute_dRdE(material: str = "Si", mchi_eV: float = 1e7, sigma_e_cm2: float = 1.0, halo: dict | None = None,
                 binsize_eV: float = 0.01, Emax_eV: float = 50.0, epsilon_h5: str | None = None, **_ignored):
    resp = K.response(epsilon_h5)
    hk = K.halo_kms(halo)
    E, R = core.spectrum(resp, float(mchi_eV), dE=binsize_eV, Emax=Emax_eV, halo=hk, extra_q_weight=lambda q: (core.Q0 / q) ** 2)
    meta = dict(model="electric_dipole", material=material, mchi_eV=float(mchi_eV), form_factor="|F|^2=(alpha m_e/q)^2",
                coupling="sigma_e_bar [cm^2]", sigma_e_cm2=sigma_e_cm2, halo_kms=hk, response="QCDark2 Si")
    return K.pack(E, R * float(sigma_e_cm2), resp['E_gap_eV'], meta)


def _cli():
    ap = argparse.ArgumentParser(description="Electric-dipole DM-electron dR/dE in Si")
    ap.add_argument("--mchi_MeV", type=float, required=True); ap.add_argument("--sigma_e_cm2", type=float, default=1e-41)
    ap.add_argument("--binsize_eV", type=float, default=0.01)
    K.add_common_cli(ap)
    a = ap.parse_args()
    res = compute_dRdE("Si", a.mchi_MeV * 1e6, a.sigma_e_cm2, K.halo_from_cli(a), a.binsize_eV, a.Emax_eV, a.epsilon_h5)
    K.write(a.out_csv, res, "electric_dipole"); print(f"wrote {a.out_csv}")


if __name__ == "__main__":
    _cli()
