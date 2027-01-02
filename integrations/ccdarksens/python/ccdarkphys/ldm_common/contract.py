"""The CCDarkSens backend contract for the light-dark-matter models: {E_eV, dRdE_kg_year_eV, meta}, events / kg / year / eV, with
explicit zero-rate points below the gap (RateTable::MakeTH1D extends the first table value to every lower bin)."""
from __future__ import annotations

import os
from functools import lru_cache

import numpy as np

from . import core

try:                                                     # inside CCDarkSens
    from ccdarkphys.common import io as CIO
except ImportError:                                      # standalone
    CIO = None

HALO_CCDARKSENS = dict(v0_kms=238.0, vE_kms=253.7, vesc_kms=544.0)   # CCDarkSens default halo (used for the report's projections)


@lru_cache(maxsize=4)
def response(epsilon_h5: str | None = None):
    """QCDark2 Si loss function (cached per file)."""
    return core.qcdark2_response(epsilon_h5)


def halo_kms(halo):
    """Accept a CCDarkSens halo dict (v0_kms/vE_kms/vesc_kms or *_cm_s) or None (CCDarkSens default)."""
    if not halo:
        return dict(HALO_CCDARKSENS)
    if 'v0_kms' in halo:
        return dict(v0_kms=float(halo['v0_kms']), vE_kms=float(halo['vE_kms']), vesc_kms=float(halo['vesc_kms']))
    return {f'{k}_kms': float(halo[f'{k}_cm_s']) / 1e5 for k in ('v0', 'vE', 'vesc')}


def pack(E, R, gap_eV, meta):
    """Prepend explicit zeros below the first tabulated energy; an empty spectrum becomes an all-zero table."""
    E, R = np.asarray(E, float), np.asarray(R, float)
    if len(E) == 0 or not np.any(R > 0):
        E, R = np.array([0.0, max(gap_eV, 1e-3)]), np.zeros(2)
    else:
        lo = max(min(gap_eV, E[0]) - 1e-6, 0.0)
        E, R = np.concatenate([[0.0, lo], E]), np.concatenate([[0.0, 0.0], R])
    return {"E_eV": E, "dRdE_kg_year_eV": R, "meta": meta}


def line(m_eV, rate, half_width_eV=0.05):
    """Absorption deposits omega = m: a triangle of total area `rate` [events/kg/yr] and half-width half_width_eV. Keep it at least as
    wide as the analysis bins (model.Emin_eV/Emax_eV/nbins), as for the stock darkphoton backend."""
    return m_eV + np.array([-half_width_eV, 0.0, half_width_eV]), np.array([0.0, rate / half_width_eV, 0.0])


def header(entry: str, meta: dict) -> list:
    return [f"# Differential Rates computed with CCDarkSens ({entry} entry, DM_target_mats light-dark-matter models)"] + \
           [f"# {k} = {v}" for k, v in meta.items()] + \
           ["# Output units: dR/dE in events / kg / year / eV", "# Columns: E (eV), dRdE (events/kg/year/eV)"]


def write(out_csv: str, res: dict, entry: str) -> None:
    lines = header(entry, res["meta"])
    if CIO is not None and hasattr(CIO, "write_csv_generic"):
        CIO.write_csv_generic(out_csv, res["E_eV"], res["dRdE_kg_year_eV"], lines)
        return
    os.makedirs(os.path.dirname(os.path.abspath(out_csv)), exist_ok=True)
    with open(out_csv, "w") as f:
        f.write("\n".join(lines) + "\nE,dRdE\n")
        for e, v in zip(res["E_eV"], res["dRdE_kg_year_eV"]):
            f.write(f"{e:.8g},{v:.10g}\n")


def add_common_cli(ap):
    ap.add_argument("--v0_kms", type=float, default=HALO_CCDARKSENS['v0_kms'])
    ap.add_argument("--vE_kms", type=float, default=HALO_CCDARKSENS['vE_kms'])
    ap.add_argument("--vesc_kms", type=float, default=HALO_CCDARKSENS['vesc_kms'])
    ap.add_argument("--epsilon_h5", default=None, help="QCDark2 Si_comp.h5 (default: $CCDARK_SENS_QCDARK2_EPSILON)")
    ap.add_argument("--Emax_eV", type=float, default=50.0)
    ap.add_argument("--out_csv", required=True)


def halo_from_cli(a):
    return dict(v0_kms=a.v0_kms, vE_kms=a.vE_kms, vesc_kms=a.vesc_kms)
