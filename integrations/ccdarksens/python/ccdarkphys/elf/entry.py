"""ELF entry point: DM-electron scattering from a tabulated loss function (dielectric / screened formalism).

Input: a dmtargets "material response package" (MRP, HDF5; schema 'dmtargets-material-response', written by the DFT chain in the
DM_target_mats repository, src/dmtargets/material_response.py) holding the direction-averaged Im[-1/eps(q, omega)] on a (|q| [1/A],
omega [eV]) grid plus density, band gap and e-h pair energy. Unlike the qedark/qcdark backends nothing here is Si-specific: the target
density, the gap and the response all come from the file.

Physics (Hochberg et al. 2021, Knapen et al. 2021; natural units hbar = c = 1):

    dR/domega = rho_chi / (rho_T m_chi) * sigma_e / (8 pi^2 alpha mu_chie^2)
                * int dq q^3 |F_DM(q)|^2 Im[-1/eps(q, omega)] eta(v_min),     v_min = omega/q + q/(2 m_chi)

with F_DM = (alpha m_e / q)^n (n = 0 heavy, 2 light) and eta the truncated-Maxwellian mean inverse speed (closed form, both branches).
Normalisation check: identical to dmtargets.rates.scatter_rate_per_sigma, which reproduces DarkELF to <= 2.6% (Si), 4.3% (Ge), 0.2%
(GaAs) on DarkELF's own tables (DM_target_mats, docs/theory/rate_validation_darkelf.md); a regression test is provided in
integrations/ccdarksens/test_elf_backend.py.

Output: the standard CCDarkSens dict {E_eV, dRdE_kg_year_eV, meta}, events / kg / year / eV, on a grid starting with explicit zero-rate
points below the gap (RateTable::MakeTH1D assigns the first table value to all bins below the table's first energy).

Public:
    compute_dRdE(material, mediator, mchi_eV, sigma_e_cm2, halo, band_gap_eV=None, eh_pair_eV=None, binsize_eV=0.1, *, elf_h5=None)
CLI:
    python -m ccdarkphys.elf.entry --elf-h5 X.h5 --mediator heavy --mchi-MeV 10 --sigma 1e-37 --out out.csv
"""
from __future__ import annotations

import argparse
import os

import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.special import erf

try:                                                     # inside CCDarkSens
    from ccdarkphys.common import io as CIO
    from ccdarkphys.common.mediator_map import MEDIATOR_TO_FDM_INDEX
except ImportError:                                      # standalone use (e.g. from DM_target_mats)
    CIO = None
    MEDIATOR_TO_FDM_INDEX = {"heavy": 0, "massive": 0, "0": 0, 0: 0, "light": 2, "massless": 2, "2": 2, 2: 2}

_ENV = "CCDARK_SENS_ELF_H5"

# constants (natural units, eV)
ALPHA = 1 / 137.035999084
ME = 510998.95                         # eV
HBARC_EV_CM = 1.973269804e-5           # eV cm
HBARC_EV_A = 1973.269804               # eV A
C_CM_S = 2.99792458e10
CM = 1.0 / HBARC_EV_CM                 # 1 cm in 1/eV
SEC = 1.0 / 6.582119569e-16            # 1 s in 1/eV
YEAR = 365.25 * 86400.0 * SEC          # Julian year (CCDarkSens sec_per_year)
GRAM = 5.60958860e32                   # eV
KG = 1e3 * GRAM
RHO_CHI_GEV_CM3 = 0.3                  # CCDarkSens common.constants.rho_X_eVcm3 = 0.3e9 eV/cm^3


def eta_shm(vmin, v0, vE, vesc):
    """Mean inverse speed (units 1/c; all velocities in units of c): truncated Maxwellian boosted by vE, closed form (Lewin & Smith;
    Savage et al.), both branches |vE - vesc| < vmin < vE + vesc included."""
    vmin = np.asarray(vmin, float)
    x, y, z = vmin / v0, vE / v0, vesc / v0
    nesc = erf(z) - 2.0 / np.sqrt(np.pi) * z * np.exp(-z ** 2)
    out = np.zeros_like(vmin)
    a = x < abs(y - z)
    b = (x >= abs(y - z)) & (x < y + z)
    out[a] = (erf(x[a] + y) - erf(x[a] - y) - 4.0 / np.sqrt(np.pi) * y * np.exp(-z ** 2)) / (2 * nesc * vE)
    out[b] = (erf(z) - erf(x[b] - y) - 2.0 / np.sqrt(np.pi) * (y + z - x[b]) * np.exp(-z ** 2)) / (2 * nesc * vE)
    return out


def _halo_c(halo: dict):
    """(v0, vE, vesc) in units of c from a CCDarkSens halo dict (v0_kms/vE_kms/vesc_kms or *_cm_s keys)."""
    def g(name):
        if f"{name}_cm_s" in halo:
            return float(halo[f"{name}_cm_s"]) / C_CM_S
        return float(halo[f"{name}_kms"]) * 1e5 / C_CM_S
    return g("v0"), g("vE"), g("vesc")


def load_mrp(path):
    """Minimal reader of a dmtargets material response package (no dependency on the dmtargets package)."""
    import h5py
    with h5py.File(path, "r") as f:
        if f.attrs.get("schema") != "dmtargets-material-response":
            raise ValueError(f"{path}: not a dmtargets material response package")
        m = f["meta"].attrs
        out = dict(q_invA=f["elf/q_invA"][()], omega_eV=f["elf/omega_eV"][()], elf=f["elf/elf"][()],
                   material=str(m["material"]), density_g_cm3=float(m["density_g_cm3"]), E_gap_eV=float(m["E_gap_eV"]),
                   e_eh_eV=float(m["e_eh_eV"]) if "e_eh_eV" in m else None, method=str(m.get("method", "")),
                   xc=str(m.get("xc", "")), code=str(m.get("code", "")), provenance=str(m.get("provenance", "")))
    return out


class ELFTable:
    """elf(Q, W), Q and W in eV: log-q / linear-omega interpolation; Q clamped at q_min; 0 above q_max, outside omega, below E_gap."""

    def __init__(self, q_invA, omega_eV, elf, E_gap_eV):
        self.lq = np.log(np.asarray(q_invA) * HBARC_EV_A)
        self.w = np.asarray(omega_eV)
        self.ip = RegularGridInterpolator((self.lq, self.w), np.asarray(elf), bounds_error=False, fill_value=0.0)
        self.Eg = float(E_gap_eV)

    def __call__(self, Q, W):
        Q, W = np.broadcast_arrays(np.asarray(Q, float), np.asarray(W, float))
        lq = np.log(np.maximum(Q, 1e-300))
        out = self.ip(np.stack([np.clip(lq, self.lq[0], None), W], axis=-1))
        return np.where((lq > self.lq[-1]) | (W < self.Eg), 0.0, out)


def dRdomega(table: ELFTable, omega_eV, mchi_eV, n_fdm, rho_T_g_cm3, halo_c, nq=600):
    """dR/domega in events / kg / year / eV for sigma_e = 1 cm^2 at the energies omega_eV (array)."""
    v0, vE, vesc = halo_c
    vmax = vE + vesc
    mu = mchi_eV * ME / (mchi_eV + ME)
    rho_T = rho_T_g_cm3 * GRAM / CM ** 3
    rho_chi = RHO_CHI_GEV_CM3 * 1e9 / CM ** 3
    pref = rho_chi / (rho_T * mchi_eV) / (8 * np.pi ** 2 * ALPHA * mu ** 2) * CM ** 2
    out = np.zeros(len(omega_eV))
    for i, w in enumerate(np.asarray(omega_eV, float)):
        if w <= 0 or w >= 0.5 * mchi_eV * vmax ** 2:
            continue
        # kinematically allowed q: v_min(q) < vmax  <=>  q in [q-, q+], q+- = m vmax (1 +- sqrt(1 - 2 w/(m vmax^2)))
        s = np.sqrt(max(1.0 - 2.0 * w / (mchi_eV * vmax ** 2), 0.0))
        qlo, qhi = mchi_eV * vmax * (1 - s), mchi_eV * vmax * (1 + s)
        q = np.geomspace(max(qlo, 1e-3), qhi, nq)
        vm = w / q + q / (2 * mchi_eV)
        integrand = q ** 3 * (ALPHA * ME / q) ** (2 * n_fdm) * table(q, np.full_like(q, w)) * eta_shm(vm, v0, vE, vesc)
        out[i] = pref * np.trapezoid(integrand, q)
    return out * KG * YEAR


def compute_dRdE(material: str, mediator, mchi_eV: float, sigma_e_cm2: float, halo: dict, band_gap_eV: float | None = None,
                 eh_pair_eV: float | None = None, binsize_eV: float = 0.1, *, elf_h5: str | None = None, Emax_eV: float | None = None,
                 nq: int = 600, **_ignored):
    """Standard CCDarkSens DM-electron contract. band_gap_eV, if given, overrides the file's gap as the threshold (e.g. to apply a
    scissor at rate level); eh_pair_eV is metadata (the ionization model lives in the C++ P(n_e|E) table)."""
    path = elf_h5 or os.environ.get(_ENV)
    if not path:
        raise ValueError(f"elf backend needs elf_h5=... or ${_ENV}")
    d = load_mrp(path)
    Eg = float(band_gap_eV) if band_gap_eV is not None else d["E_gap_eV"]
    key = mediator if isinstance(mediator, (int, float)) else str(mediator).lower()
    if key not in MEDIATOR_TO_FDM_INDEX:
        raise ValueError(f"mediator {mediator!r} not supported by the elf backend (heavy | light)")
    n = MEDIATOR_TO_FDM_INDEX[key]
    halo_c = _halo_c(halo)
    vmax = halo_c[1] + halo_c[2]
    Etop = min(d["omega_eV"][-1], 0.5 * mchi_eV * vmax ** 2, Emax_eV if Emax_eV else np.inf)
    E = np.arange(Eg, Etop + 0.5 * binsize_eV, binsize_eV) if Etop > Eg else np.array([Eg])
    table = ELFTable(d["q_invA"], d["omega_eV"], d["elf"], Eg)
    R = dRdomega(table, E, mchi_eV, n, d["density_g_cm3"], halo_c, nq=nq) * float(sigma_e_cm2)
    E = np.concatenate([[0.0, max(Eg - 1e-6, 0.0)], E]); R = np.concatenate([[0.0, 0.0], R])   # explicit zeros below the gap
    meta = dict(material=material or d["material"], mediator=str(mediator), table_path=os.path.abspath(path),
                table_sha1=(CIO.sha1sum(path) if CIO and hasattr(CIO, "sha1sum") else ""), v0_cm_s=halo_c[0] * C_CM_S,
                vE_cm_s=halo_c[1] * C_CM_S, vesc_cm_s=halo_c[2] * C_CM_S, mchi_eV=mchi_eV, sigma_e_cm2=sigma_e_cm2,
                band_gap_eV=Eg, eh_pair_eV=eh_pair_eV if eh_pair_eV is not None else d["e_eh_eV"],
                density_g_cm3=d["density_g_cm3"], method=d["method"], xc=d["xc"], code=d["code"])
    return {"E_eV": E, "dRdE_kg_year_eV": R, "meta": meta}


def _main():
    ap = argparse.ArgumentParser(description="DM-electron dR/dE from a dmtargets ELF package")
    ap.add_argument("--elf-h5", required=True); ap.add_argument("--mediator", default="heavy")
    ap.add_argument("--mchi-MeV", type=float, required=True); ap.add_argument("--sigma", type=float, default=1e-37)
    ap.add_argument("--v0", type=float, default=238.0); ap.add_argument("--vE", type=float, default=253.7)
    ap.add_argument("--vesc", type=float, default=544.0); ap.add_argument("--binsize", type=float, default=0.1)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    res = compute_dRdE(None, a.mediator, a.mchi_MeV * 1e6, a.sigma, dict(v0_kms=a.v0, vE_kms=a.vE, vesc_kms=a.vesc),
                       binsize_eV=a.binsize, elf_h5=a.elf_h5)
    if CIO is not None:
        CIO.write_csv(a.out, res["E_eV"], res["dRdE_kg_year_eV"], res["meta"], entry="ELF")
    else:
        os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
        with open(a.out, "w") as f:
            f.write("# Differential Rates (dmtargets ELF backend, standalone)\n# Output units: dR/dE in events / kg / year / eV\nE,dRdE\n")
            for e, v in zip(res["E_eV"], res["dRdE_kg_year_eV"]):
                f.write(f"{e:.8g},{v:.10g}\n")
    print(f"wrote {a.out}")


if __name__ == "__main__":
    _main()
