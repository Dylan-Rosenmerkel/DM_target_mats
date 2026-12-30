#!/usr/bin/env python3
"""Expand a (mass, coupling) grid into rate CSVs for the light-dark-matter model backends (DM_target_mats research/ldm_models):

    backend               model.type in the scan   mass axis   coupling axis   rate scales as
    higgs_portal          migdal                   mchi_MeV    sigma_n_cm2     sigma_n
    inelastic             dm_electron              mchi_MeV    sigma_e_cm2     f * sigma_e-bar
    electric_dipole       dm_electron              mchi_MeV    sigma_e_cm2     sigma_e-bar
    magnetic_dipole       dm_electron              mchi_MeV    sigma_e_cm2     sigma_e-bar (g/Lambda from the entry's helper)
    anapole               dm_electron              mchi_MeV    sigma_e_cm2     sigma_e-bar (g/Lambda^2 from the entry's helper)
    fermionic_absorption  dm_electron              mchi_MeV    sigma_e_cm2     sigma_e (masses in MeV, keV values allowed)
    vector_absorption     dark_photon              mA_eV       epsilon         kappa^2 (kappa = g_e/e)
    alp_absorption        dark_photon              mA_eV       epsilon         g_aee^2

Same layout and keys as utils/migdal_generate_grid.py: each rate is computed once per mass at unit coupling and rescaled (every
model is linear in its coupling, or quadratic for absorption).

JSON keys
---------
backend, material ("Si"), mediator (filename tag), rates_dir, filename_template,
grid: {"mchi_MeV" | "mA_eV": ..., "sigma_n_cm2" | "sigma_e_cm2" | "epsilon": ...}   (same axis syntax as qedark_generate_grid),
halo: {"v0_kms": 238, "vE_kms": 253.7, "vesc_kms": 544}            (scattering backends; default = CCDarkSens default),
detector: {"Emax_eV": 50.0, "binsize_eV": 0.01},
model_options: backend keywords, e.g. {"delta_eV": -10} (inelastic), {"m_phi_eV": 1e7, "quenching": "impact"} (higgs_portal),
               {"half_width_eV": 0.05} (absorption lines), {"epsilon_h5": ".../Si_comp.h5"} (else $CCDARK_SENS_QCDARK2_EPSILON),
options: {"skip_existing": true, "overwrite": false, "parallel": 0, "format": {"mchi": ".6f", "sigma": ".1e"}}.

Usage::

    python3 utils/ldm_generate_grid.py configs/ldm/inelastic_exo10_generate.json
"""
from __future__ import annotations

import importlib
import json
import os
import sys
from multiprocessing import Pool
from pathlib import Path

_REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO_ROOT / "python"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from qedark_generate_grid import _expand_axis  # shared grid-axis parser
from ccdarkphys.ldm_common import contract as K

BACKENDS = {   # backend: (mass key, coupling key, power of the coupling in the rate)
    "higgs_portal": ("mchi_MeV", "sigma_n_cm2", 1),
    "inelastic": ("mchi_MeV", "sigma_e_cm2", 1),
    "electric_dipole": ("mchi_MeV", "sigma_e_cm2", 1),
    "magnetic_dipole": ("mchi_MeV", "sigma_e_cm2", 1),
    "anapole": ("mchi_MeV", "sigma_e_cm2", 1),
    "fermionic_absorption": ("mchi_MeV", "sigma_e_cm2", 1),
    "vector_absorption": ("mA_eV", "epsilon", 2),
    "alp_absorption": ("mA_eV", "epsilon", 2),
}
_TARGET_NUCLEUS = {"si": "Si28"}


def _out_path(rates_dir, templ, material, mediator, mass_key, mass_str, coup_key, coup_str):
    fname = templ.format(material=material, target_nucleus=_TARGET_NUCLEUS.get(material.lower(), material), mediator=mediator,
                         **{mass_key: mass_str, coup_key: coup_str})
    Path(rates_dir).mkdir(parents=True, exist_ok=True)
    return Path(rates_dir) / fname


def _one_mass(task):
    mod = importlib.import_module(f"ccdarkphys.{task['backend']}.entry")
    mass_key, coup_key, power = BACKENDS[task["backend"]]
    kw = dict(task["model_options"])
    if mass_key == "mA_eV":
        res = mod.compute_dRdE(task["material"], mA_eV=task["mass"], epsilon=1.0, **kw)
    else:
        res = mod.compute_dRdE(task["material"], mchi_eV=task["mass"] * 1e6, halo=task["halo"], binsize_eV=task["binsize_eV"],
                               Emax_eV=task["Emax_eV"], **{coup_key: 1.0}, **kw)
    for val, s, path in task["items"]:
        meta = dict(res["meta"]); meta[coup_key] = val
        K.write(str(path), {"E_eV": res["E_eV"], "dRdE_kg_year_eV": res["dRdE_kg_year_eV"] * float(val) ** power, "meta": meta},
                task["backend"])
    return f"[ldm-grid] {task['backend']} {mass_key}={task['mass_str']}: {len(task['items'])} files"


def run_from_config(cfg: dict) -> None:
    backend = cfg["backend"]
    if backend not in BACKENDS:
        raise ValueError(f"unknown backend {backend!r}; one of {sorted(BACKENDS)}")
    mass_key, coup_key, _ = BACKENDS[backend]
    material, mediator = cfg.get("material", "Si"), cfg.get("mediator", backend)
    det = cfg.get("detector", {})
    opts = cfg.get("options", {})
    fmt = opts.get("format", {})
    fm, fs = fmt.get("mchi", ".6f"), fmt.get("sigma", ".1e")
    skip = bool(opts.get("skip_existing", True)) and not bool(opts.get("overwrite", False))
    masses = _expand_axis(cfg["grid"][mass_key], mass_key)
    coups = _expand_axis(cfg["grid"][coup_key], coup_key)
    tasks = []
    for m in masses:
        ms = format(m, fm)
        items = []
        for c in coups:
            cs = format(c, fs)
            p = _out_path(cfg["rates_dir"], cfg["filename_template"], material, mediator, mass_key, ms, coup_key, cs)
            if skip and (p.exists() or Path(str(p) + ".gz").exists()):
                continue
            items.append((float(cs), cs, p))   # rescale with the value as written in the file name
        if items:
            tasks.append(dict(backend=backend, material=material, mass=float(m), mass_str=ms, items=items,
                              halo=cfg.get("halo"), Emax_eV=float(det.get("Emax_eV", 50.0)),
                              binsize_eV=float(det.get("binsize_eV", 0.01)), model_options=cfg.get("model_options", {})))
    if not tasks:
        print("[ldm-grid] all files already exist, nothing to do.")
        return
    print(f"[ldm-grid] {backend}: {len(tasks)} masses x up to {len(coups)} couplings", flush=True)
    par = int(opts.get("parallel", 0))
    if par > 1:
        with Pool(par) as pool:
            for msg in pool.imap(_one_mass, tasks):
                print(msg, flush=True)
    else:
        for t in tasks:
            print(_one_mass(t), flush=True)


def main() -> None:
    if len(sys.argv) != 2:
        print("usage: python3 utils/ldm_generate_grid.py <config.json>")
        sys.exit(1)
    run_from_config(json.load(open(sys.argv[1])))


if __name__ == "__main__":
    main()
