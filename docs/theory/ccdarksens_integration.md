# Integrating the DFT chain with CCDarkSens (2026-10-24)

## 1. What CCDarkSens does (branch `ccdarksens`, a copy of github.com/Diegocami97/CCDarkSens)

CCDarkSens is a Skipper-CCD dark-matter sensitivity framework with two halves.

- **Python (`python/ccdarkphys`), offline:** computes signal spectra and writes one CSV per (m_chi, sigma_e) grid point:
  `E [eV], dR/dE [events/kg/yr/eV]`, file name `dRdE_{material}_{mediator}_m{mchi:.6f}_s{sigma:.1e}.csv`.
  - DM–electron backends: `qedark` (default; unscreened crystal form factor `Si_f2.txt`), `qcdark` (QCDark v1 |F|^2 HDF5, analytic
    Lindhard screening with Si parameters), `qcdark2` (DFT dielectric function eps(q, omega) from HDF5, via the external `qcdark2`
    package), and an EXCEED-DM converter.
  - Grid driver: `utils/qedark_generate_grid.py` (config: backend, halo, detector, grid, rates_dir).
- **C++17 (`src/`, `apps/`), never computes physics rates:** `RateTable` loads the CSVs, then:
  - `ChargeIonization` folds dR/dE into n_e with a P(n_e | E) table (`data/p100K_table.csv`: Si 100 K, E_gap 1.2 eV, eps 3.8 eV;
    `utils/build_p100K_scaled.py` remaps it to another (E_gap, eps)).
  - Response folds (n_e efficiency, pattern space with diffusion and readout), backgrounds (dark current, flat, LEE, Bp/Br templates).
  - Poisson profile likelihood, giving sigma_UL(m_chi) (`ccdarksens_scan_generic`).

Every DM–electron backend is restricted to Si in code. "Hypothetical materials" (including a SrCd2Sb2-like HypMat) are modelled as
scissor-shifted **Si** dielectric functions with a remapped Si ionization table.

## 2. The seam: where our results enter

The natural interface is the **rate CSV plus the ionization CSV**. Everything after them (charge, patterns, backgrounds, statistics) runs
unchanged. The only thing missing in CCDarkSens is a backend that turns a **material-specific loss function** Im[-1/eps(q, omega)] into
dR/dE. We have exactly that physics validated (`dmtargets.rates`: ≤ 2.6% vs DarkELF on Si, 4.3% Ge, 0.2% GaAs).

What we added:

| Piece | Where | What |
|---|---|---|
| Material response package (MRP) | `src/dmtargets/material_response.py` | HDF5 hand-off file: direction-averaged ELF on (\|q\| [1/A], omega [eV]), optional eps, optical limit, density, cell, E_gap, scissor, e-h pair energy, functional, code, broadening, k-grid, structure, provenance (git commit, spec). Readers/writers; adapters from our existing outputs (`from_elf_repro_npz`, `from_shell_blocks`, `from_reference_darkelf`); `elf_fn()` for our rate code; `to_darkelf()` exporter. |
| CCDarkSens backend `elf` | `integrations/ccdarksens/python/ccdarkphys/elf/` | Same `compute_dRdE(...)` contract as qedark/qcdark/qcdark2; reads an MRP; dielectric DM–e rate; full two-branch truncated-Maxwellian eta; explicit zero points below the gap (RateTable assigns the first table value to bins below the table start). Nothing Si-specific. Also usable standalone. |
| Grid-generator hook | `integrations/ccdarksens/patches/0001-grid-generator-elf-backend.patch` | `backend: "elf"` + `elf_h5` key in `utils/qedark_generate_grid.py` (17 lines). |
| Regression test | `integrations/ccdarksens/test_elf_backend.py` | Backend vs `dmtargets.rates` on DarkELF's Si table: **worst deviation 0.61 %** over m = 1 MeV–1 GeV, heavy and light. |
| Example config | `integrations/ccdarksens/elf_generate_example.json` | Rate-grid config for backend `elf`. |

**Tested inside the CCDarkSens tree** (local worktree, not committed there): copying `ccdarkphys/elf` in and applying the patch,
`python3 utils/qedark_generate_grid.py <config>` wrote standard rate CSVs from our GPAW Si MRP. Physics check against CCDarkSens's
own QEDark (unscreened) for Si, same halo: ELF (screened) / QEDark = 0.38 (heavy) and 0.24–0.26 (light) at 10 and 100 MeV, the expected
in-medium screening suppression. **Not tested:** the C++ scan, because ROOT is not installed in this container. The CSVs follow the
documented contract, so the C++ side needs no change.

To install into CCDarkSens:
```
cp -r integrations/ccdarksens/python/ccdarkphys/elf <CCDarkSens>/python/ccdarkphys/
cd <CCDarkSens> && git apply <DM_target_mats>/integrations/ccdarksens/patches/0001-grid-generator-elf-backend.patch
python3 utils/qedark_generate_grid.py <config with "backend": "elf", "elf_h5": "<material>.mrp.h5">
python3 utils/build_p100K_scaled.py --band-gap-eV <Eg> --eh-pair-eV <eps> --out data/p100K_<mat>.csv
# scan config: model.rates_dir -> the rate folder; response.charge_ionization.table_csv -> the P(n_e|E) table;
# detector.density_g_cm3 -> the material density
```

## 3. Modular, self-contained DFT chain: `dmchain`

`src/dmchain/` runs everything from **one YAML spec per material** (`specs/<material>.yaml`) to the CCDarkSens inputs:

```
structure  -> structure.json          builder ('module:function'), CIF, or ase bulk; cell volume, mass, density
response   -> response.npz            ground state (xc, kpts, ecut, nbands) + grid gap + scissor to gap_target_eV + RPA eps/ELF with local
                                      fields at all irreducible q (GPAW; MPI: ground state per rank, response parallel)
package    -> <mat>_<tag>.mrp.h5      direction average over |q+G| shells -> MRP with full metadata/provenance
ccdarksens -> ccdarksens/             rate CSVs at sigma_ref for every mass and mediator, P(n_e|E) table (via CCDarkSens's
                                      build_p100K_scaled), scan-config fragment
```

- **Caching and invalidation:** each stage writes a marker with a hash of the spec sections it depends on. Changing, say, the
  response functional reruns `response` and everything downstream; unchanged stages are skipped.
- **CLI:** `python -m dmchain run specs/X.yaml [--only ...] [--force ...]`, `python -m dmchain status specs/X.yaml`.
- **Swapping methods:** the only contract between stages is the file each writes, so a new method is a new stage implementation
  selected in the spec. Examples: QE instead of GPAW, a k·p/BHZ response for narrow-gap targets, a QCDark2 ε, or a different functional
  or scissor source such as HSE06 or G0W0 instead of experiment. The other stages do not change.
- **Specs written:**
  - `specs/Si.yaml`: the DarkELF recipe, used for validation.
  - `specs/Si_smoke.yaml`: coarse mechanics test. It passed end to end on 4 cores, giving an MRP, 3 rate CSVs, the ionization table
    and a config fragment.
  - `specs/SrCd2Sb2.yaml`: best structure, TB09 scissored to the measured 0.63 eV.

**Inputs a material needs (the minimal self-contained set):**
- structure (CIF or builder);
- functional and numerical settings (k-grid, cutoffs, bands, response cutoff, broadening);
- the scissor target gap (experiment, or a calculated HSE/GW gap);
- the e-h pair energy (measured, or Klein-type 2.67 E_g + 0.87 eV, the CCDarkSens convention);
- the DM grid and halo for the export.

Density, cell mass and volume come from the structure.

## 4. QCDark / QCDark2

We do **not** use QCDark or QCDark2 anywhere in DM_target_mats.

- **QCDark2** (dielectric function eps(q, omega) from DFT with PySCF, Gaussian basis, all-electron-like; rates with optional
  screening) is used in CCDarkSens only through the **external** `qcdark2` package. That package is not vendored, is not on PyPI
  (checked), and is not installed here. The CCDarkSens Si rate tables it produced are not in git either.
- **How it could be useful:**
  - **Independent cross-check of our GPAW ε(q, omega)** for the same material. Different basis and code, same RPA physics. This is
    exactly the code-to-code check that caught the QE r2SCAN problem earlier.
  - **Interoperability:** our MRP could also be exported in QCDark2's ε HDF5 layout (`epsilon[q, E]` complex, `q`, `E`, `M_cell`,
    `V_cell`, `dE`, `scissor_bandgap_eV`). Then the existing `qcdark2` backend would read our DFT. That needs QCDark2's q-unit
    convention, which can only be confirmed with the package source.
  - **Unscreened comparisons:** the QCDark v1 |F|^2 path gives the unscreened rate, useful to quantify screening.
- **To use it:** obtain the QCDark2 source (the authors' repository; not on PyPI), install it with PySCF, run it for Si to cross-check
  `specs/Si.yaml`, then for SrCd2Sb2.

## 5. Caveats and next steps

- **Detector response:** the downstream CCDarkSens folds assume the Si skipper-CCD charge transport and pattern response. For a new
  target the ionization table (P(n_e|E)) is remapped from Si with (E_gap, eps); a material-specific charge-yield model would replace it.
- **Near-threshold accuracy:** Lorentzian broadening (eta) inflates the loss just above the gap (Si: about 4× at 1 MeV for eta = 0.1;
  about 1.3× extrapolated to eta → 0). The `response` stage should get an eta → 0 / tetrahedron option (plan item D1) before
  near-threshold limits are quoted.
- **Merging upstream:** the `elf` backend, the patch and the docs are self-contained and ready to propose to the CCDarkSens maintainers
  (or commit to the `ccdarksens` branch of this repository) on request.
- **Anisotropy:** the MRP stores a direction-averaged ELF, the right input for an isotropic halo. Daily-modulation studies would need
  the directional table, a straightforward extension (an extra direction axis).
