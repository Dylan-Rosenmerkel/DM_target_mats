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

### 3.1 What it does

`src/dmchain/` turns **one YAML spec per material** (`specs/<material>.yaml`) into everything CCDarkSens needs. Stages run in order;
each writes one file (the only contract between stages) and is cached with a hash of the spec sections it depends on.

| Stage | Optional? | Output | What happens |
|---|---|---|---|
| `structure` | no | `structure.json` | Builds the crystal: a Python builder (`module:function`), a CIF, or `ase.build.bulk`. Records cell volume, cell mass and density. |
| `relax` | yes | `structure_relaxed.json`, `relax.json` | Symmetry-preserving relaxation with a chosen functional. Mode `z` keeps the cell and relaxes internal coordinates; mode `cell` relaxes cell + internal (stress, FrechetCellFilter). All later stages use the relaxed structure. |
| `validate` | yes | `validation.json` | SOC band gaps with several functionals (pbe, r2scan, tb09, hse06) on the same structure, with errors against `expt_gap_eV`. PBE and r²SCAN use the special points plus 3³ cubes. TB09 and HSE06 use the SCF grid; HSE06 is corrected for off-grid edges with the r²SCAN dispersion. |
| `response` | no | `response.npz` (+ `response_eta2.npz`) | Ground state (functional, k-grid, cutoff, bands; one copy per MPI rank), gap on the grid, scissor to the target gap, then RPA ε/ELF with local fields at every irreducible q (GPAW, parallel over the MPI world). |
| `package` | no | `<mat>_<tag>.mrp.h5` | Direction average over \|q+G\| shells, giving the material response package, with η → 0 extrapolation if requested. Full metadata and provenance. |
| `ionization` | yes | `ionization_table.csv`, `ionization.json` | P(n_e\|E) from the material's own DFT DOS (impact-ionization cascade MC, §3.4). |
| `ccdarksens` | no | `ccdarksens/` | Rate CSVs for every mass and mediator (backend `elf`), the P(n_e\|E) table (from `ionization`, or CCDarkSens's Si p100K remapped with (E_gap, e_eh)), and a scan-config fragment. |

**Rules:**
- Changing a setting reruns that stage and everything downstream; unchanged stages are skipped.
- After a container restart, rerun the same command.
- MPI stages (`relax`, `validate`, `response`) are launched with `mpiexec -n run.cores`.
- **Commands:**
  ```
  python -m dmchain run specs/X.yaml [--only response,package] [--force package]
  python -m dmchain status specs/X.yaml
  ```

### 3.2 Inputs (everything a material needs)

```yaml
name: SrCd2Sb2
structure: {builder: 'structure:relaxed', sys_path: [dft/SrCd2Sb2], kwargs: {variant: r2scan}}   # or cif: path | bulk: {...}
relax:    {enabled: false, xc: r2scan, mode: z, kpts: [8,8,5], ecut: 600, fmax: 0.005}
validate: {enabled: false, functionals: [pbe, r2scan, tb09, hse06], kpts: [8,8,5], hse_kpts: [4,4,2], expt_gap_eV: 0.63}
material: {e_eh_eV: null, density_g_cm3: null}        # null -> Klein-type 2.67 Eg + 0.87 / density from the structure
response: {method: gpaw_rpa, xc: tb09, kpts: [6,6,4], ecut: 400, nbands: 70, ecut_resp: 50, omegamax: 40,
           eta: 0.05, broadening: extrapolate,          # lorentzian | extrapolate (eta, 2 eta -> eta -> 0) | tetrahedron
           gap_target_eV: 0.63}                         # number | null (no scissor) | {from_validation: hse06}
ionization: {enabled: false, xc_dos: pbe, kpts: [12,12,8], hw_ph_eV: 0.02, calibration: {material: Si, eps_eV: 3.8}}
ccdarksens: {mediators: [heavy, light], masses_MeV: {logspace: [0.5, 1000, 30]}, halo: {...}, ccdarksens_dir: ...}
run: {tag: tb09_k664_r2z, cores: 4}
```

Only `name`, `structure` and the gap choice are essential; everything else has defaults (`src/dmchain/spec.py`, `DEFAULTS`).

### 3.3 Changing the DFT model

- **Functional for the response:** `response.xc` (pbe, r2scan, tb09, ...). TB09 gives better band shapes and gaps for sp
  semiconductors (T6).
- **Gap:** `response.gap_target_eV`. Use the experimental gap, or `{from_validation: hse06}` / `{from_validation: r2scan}` to scissor to a
  computed gap, for materials never measured.
- **Numerics:** `kpts`, `ecut`, `nbands`, `ecut_resp` (sets the maximum \|q+G\| ≈ √(2 m ecut_resp)), `omegamax`, `eta`, `broadening`.
- **Structure:** a different builder or CIF, or `relax.enabled` with any functional (r²SCAN recommended; validated on SrSn2As2).
- **A different method altogether:** add a function `run_response_<method>` in `stages.py` and select it with `response.method`.
  Candidates:
  - QE + Yambo;
  - the k·p/BHZ response for narrow-gap targets (already in `dmtargets.kp_response`; it needs the band fit from `validate` or path
    runs);
  - QCDark2's ε.

  As long as it writes `response.npz` in the documented layout, or directly an MRP, nothing downstream changes.
- **Several models side by side:** the same material with different `run.tag` values gives separate workspaces and separate MRPs. The
  rates and limits can then be compared one-to-one.

### 3.4 Charge yield (P(n_e|E)) instead of the Si table

`dmtargets/ionization.py` implements an impact-ionization cascade Monte Carlo on the material's own DFT density of states, in the
spirit of Ramanathan & Kurinsky (PRD 102, 063026, 2020), which produced CCDarkSens's Si p100K table:
- an energy deposit creates a pair, with its excess energy split by the joint DOS;
- hot carriers either impact-ionize (new pair, energy shared by phase space) or emit phonons (ħω_ph);
- one free parameter r (phonon emission per ionization attempt) is calibrated on Si (ε = 3.8 eV).

Output: P(n_e|E), the mean pair energy ε and the Fano factor, in the CCDarkSens table layout.

**Limits:** r is transferred from Si (the ratio of phonon to impact-ionization rates); a measured ε for the target can be used instead
(`ionization.target_eps_eV`). ħω_ph should come from a phonon calculation (`dft/SrSn2As2/zpr_run.py` has the machinery).

**Charge transport (diffusion, collection) in the CCD** is device physics. In CCDarkSens it is the Si skipper-CCD pattern response,
appropriate as long as the readout device is a Si CCD. A target that is itself the sensor would need its own transport model:
- the carrier mobility and diffusion constant come from DFT electron-phonon coupling (e.g. EPW or Phono3py with the Boltzmann transport
  equation), feasible but a separate project;
- the CCDarkSens diffusion model (`ChargeTransport`, sigma(z) ∝ sqrt(D z / v_drift)) could take those numbers;
- the pattern and efficiency maps would then have to be regenerated with CCDarkSens's `EfficiencyMC`.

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
- **Near-threshold accuracy:** Lorentzian broadening (eta) inflates the loss just above the gap. Implemented fix: `broadening:
  extrapolate`, a Richardson η → 0 from η and 2η, the chain default. On Si (8³), DM rates vs DarkELF go from 4.15×/6.83× (heavy/light)
  at 1 MeV for η = 0.1 to 1.27×/1.24×, and to ≤ 1.18× at 3 MeV; ≥ 10 MeV is unchanged (≤ 1.10×). `tetrahedron` is available without
  a scissor (GPAW refuses the combination).
- **Merging upstream:** the `elf` backend, the patch and the docs are self-contained and ready to propose to the CCDarkSens maintainers
  (or commit to the `ccdarksens` branch of this repository) on request.
- **Anisotropy:** the MRP stores a direction-averaged ELF, the right input for an isotropic halo. Daily-modulation studies would need
  the directional table, a straightforward extension (an extra direction axis).
