# Implementing the halo-millicharge model in CCDarkSens

_Guide for CCDarkSens maintainers and users, 2026-11-03. Physics and validation: `millicharge/README.md` and
`millicharge/latex/millicharge_summary.pdf`._

This guide adds a **`millicharge`** DM model to CCDarkSens: halo millicharged particles with effective charge **Q**, scattering on
electrons by photon (or ultralight dark-photon) exchange. The scan then produces 90% CL limits **directly in the (m_χ, Q) plane**,
using the existing detector response, ionization model, backgrounds and profile likelihood. Two abundance assumptions are supported:
- MCPs are all of the DM (`all_dm`);
- the irreducible frozen-in MCP background (`freeze_in`, Iles, Heeba & Schutz 2025).

There are two levels of integration:

| Level | What CCDarkSens gets | Status |
|---|---|---|
| **1. Model type + charge axis** (C++ patch) | `model.type: "millicharge"` and a `Q` grid axis in the scan | done, tested (`ccdarksens_plugin/0002-millicharge-model.patch`) |
| **2. Native rate backend** (Python) | `backend: "millicharge"` in CCDarkSens's grid generator, so the (m, Q) rate files are made inside CCDarkSens | specified below, not yet written |

Today, level 1 plus the rate generator in this repository (`millicharge/mcp/`) is a complete, working path.

---

## 1. Why this fits CCDarkSens's architecture

CCDarkSens separates the **physics** from the **detector and statistics**:

1. A Python backend (`python/ccdarkphys/<backend>/entry.py`) writes **dR/dE tables** (CSV, events/kg/yr/eV), one per point of a
   (mass, coupling) grid.
2. A C++ model class loads one table per grid point (`RateTable`) and returns the dR/dE histogram (`MakeSpectrum_E`).
   `ModelFactory::MakeSignalSpectrumE` dispatches on `model.type`.
3. The rest is model-independent: `ChargeIonization` (P(n_e|E)), pattern/n_e response, dark current, and the profile-likelihood
   scan.

**Why no new C++ physics is needed.** For halo MCPs the energy spectrum depends on Q only through an overall factor:
- **Q² f(Q)**, where f is the abundance fraction;
- for `freeze_in`, f = (Q/Q_relic)², so the rate goes as Q⁴.

The scan interpolates *signals between neighbouring grid files* (`InterpolateSignal`, `UlFromQMonoCrossing`) and never assumes a
scaling law. So it is enough to:
- write a physically complete spectrum at every (m, Q) grid point, with the abundance already applied;
- teach the scan that the coupling axis is called `Q`.

---

## 2. Level 1: the C++ patch (two files, ~40 lines)

**File:** `millicharge/ccdarksens_plugin/0002-millicharge-model.patch`, a unified diff against the CCDarkSens tree used here.

**`src/model/ModelFactory.cc`:**
- Adds a `millicharge` branch to the `model.type` dispatch.
- It reuses `DMElectronConfig` / `DMElectronModel`, because the file format and the filename resolution are identical. The coupling
  string is the charge Q, passed through the `{sigma_e_cm2}` slot of the filename template.

**`apps/ccdarksens_scan_generic.cc`:**
- Both grid-reading blocks (the joint-channel path near line 300 and the single-channel path near line 510) gain a branch:

```cpp
} else if (mj.type == "millicharge") {     // coupling axis = effective charge Q
  mchi_list  = ExpandAxisFromGrid(jgrid, {"mchi_MeV"});
  sigma_list = ExpandAxisFromGrid(jgrid, {"Q", "sigma_e_cm2"});
}
```

**Apply and build:**

```bash
cd <CCDarkSens>
patch -p1 < <DM_target_mats>/millicharge/ccdarksens_plugin/0002-millicharge-model.patch
cmake --build build --target ccdarksens_scan_generic      # or: make -C <build-dir> ccdarksens_scan_generic
```

**What is unchanged:** `ConfigManager` (it already reads `model.type` as a free string); the ionization, response, background and
statistics code; and every other model type. The patch is additive.

**Prerequisite:** the elf backend from `integrations/ccdarksens/patches/0001-grid-generator-elf-backend.patch`. It is needed only if
you also want CCDarkSens itself to generate ELF-based rates (level 2). Level 1 alone does not need it.

---

## 3. Inputs the scan expects

### 3.1 Rate files (one per (m, Q))

- **Location:** `model.rates_dir`.
- **Name:** `dRdE_{material}_{mediator}_m{mchi_MeV}_s{Q}.csv`, with `mediator = millicharge`, `mchi_MeV` formatted `.6f` and Q
  formatted as `model.grid.format.sigma` (we use `.3e`).
- **Content:** the standard CCDarkSens contract.

```text
# Differential Rates (mcp halo millicharge; screened response Si_darkelf_recipe_lq.mrp.h5)
# mX (MeV) = 10.0, Q = 1.000e-12, abundance mode = all_dm, f = 1.0000e+00
# Output units: dR/dE in events / kg / year / eV
E,dRdE
0,0
1.109999,0                <- explicit zero just below the gap
1.11,<value>
1.12,<value>
...
```

- **Energy step:** 0.01 eV, matched by `model.nbins = 5000` over 0–50 eV. This matters for light DM, where the whole spectrum can
  be narrower than a coarse bin.
- **Abundance:** the files already include it (`f = 1`, fixed, or `(Q/Q_relic)²` capped at 1).

### 3.2 Scan configuration (the `model` block)

Everything else (detector, experiment, response, backgrounds, run) is exactly as for a `dm_electron` scan.

```json
"model": {
  "type": "millicharge",
  "mediator": "millicharge",
  "material": "Si",
  "rates_dir": "/path/to/rates_all_dm",
  "filename_template": "dRdE_{material}_{mediator}_m{mchi_MeV}_s{sigma_e_cm2}.csv",
  "Emin_eV": 0.0, "Emax_eV": 50.0, "nbins": 5000,
  "grid": {
    "mchi_MeV": {"values": [0.3, 0.42, 0.59, "...", 1000.0]},
    "Q":        {"logspace": {"start_exp": -14, "stop_exp": -6, "num": 73, "endpoint": true}},
    "format":   {"mchi": ".6f", "sigma": ".3e"}
  }
}
```

**Q grid density:** keep at least ~9 points per decade. The frozen-in signal changes as Q⁴, and a coarse grid biases the
interpolated limit by a few percent; with 9 per decade the internal consistency check holds to 0–5%.

**Ionization:** use the same `charge_ionization` block as for DM–electron scans; it is model-independent. For P(n_e|E) we add
explicit table rows at the gap, with P(1|E) = 1 on [E_g, 2E_g) (`integrations/ccdarksens/run_cpp_trial.py: threshold_table`).
Recommended for every low-mass model.

### 3.3 Output

These are the usual objects in the ROOT file. `upper_limit_sigma_e_mchi_graph` now holds **Q_UL(m)** (the name is kept for
compatibility), along with `q_mchi_sigma` and `exposure_kg_year`. A point at the top of the Q grid means "no limit".

---

## 4. Generating the rate files (today: from this repository)

```python
import sys; sys.path.insert(0, '<DM_target_mats>/millicharge')
import numpy as np
from mcp.rates import load_response
from mcp.ccdarksens import write_rate_grid, scan

resp   = load_response('<path>/Si_darkelf_recipe_lq.mrp.h5')        # any dmtargets loss-function package (screened)
masses = np.geomspace(0.3, 1000, 25)                                 # MeV
Qs     = np.geomspace(1e-14, 1e-6, 73)
write_rate_grid(resp, 'Si', masses, Qs, 'rates_all_dm', mode='all_dm')        # or mode='freeze_in' / 'fixed' (f_fixed=...)
out = scan('<card>.json', 'Si_pattern_all_dm', masses, Qs, 'rates_all_dm', 'work/Si_pattern_all_dm',
           template='scan_SrCd2Sb2_heavy_projection_1kgyear.json')            # builds the scan JSON above and runs the C++ scan
print(out['mchi_MeV'], out['Q_UL'])
```

**Batch driver** (Si; pattern and n_e = 1–20; both abundance modes): `python millicharge/scripts/run_limits.py --targets Si`. Results
go to `millicharge/results/limits.json`; figures come from `scripts/plot_limits.py` (Q) and `scripts/plot_sigma.py`
(cross-section form).

**Physics in the generator:**

| Piece | Where | Method |
|---|---|---|
| dR/dω | `mcp/rates.py` | Lindhard energy loss of a slow charge, (2αQ²/π) ∫ dq/q Im[−1/ε(q,ω)] η(v_min), with in-medium screening |
| Q_relic(m), f(Q) | `mcp/abundance.py` | Freeze-in Boltzmann equation: e, μ annihilation + transverse-plasmon decay |
| overburden ceiling | `mcp/attenuation.py` | Electronic + nuclear stopping (Q_ceil ~ 10⁻⁷ at Modane, irrelevant for current limits) |

---

## 5. Level 2: native backend inside CCDarkSens (to implement)

**Goal:** CCDarkSens's grid generator (`utils/qedark_generate_grid.py`) makes the rate files itself, so no external repository is
needed.

**New files:**

```
python/ccdarkphys/millicharge/__init__.py
python/ccdarkphys/millicharge/entry.py        # compute_dRdE(material, mediator, mchi_eV, Q, halo, *, response_h5, abundance, f_fixed,
                                              #              band_gap_eV, binsize_eV, Emax_eV) -> {"E_eV", "dRdE_kg_year_eV", "meta"}
python/ccdarkphys/millicharge/abundance.py    # copy of mcp/abundance.py (pure numpy/scipy; no other dependency)
configs/millicharge_generate_Si.json          # backend: "millicharge", grid {mchi_MeV, Q}, response_h5, abundance
configs/millicharge_scan_Si_pattern_1kgyear.json
tests/test_millicharge_backend.py
```

**`entry.compute_dRdE`:**
- Port `mcp/rates.dRdomega` (about 40 lines; it shares the ELF reader and `eta_shm` with `ccdarkphys/elf/entry.py`, which can be
  imported).
- Multiply by Q² f(Q, m).
- Emit the CSV through `ccdarkphys.common.io.write_csv` with `meta` including `Q`, `abundance`, `f`, `Q_relic`, `response_sha1`
  and `halo`.

**Grid generator:**
- Register `backend == "millicharge"` next to `elf`/`qedark`.
- Iterate the `Q` axis instead of `sigma_e_cm2`.
- Compute the Q = 1 spectrum once per mass and scale it by Q² f (exact).

**Response input:**
- Any dmtargets `mrp.h5`; see `integrations/ccdarksens/README.md` for the schema.
- For an unscreened cross-check, a package with `eps_im` works with `response: "unscreened"`.

**Tests to port** (from `millicharge/tests/test_mcp.py`):
1. *Rutherford limit:* a dilute free-electron-gas response reproduces n_e v dσ_Ruth/dE (analytic, better than 5%).
2. *Freeze-in:* Q_relic agrees with the bundled `previous_limits/light_mediator/Freeze_in_limit.csv` to within 0.6–1.6 (measured
   0.74–1.35) for 0.03–30 MeV.
3. *Scaling:* Ω(2Q) = 4Ω(Q), and f = (Q/Q_relic)².
4. *Regression:* Si, pattern, 1 kg·yr, all_dm gives Q_UL ≈ 1.25×10⁻¹³ at ~10 MeV (`millicharge/results/limits.json`).

**Bundled data to add:**
- `data/previous_limits/millicharge/`: published Q limits (SENSEI-NuMI, CONNIE/Atucha, ArgoNeuT, milliQan) for plots;
- the module's freeze-in line as `freeze_in_Q_relic.csv`.

---

## 6. Validation status (independent review, 2026-11-03)

**Correct:**
- the rate prefactor and kinematics, checked against the Bethe and Rutherford limits and an independent halo Monte Carlo
  (0.2–0.8%);
- the screened response Im[−1/ε] for both a pure millicharge and an ultralight dark photon;
- the freeze-in formalism;
- Ω ∝ Q² and the Q⁴ signal scaling.

**Fixed after the review:**
- the Q grid (49 → 73 points);
- masking frozen-in points above Q_relic;
- cutting the relic line at 300 MeV (τ and hadron channels missing);
- the circular test, replaced by an analytic one.

**Open caveats** (document them alongside any limit):
- Galactic magnetic fields and supernova-shock evacuation of the MCP disk population (dominant and unquantified);
- the heliosphere and the geomagnetic field at low mass and large Q;
- the freeze-in channels above 300 MeV;
- the stellar-cooling overlay, which is approximate.

---

## 7. Checklist for upstreaming

- [ ] Rebase `0002-millicharge-model.patch` onto upstream CCDarkSens (the tree used here was a snapshot, not a git checkout).
- [ ] Add the level-2 backend, configs and tests (§5).
- [ ] Optional: rename the output graph or add an alias, e.g. `upper_limit_Q_mchi_graph`, when `model.type == "millicharge"`.
- [ ] Optional: expose an analytic Q-scaling option in the scan (S(Q) = S₁ Q² f(Q)). That would make the Q grid density
  irrelevant and cut the number of rate files by ~70×.
- [ ] Add the plot style for Q limits and published MCP bounds.
