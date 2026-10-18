# Rate-code validation against DarkELF (Si, Ge, GaAs)

_2026-10-18. Validates the rate half of the pipeline (`src/dmtargets/rates.py`, `halo.py`) independently of our DFT, by running
both codes on the **same loss function** (DarkELF's own tables). Data: `data/benchmarks/darkelf_rate_check.json`
(per target: `darkelf_rate_check_{Si,Ge,GaAs}.json`), `data/benchmarks/qedark_q_bins_check.json`._

## 1. What is compared, and why it isolates the rate code

Both codes compute the spin-independent DM–electron rate from the loss function W(q, ω) = Im[−1/ε(q, ω)]:

  dR/dω = ρ_χ σ̄_e / (ρ_T m_χ μ_χe² · 8π²α) ∫ dq q³ |F_DM(q)|² W(q, ω) η(v_min),  v_min = ω/q + q/(2m_χ)

(DarkELF `electron.py:dRdomegadk_electron` writes the same prefactor as 1/(2π)² · 1/(2α); ours is `rates.py`).
F_DM = 1 (heavy) or (αm_e/q)² (light; DarkELF `mMed = 0`; heavy uses `mMed = 1000 m_χ`, so |F|² − 1 < 1e-8).
The ELF enters both codes from the same table through `dmtargets/reference_elf.py`, which reproduces DarkELF's
interpolation exactly (max |ΔW| = 2e-15 on 300 random (q, ω) points per table, incl. points off the grid). The SHM η(v_min)
agrees with DarkELF's `etav` to 8e-11 for identical parameters. So any difference is integration numerics or constants.

**DarkELF install (isolated):** `python -m venv ~/work/venv_darkelf`; `pip install "numpy<2.3" "scipy<1.16" pandas==2.2.3 pyyaml
matplotlib`; `pip install --no-deps -e ~/work/ref/DarkELF` (git 2f01cd5). pandas ≥ 3 breaks DarkELF
(`read_csv(delim_whitespace=…)`, `fillna(method=…)` were removed). System numpy 2.5.3 / scipy 1.18.1 / pandas 3.0.5 (GPAW) unchanged.

**DarkELF table format** (`data/<T>/<T>_gpaw_{withLFE,noLFE}.dat`, `<T>_mermin.dat`; read by `epsilon.py:load_epsilon_grid`):
line 1 = citation; then rows `omega[eV]  k[eV]  eps1  eps2` on a full tensor grid (k fastest). k is the *total* momentum |q+G|
in eV (1 Å⁻¹ = 1973.27 eV). GPAW: Si 96 ω × 2094 k, Ge 94 × 5013 (k = every distinct |q+G| of the k-mesh, 0–22545 eV, irregular);
ω on a non-linear grid 0–89.2 eV (Si) / 0–81.0 eV (Ge). Mermin: 249 × 100 regular, ω 0.1–99.3 eV, k 37–37290 eV.
DarkELF interpolates ε₁, ε₂ linearly in (ω, k) and forms ε₂/(ε₁² + ε₂²); outside the grid ε = 1 (W = 0), k < k_min clamped.
Our convention: `elf_fn(Q, W)` with q and ω in eV — `ReferenceELF.from_darkelf("Si")` is directly such a callable.

## 2. Settings

- σ̄_e = 1e-37 cm², rates in events/(kg yr); ρ_T from DarkELF yaml (Si 2.33, Ge 5.323, GaAs 5.32 g/cm³).
- **Halo "ours" (main table):** DarkELF set to OUR SHM: v0 = 220, v_E = 232, v_esc = 544 km/s, ρ_χ = 0.3 GeV/cm³
  (`update_params(v0kms, vekms, vesckms)`, `rhoX = 0.3e9`). **Halo "darkelf" (check):** our code given DarkELF's defaults
  220 / 240 / 500 km/s, 0.4 GeV/cm³.
- Thresholds: ω > E_gap; ω ≥ E_gap + e0 (DarkELF's default "2e⁻" threshold); bins Q = 1 + floor((ω − E_gap)/e0), Q = 1–4,
  with DarkELF's E_gap / e0 = 1.11 / 3.6 eV (Si), 0.67 / 2.9 (Ge), 1.42 / 4.7 (GaAs).
- Numerics. DarkELF: `quad(limit=50)` over k per ω, 200-point linspace in ω for totals, 20 points per Q bin. Ours: 300 ω × 400
  log-q trapezoid ("ratio"), and a dense run (1000 ω × 4000 log-q ∪ all table k-nodes; "dense").
- Constants are left as each code has them (DarkELF α = 1/137, m_e = 511 keV, yr = 365 d); they shift ours/DarkELF by only
  +0.09 % (heavy) / −0.02 % (light) (`const_ratio` in the json).

## 3. Results: ours / DarkELF (halo "ours")

R(ω>E_g) column is DarkELF's value in events/(kg yr). "–" = kinematically closed.

**Si** (`Si_gpaw_withLFE.dat`)

| med. | m_χ [MeV] | R(ω>E_g) DarkELF | ratio | dense | R(≥2e) | Q=1 | Q=2 | Q=3 | Q=4 | halo "darkelf" R(ω>E_g) |
|---|---|---|---|---|---|---|---|---|---|---|
| heavy | 0.5 | 9.364e-4 | 1.002 | 1.002 | – | 1.067 | – | – | – | 1.002 |
| heavy | 1 | 7.053 | 0.987 | 0.988 | – | 1.018 | – | – | – | 0.981 |
| heavy | 3 | 1.130e4 | 1.011 | 1.007 | 0.994 | 1.012 | 0.995 | 0.984 | – | 1.002 |
| heavy | 10 | 4.809e4 | 0.994 | 0.993 | 1.005 | 0.997 | 1.014 | 0.975 | 1.010 | 1.006 |
| heavy | 100 | 1.069e4 | 0.999 | 1.007 | 1.005 | 0.969 | 1.017 | 1.010 | 1.015 | 1.014 |
| heavy | 1000 | 1151 | 1.014 | 1.008 | 1.006 | 0.984 | 1.013 | 1.007 | 1.003 | 1.003 |
| light | 0.5 | 0.03702 | 1.001 | 1.001 | – | 1.072 | – | – | – | 1.000 |
| light | 1 | 41.54 | 0.974 | 0.975 | – | 1.008 | – | – | – | 0.995 |
| light | 3 | 3817 | 1.004 | 1.004 | 0.985 | 1.014 | 0.985 | 0.981 | – | 0.998 |
| light | 10 | 7901 | 0.991 | 0.988 | 1.004 | 1.001 | 1.007 | 0.983 | 1.013 | 1.001 |
| light | 100 | 1384 | 1.005 | 1.003 | 1.013 | 0.990 | 1.015 | 1.009 | 1.010 | 1.007 |
| light | 1000 | 145.7 | 1.002 | 1.003 | 1.012 | 0.994 | 1.014 | 1.003 | 0.996 | 1.005 |

**Ge** (`Ge_gpaw_withLFE.dat`)

| med. | m_χ [MeV] | R(ω>E_g) DarkELF | ratio | dense | R(≥2e) | Q=1 | Q=2 | Q=3 | Q=4 | halo "darkelf" R(ω>E_g) |
|---|---|---|---|---|---|---|---|---|---|---|
| heavy | 0.5 | 4.508e-3 | 0.971 | 0.968 | – | 0.972 | – | – | – | 1.032 |
| heavy | 1 | 5.266 | 1.031 | 1.028 | – | 1.039 | – | – | – | 0.984 |
| heavy | 3 | 5332 | 1.005 | 1.003 | 0.989 | 1.013 | 0.990 | 0.997 | 0.967 | 1.015 |
| heavy | 10 | 1.750e4 | 1.013 | 1.001 | 1.005 | 1.048 | 1.010 | 0.998 | 0.998 | 0.995 |
| heavy | 100 | 3854 | 1.004 | 1.002 | 1.007 | 1.020 | 0.993 | 0.995 | 0.999 | 0.995 |
| heavy | 1000 | 418.0 | 1.006 | 1.002 | 1.010 | 1.049 | 0.998 | 0.997 | 1.014 | 1.002 |
| light | 0.5 | 0.2216 | 0.982 | 0.981 | – | 1.003 | – | – | – | 1.008 |
| light | 1 | 38.06 | 1.043 | 1.041 | – | 1.040 | – | – | – | 0.969 |
| light | 3 | 2097 | 0.997 | 1.000 | 0.996 | 1.001 | 1.001 | 0.999 | 0.955 | 1.000 |
| light | 10 | 3504 | 1.010 | 0.998 | 1.007 | 1.032 | 1.013 | 0.995 | 1.001 | 0.999 |
| light | 100 | 582.6 | 1.006 | 1.005 | 1.007 | 1.027 | 0.993 | 0.992 | 0.994 | 1.004 |
| light | 1000 | 61.09 | 1.019 | 1.004 | 1.009 | 1.039 | 1.002 | 0.998 | 1.008 | 1.002 |

**GaAs** (`GaAs_mermin.dat`, smooth table): all totals and Q bins agree to ≤ 0.3 %, except Q = 1 at 0.5 MeV (0.56) and 1 MeV
(0.97–0.99) where DarkELF's 20-point bin has only one or two nodes below ω_max = 1.67 eV (its own 200-point total agrees with ours
to 0.1 %).

**dR/dω at fixed ω** (E_g + 0.3, 3, 5, 10, 20, 40 eV; json `dRdw:*`): for ω ≥ 3 eV ours/DarkELF = 0.90–1.10 pointwise; at
ω = E_g + 0.3 eV, 0.57–1.9.

### Which code is right where they differ (json `diagnostics`)
Re-integrating **DarkELF's own integrand** (`dRdomegadk_electron`) over k with a dense trapezoid (20 000 points plus every
table k-node):
- dR/dω near the gap: DarkELF's `quad(limit=50)` is off by −43 % … +43 % (Si 1.41 eV: quad/dense = 1.43, 0.68, 0.83, 0.88; Ge 0.97 eV:
  0.81, 0.57); our dense result equals the dense DarkELF integral to ≤ 0.7 %. Cause: the GPAW ELF is piecewise linear on
  thousands of irregular k-nodes and noisy near the gap; adaptive quad with 50 subintervals misses structure. At 40 eV quad is
  fine (0.994, 0.998).
- Ge 1 MeV totals (the largest total deviations, 3–4 %): dense DarkELF integrand gives 39.62 (light) / 5.409 (heavy) vs our
  dense 39.62 / 5.414 and DarkELF `R_electron` 38.06 / 5.266. Again DarkELF's quadrature.
- Q-bin outliers at 0.5 MeV: DarkELF's `dRdomega_electron` on 200 ω points instead of `dRdQ_electron`'s 20 moves its Si Q = 1
  rates up by 6.4 % / 7.1 % (→ ratio 1.002 / 1.001), Ge by 0.1 % / 2.2 %.

**DarkELF bug found (not ours):** `dRdQ_electron(Q)` allocates `dRdQ = np.zeros_like(Q)`; with integer Q (e.g. `[1, 2, 3, 4]`,
the natural call) the rates are silently **truncated to integers** (first run gave Q=4 "ratios" of 1.38 for light 1 GeV: DarkELF
2 vs ours 2.77). Pass floats (`[1., 2., 3., 4.]`). Same pattern in `dRdomega_electron` (`zeros_like(omega)`) for integer ω input.

**Our numerics caveat (not a physics bug, rates.py unchanged):** with rates.py's default q grid (400 log points from ω_min/v_max
to 2 m_χ v_max) single-ω spectra near the gap are under-resolved on the irregular GPAW tables (e.g. Ge heavy 100 MeV, ω = 0.97 eV:
default −33 % vs dense; Si heavy 10 MeV, 1.41 eV: +20 %). Totals are unaffected (default vs dense ≤ 1.3 % everywhere) because the
errors average over the ω grid. For spectra from noisy tables, pass a denser `q_grid` (e.g. union with the table's k-nodes).

## 4. Published benchmark: QEdark Si/Ge dR/dQ (100 MeV, light mediator, σ̄_e = 1e-38 cm²)

Source: QEdark numbers (Essig et al. 2016, arXiv:1509.01598, via the ddlDM web tool) as tabulated in DarkELF's
`examples/darkelf_electron.ipynb` (Q = 1–10; Si: 434.1, 337.9, 56.3, 11.05, 1.946 …; Ge: 127.1, 151.9, 42.3, 9.78, 2.49 …
events/kg/yr). QEdark has no screening and no local fields, so the like-for-like quantity is our rate with W → Im ε from
`*_gpaw_noLFE.dat`. Halo of those numbers is not stated; we use QEdark's documented one (v0 230, v_E 240, v_esc 600 km/s,
0.4 GeV/cm³) and QEdark's Si binning (E_g 1.2 eV, e0 3.8 eV). Script `src/analysis/qedark_q_bins_check.py`.

| Q | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|
| Si unscreened (GPAW noLFE) / QEdark | 0.84 | 0.85 | 0.70 | 0.47 | 0.39 |
| Si screened (GPAW LFE) / QEdark | 0.18 | 0.30 | 0.36 | 0.29 | 0.26 |
| Ge unscreened / QEdark | 0.62 | 1.00 | 0.83 | 0.76 | 0.62 |
| Ge screened / QEdark | 0.12 | 0.31 | 0.40 | 0.44 | 0.40 |

This is an ELF comparison (GPAW-TB09 70 bands, k < 22 keV, Ge 3d frozen vs QEdark's PBE-based form factors), not a rate-code
test: unscreened agreement to 0.6–1.0 in the 1–3e⁻ bins and the screening suppression (×0.1–0.4 for the light mediator) match
the statements of Knapen–Kozaczuk–Lin 2101.08275 (Fig. 5 / App. B). With our SHM and DarkELF binning the unscreened ratios are
0.5–0.6 (Si Q=1–2), i.e. the halo choice alone is a 30–40 % effect at 100 MeV for the light mediator. No other tabulated rate
numbers (as opposed to plots) were found in `docs/Literature`.

## 5. DarkELF's GPAW ELF settings (for our reproduction)

From Knapen, Kozaczuk, Lin, PRD 104, 015031 (arXiv:2101.08275 §III, App. A/B; DarkELF paper 2104.12786 refers to it):
- Code GPAW, plane-wave basis, **E_cut = 500 eV** (→ |q+G| ≲ 22 keV; tables end at k = 22545 eV).
- **Γ-centred Monkhorst–Pack 8×8×8 (Si), 12×12×12 (Ge)**; zero temperature.
- **70 bands** per spin (ELF not valid above ω ≈ 75 eV; tables end at 89 / 81 eV).
- KS states with **TB09 (Tran–Blaha mBJ) functional**, plus a **scissor** to the experimental T = 0 gaps (values not quoted;
  standard T = 0 gaps are Si 1.17, Ge 0.74 eV; DarkELF's yaml E_gap 1.11 / 0.67 eV are room-temperature values used for thresholds).
- **Ge 3d in the frozen core** (unlike QEdark).
- Response: **RPA** (no ALDA), longitudinal dielectric matrix for all q of the MP grid; direction-averaged diagonal:
  ε(ω,k) = (1/N(k)) Σ_{q,G} ε_GG(q,ω) δ_{k,|q+G|} ("noLFE"); "withLFE": ε_GG → 1/(ε⁻¹)_GG before averaging (default in DarkELF).
  The **averaged ε** is tabulated; DarkELF forms Im(−1/⟨ε⟩) (our `dft_elf.py` instead averages −Im ε⁻¹_GG; different by
  construction — use DarkELF's order when reproducing their tables).
- Inferred from the tables (not stated in the papers): GPAW non-linear frequency grid ω_i = Δ i / (1 − β i), β = (√2−1)Δ/ω₂,
  with **Δ = domega0 = 0.2 eV, ω₂ = 10 eV** (fits all nodes; i = 95 → 89.2 eV Si). Lattice constant from the |q+G| set:
  a ≈ 5.445 Å (Si), 5.673 Å (Ge) (±0.01 Å; k is rounded to 1 eV in the files) — slightly above experiment (5.431 / 5.658).
  Broadening η not stated (GPAW `DielectricFunction` default is 0.2 eV, unverified). Paper: "ELF grids are fairly noisy for
  ω ≲ 2E_gap, expect O(1) theoretical uncertainties there".

## 6. Conclusions

- **Our rate code is correct**: with identical ELF, halo and thresholds, totals agree with DarkELF to ≤ 2.6 % (Si, worst: light 1 MeV, 0.974; corrected 2026-10-18 from "1.4 %"), ≤ 4.3 % (Ge),
  ≤ 0.2 % (GaAs) for all 6 masses × 2 mediators × 2 halos, and Q = 1–4 bins to ≤ 5 % except where DarkELF's 20-point bins are
  too coarse. The remaining 1–4 % differences are DarkELF's quadrature (`quad(limit=50)` over noisy irregular k tables), shown by
  re-integrating DarkELF's own integrand. No bug found in `rates.py` / `halo.py`; no source change made.
- Prefactor, μ_χe, F_DM reference momentum αm_e, η(v_min) definition and normalization, q-limits, and the Im(−1/ε) convention are
  identical in both codes (constants differ by < 0.1 %).
- Use dense q grids (or the table k-nodes) for dR/dω spectra from GPAW tables; totals are fine with defaults.

**Open questions:** halo of the QEdark notebook numbers; DarkELF's lattice constant / broadening / exact scissor values (ask the
authors or reproduce: with our GPAW, TB09 + scissor, 8³ / 12³, 500 eV, 70 bands, RPA + LFE, average ε then invert); Ge 3d
frozen core vs our setups (our Ga setup lacked 3d semicore; check the Ge setup).
