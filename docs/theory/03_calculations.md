# 03 — Calculations: methods, validation, results

Code: `src/dmtargets/` (library), `src/analysis/` (scripts), `src/tests/` (run with
`python -m pytest src/tests`). Raw outputs: `data/calculations/`. Figures:
`docs/theory/figures/` (regenerate with `python src/analysis/make_figs.py`).

All results are **model-ELF estimates** for ranking and scaling. They are not
substitutes for ab initio loss functions. Assumed inputs are marked with *.

---

## 1. What the library does

| Module | Content |
|---|---|
| `constants` | Natural units (eV); SHM: v₀ = 220, v_E = 232, v_esc = 544 km/s; ρ_χ = 0.3 GeV/cm³ |
| `halo.eta` | Closed-form SHM mean inverse speed η(v_min) with escape-velocity truncation |
| `dielectric` | Lindhard and Mermin electron gas. **Gapped 3D Dirac** (one-loop, isotropic and anisotropic; Hochberg+ 2018, Geilhufe+ 2020). **Layered 2D-massive-Dirac stack** (new here; analytic Kramers–Kronig real part). Levine–Louie. Numerical KK. Direction-averaged ELF. Unpolarized absorption ELF. |
| `rates` | Scattering rate per σ̄_e from any ELF(q,ω) (light / heavy / EDM form factors); dark-photon and ALP absorption; 3-event reach |
| `thermal` | Effective DOS, intrinsic carriers, SRH dark generation, T_max(E_g) |
| `hydrogenic` | Shallow-dopant E_I, Bohr radius, Mott density |
| `radioactivity` | Intrinsic activity of a composition from long-lived natural isotopes |

### Layered Dirac model

Each sheet (spacing d) is a 2D massive Dirac system with E = ±√(v²k_∥² + Δ²):

* Π_2D(q,ω)/q_∥² = (g/16π) ∫_{4Δ²}^{E_c²} dt t^{−1/2}(1 + 4Δ²/t)/(t − s − i0), with
  s = ω² − v²q_∥²;
* ε(q,ω) = q̂·κ·q̂ + (4πα/d)(q_∥²/q²) Π_2D/q_∥².

The integral has a closed form, implemented in `_layered_G`. It reproduces the gapped
2D conductivity σ = (g e²/16)(1 + 4Δ²/ω²) exactly, and its real part agrees with a
principal-value integration. Use this model for SrSn₂As₂-type layers, where v_z ≈ 0
makes the 3D cone model (and its cutoff) unphysical.

---

## 2. Validation

| Test | Result |
|---|---|
| Free electrons at rest (ELF = δ-function) through the full rate pipeline vs analytic n_e σ̄_e⟨v⟩ | agrees to 0.1% (10⁶–10⁸ eV) |
| Mermin f-sum rule ∫ω W dω = πω_p²/2 | 0.994 |
| Layered-Dirac optical sum rule | exact (1 × 10⁻⁶) |
| Layered KK real part vs principal-value quadrature | agrees to 10⁻⁸ |
| Si intrinsic n_i(300 K) | 1.16×10¹⁰ cm⁻³ (lit. ~1×10¹⁰) |
| SRH dark rate for a DAMIC-M pixel at 130 K | 10⁻³–10⁻² e/pix/day (meas. ~10⁻⁴–10⁻³) |
| Ideal gapped Dirac (Hochberg+ 2018 benchmark parameters) | σ̄_e reach 4×10⁻⁴³ cm² at 10 keV (light), κ ≈ 6×10⁻¹⁶ absorption — same regime as their Figs. 4 and 6 |
| v_F = 4×10⁻³ c Dirac material | scattering rate exactly 0 (kinematic forbiddenness) |

---

## 3. Results

### 3.1 Kinematics (`s1_kin_thermal.py`)
v_max = 776 km/s gives m_χ,min = 2E_th/v_max²:
* 1.12 eV → 334 keV
* 0.41 eV → 122 keV
* 100 meV → 30 keV
* 20 meV → 6 keV
* 10 meV → 3 keV

### 3.2 Thermal floor (`s1_kin_thermal.py`, `figures/thermal_Tmax.png`)
Requiring fewer than 1 thermal carrier per kg-yr gives E_g/k_BT_max = 118 (5 meV) to
134 (1.12 eV). Examples:
* 20 meV → 1.9 K
* 70 meV → 6.4 K
* 0.41 eV → 36 K
* Si → 97 K

### 3.3 Dirac parameter scan (`s3_dirac_scan.py`, `figures/dirac_vF_kappa_scan.png`)

Grid: v_F ∈ [3×10⁻⁵, 10⁻²] c × κ ∈ {3, 10, 30, 100, 300} × 2Δ ∈ {5, 20, 70, 200} meV ×
m_χ ∈ {10 keV, 100 keV, 1 MeV} × {light, heavy}; ρ_T = 6 g/cc, g = 2, Λ = 200 eV.

* Optimum v_F (light mediator):
  * 1.6–2.4×10⁻⁴ c at 10–100 keV;
  * 2.4–5.5×10⁻⁴ c at 1 MeV;
  * ≈ 8×10⁻⁴ c for a 200 meV gap.

  Moving v_F by ×2 from the optimum changes the reach by ≲ ×2–3.
* **v_F ≥ v_max ⇒ no near-threshold scattering.**
* κ dependence at 20 meV, 100 keV:

  | κ | 3 | 10 | 30 | 100 | 300 |
  |---|---|---|---|---|---|
  | σ̄_e reach (cm²) | 1.0e-42 | 1.9e-42 | 5.9e-42 | 3.5e-41 | 2.5e-40 |

  That is σ ∝ κ^1.7 roughly. *(Refined 2026-10-17, T5: the exponent depends on mass and mediator, p ≈ 1.2–2 for light-mediator scattering, ≈2 heavy, ≈0.7 absorption.)*
* Caveat: points with 2Λv_F < E_g are artifacts of the linear-cutoff model (no states)
  and appear as gaps in the curves.

### 3.4 Candidate materials (`s4_candidates.py`, `s6_layered.py`, `s7_srsn2as2_dft_reach.py`, `figures/reach_*.png`)

> **Update 2026-10-17 (DFT):** first-principles SrSn₂As₂ is a nearly *isotropic* 3D Dirac system near Γ
> (v_z ≈ v_∥ ≈ 5×10⁻⁴ c, not 2×10⁻⁶ c), with background κ ≈ 20 (in-plane) / 12 (out of plane). The "layered"
> rows below assumed v_z → 0 and over-estimate the reach by ~5–25× (light mediator) and ~10³× (heavy, 1 MeV). The
> DFT row is still 4–30× better than ZrTe₅. The Dirac model ignores the inverted ring (a Mexican-hat valence band,
> whose near-1D density of states should *raise* the response just above the gap): next step is a BHZ/k·p ELF.

σ̄_e reach in cm² for 1 kg-yr and 3 events (model rows recomputed 2026-10-17 with the ω grid ending exactly at the model cutoff E_c; previously 1.2 E_c biased the rate high by up to ~6%, 11% at one point). "light" is the ultralight dark-photon
mediator, "heavy" is F_DM = 1, and κ_abs is the absorption reach at m_A′ = 1.5 E_g.

| Material (model) | light 30 keV | light 100 keV | light 1 MeV | heavy 1 MeV | κ_abs |
|---|---|---|---|---|---|
| Ideal Dirac (2Δ = 5 meV, v = 4e-4, κ = 40) | 1.1e-42 | 5.9e-42 | 3.2e-40 | 4.3e-35 | 6e-16 |
| BNQ-TTF (2Δ = 10 meV*) | 2.3e-43 | 1.5e-42 | 1.7e-40 | 1.8e-34 | 2e-16 |
| **SrSn₂As₂ layered, 25 meV*, κ = 25*** | 1.9e-42 | 2.1e-42 | 3.5e-41 | 5.9e-38 | 5e-16 |
| SrSn₂As₂ layered, 25 meV*, κ = 10* | 1.2e-42 | 1.1e-42 | 1.2e-41 | 1.4e-38 | 4e-16 |
| **SrSn₂As₂ DFT (r²SCAN+SOC, expt. structure): 3D Dirac, 2Δ = 45 meV, v = (4.6, 4.6, 5.2)e-4, κ_bg = (19.6, 19.6, 11.5)** | 5.3e-41 | 1.2e-41 | 3.2e-40 | 3.9e-35 | 4e-16 |
| SrSn₂As₂ DFT parameters, gap 30 meV (JHU) | 9.9e-42 | 7.9e-42 | 2.5e-40 | 3.2e-35 | 4e-16 |
| **SrSn₂As₂ layered, 70 meV (HSE06), κ = 25*** | 3.9e-40 | 7.9e-42 | 5.1e-41 | 7.4e-38 | 3e-16 |
| BaSn₂As₂ layered, 112 meV, κ = 25* | — | 3.0e-41 | 7.8e-41 | 1.0e-37 | 3e-16 |
| SrSn₂P₂ layered, 198 meV, κ = 20* | — | 4.4e-40 | 7.8e-41 | 6.0e-38 | 2e-16 |
| Na₃Bi-like, 20 meV*, κ = 15* | 1.4e-41 | 2.4e-41 | 1.3e-39 | 1.6e-33 | 3e-16 |
| ZrTe₅ (exp. v_F, gap; κ from DFPT) | 1.9e-40 | 2.4e-40 | 9.3e-39 | 4.8e-33 | 6e-16 |
| Yb₃PbO | 5.9e-40 | 2.4e-40 | 8.9e-40 | 3.7e-37 | 1e-15 |
| Pb₁₋ₓSnₓTe, 30 meV*, κ = 33 | 2.1e-38 | 2.8e-39 | 1.7e-38 | 9.1e-34 | 8e-16 |
| HgCdTe (100 meV), InSb (235 meV) | forbidden | forbidden | forbidden | forbidden | 7–8e-16 |

Starred inputs (*) are assumptions: κ, Λ and ρ for SrSn₂As₂ (5.8 g/cc estimated from
the hexagonal cell, d = 9 Å, E_c = 0.3 eV, g = 2); the gap for BNQ-TTF and the alloys.

**Reading of the table**
1. With these assumptions, the layered tin pnictides are **within a factor of a few of
   the idealized Dirac benchmark and about 100× better than ZrTe₅** *(layered-model assumption v_z → 0; with DFT parameters SrSn₂As₂ is 4–30× better than ZrTe₅, see the DFT row and T5)*. Their advantages:
   v_F near optimum, quasi-2D kinematics, and an assumed modest κ.
2. **The 25 vs 70 meV gap question (r²SCAN vs HSE) matters most below about 50 keV.**
   At 30 keV the reach differs by 200×. Above 100 keV the two agree within ×4.
3. **κ is the next most important number.** κ = 10 vs 25 is worth 2–3× at 1 MeV.
4. The heavy-mediator reach (larger q) is set by the total spectral weight up to
   ω_max. Here, cutting the model ELF at the end of the linear regime makes the numbers
   conservative.
5. Absorption reaches are all κ ~ (2–10)×10⁻¹⁶ in 1 kg-yr. Absorption discriminates
   mainly through *where the gap opens*, i.e. the lowest accessible mass.

### 3.5 Shallow dopants (`s1_kin_thermal.py`)
Hydrogenic estimates; the measured central-cell values are in brackets:

| Host | E_I | a* |
|---|---|---|
| Si | 25.8 meV [P: 45] | 24 Å |
| Ge | 6.4 meV [Sb: 10] | 71 Å |
| GaAs | 5.5 meV | 102 Å |
| CdTe | 11 meV | — |
| ZnSe | 26 meV | — |
| ZnO | 45 meV | — |
| 4H-SiC | 56 meV | — |

Mott densities are 1.3×10¹⁸ (Si), 5×10¹⁶ (Ge) and 1.7×10¹⁶ cm⁻³ (GaAs). Hosts with large
ε (PbTe, PbS, InSb, Bi₂Se₃) bind donors at ≲ 1 meV, so carriers do not freeze out.
**Narrow-gap hosts cannot be doped and compensated as easily as Si/Ge: their
residual carriers stay free.** This is the defect-chemistry side of gate G4.

### 3.6 Intrinsic radioactivity (`dmtargets.radioactivity`)
See `02_material_criteria.md` G6 and `04_group_slides_review.md` §3.

---

## 4. Known limitations / next calculations

* One-loop Dirac and RPA. No local-field effects, no excitons (excitons *lower* the
  effective threshold in narrow-gap materials), no phonon-assisted (indirect)
  transitions.
* Isotropic SHM time-averaged rates only. Daily modulation with the anisotropic
  layered ELF is the next step (rotate q̂ against the Earth-frame wind using `halo`).
* The model cutoffs (Λ, E_c) truncate spectral weight at higher ω. The heavy-mediator
  numbers are therefore lower bounds on sensitivity.
* **Highest-value next input:** an ab initio ε∞ tensor, v_F tensor and q → 0 ELF for
  SrSn₂As₂/SrSn₂Sb₂ (and the A-site and Pn-site alloys) from the APL r²SCAN/HSE
  workflow. Feed those directly into `rates.scatter_rate_per_sigma` with a tabulated
  ELF.
