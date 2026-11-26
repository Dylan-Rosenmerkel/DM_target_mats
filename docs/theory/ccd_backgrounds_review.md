# CCD backgrounds in CCDarkSens: what is modelled, weak points, open research paths (2026-11-25)

Sources:
- CCDarkSens source code (`ccdarksens` branch, as built in `~/work/ccd_build/src`) and its `docs/Beginners_Guide.md` §5.
- DAMIC at SNOLAB, skipper-CCD confirmation of the low-energy excess: arXiv:2306.01717, PRD 109, 062007 (2024).
- DAMIC surface-background and backside partial-charge-collection model: arXiv:2110.13133.
- DAMIC-M LBC hidden-sector search: arXiv:2503.14617 (2025).
- Review of low-energy backgrounds in solid-state charge and phonon detectors: Baxter et al., arXiv:2503.08859 (2025).

## 1. What CCDarkSens models

| Component | Implementation | Inputs |
|---|---|---|
| Dark current (DC) | `BackgroundBuilder` + `PoissonDarkCurrent`: B_dc(n_e) = N_active pixels × Poisson(n_e \| λ per exposure) | One rate λ (e⁻/pix/yr) for all pixels; `exposure_time_s` sets pile-up |
| Radiogenic | A flat differential rate in d.r.u., folded through the charge yield and the detector response like a signal | `norm_per_kg_year_keV`, energy range |
| Pattern templates | Bp (random coincidences of DC, via a confusion matrix B[p\|q]) and Br (radiogenic), as fixed vectors | Br comes from external Geant4 and is not recomputed |
| Nuisances | `scale` (one factor on the whole template) or `Bp_theta_Br` (θ on the radiogenic part, gamma prior) | — |
| Pattern efficiency | Precomputed Si table (`Efficiencies_patterns_Nsims1000000_DCTrue_alpha1.csv`) or the efficiency MC (diffusion σ_xy(z), readout noise, DC) | A, b fixed to the DAMIC-M Si fit |
| Partial charge collection | `PCDCalculator.cc` exists but is entirely commented out; `PCDBasedResponse` is not used in the analyses we run | — |
| Observed data | Asimov by default (D = B); real counts are optional | — |

## 2. What the experiments see that the framework does not model

### 2.1 The DAMIC low-energy excess (LEE)
- **First observation.** DAMIC at SNOLAB (11 kg-day, 2020) found a 3.7σ excess of bulk events at 50–200 eVee over its background model. It is best described by events uniform in the bulk with an exponential spectrum, decay energy ε = 67 ± 37 eVee and rate 5.1 ± 2.3 events/kg-day.
- **The dominant systematic** was surface-background modelling: bulk and surface events could then only be separated statistically.
- **Skipper-CCD confirmation** (arXiv:2306.01717): 3.25 kg-day, threshold 23 eVee, with a depth fiducial on the lateral spread σ_xy that removes 95.4% of surface events.
  - Best fit: s = 11.0 (+4.4/−3.8) excess events with ε = 89 (+36/−24) eVee, giving 10.0 (+4.0/−3.4) events/kg-day in total; 3.4σ.
  - Compatible with the 2020 result, suggesting a common origin.
  - The rise at large σ_xy and low energy is explained by **partial charge collection on the backside**. The leakage of surface events into the fiducial sample is 4 ± 1% (backside) and 3 ± 1% (frontside).
- **Candidate origins.**
  - The only known interaction that reproduces the spectrum is neutron scattering on Si: neutrons up to ~17 keV with a flux of ~0.2 cm⁻² d⁻¹, but no such source has been identified.
  - It is also well described by a ~2.5 GeV WIMP with σ ~ 3×10⁻⁴⁰ cm², which is nominally excluded by CDMSlite and DarkSide-50.
  - It is distinct from the phonon LEEs of mK calorimeters, which are attributed to stress relaxation.
- **DAMIC-M LBC (2025).** The SNOLAB excess would give O(1) event in their search. They also see an excess of isolated 2 e⁻ pixels, much stronger in one CCD (2-A), which points to the serial register or readout stage. Its origin is "still to be fully understood". The LBC will test the bulk LEE in a different environment, which is a check on radiogenic origins such as neutrons.

### 2.2 Single-electron (SEE) and few-electron backgrounds (Baxter et al. 2025)
- **Identified sources:**
  - infrared light from warm components and light leaks;
  - low-energy photons made by high-energy particles (Cherenkov radiation, luminescence), which give single electrons correlated with tracks;
  - spurious, clock-induced charge from the readout;
  - thermal generation at ~140 K.
- **SENSEI** reduced its single-electron rate from 1.14 (2018) to 1.39×10⁻⁵ e⁻/pix/day (2024). Only a mild excess over thermal generation remains. It also saw four 3 e⁻ events against an expectation of zero from pile-up; two are in pixels likely affected by defects, and two are unexplained.
- **DAMIC-M LBC:** 4.5×10⁻³ e⁻/pix/day initially. **CONNIE (reactor off):** 4.5×10⁻² e⁻/pix/day.

## 3. Weak points of the current modelling

1. **No partial charge collection (PCC).** Events near the backside (and the frontside) lose charge in the PCC layer and move from higher energies into the 2–20 e⁻ bins. DAMIC needed this to understand its spectrum. The PCD code path is disabled. In n_e-space projections, every background event is treated as fully collected.
2. **No depth or surface dimension in the n_e analyses.** The σ_xy–depth correlation that DAMIC uses for its fiducial cut is not part of the likelihood. Surface backgrounds (²¹⁰Pb plate-out, backside PCC) cannot be separated from bulk ones, which was DAMIC's dominant systematic.
3. **The radiogenic background is flat in d.r.u. down to threshold.** Real Compton spectra in Si have steps at shell binding energies; DAMIC notes a 50% drop between 200 and 100 eV. Cosmogenic tritium and ³²Si β spectra, and ²¹⁰Pb surface components, are absent unless baked into an external Br template.
4. **Dark current is one uniform Poisson rate.** There are no hot pixels or columns (overdispersion), edge or amplifier glow, serial-register dark current (implicated in the DAMIC-M 2 e⁻ excess), spurious charge as a separate clock-dependent component, temperature or time dependence, or IR light leaks.
5. **No correlated single electrons near high-energy tracks** (Cherenkov, luminescence, recombination). These are handled in experiments by masks; here they enter only through `active_fraction`.
6. **No LEE component.** For projections with n_e ≳ 6 e⁻ clusters, the SNOLAB excess would contribute O(1) events per DAMIC-M exposure. An exponential template (ε ≈ 70–90 eVee, 5–10 events/kg-day) could be added as a background with its own nuisance.
7. **Detector-response tables are fixed to Si.** The pattern efficiency, the diffusion constants (A, b) and the background confusion matrix B[p|q] are precomputed for DAMIC-M Si. Our patch 0003 adds charge loss, but the precomputed pattern efficiency is still Si's.
8. **Statistics.** Asimov only (median sensitivity); one scale nuisance or the Bp/Br split; no shape uncertainty in the background templates; no time-dependence or cross-check with real data in the projections.
9. **Everything is Si-specific, which matters for our targets.**
   - Intrinsic radioactivity: natural Cd contains ¹¹³Cd (12.2%, T½ = 8.0×10¹⁵ y, Q = 324 keV, a forbidden β decay). That gives **1.8 Bq/kg of Cd**, so **SrCd₂Sb₂ itself is ~0.72 Bq/kg ≈ 6×10⁴ decays/kg/day**. At E → 0 the β⁻ spectrum is roughly flat (the Fermi function ∝ 1/p). With a shape factor of 1–3, about 3×10⁻⁴ to 1×10⁻³ of the decays fall below 100 eV: **~20–60 events/kg/day there, ~200–600 d.r.u.** That is 3–4 orders of magnitude above DAMIC-M's 0.1 d.r.u. goal, before counting the pile-up and masking from 6×10⁴ high-energy tracks per kg-day. Cd-112/114-enriched (¹¹³Cd-depleted) material would be required. Uncertainty: the shape factor of this 4-fold forbidden decay; measured spectra exist (e.g. COBRA, CdWO₄ experiments).
   - Cosmogenic activation in Sn (¹¹³Sn, ¹¹⁹ᵐSn, ¹²¹ᵐSn), Sb (¹²⁵Sb, T½ 2.76 y), As (⁷³As, ⁷⁴As), Sr (⁸⁵Sr), Te (¹²¹ᵐTe, ¹²³ᵐTe for ZrTe₅); trace ⁹⁰Sr in Sr.
   - Compton steps at the target's own shell energies. Our DFT large-q module already computes the semicore levels.
   - Dark current from the target's gap and temperature (our transport cards), and the Cherenkov threshold set by the refractive index.

## 4. Research paths (priority set by the user, 2026-11-25: material background budgets moved to the end)

1. **Partial charge collection (PCC) model and template.** Re-enable or rewrite the PCD path:
   - a depth-dependent collection efficiency near the backside, eta(z) rising over ~3 um (user's round-2 Fe-55 fit: w = 3.1 um; DAMIC at SNOLAB used 4-9 um, arXiv:2110.13133);
   - fold the radiogenic spectrum through it to get the PCC feed into 2-20 e-;
   - quantify its effect on the limits, and how a sigma_xy/depth fiducial recovers sensitivity.
   For non-Si targets the PCC layer depends on surface preparation and passivation, so it is an open materials question.
   **Correction (2026-11-26):** the x1.8-1.9 below used a template acceptance rule inconsistent with CCDarkSens' signal rule, and the
   n_e >= 6 statement holds only for the n_e 1-5 projection (the n_e <= 20 table gives n_e 6-20 full acceptance). Recomputing (queue 32,
   patch 0007 also adds a migration fold).
   **Status (2026-11-25): done for Si** (`latex/pcc_model_report.pdf`, patches 0005 and 0006). The ramp width is w = 3.1 um, from
   the user's round-2 Fe-55 analysis with the wide-angle source geometry. Back-surface 210Pb at the DAMIC level weakens the
   low-dark-current 1 kg-yr projection by x1.8-1.9 once back-side clusters get their own, much lower, single-pixel acceptance. It is
   a ~5% effect at a dark current of 36.5 e-/pix/yr. Side finding: CCDarkSens' single-pixel classifier caps at
   `max_e_per_pixel = 5`, so n_e >= 6 bins carry zero acceptance in n_e mode.
2. **Depth- and diffusion-aware likelihood.** Add sigma_xy (or reconstructed depth) as a second analysis dimension, using our
   material-dependent sigma_xy(z) from patch 0003, so that surface and bulk backgrounds separate in the fit as in DAMIC.
3. **The low-energy excess as a background component, and its possible origins.**
   - Add an exponential template (eps ~ 70-90 eVee, 5-10 events/kg-day) with a nuisance; report its impact on n_e >= 2 projections.
   - Physics: the nuclear-recoil ionization yield at ~100 eV, which molecular-dynamics studies suggest Lindhard overestimates.
4. **Non-Poisson and correlated single electrons.** A negative-binomial or mixture dark current (hot pixels), a separate
   serial-register term, and SEE clusters correlated with tracks (Cherenkov and luminescence).
5. **Compton steps from first principles.** Use the DFT semicore levels and our loss function for the low-energy Compton spectrum
   instead of a flat d.r.u.; validate against the Si 99/150 eV step measurements (Botti et al.).
6. **Statistical treatment.** Toy-MC sensitivity bands with background-shape uncertainties (pattern confusion matrix, PCC fraction,
   LEE amplitude), not only Asimov medians.
7. **Material background budgets for the targets** (lower priority). Intrinsic and cosmogenic activities per material: 113Cd in the
   Cd compounds (~0.72 Bq/kg in SrCd2Sb2, a possible show-stopper unless isotopically depleted); Sr, Sn, Sb and As cosmogenics;
   Te for ZrTe5. Fold them through our yield model to get B(n_e) per target.

## 5. Connections to our yield and transport work
- The near-threshold yield sets how background energy deposits (Compton, β, LEE) map to n_e, exactly as for signal. A lower yield (the Lewis table) also lowers the background in the n_e ≥ 2 bins. The background–signal ratio near threshold is the quantity to propagate.
- The surface-loss result for photons (about half of the hot first-pair carriers lost near the surface) is the same physics as PCC near the backside. Both are interface charge-loss effects, which could be modelled together.
- For narrow-gap targets, the transport cards already give the dark-current temperature and the (failed) full-depletion condition. The backgrounds above make the material-purity requirement even stronger.
