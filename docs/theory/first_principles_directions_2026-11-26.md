# First-principles ways to look at diffusion, PCC and 210Pb (2026-11-26)

Goal: replace fitted or empirical pieces of the detector model with calculations from known physics, and turn each into a test that
existing data can pass or fail.

## Started
1. **Temperature dependence of the back-contact models (done).** The same solver (`dmtargets.cce_models`) at 135 and 185 K, same doping:

   | model | 50% point, 135 → 185 K | integral of (1−η) |
   |---|---|---|
   | H0 | 2.20 → 2.16 µm | ×1.01 |
   | H1 | 1.40 → 1.35 µm | ×0.96 |
   | H2 | 3.00 → 2.27 µm | ×0.80 |
   | H3 | 2.58 → 2.19 µm | ×0.86 |

   - H2/H3 move strongly because band-gap narrowing over kT and incomplete ionization both change with temperature.
   - The measured tail changes only 13–17%, which favours weak-field or diffusion-like physics (H0/H1), unless something else compensates.
   - Caveat: "tail change" in the data and "integral of (1−η)" here are not yet the same observable. The next step is folding each
     profile through the Fe-55 back-window fit at both temperatures.
2. **Coulomb self-repulsion of the hole cloud (running).** `src/analysis/cloud_repulsion_nbody.py`: an N-body drift-diffusion of one
   cloud, including the cloud's stretching along z by the field gradient and velocity saturation.
   - Question: can repulsion give the Fe-55 κ = 1.41 while keeping the measured charge dependence over 6–60 keV to a few per cent?
   - Analytic virial estimate (isotropic Gaussian): dσ²/dt = 2D(1 + a/σ), with a = N e²/(24 π^1.5 ε kT) = 1.6 µm for 1600 holes.
     This gives κ ≈ 1.15 for Fe-55 and ≈ 2 for Am-241 (16 000 holes). If the full simulation agrees, repulsion cannot be the explanation:
     its charge dependence would be far too strong.

## Next, in order of value
3. **Where 210Pb really sits, from recoil implantation.**
   - Radon daughters plate out on the outermost surface. ²¹⁰Pb is born from ²¹⁴Po α decay with a ~146 keV recoil, and a heavy ion of that
     energy stops within roughly 0.05–0.1 µm.
   - Unless the contamination happened before the backside stack was deposited, ²¹⁰Pb should sit within ~0.1 µm of the outer surface:
     the "outer" source case, under 3.3 µm of dead material.
   - DAMIC-SNOLAB's "few µm" depth would then point to contamination during fabrication, or to diffusion.
   - To do: proper stopping-range estimates (ZBL nuclear stopping plus LSS electronic) for ²¹⁴Pb (112 keV) and ²¹⁰Pb (146 keV) in
     Si₃N₄/SiO₂/poly-Si.
4. **Fe-55 photoelectron and Auger smearing of the measured PCC profile.**
   - A 5.9 keV X-ray absorbed at depth z' makes a 4.1 keV photoelectron (range ~0.3 µm) and a 1.6 keV KLL Auger electron, not a point.
   - The fitted η(z') is therefore η convolved with the deposit profile. This matters most at the onset, the region that sets the
     few-electron background.
   - To do: Joy MC deposits folded with each candidate η, then re-fit the Fe-55 tail.
5. **Electron transport from our own DFT dielectric function.**
   - Replace the Joy–Luo stopping power with inelastic cross sections from the Si energy-loss function (the full-Penn algorithm, as
     used for inelastic mean free paths), and screened-Rutherford elastic scattering with Mott partial-wave cross sections.
   - This gives the discrete energy losses and secondary electrons down to ~10 eV. That is what decides how much an escaping ²¹⁰Pb
     electron leaves in the first 0.1 µm.
   - Validate against NIST inelastic mean free paths, the Si backscatter coefficient and Si ranges. It reuses the DFT energy-loss
     pipeline built for the DM targets.
6. **The onset from contact physics.**
   - The recombination at the silicon surface (S) is now a tuning knob. Poly-emitter theory, with the polysilicon thickness and the
     interfacial oxide that sets tunnelling, predicts the effective S from the stack measured by SIMS.
   - Then η(0) and the slope of the onset follow, without tuning.
7. **A consistent heavy-doping transport model.**
   - Fermi–Dirac statistics at 3×10²⁰ cm⁻³ (the current solver is Boltzmann).
   - The Schenk many-body band-gap narrowing model, which is first-principles, in place of the empirical Slotboom and del Alamo fits.
   - Temperature-dependent ionization from the measured P donor levels.
8. **Pair-creation energy and Fano factor at 135 K** from the DFT energy-loss cascade, already built for new materials, applied to Si
   as a check of ε = 3.75 eV and of its temperature dependence.

## Data each one needs
- (1) The Fe-55 back-window spectra at 135 and 185 K, or a run of the user's fit with these profiles.
- (2) Nothing new: the existing σ-vs-charge measurement over 6–60 keV is the test.
- (3) SRIM-quality stopping data; the history of the backside processing.
- (4) The Fe-55 back-window spectrum.
- (5) Our Si energy-loss function (exists).
- (6) The thicknesses of the stack layers (SIMS) and the interfacial oxide.

## Result: sensitivity to the surface recombination velocity S (H4, calibrated to Fe-55)
- The 10/50/90% collection depths (1.72/3.07/4.01 µm) do not change with S.
- Only the onset changes, and with it the few-electron ²¹⁰Pb background:

  | S (cm/s) | η at the surface | η at 0.25 µm | ²¹⁰Pb point deposits, 1–5 e⁻ (/kg·yr) |
  |---|---|---|---|
  | ≤ 10³ | 0.8% | 1.0% | 40 |
  | 10⁴ | 0.7% | 1.0% | 45 |
  | 10⁵ | 0.26% | 0.8% | 73 |
  | 10⁶ | 0.04% | 0.7% | 130 |
  | 10⁷ | 4×10⁻⁵ | 0.7% | 148 |

- The physical ceiling on S is the hole thermal velocity divided by 4, a few ×10⁶ cm/s at 135 K. A polysilicon contact with an
  interfacial oxide gives 10³–10⁵ in polysilicon-emitter theory.
- So the background is bounded to 40–150 events/kg·yr, a ×3.7 band. That is smaller than the uncertainty from the doping profile.
- Next: pin S from polysilicon-emitter theory (polysilicon thickness and grain size, interfacial oxide from SIMS/TEM) at 135 K.

## Result: pair-creation energy vs temperature (item 8)
- `src/analysis/pair_energy_T.py`: the best Si cascade with discrete optical phonons (emission × (n+1), absorption × n) and the
  Varshni band gap. No parameter is retuned per temperature.

  | T (K) | E_g (eV) | ε at 1 keV (eV) | Fano |
  |---|---|---|---|
  | 100 | 1.164 | 3.875 | 0.115 |
  | 135 | 1.159 | 3.870 | 0.115 |
  | 163 | 1.154 | 3.861 | 0.110 |
  | 185 | 1.150 | 3.857 | 0.125 |
  | 230 | 1.141 | 3.851 | 0.124 |
  | 300 | 1.125 | 3.842 | 0.120 |

- The change comes entirely from E_g(T). Phonon occupation is negligible (ħω = 63 meV, n ≤ 0.1). Moving the momentum-conserving
  threshold with E_g changes nothing.
- The model gives dε/dE_g ≈ 0.85. The data give ≈ 2.2 (ε = 2.15 E_g + 1.21 eV; 3.76 eV at 90 K, 3.62 eV at 300 K). The model shifts
  only the gap, not the rest of the band structure.
- With either slope, ε at 135 K is within 0.3% of ε at 100 K (the p100K table), so it is not a significant uncertainty for the CCDs.

## Result: S of the back contact from polysilicon-contact theory (item 6)
- `src/analysis/poly_contact_S.py` → `data/pcc/poly_contact_S.json`, at 135 K.
- The physical ceiling is v_th/4 = 2.4×10⁶ cm/s (hole v_th = 9.7×10⁶ cm/s).
- **Interface states:** S_it = σ_p v_th N_it = 10–10⁴ cm/s (σ_p 10⁻¹⁶–10⁻¹⁵ cm², N_it 10¹⁰–10¹² cm⁻²).
- **Tunnelling into the poly:** WKB through the interfacial oxide, with a 4.5 eV hole barrier and m_ox = 0.4.
  - 41 cm/s at 0.8 nm, 0.2 cm/s at 1.2 nm. An intact native oxide blocks the holes.
  - Without oxide, the finite-poly formula (W = 1 µm, L = 0.03–0.3 µm, D = 1–3 cm²/s) gives 3×10⁴–10⁶ cm/s.

  | back-contact scenario | S (cm/s) | ²¹⁰Pb points, 1–5 e⁻ (/kg·yr) |
  |---|---|---|
  | intact native oxide, N_it 10¹¹–10¹² | 10²–10⁴ | 40–45 |
  | intact oxide, good passivation | 10–10³ | 40–41 |
  | oxide broken up (1–10% open) | 3×10²–10⁵ | 40–72 |
  | direct poly contact, no oxide | 3×10⁴–10⁶ | 60–130 |

- The answer turns on one fact: is there an interfacial oxide between the bulk and the in-situ doped poly? A TEM of the stack, or the
  process history (HF dip before deposition?), would settle it.
- With an oxide, S ≲ 10⁴ cm/s and the surface CCE η(0) ≈ 0.7–0.8%; without one, S ≈ 10⁵–10⁶ cm/s.
- The point background moves by at most ×3 over all scenarios, and less for tracks, whose escaping electrons dominate.

### Stack from the user (2026-11-26)
- From the outside in: oxide layers, then in-situ doped polysilicon, then nitride. Under the nitride is an in-situ doped polysilicon
  gettering layer lying **directly on the silicon**. Phosphorus diffuses from it into the bulk, which is the SIMS tail.
- So there is no intact interfacial oxide and the "direct poly contact" case applies. S comes from the inner poly layer, with its
  poly/nitride interface as the outer boundary (S_c).

  | inner poly thickness W | S_c 10³ | S_c 10⁵ | S_c 10⁷ |
  |---|---|---|---|
  | 0.05 µm | 7×10³–9×10⁵ | 7×10⁴–9×10⁵ | 2×10⁵–10⁶ |
  | 0.2 µm | 2×10⁴–10⁶ | 4×10⁴–10⁶ | 6×10⁴–10⁶ |
  | 1 µm | 3×10⁴–10⁶ | 3×10⁴–10⁶ | 3×10⁴–10⁶ |

  The ranges come from L_poly 0.03–0.3 µm and D_poly 1–3 cm²/s.
- **Adopted:** S = 10⁵ cm/s (the H4 default), with a range of 10⁴–10⁶. The ²¹⁰Pb point background is then 73 per kg·yr
  (45–130). The S range is now set by the poly's hole diffusion length, not by an unknown oxide.
- Consistency check: the gettering poly is the phosphorus source of the doping tail. A diffusion profile from a poly source
  (erfc/Gaussian with √(Dt)) is the physical shape to fit to the SIMS, replacing the two-exponential tail.

## Result: warm-hole transverse diffusion (candidate for κ)
- `src/analysis/hot_hole_diffusion.py` → `data/benchmarks/diffusion/hot_hole_diffusion.json`.
- In the drift field the holes run warmer than the lattice (T_e > T). With the generalized Einstein relation the lateral spread is
  dσ² = 2(kT_e/e) dz/E, so κ² is the drift-time-weighted mean of T_e/T.
- T_e comes from the measured hole drift velocities (Canali 1975 parametrization, 6–430 K; μ ∝ T_e^−½). An acoustic-only Shockley
  bound is also given. Field: 1268 V/cm at the pixels down to 80 V/cm at the back (N = 1.15×10¹¹, V_b = 45.1 V).

  | | T_e/T at 80 / 300 / 1268 V/cm | κ, back (Fe-55) | κ, deposits 100 µm deep | κ, depth-averaged (muon-like) |
  |---|---|---|---|---|
  | measured velocities, μ0 = 2700 | 1.03 / 1.11 / 1.53 | 1.08 | 1.22 | 1.13 |
  | range μ0 = 2000–3500 | | 1.06–1.11 | 1.16–1.29 | 1.10–1.18 |
  | Shockley upper bound | 1.02 / 1.20 / 2.62 | 1.19 | 1.58 | 1.35 |
  | measured | | 1.41 | | 1.12 |

- *(Corrected 2026-11-27: κ is a σ² factor; these σ ratios correspond to σ² factors 1.18 at the back and 1.29 depth-averaged, which does not explain the muons either; see the back-field section.)* **Original statement (superseded): warm holes explain the muon excess (1.12) but not the Fe-55 one.** Back-side events spend most of their drift time in the low-field
  region near the back, where the holes are nearly thermal, so heating gives only κ ≈ 1.08 there.
- The Fe-55 excess left over after heating is 1.41/1.08 ≈ 1.3. It is Fe-55-specific, or a 5–13 V bias offset, as before.
- **Prediction to test:** κ grows toward the front (1.2–1.3 at 100 µm). A track width vs depth curve is steeper near the pixels than
  −A ln(1 − Bz) with the lattice A: compare muon widths in the first ~150 µm.
- The diffusion fits should use D_T(E) = μ(E) k T_e(E)/e, which changes the shape of σ²(z), not only its scale.

## Result: the phosphorus profile from the gettering poly (diffusion theory)
- `src/analysis/p_diffusion_profile.py` → `data/pcc/p_diffusion_profile.json`, `data/pcc/cce_pdiff.json`,
  `latex/figures/p_diffusion_profile.png`.
- Setup: P diffuses from the poly, held at C_s = 3×10²⁰ at the poly/Si interface. The resulting profile goes through the H4
  collection solver at 135 K with S = 10⁵ cm/s and is compared with the Fe-55 crossings 1.7/3.1/4.0 µm.
- Two standard diffusion models:
  - Fair: vacancy charge states plus field enhancement. It gives a steep "box" profile.
  - Fair–Tsai: the kink-and-tail of P from a high-concentration source. This is the physically expected shape.

  | model, anneal (best time at each T) | crossings (µm) | rms | e-folds 3e20→3e19 / 3e19→3e18 (µm) | η(0) | η(0.25 µm) | ²¹⁰Pb points 1–5 e⁻ |
  |---|---|---|---|---|---|---|
  | Fair–Tsai, 900 °C, 9.8 h | 1.12/2.83/4.57 | 0.49 | 0.84/0.84 | 1.5% | 4.0% | 2 |
  | Fair–Tsai, 950 °C, 3.8 h | 1.20/2.84/4.49 | 0.43 | 0.90/0.78 | 1.2% | 3.3% | 4 |
  | Fair–Tsai, 1000 °C, 1.6 h | 1.26/2.86/4.44 | 0.39 | 0.94/0.73 | 0.9% | 2.7% | 7 |
  | Fair–Tsai, 1050 °C, 43 min | 1.32/2.87/4.40 | 0.35 | 0.98/0.70 | 0.7% | 2.2% | 11 |
  | Fair (box), 1100 °C, 3.8 h | 2.09/3.07/3.69 | 0.29 | 1.47/0.17 | 0.03% | 0.1% | 733 |
  | H4 two-exponential (calibrated) | 1.72/3.07/4.01 | 0.00 | 1.38/0.30 | 0.26% | 0.8% | 73 |

- **Finding 1:** a diffused profile with a realistic thermal budget (about 1 h at 1000–1050 °C, or the equivalent) reproduces the
  Fe-55 50% point exactly (2.85 µm vs 3.1) and the 10–90% width to 0.3–0.5 µm. The tail it needs (e-fold 0.7–0.9 µm) is what
  kink-and-tail diffusion makes.
- **Finding 2:** the few-electron background depends on the profile shape at the factor-of-100 level. With the same collection
  depths:
  - the physical kink-and-tail profile collects 0.7–1.5% already at the surface (2–4% at 0.25 µm), so ²¹⁰Pb point deposits give
    only 2–11 events/kg·yr;
  - a box profile collects nothing near the surface and gives about 750.
- The SIMS profile shape (does it have the Fair–Tsai tail?) and the thermal budget therefore decide the onset. Running the ²¹⁰Pb
  tracks for these profiles is next (queue 42 A).
- A remaining mismatch: Fair–Tsai puts the 10% point at 1.1–1.3 µm instead of 1.7. That may be the Fe-55 smearing, a dead layer, or
  a different C_s.

## Result: near-gap light → isolated single electrons
- `src/analysis/subgap_light.py` → `data/benchmarks/subgap_light.json`. Ingredients:
  - absorption from Rajkanan–Singh–Shewchun at 135 K;
  - n = 3.42 from our DFT ε∞;
  - Cherenkov yield along the CSDA path;
  - recombination luminescence in the n⁺ back layer;
  - photon Monte Carlo in the 669 µm × 9.2 × 2.3 cm CCD, with light trapping by total internal reflection and loss per bounce at the
    back and front of 3–30% and 10–50%.
- Absorption at 135 K: 10⁻³ / 0.28 / 5.6 / 68 / 435 cm⁻¹ at 1.10 / 1.15 / 1.20 / 1.30 / 1.50 eV. At 300 K it is 0.44 / 8.7 / 42 /
  211 / 960 cm⁻¹, so cooling opens a wide window of very long-range photons. Isolated photons (absorbed more than 3 pixels away)
  are at 1.15–1.40 eV, with 60–80% of photons absorbed there.
- **Isolated 1e⁻ per event** (range over the loss assumptions):
  - vertical muon: 3.4–4.0;
  - ²¹⁰Bi decay at the back: 1.4–1.7;
  - ²¹⁰Pb decay: 0.007–0.009 (its electrons are mostly below the 23 keV Cherenkov threshold);
  - per hole lost in the n⁺ layer: 1.5×10⁻⁶. The radiative fraction is only 5×10⁻⁴ against Auger, and the BGN-shifted emission
    (~1.0 eV) lies below the bulk gap, where the bulk is transparent.
- **Rates:**
  - underground, at the DAMIC-SNOLAB ²¹⁰Pb/²¹⁰Bi level (1.1×10⁴ decays/kg·yr): 1.8×10⁴ isolated 1e⁻ per kg·yr, i.e.
    2×10⁻⁸ e⁻/pixel/day. That is about 10⁴ times below a 10⁻⁴ e⁻/pixel/day dark rate: negligible;
  - at the surface (JHU lab, ~1 muon/cm²/min): about 10⁻² e⁻/pixel/day from muon Cherenkov light alone, comparable to or above
    the intrinsic dark rate. A surface measurement of the single-electron rate should veto or mask around muon tracks, and expect a
    uniform floor of this size.

## Result: Pb migration barriers (DFT, GPAW LCAO dzp PBE, Γ, drag method)

| path | result | diffusion length in 3 yr, 300 / 135 K |
|---|---|---|
| interstitial Pb in Si, T → H → T | E_m = 0.36 eV | mm / ~3 µm |
| substitutional Pb + vacancy → midpoint | no barrier; −0.56 eV to the split-vacancy complex | — |
| interstitial Pb along the α-quartz c channel | E_m = 0.31 eV | mm / ~20 µm |

- Diffusion lengths use D = z ν l² e^{−E/kT}/(2·dim) with ν = 1e13 /s (`data/benchmarks/pb_migration.json`).
- Criterion: E_m ≲ 0.8 eV allows 1 µm in 3 yr at room temperature. A neutral interstitial Pb is mobile in both silicon and quartz, so the DFT does
  not exclude migration of radon-implanted ²¹⁰Pb from the outer oxide into the silicon.
- These barriers are lower bounds:
  - amorphous SiO₂ and Si₃N₄ have no straight channels;
  - after implantation the Pb is likely Pb²⁺ bonded in the network (PbO-like).
- Follow-up (queue 44):
  - β-Si₃N₄ c channel: 0.36 eV.
  - Sideways hop between quartz channels through a ring window: **1.96 eV**.
  - Amorphous layers have no straight channels, so every step crosses a ring: radon-implanted ²¹⁰Pb stays in the outer oxide.
  - Caveats: rare large rings in a-SiO₂; ²¹⁰Pb introduced during fabrication.
  - Pb²⁺: quartz channel 0.22 eV, ring window **2.06 eV** (queue 46). The conclusion holds for both charge states.
- Earlier next step (superseded): bonded Pb in an a-SiO₂ model and in Si₃N₄. The experimental test is the ²¹⁰Pb depth (α spectroscopy of ²¹⁰Po, or SIMS on an exposed
  witness sample).
- Note: the first quartz run used a malformed cell (P3₁21/P3₂21 settings mixed) and was rerun with `ase.spacegroup` (queue 43).

## Result: Fe-55 photoelectron/Auger smearing (item 4): negligible

`src/analysis/fe55_smearing.py`, `data/pcc/fe55_smearing.json`.
- Method: a Si K-shell absorption at depth z0 is modelled as a 4.06 keV photoelectron (dipole angular distribution) plus a 1.62 keV KLL
  Auger electron plus 0.22 keV deposited on the spot. Transport uses the Joy MC, with a 3.3 µm dead stack. The fit measures the smeared
  f(z0) = ⟨Σ e_i η(z_i)⟩/5.9 keV.
- Deposit size: the energy-weighted rms spread is 0.054 µm. Most of the energy is lost at the dense end of the track, so the 0.3 µm range
  barely matters.
- Crossings: they move by ≤ 0.01 µm for the Gumbel, H4 and all three P-diffusion profiles.
- Onset: η(0) drops by about 25 % (part of the cloud enters the dead layer); η(0.5 µm) is unchanged.
- Refit: the P-diffusion profiles are unchanged (`cce_pdiff_smear.json` equals `cce_pdiff.json` to the fit precision).
- Conclusion: the Fe-55 back-window fit can be treated as a point-deposit measurement of η(z'). Item 4 is closed.

## Result: is the back underdepleted? No (corrected 2026-11-27)

`src/analysis/back_field_kappa.py`, `data/benchmarks/diffusion/back_field_kappa.json`.

**Correction.** κ in the diffusion model (A = κ·2kTε/(e²N)) multiplies σ². The first versions of this section, and the warm-hole
section above, compared σ ratios with κ.

| case (fixed bias 45.1 V) | σ² factor, Fe-55 | σ² factor, muons | b implied (1e-3/µm) |
|---|---|---|---|
| N = 1.15e11 (adopted), thermal | 1.00 | 1.00 | 1.401 |
| same, warm holes | 1.18 | 1.29 | 1.401 |
| N = 1.30e11 (back just depleted), thermal | 1.34 | 1.07 | 1.493 |
| N = 1.33e11 (7 µm undepleted), thermal | 1.49 | 1.10 | 1.510 |
| measured | 1.41 | 1.12 (repulsion-corrected) | 1.407 ± 0.027 (Fe-55), 1.396 ± 0.035 (µ) |

- A weak back field would reproduce both κ values only at N ≈ 1.30–1.33e11. But that field gives b ≈ 1.50e-3, which is 3–4σ above both
  measured curvatures.
- Any undepleted layer needs b ≥ 1/d = 1.495e-3.
- The measured b gives N = (1.16 ± 0.03)e11 and V_fd = 40.1 ± 1.5 V: the CCDs run about 5 V above full depletion.
- Warm holes give 1.18/1.29: too little for Fe-55 and too much for the muons. Warm holes do NOT explain the muons, contrary to the
  earlier statement.
- The Fe-55 κ = 1.41 remains unexplained.
  - Both raw fits give A ≈ 185 (Fe-55 183, muons 186). The muons drop to κ 1.12 only after the self-repulsion correction (A 162 at b 1.33e-3).
  - So the question is really whether the repulsion correction, or the Fe-55 depth and angle model, is right.
- Collection near the back would not change even for an undepleted layer (crossings ≤ 0.07 µm), so the PCC results stand either way.

## Result: Compton scattering in Si below the measured range (²⁴¹Am, 59.54 keV) and what it means for the LEE

`src/analysis/compton_si_lowE.py` → `data/benchmarks/compton_si_lowE.json`, `latex/figures/compton_si_lowE.png`.

- **Model.** Waller–Hartree Compton cross section dσ/dω ∝ ∫dΩ (1+cos²θ)/2 (k′/k) q² W(q, ω), with two loss functions W:
  - our impulse approximation (IA; the physics of the RIA used in Geant4, all shells);
  - QCDark2's ab initio crystal response (q ≤ 47.3 Å⁻¹ covers every angle at ω ≤ 50 eV).
- **Validation of the IA**, after adding the measured Si core levels (see below): step heights follow electron counting.

  | step | IA | electron counting |
  |---|---|---|
  | L₂,₃ (99.2 eV) | ×2.44 | ×2.5 |
  | L₁ | ×1.20 | ×1.2 |
  | K (1839 eV) | ×1.155 | ×1.167 |

  This is the sharp-step RIA picture that DAMIC-M measured to be too sharp. FEFF10 does better there, and the RIA is up to 20 % high below 0.5 keV (Norcini et al. 2022, arXiv:2207.00809).
- **Prediction below the 23 eV measured threshold** (QCDark2 / IA, integrated):

  | energy deposit | ≈ n_e | QCDark2 / IA |
  |---|---|---|
  | 23–50 eV | 7–13 | 1.00 |
  | 10–23 eV | 3–6 | 0.69 |
  | 5–10 eV | 2–3 | 0.49 |
  | 1.2–5 eV | 1 | 0.09 |

  Pointwise: 0.01 at 2 eV, 0.05 at 3 eV, 0.28 at 5 eV, 0.5 at 8 eV, 0.76 at 12–20 eV.
  - The IA's flat valence plateau continues to the gap. The crystal response collapses below ~20 eV: a large-momentum transfer with a few eV of energy is hard to satisfy with real band states.
  - So an RIA-based (Geant4) Compton background is ~×1.5–2 too high in the 2–6 e⁻ bins and ×10 or more in the 1 e⁻ bin.
  - This is testable when DAMIC-M lowers its Compton-calibration threshold below 23 eV.
- **For the LEE.** Compton mismodelling cannot make the DAMIC excess (this relies on the DAMIC-M measurement, which we agree with):
  - *Wrong sign:* the measured RIA error is an OVERestimate (up to 20 %), so real Compton is lower than simulated; our ab initio result agrees with the IA within that 20 % at 23–50 eV.
  - *Wrong size:* a few dru gives ~0.6 events/kg/day in 50–200 eVee, against ~10 for the LEE.
- **Code fix found on the way.** `dmtargets.large_q` had no measured Si core levels, so Si fell back to aligned Hartree–Fock: L₂,₃ at 114 eV, K at 1875 eV.
  - Added: Si 2p 98.1, 2s 148.6, 1s 1837.9 eV below the VBM, i.e. thresholds 99.2 / 149.7 / 1839 eV.
  - It does not affect any limit (CCD analyses stop at 50 eV). Existing Si `_lq` packages keep the old core edges above 99 eV until regenerated.

## Result: LEE candidate budget (`src/analysis/lee_candidate_budget.py` → `data/benchmarks/lee_candidate_budget.json`)

Target (DAMIC at SNOLAB 2023): ~10 events/kg/day, bulk, point-like, exponential with ε ≈ 89 eVee.

| candidate | rate in the LEE region | shape / topology | verdict |
|---|---|---|---|
| Compton mismodelling | whole Compton 0.15–0.75 /kg/day (1–5 dru) | correction lowers it (RIA too high) | ruled out (×13–67, wrong sign) |
| back-surface ²¹⁰Pb/²¹⁰Bi (outer oxide, H4) | 0.5 /kg/day at 13–30 e⁻ | widest clouds, not bulk-like | ruled out (×20) |
| near-gap light | — | isolated single electrons | ruled out (topology) |
| thermal-neutron capture on ²⁸Si | 1.5 captures/kg/day at the unshielded SNOLAB flux (52 % in 50–200 eVee); orders of magnitude less inside the shield | box-like 22–257 eVee (10–90 %), edge at 290 eVee | ruled out as dominant; needs 6×10⁻⁵ n/cm²/s (13× the open-lab flux) |
| solar ⁸B CEvNS | ~10⁻³ /kg/day | NR | ruled out |
| heat-only releases (stress, annealing) | — | no ionization in calorimeter LEEs | only if nuclear-recoil-like (0.2–1.1 keVnr, ~10/kg/day) |

Capture-recoil kinematics: two-step 3539 + 4934 keV cascade (~63 %), single 8474 keV (~3 %, 1.33 keVnr), other cascades approximated as three ~2.8 MeV
gammas. E_R = p²/2M is flat between the extremes for isotropic relative emission. Lindhard quenching (k = 0.146); Si quenching below 1 keVnr is
uncertain by tens of %. The SNOLAB thermal flux of 4145 ± 50 ± 105 n/m²/day is quoted in arXiv:2607.16151. Si recoils after capture: arXiv:2302.02044.

**Takeaways.**
- No known background reaches the DAMIC excess.
- Thermal-neutron capture is the only one with the right energy range. A deliberate thermal-neutron exposure would give a CRAB-like Si nuclear-recoil calibration at 20–290 eVee, and would test whether part of the excess scales with thermal flux.
- The remaining options:
  - an ionizing, nuclear-recoil-like local release (~0.5 keVnr);
  - a detector effect: charge release from traps, or clusters made by the readout.

## Result: muon tracks repel themselves as a LINE charge, which explains the raw muon κ (`src/analysis/muon_line_repulsion.py`)

- **Physics.** For a line of λ holes/µm, the 2D virial gives, exactly in mean field, dσ²/dt = 2D + μλe/(4πε) per lateral direction.
  - This does not fade as the track widens (a point cloud's excess ~a/σ does).
  - The field gradient stretches the track along z, diluting λ by (1 − b z0) over the drift.
  - Result: σ²(z0) = A_th[−ln(1 − b z0)] + (eλ/(4πεE0)) z0, with A_th = 131 µm².
- **Size.** Fitting σ²(z) = A(−ln(1 − b z)) over 5–665 µm, as the muon analysis does:

  | λ (e⁻/µm) | fitted A (µm²) | κ = A/A_th | fitted b (10⁻³/µm) |
  |---|---|---|---|
  | 0 | 131 | 1.00 | 1.400 |
  | 50 | 161 | 1.23 | 1.359 |
  | 75 (MIP most probable) | 177 | 1.35 | 1.338 |
  | 100 | 194 | 1.48 | 1.315 |

  The measured raw muon fit is A = 186 ± 16 (κ 1.42), b = 1.396×10⁻³. **Line repulsion alone accounts for nearly all of the raw muon excess.** At zero density the muons look close to thermal, consistent with the corrected κ ≈ 1.12.
- **Tension to check in the muon analysis.** Repulsion lowers the fitted b. So correcting to zero density should raise b toward 1.40×10⁻³, but the quoted correction lowers it (1.396 → 1.33).
- **Testable signatures.**
  - A rises by 0.67 µm² per e⁻/µm of track charge: bin the muons by charge per length.
  - The excess falls with depth, from 1.37 at 100 µm to 1.14 at 650 µm (λ = 75), so σ²(z) is not of the pure −ln(1 − bz) form.
- **Consequence for κ.** The muon excess is explained, but the Fe-55 one is not. A point cloud of 1620 holes gets only 1.06 from repulsion (cloud_repulsion_nbody.py). The Fe-55 κ = 1.41 remains the open item.

## Result: phonon-assisted (indirect-gap) absorption near threshold strengthens the lightest-mass Si limits (`src/analysis/si_phonon_assisted_elf.py`)

- **Why it is missing.** Si's gap is indirect (Γ → near X, ~0.97 Å⁻¹). DM near threshold transfers q ≳ ω/v ≈ 0.2 Å⁻¹, so between E_g = 1.16 eV (135 K) and the direct gap (~3.3 eV) the small-q transitions need a phonon. The RPA DFT has none; its strength there is broadening leakage.
- **Fix.** The phonon-assisted strength at q → 0 comes from the measured absorption, α(E, 135 K) from Rajkanan–Singh–Shewchun.
  - ELF_opt = ε₂/(ε₁² + ε₂²), with ε₂ = 2nκ, κ = αħc/2E, and n from the Si optical constants.
  - It is taken q-independent for q < 1 Å⁻¹: W = max(W_DFT, ELF_opt) for E_g < ω < 3.3 eV.
- **Size of the gap.** At 1.3 / 1.6 / 2.0 eV, ELF_opt is 2.8×10⁻⁵ / 1.8×10⁻⁴ / 4.6×10⁻⁴, against a DFT median at q < 1 Å⁻¹ of 6.6×10⁻⁷ / 1.3×10⁻⁶ / 5.3×10⁻⁵ (×40–140). By 2.5–3 eV the DFT is comparable or larger.
- **Limits** (135 K card, p100K, 1 kg·yr), σ_UL(with phonon-assisted)/σ_UL(DFT):

  | mass (MeV) | light, pattern | light, n_e = 1–20 | heavy, pattern | heavy, n_e = 1–20 |
  |---|---|---|---|---|
  | 0.40 | 0.10 | 0.07 | 0.10 | 0.21 |
  | 0.50 | 0.18 | 0.28 | 0.36 | 0.44 |
  | 0.63 | 0.56 | 0.54 | 0.56 | 0.75 |
  | 0.79 | 0.56 | 0.82 | 0.91 | 0.96 |
  | ≥ 1.26 | 1.00 | 1.00 | 1.00 | 1.00 |

  The heavy n_e = 1–20 reach extends from 0.50 to 0.40 MeV.
- **Reading.** Near threshold the physical Si response is phonon-assisted, and leaving it out understates the reach at 0.4–0.8 MeV by ×2–14. That more than offsets the 135 K gap correction (×3 weaker at 0.4 MeV).
- **Caveats.**
  - The q-independence up to 1 Å⁻¹ and the max() make this closer to an upper estimate.
  - A proper treatment computes phonon-assisted DM–electron scattering, i.e. the electron–phonon matrix elements at finite q.
  - DarkELF's Si table also lacks it.
- **Open.** The same correction applies to Ge (indirect, 0.67 eV) and to any indirect-gap target.

## Fe-55 κ: the last microscopic suspects are closed

Fe-55 needs an extra σ² ≈ 0.41 × A_th × (−ln(1 − bd)) ≈ 150 µm² at the back. The two remaining microscopic candidates both fall short by more than 10⁴:
- **Initial cloud size** (photoelectron + Auger): energy-weighted rms 0.054 µm (fe55_smearing.py), σ₀² ≈ 0.003 µm².
- **Hot-carrier thermalization:** the excess energy of a few eV relaxes within a mean free path of tens of nm, σ² ≲ 0.01 µm².

Together with point-cloud repulsion (1.06), warm holes (σ² factor 1.18, too small) and a weak back field (excluded by b), no transport mechanism gives the Fe-55 excess. The remaining candidates are in the detector or the analysis, and only the data can test them:
- charge-transfer inefficiency on large (1600 e⁻) clusters, which adds spread along the readout directions;
- the absorption-depth model at wide incidence angles (⟨cos θ⟩ ≈ 0.68);
- pixelization and noise in the σ fit.

## Thermal-neutron capture calibration for DAMIC-M (`src/analysis/capture_calibration_design.py`)

- **Signal.** ²⁸Si(n,γ)²⁹Si gives isolated Si recoils of 0.14–1.2 keVnr, i.e. 22–257 eVee (10–90 %) with an edge at ~290 eVee. That is the LEE energy range and the poorly measured sub-keV quenching region.
- **Rates.** A DAMIC-M CCD (13.3 g) gives 4.2×10³ captures/day per n/cm²/s. So 10³ captures in a day need 0.24 n/cm²/s of thermal neutrons; 10⁴ in a week need 0.34. A weak moderated source supplies this.
- **Isolation.** Each capture gamma (3.5–8.5 MeV) interacts in the 675 µm CCD with p ≈ 0.5 %, so the recoil is isolated in > 99 % of captures.
- **Backgrounds.** The source and moderator gammas add Compton events. Subtract them with a cadmium-shielded (gamma-only) run.
- **What it delivers.**
  1. Si quenching at 0.1–1 keVnr, through the shape of the 290 eVee edge.
  2. A direct template for "NR-like local releases", to compare with the LEE spectrum shape.
  3. A test of whether any LEE component scales with thermal flux.

## LEE: what would distinguish the surviving origins (observables DAMIC-M can vary)

The budget (lee_candidate_budget.py) leaves three classes. Each predicts a different dependence on things the experiment controls:

| origin | time since cooldown / arrival underground | CCD temperature | exposure vs readout time | thermal-neutron flux | depth / position | correlation with earlier big events |
|---|---|---|---|---|---|---|
| stored-energy release (mounting stress, fabrication defects), if it ionizes | decays after each cooldown (calorimeter LEEs: τ ~ days–weeks); resets with thermal cycling | weak (driven by relaxation, not kT) | scales with exposure | none | may cluster near mounts/edges or the back | none |
| cosmogenic radiation-damage annealing | decays with time underground; reset by surface exposure; ∝ prior exposure | Arrhenius (annealing barrier) | exposure | none | uniform | none |
| thermally activated charge release from traps (clusters) | can follow fills | Arrhenius: ×1.8 / ×3.3 / ×5.9 / ×19 from 135 → 145 K for E_t = 0.1 / 0.2 / 0.3 / 0.5 eV (×4–825 at 160 K) | exposure | none | follows trap density | YES: excess after high-energy events in the same region |
| readout-made clusters (serial register, amplifier) | none | via the register | scales with READOUT time | none | horizontal/register geometry | with clock settings |
| thermal-neutron capture recoils (known physics) | none | none | exposure | ∝ flux | uniform | none; box spectrum, 290 eVee edge |

**Cheapest discriminating measurements** (no new hardware):
1. Rate vs time since cooldown, and after a deliberate warm-up cycle (stored energy, annealing).
2. Rate at two CCD temperatures, 135 and 145–150 K (traps, annealing). A trap origin with E_t ≥ 0.3 eV changes ×6 or more.
3. Rate vs exposure time at fixed readout time (bulk vs readout origin).
4. Spatial-temporal correlation of LEE clusters with preceding muons or high-energy deposits (trap filling).

With a capture source (capture_calibration_design.py), the NR template and the flux scaling come for free.

## Result: the hole lifetime in the back contact sets the PCC depth; Auger density bug fixed (2026-12-14)
User question: can the partial-charge-collection (PCC) layer be computed from first principles, in silicon?

**What sets the depth (one-at-a-time sensitivity, H4 at 135 K on the best Fair profile; scratch study):**

| input | shift of the 50 % point |
|---|---|
| hole lifetime in the n⁺ layer ×10 / ×0.1 | −1.23 / +0.43 µm |
| mobility ×2 / ×0.5 | −0.25 / +0.18 µm |
| band-gap narrowing ×0.8 / ×1.2 | −0.21 / +0.29 µm |
| S = 10²–10⁷ cm/s | 0 |
| donor level ±20 %, Mott density ×2, T = 120–150 K | ≤ 0.04 µm |

Holes recombine inside the doped layer before they reach the surface, so S is irrelevant for the depth (it only sets the onset).
The lifetime is the lever.

**Bug found and fixed.** `cce()` fed the eeh Auger term (C n² with C = 2.8×10⁻³¹ cm⁶/s) with the Boltzmann `ionized()` density
even for H4, whose own potential uses Fermi–Dirac + Mott ionization. The Boltzmann formula saturates near N_c (8.5×10¹⁸ at 135 K):
n = 1.85×10¹⁹ instead of 1.0×10²⁰ at N = 10²⁰, 3.4×10¹⁹ instead of 3×10²⁰ in the plateau, so the Auger rate was too low by up to ×80.
H4 and H2fd/H3fd now use `free_electrons_fd()`; H2/H3 (Boltzmann by construction) are unchanged. `cce(..., C_auger=)` takes a number
or a callable C(n). Tests: `src/tests/test_cce_models.py`.

**Consequences (all at 135 K, S = 10⁵ cm/s):**
- With the consistent density, Auger dominates the lifetime in the plateau (SRH ×10 either way moves the 50 % point < 0.1 µm).
- H4 recalibrated to the Fe-55 points (`src/analysis/pcc_h4_calibrate.py`, the generator audit A3 lacked): rms 0.23 µm (was 0.02),
  crossings 1.93/2.80/4.08 vs 1.7/3.1/4.0; the plateau length goes to zero (z_p → 0).
- P-diffusion fit (`p_diffusion_profile.py`) rerun: best is now Fair–Tsai kink-and-tail, C_s 3×10²⁰, 1050 °C for 36 min
  (was the Fair box, 1050 °C for 600 min), crossings 1.84/2.81/4.10, rms 0.20 µm (was 0.31).
- The onset collapses: η(0.5 µm) 1.4×10⁻² → 6×10⁻⁵. The ²¹⁰Pb point-deposit feed at 1–5 e⁻ (surface source, λ = 3 µm) goes from
  72 to 875 per kg·yr.
- The Fe-55 shape itself prefers a weaker effective Auger: refitting H4 for each coefficient gives

  | C (cm⁶/s) | rms (µm) | η(0.5 µm) | ²¹⁰Pb points 1–5 e⁻ (/kg·yr) |
  |---|---|---|---|
  | 2.8×10⁻³¹ | 0.23 | 6×10⁻⁵ | 875 |
  | 1.0×10⁻³¹ | 0.17 | 7×10⁻⁴ | 1107 |
  | 3×10⁻³² | 0.08 | 4×10⁻³ | 480 |
  | 1×10⁻³² | 0.015 | 1.1×10⁻² | 121 |

  So the effective eeh Auger rate in the degenerate plateau at 135 K is worth a factor ~10 in the few-electron surface background,
  and the Fe-55 shape alone prefers it ×10–30 below the standard (non-degenerate, 300 K) value. Two physical candidates:
  (1) the Auger coefficient itself is smaller in degenerate n⁺ Si at 135 K (screening of the phonon-assisted part, phonon occupation);
  first-principles values at 300 K and 10¹⁸ cm⁻³: eeh 3.19×10⁻³¹ (direct 0.86, phonon-assisted 2.33; Bushick & Kioupakis,
  PRL 131, 076902 (2023), arXiv:2207.08028), with the phonon-assisted part reduced at high density by screening;
  their numbers alone (0.86 + 2.33/(1 + n/2×10¹⁹)) still give rms 0.19 µm, so (1) by itself does not obviously close the gap;
  (2) electrically inactive phosphorus: at 3×10²⁰ much of the P is clustered or precipitated (P_nV clusters, SiP), and the Auger rate
  goes as the ACTIVE density squared.
- The downstream H4 products (`data/pcc/pcc_track_mc_joy*_h4*.json`, `pcc_bi210_mc*_h4*.json`, `fe55_smearing.json`,
  `cce_pdiff_smear.json`, `lee_candidate_budget`, the "73 per kg·yr" and "133 with H4" in the reports) were made with the buggy
  Auger term and are STALE. Rerun them once the Auger/activation question below is settled, so they are not redone twice.

**First-principles plan for the lifetime (in silicon):**
1. eeh Auger coefficient C(n, T) for degenerate n-type Si (10¹⁹–3×10²⁰ cm⁻³) at 135 K, direct + phonon-assisted, with the screening
   of the actual electron gas (the Bushick–Kioupakis method: DFT + DFPT e-ph + GW-corrected Wannier bands); reuses the Si e-ph work.
2. Electrically active P vs total P after the anneal: DFT formation energies of P_nV clusters and SiP precipitates → active fraction.
3. Minority-hole mobility vs N at 135 K (e-ph + ionized-impurity scattering, EPW). Then the Fe-55 crossings become a test.

**Correction (2026-12-14, later; user: "that plateau is the polysilicon, anything after it is the silicon and the phos that
diffuses into the silicon").** The ~3×10²⁰ SIMS plateau is the inner P-doped poly (source and contact, entering the model as S),
not Si. The Si holds only the diffusion tail from ~3×10²⁰ at the interface; `cce_models.doping` now has no plateau in the Si
(z_p fixed at 0; all fits had already driven it to < 2×10⁻⁵ µm, so H2/H4 are unchanged). Consequences
(research/pcc_firstprinciples/README.md):
- Item 2 is dropped: even with all P above 10²⁰ (or 5×10¹⁹) inactive, the 10/50/90 % points move by ≤ 0.01 µm.
- Item 1 narrows to n = 10¹⁹–10²⁰: C ×0.1 for n ≥ 10²⁰ moves nothing, for 3×10¹⁹–10²⁰ it moves the 10 % point by −0.45 µm.
- The "prefers a ×10–30 smaller C" result above depended on the free top slope (H4 fits lam1 = 1.0 µm; SIMS 0.43–0.52). With the
  SIMS slope held and depths counted from the poly/Si interface, no C fits (rms ≥ 0.59 µm; smaller C is worse). With a free depth
  offset d of the Fe-55 origin, rms ~0.24 µm at C = 1×10⁻³⁰–2.8×10⁻³¹ with d = 0.74–1.2 µm, about the ~0.9 µm coating stack.
  Open question to the user: where is zero of the 1.7/3.1/4.0 µm depths, and how thick is the inner poly?

**Answer and recalibration (2026-12-14, 04:00 UTC; user: "The poly is about a micron and I believe it's from the outer layer of
the CCDs. Also when these operate the polysilicon is acting as an ohmic contact for a frontside applied substrate voltage").**
- Depth origin = the outer back surface. The digitized ToF-SIMS puts the poly/Si interface at 1.45 µm (`cce_models.D_STACK_UM`),
  so the Fe-55 points sit 0.25/1.65/2.55 µm into the Si (`FE55_SI_UM`).
- Ohmic poly: minority holes reaching it are lost at the thermionic velocity, S = √(kT/2πm*) = 2.2×10⁶ cm/s at 135 K
  (`cce_models.s_ohmic`). The Fe-55 depths do not depend on S (< 0.02 µm from 10³ cm/s to ∞); the collection at the interface and
  the few-electron 210Pb feed do (×200 between 10⁴ cm/s and ∞).
- Production H4 (`pcc_h4_calibrate.py`): the measured SIMS in the Si plus a fitted tail (0.49 µm/e-fold) and C_eff = 8.9×10⁻³² cm⁶/s
  give 1.81/2.78/4.11 µm from the outer surface (rms 0.20 µm); with C = 2.8×10⁻³¹, 2.10/2.92/4.20 (rms 0.28). H0–H3 on the same
  profile miss by rms 0.54–1.18 µm. P diffused from the poly (Fair–Tsai, 850 °C, ~8 h) with C = 2.8×10⁻³¹ gives rms 0.26 µm and
  predicts the measured SIMS slope (0.46–0.50 µm/e-fold).
- Item 1 stands: C(n, T) at n = 10¹⁹–10²⁰, 135 K, decides between C_eff ~ 9×10⁻³² and the ~2×10⁻³¹ expected (queue 77).
- Products made with the old origin (track MCs, Fe-55 smearing, Gumbel templates, explainer figures) are stale; see the
  research README.
