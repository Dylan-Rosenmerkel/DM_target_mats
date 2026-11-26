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

- **Warm holes explain the muon excess (1.12) but not the Fe-55 one.** Back-side events spend most of their drift time in the low-field
  region near the back, where the holes are nearly thermal, so heating gives only κ ≈ 1.08 there.
- The Fe-55 excess left over after heating is 1.41/1.08 ≈ 1.3. It is Fe-55-specific, or a 5–13 V bias offset, as before.
- **Prediction to test:** κ grows toward the front (1.2–1.3 at 100 µm). A track width vs depth curve is steeper near the pixels than
  −A ln(1 − Bz) with the lattice A: compare muon widths in the first ~150 µm.
- The diffusion fits should use D_T(E) = μ(E) k T_e(E)/e, which changes the shape of σ²(z), not only its scale.
