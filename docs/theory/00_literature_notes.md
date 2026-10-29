# 00 — Reading notes on the `docs/` corpus

Notes on every document in `docs/`, written so that they can be used without
reopening the PDFs. Each entry ends with **→ Takeaway for us**: what it means for
choosing and computing a low-mass dark matter (DM) target. Equation numbers refer
to the original papers.

---

## A. Our own program

### JHU Discovery: "CCD Discovery: Summary of Progress (2025–2026)" (`ccd_discovery_summary-2/`)
* Goal: push Skipper-CCD sensitivity below the Si threshold (E_g = 1.12 eV). The two
  limits on reach are (i) the gap and (ii) dark current, which is still about 100× above
  the theoretical expectation.
* Thrust 1 (materials): lower-gap absorbers. Options are PbS quantum dots (QDs, with a
  tunable gap) and DFT/ML screening of narrow-gap semiconductors.
* Thrust 2 (fabrication): fabricate Skipper CCDs in-house so that backside processing,
  passivation and QD coatings can be changed. The first run gave 28 packaged CCDs. The
  output stage still has problems: the RC response is wrong and the summing-well (SW)
  coupling is missing.
* PbS QD films were direct-photopatterned with a crosslinker down to 2 µm features,
  which matches the CCD pixel and gate scale.
* Materials: the screening used targeted substitutions plus r²SCAN. It was benchmarked on
  Eu₅In₂Sb₆ (the SPLENDOR target) and on Sr pnictides with measured gaps. The focus is on
  spin-orbit-gapped *AM₂Pn₂* compounds (Inzani 2021):
  * SrSn₂Sb₂ and SrSn₂As₂: r²SCAN gaps of about 20–30 meV. *(Update 2026-10-17: the SrSn₂As₂ plot behind this has no SOC; its 21 meV is a k-path artefact at a band crossing. See T3.)*
  * SrCd₂Sb₂: 0.56 eV calculated vs 0.63 eV measured. Crystals were grown (McQueen group);
    the structure is P-3m1, as mm hexagonal platelets with strong (00l) texture.

**→ Takeaway:** the group already has (a) a charge-readout platform with single-e⁻
resolution, (b) a QD integration route and (c) a DFT plus crystal-growth pipeline for
pnictides. The best materials work is therefore work that plugs into a charge (or
phonon) readout and that a solid-state chemistry group can grow as mm–cm crystals.

---

## B. Theory: how a material sets the DM rate

### Griffin, Hochberg, Lehmann, Ovadia, Persson, Suter, Yang, Zhao — "First High-Throughput Evaluation of DM Detector Materials" (arXiv:2506.19905, 2025)
* For spin-independent DM–electron scattering the whole material response is the
  **energy-loss function (ELF)**, W(q,ω) = Im[−1/(q̂·ε(q,ω)·q̂)].
  The dynamic structure factor is S(q,ω) = (8πα/q²) W(q,ω), and
  R = (1/ρ_T)(ρ_χ/m_χ)(πσ̄_e/μ²) ∫d³q dω/(2π)³ g₀(q,ω) F(q)² S(q,ω).
* Dark-photon absorption: Γ = κ² m_χ Im[−1/ε(q≈0, ω=m_χ)].
* Data: about 1000 Materials Project (MP) dielectric tensors at q = 0. They were extended
  to q > 0 by fitting each plasmon peak (each zero of Re ε) to a Lindhard function and
  then rescaling with a ratio r(ω) so that the fit matches the data at q = 0.
* Gaps are corrected by shifting GGA spectra to HSE/r²SCAN gaps, and the response below
  the gap is masked: W(ω < E_g) = 0. **GGA gives spurious sub-gap loss that would fake
  low-mass sensitivity**, so this masking matters.
* Figure of merit η = ∫ −log α(m) d log m over each half-decade of mass, where α is the
  smallest detectable coupling.
* Winners:
  * Graphite C (mp-569304) and LiMoO₂ across many mass ranges.
  * CaAsAu and Bi₂TeO₂ (gapless in DFT), KNa₂Bi and Li₃N.
  * The anisotropic ones show daily modulation of O(20–50%) at m_χ ≈ 10 keV.
* Scattering reach curves are smooth in mass because scattering averages over ω.
  Absorption picks out local spectral features, so a different material wins in each
  mass bin.

**→ Takeaway:** the ELF is the single quantity to compute. For absorption only
q → 0 is needed (optics, from DFPT or a Kubo–Greenwood calculation). For scattering,
finite-q, ideally with local-field effects (LFE), is needed. Scissor-shifting and masking
the sub-gap response are required steps.

### Hochberg, Kahn, Lisanti, Zurek, Grushin, Ilan, Griffin, Liu, Weber, Neaton — "Detection of sub-MeV DM with 3D Dirac materials" (PRD 97, 015004, 2018)
* Gapped Dirac Hamiltonian, E = ±√(v_F²ℓ² + Δ²). The in-medium coupling is
  α̃ = g α/(κ v_F), where κ is the background dielectric constant and
  g = g_s g_C (spin × cone degeneracy).
* **The Ward identity keeps the photon massless in a Dirac material: Π_L ∝ q².** In a
  metal or superconductor, Thomas–Fermi screening gives the dark photon an in-medium mass
  and the rate is suppressed by 4–6 orders of magnitude. Dirac materials avoid this. That
  makes them the best targets for **kinetically mixed dark photon** models, for both
  scattering and absorption.
* Kinematics: for interband scattering near the cone, v_min > v_F. So **v_F must be below
  v_DM,max ≈ 2.6×10⁻³ c**. The prefactor goes as κ² v_F²/g, which opposes the push to
  lower v_F, so the optimum is v_F ≈ 10⁻⁴ c (just where α̃ ≈ 1). Absorption also prefers
  v_F ≲ 10⁻⁴ and κ/g ≈ 10.
* The wavefunction overlap |f|² = ½(1 − ℓ̂·ℓ̂′) vanishes at q → 0, which costs about 10×
  in rate compared with a naive overlap of 1.
* ZrTe₅ parameters:
  * Calculated: v_F = (2.9, 0.50, 2.1)×10⁻³ c and 2Δ = 35 meV.
  * Measured: 2Δ ≈ 23.5 meV.
  * κ = (187.5, 9.8, 90.9), Λ = 0.14 keV, n_e = 8.3×10²³ /kg.
* Getting E_F into the gap: 1% compression or 0.2 e/cell n-doping works. Nb/Ta doping
  puts d states at E_F and makes the material metallic. ZrSe₅ or Zr(Te,Se)₅ alloys
  should shrink the SOC gap.
* For ALP absorption (no in-medium effect), superconductors win because they have more
  phase space.

**→ Takeaway:** the parameters to extract are (v_F tensor, 2Δ, κ tensor, g, Λ,
n_e). The target window is v_F ≈ 10⁻⁴–10⁻³ c and 2Δ ≈ 5–50 meV. E_F must sit inside the
gap, so control of defect chemistry is needed.

### Geilhufe, Kahlhoefer, Winkler — "Dirac materials for sub-MeV DM detection: new targets and improved formalism" (PRD 101, 055005, 2020)
* Correct anisotropic polarization tensor, with each κ_ii kept separately (not a mean).
  The Λ cutoff is the **minimum** over directions of Λ_i v_F,i.
* **Absorption of unpolarized dark photons shows no daily modulation**: Π_ii does not
  depend on q when ω ≫ q. This corrects earlier claims.
* Scattering shows strong daily modulation because v_min ≥ √(v_F,i² + …) along the
  instantaneous wind direction.
* Statistic χ² = A² N_s. A 3σ modulation needs about 225 events if A = 20%, or about 40 if
  A = 50%. With unmodelled backgrounds, χ² → χ² N_s/(N_s + N_b).
* New candidates:
  * Yb₃PbO: cubic antiperovskite, 2Δ ≈ 35–39 meV, v_F ≈ 9×10⁻⁴, κ = 43, 6 cones.
  * BNQ-TTF: organic Dirac crystal, v_F ≈ 2×10⁻⁴, gap under strain assumed ≈ 10 meV,
    κ ≈ 6–19.
  * ZrTe₅ with SCAN: 2Δ = 23.6–31.2 meV.
* They note that impurity islands can give an exponentially small density of states in
  the gap, and that this has not been quantified for rare-event searches.

**→ Takeaway:** for absorption, anisotropy buys nothing beyond the averaged rate. For
scattering, anisotropy gives a discovery handle. Small κ helps scattering, through
α̃ ∝ 1/κ and the absence of screening.

### Inzani, Faghaninia, Griffin — "Prediction of tunable spin-orbit gapped materials for DM detection" (PRR 3, 013069, 2021)
* Strategy: screen for compounds that are metallic without SOC and gapped with SOC. Then
  E_g ≈ SOC scale ≈ meV, and the classic DFT gap error matters less.
* CuIn(S,Se,Te)₂: the PBE SOC gap of 6–12 meV is an artifact. HSE gives 0.5–1 eV, in
  line with experiment. These are **false positives of trivial gaps underestimated by
  PBE**.
* Tin pnictides *A*Sn₂*Pn*₂ (R-3m): Sn–As honeycomb bilayer with Kane–Mele-like pz
  crossings.
  * PBE+SOC: SrSn₂As₂ and BaSn₂As₂ are topological insulators.
  * HSE06+SOC: they turn **trivial**, with direct gaps of 70 meV (Sr), 112 meV (Ba) and
    198 meV (SrSn₂P₂). CaSn₂As₂ stays semimetallic.
  * So they **sit at the topological critical point**: the gap depends on the functional
    and is tunable by strain or alloying.
  * v_F ≈ (3.0–3.5)×10⁻⁴ c, very anisotropic (v_z ≈ 2×10⁻⁶ c). Buckling height correlates
    linearly with v_F.
* Li₆Bi₂O₇: Bi⁴⁺ is unstable (charge disproportionation), so the MP structure is
  probably not real.
* Methodology warnings:
  * PBE overestimates inverted gaps (false topological positives).
  * HSE overestimates narrow trivial gaps (false negatives).
  * QSGW systematically overestimates gaps.
  * Geometry from different functionals changes the topology.
  * Experimental verification is always needed.

**→ Takeaway:** this is the family the JHU team chose. Note the large spread in
predicted gaps: r²SCAN gives 20–30 meV (JHU, no SOC — see §F update), HSE gives 70–200 meV. A *measured* gap
(optics or ARPES on the grown crystals) is the crucial next datum. Doing the DFT
correctly near a band inversion means checking a ladder of functionals
(PBE → r²SCAN → HSE with tuned α → G₀W₀ on top of HSE) and comparing against measured
reference compounds (SrCd₂Sb₂ is a good anchor).

### Graham, Kaplan, Rajendran, Walters — "Semiconductor probes of light DM" (Phys. Dark Univ. 1, 32, 2012) [JHU]
* Models:
  * Electric and magnetic dipole DM, L = −(i/2) χ̄σ^{μν}(μ_χ + d_χ γ⁵)χ F_{μν}. These
    arise from loops of heavy charged states, M ≈ 500 GeV with g ≈ 0.2, which gives
    d_χ ≈ 3×10⁻⁴ TeV⁻¹ while δm_χ stays ≈ 100 MeV.
  * Contact four-fermion operators, which are already constrained to Λ ≳ 480 GeV by LEP.
  * Kinetically mixed U(1)′.
* Ionization requires q ≥ q_min ≈ (E_B + E_R)/v. Semiconductors (E_B ≈ 1 eV) need
  q ≈ keV, while noble gases (≈ 10 eV) need ≈ 10 keV. The form factor drops steeply for
  q ≫ 1/a₀, **so a low binding energy gains both kinematically and through the form
  factor.**
* Sommerfeld/Fermi factor for the outgoing electron, with Z_eff set by the hole.
* Annual modulation ≈ 6% for dipole operators.

**→ Takeaway:** dipole DM, a very JHU-flavoured model, is enhanced at low q (EDM gives
|F_DM|² ∝ 1/q²). Its reach therefore scales strongly with how low the threshold is. It
is a good secondary benchmark beyond the standard dark photon.

### Du, Egaña-Ugrinovic, Essig, Sholapurkar — "Doped semiconductor devices for sub-MeV DM detection" (PRD 109, 055009, 2024)
* Shallow donors and acceptors have hydrogenic levels,
  E_I = (m*/m_e)/ε² × 13.6 eV ≈ 10–100 meV, with a Bohr radius ε(m_e/m*) a₀ that is
  10–100 lattice spacings. The values are set by the host, not the dopant.
  * Si:P has E_I = 45 meV, and the 1s valley-orbit splitting is ≈ 10 meV.
* Ionizing a donor gives a single carrier (electron only, or hole only). It can be read
  with CCD/BIB technology.
* "Kinematic matching": the momentum spread of a bound state, ~1/a* ≈ 0.1–1 keV, matches
  the q ≈ m_χ v of sub-MeV DM well.
* The ELF is computed from the effective-mass model and from measured Si:P optical data.
* Reach:
  * About 100 g-day with no dark counts probes the whole freeze-in band below 1 MeV.
  * About 1 g-day at the current dark-count level, SENSEI ≈ 450 DC/(g·day), already
    beats existing limits on dark-photon absorption.
* Requirements: doping below the Mott transition (≈ 3.7×10¹⁸ cm⁻³ for Si:P), with
  broadening and hopping conduction in mind, and operation at T ≲ 1 K or lower.
* A phonon readout of bound–bound transitions is possible in principle.

**→ Takeaway:** this route is perhaps **the most directly actionable for a Skipper-CCD
group.** The dopant ionization energy is set by m*/ε², so a host with small m* and large
ε gives meV thresholds. Examples:
* Ge:Sb ≈ 10 meV.
* InSb, where E_I ≈ 0.7 meV is too shallow.
* PbTe, ε ≈ 400, where donors are not bound at all.
There is a real materials-design axis here: E_I(m*, ε) versus the Mott density
n_c ≈ (0.26/a*)³.

### Das, Jang, Min — "Sub-MeV DM detection with bilayer graphene" (PRD 110, 043020, 2024)
* AB-stacked bilayer graphene (BLG) under a displacement field has a gate-tunable gap of
  0–250 meV. The RPA dielectric function is computed.
* Scattering reach is competitive with superconductors, with a tunable threshold. Daily
  modulation can be larger than 2×.
* Suggestions: match the band velocity to v_DM, and use flat bands (twisted or multilayer
  graphene, kagome lattices) to increase phase-space overlap.

### Icking et al. — "Transport spectroscopy of ultraclean tunable band gaps in bilayer graphene" (Adv. Electron. Mater. 2022)
* Graphite-gated hBN/BLG/hBN devices show no subgap states, gaps up to about 120 meV and
  R ≈ 100 GΩ (limited by the setup). Au gates give some subgap states, and Si/SiO₂ gates
  show no measurable gap.

**→ Takeaway:** subgap disorder states are what kill narrow-gap detectors. The
electrostatic environment (gate material) controls them. For bulk narrow-gap crystals
the analogue is the density of Urbach-tail and defect states. **Subgap state density is
a figure of merit, not a detail.**

### Catena, Emken, Matas, Spaldin, Urdshals — "Graphene detectors, Part I (electronic structure) and Part II (sensitivity)" (PRR 5, 043257/043258, 2023)
* Non-relativistic effective theory (NREFT) for all scalar and spin-½ DM–electron
  operators. For electron *ejection* with a plane-wave final state, everything reduces to
  one graphene response function (essentially the electron momentum density).
* DFT is preferred over tight-binding. Hydrogenic Z_eff orbitals are poor. A factor-2
  error in the earlier Hochberg et al. rate is found (N_cell vs N_C).
* Studies carbon nanotubes (CNTs) and graphene stacks (PTOLEMY). Strong daily modulation;
  directional vetoing.

**→ Takeaway:** for non-standard operators (anything beyond the ELF), one needs
wavefunction-level DFT responses (QEDark/EXCEED-DM style), not just ε. Keep the
operator basis in mind.

---

## C. Band-structure tuning toward Dirac/narrow-gap states

### Narayan, Di Sante, Picozzi, Sanvito — "Topological tuning in 3D Dirac semimetals" (PRL 113, 256403, 2014)
* DFT+CPA: Na₃Bi₁₋ₓSbₓ goes from Dirac semimetal (DSM) to trivial insulator at x ≈ 50%.
  Cd₃(As₁₋ₓPₓ)₂ makes the same transition at x ≈ 10%.
* The Dirac points move toward Γ and annihilate there, together with the band-order
  reversal. The 3D cone is robust against alloy disorder (vanishing self-energy at the
  node).

### Pulkkinen et al. — "Semiconductor-to-Dirac semimetal transition in Na–Sb–Bi alloys with x-ray Compton scattering" (arXiv:2506.02833, 2025)
* Fully relativistic KKR-CPA: the Na₃(Sb,Bi) gap closes already at x(Bi) ≈ 0.25, versus
  > 0.6 in the virtual-crystal approximation (VCA). Alloy-modelling method matters.
* Compton profiles measure the SOC-driven charge redistribution, q ≈ 0.1 e/Na. This is
  consistent with a Born charge Z*(Na) = 0.9.

### Fang, Gao, Venderbos, Rappe — "Ideal near-Dirac triple-point semimetal in III-V alloys" (PRB 101, 125202, 2020)
* Wurtzite GaBi and InBi are Dirac–Weyl semimetals. Ga(As,Sb)₀.₅Bi₀.₅ and InSb₀.₅Bi₀.₅
  are triple-point near-Dirac semimetals.
* Bi substitution increases SOC and drives band inversion.
* III-V platform: GaAs, InSb, etc. are compatible with mature epitaxy and devices.

**→ Takeaway (C):** composition x is a continuous knob that drives E_g → 0 through a
band inversion. **At a chosen x on the trivial side, the gap can be set to any value
from 0 to ~100 meV.** Candidate systems: Na₃(Sb,Bi), Cd₃(As,P)₂, (Hg,Cd)Te, Pb₁₋ₓSnₓTe,
Bi₁₋ₓSbₓ, (Ga,In)(As,Sb,Bi), SrSn₂(As,P)₂. Near the critical point the dispersion is
Dirac-like with v_F set by the inverted-band hybridization. This combines the
Dirac-material advantages (no in-medium mass, matched v_F) with a gap that can be
engineered. **Make this the core design principle.**

### Tang et al. — "3D quantum Hall effect and metal–insulator transition in ZrTe₅" (Nature 569, 537, 2019)
* Bulk ZrTe₅ has n ≈ 10¹⁷ cm⁻³ electrons and μ ≈ 10⁵ cm²/V·s at 0.6 K. The carrier
  type changes at T_p ≈ 95 K. It is very anisotropic (ρ_zz/ρ_xx ≈ 30). A 3D QHE and a
  field-driven metal–insulator transition are observed.

**→ Takeaway:** real ZrTe₅ is *not* insulating at low T. Residual carriers of
~10¹⁷ cm⁻³ from Te vacancies would swamp a single-carrier signal. The defect chemistry
of any Dirac candidate must be under control, so **computing defect formation energies
and the Fermi-level pinning position matters as much as the band structure.**

### Kim et al. — "Tunable band gap and anisotropic Dirac semimetal state in black phosphorus" (Science 349, 723, 2015)
* K surface doping gives a vertical field (giant Stark effect). The gap is tuned from
  0.33 eV through zero to band inversion. At the critical field the dispersion is linear
  in the armchair direction and quadratic in the zigzag direction.

---

## D. Readout technologies and backgrounds

### DAMIC-M Collaboration — "Probing benchmark models of hidden-sector DM with DAMIC-M" (arXiv:2503.14617, 2025)
* Setup: 8 Skipper CCDs (670 µm, 3.3 g each, 6144×1536 pixels of 15 µm), at about 130 K,
  with σ_ch = 0.16 e⁻ and 1.3 kg-day exposure. Pixels are binned 100×.
* Result: 144 two-electron candidates against 141.5 expected background; one
  four-electron event against 0.071 expected.
* **Excluded:** freeze-in via an ultralight mediator for 3.5–490 MeV, and freeze-out
  complex scalar DM with a heavy mediator for 2.9–21.5 MeV. For the latter, only a
  window near 25 MeV remains open.
* Background drivers: the single-e⁻ rate (dark current plus spurious charge), hot
  columns, trailing charge from traps, crosstalk, and radiogenic events (≈ 15 dru here).

**→ Takeaway:** in Si, the benchmark targets above about 3 MeV are being closed. **The
open territory is below about 1–3 MeV (scattering) and below about 1 eV (absorption)**,
which requires E_th ≲ 0.1 eV. That is exactly what the narrow-gap program targets.

### Norcini et al. (DAMIC-M) — "Precision measurement of Compton scattering in silicon with a skipper CCD" (PRD 106, 092001, 2022)
* Compton spectra down to 23 eV: Si K, L₁ and L₂,₃ steps are seen, and valence scattering
  is seen for the first time below 100 eV.
* The relativistic impulse approximation (in GEANT4) **fails below 0.5 keV**. Ab initio
  FEFF (real-space Green's function, from x-ray absorption spectroscopy) works better.

**→ Takeaway:** the low-energy Compton background in a new target is a *materials
calculation*: the dynamic structure factor S(q,ω) at large q, which is the same object
as the DM response. FEFF or DFT S(q,ω) should be part of any new-target background
model.

### Holland — "Fully depleted CCD design and technology development" (Astron. Nachr. 2023)
* LBNL p-channel CCDs on high-resistivity (> 10 kΩ·cm) float-zone n-Si, fully depleted
  at 650–725 µm. Operated at about −140 °C. Fabrication is moving to 200 mm foundries.

### Janesick et al. — "Sub-electron noise and 4096² pixel CCDs" (SPIE 1242, 1990)
* The original skipper CCD: a floating-gate output read N times non-destructively gives
  noise falling as 1/√N, below 0.5 e⁻ rms. At long sample times 1/f noise sets in.

### Asaadi et al. — "Photon counting from VUV to SWIR" (Snowmass 2021 white paper)
* Skipper-CCD, Skipper-CMOS, Ge CCDs, MKIDs, SNSPDs, SPADs and TES. Oscura aims at
  30 kg-yr with a 2e⁻ threshold. **Replacing Si for SWIR** is named as a materials
  challenge, with Ge, InGaAs and HgCdTe as options. Dark current and noise in narrow-gap
  materials is the core issue.

### SNSPD papers: Dauler et al. (Opt. Eng. 2014, system design) and Dong et al. (Sci. Rep. 2024, in-house fabrication)
* NbN or NbTiN nanowires, close to unity efficiency at 1550 nm, dark counts down to
  ≲ 10⁻⁴ Hz in the best systems, ps jitter. Fabrication covers NbTiN growth, meanders,
  optical cavities, and readout.

### Koppell, Bittencourt, Paul, Huang, Baryakhtar, Berggren — "DM haloscope with a disordered dielectric absorber (DPHaSE)" (arXiv:2506.00115, 2025)
* A dark photon or axion converts to a photon at every dielectric interface, with power
  proportional to the total interface area. A powder of dielectric grains is a
  broadband converter for 10 meV–eV. Photons diffuse out to an SNSPD.
* Projected reach goes up to 5 orders of magnitude beyond current dark-photon limits,
  and touches QCD-axion couplings (with B field).

**→ Takeaway:** for **absorption** there is a second, complementary materials axis.
Instead of absorbing the DM in the active medium, the medium converts it to a photon
(interface area, scattering length ℓ*, absorption length ℓ_a) and an excellent photon
counter reads it out. Material properties to optimize: Δε at interfaces, low optical
loss, and grain size ≈ λ.

### Quantum dots: Hahm et al. news & views (Nat. Nano. 2022), Gu et al. (Mater. Today 2025), Aberle et al. (JINST 2013), Zhao et al. (JINST 2024)
* Direct (resist-free) photolithography of QDs: benzophenone or azide crosslinkers, and
  DUV "photo-shield" acetophenone crosslinkers at 0.55 µm pixels while keeping
  photoluminescence.
* QD-doped liquid scintillators (CdS, CdS/ZnS) in organic and in water-based media:
  attenuation length, self-absorption from small Stokes shift, PLQY of 10–50%, ns decay.

**→ Takeaway:** QDs give a tunable gap set by confinement. PbS has E_g = 0.41 eV bulk and
about 0.7–1.5 eV for typical dots, and can be patterned on CCDs. Two cautions:
* The *transport* gap and trap states, not the optical gap, set the charge threshold.
* QD films have large dark currents and surface traps.
Blanco et al. (PRD 107, 095035, 2023) is the theory reference for QD DM targets.

---

## E. Reviews

### Baudis — "Dark matter detection" (J. Phys. G 43, 044001, 2016)
WIMP and axion overview: halo model, nuclear-recoil kinematics, the noble-liquid and
cryogenic programs, and complementarity with the LHC and indirect searches.

### Misiaszek & Rossi — "Direct detection of DM: a critical review" (arXiv:2310.20472, 2023)
A critical history of direct detection, including claimed signals (DAMA) and low-energy
excesses. It argues for caution about unexplained backgrounds near threshold. The
"low-energy excess" seen in many cryogenic detectors is the main systematic below
about 100 eV.

---

## F. SrSn₂As₂ family, efficient DFT methods and DM-rate codes (added 2026-10-17)

PDFs in `docs/Literature/{SrSn2As2 family, DFT Methods, DM Rate Calculations}/`, named `YEAR_Author_topic.pdf`. All arXiv IDs
checked against the arXiv API. Items marked † have no free arXiv copy here; they are listed by DOI.

### F1. SrSn₂As₂ and relatives: what has been measured

* **No measured bulk gap exists for SrSn₂As₂.** No optical, quantum-oscillation or low-T structural data were found.
* **Cao et al., Adv. Phys. Res. 3, 2300149 (2024), arXiv:2310.12824.**
  * Self-flux crystals; EDX composition Sr:Sn:As = 20.45:38.97:40.59 (Sn-poor).
  * c = 26.66 Å at room temperature.
  * Ambient resistivity is *metallic*, RRR = 2.31.
  * Superconducts above ~15 GPa (T_c max 4.6 K at 28 GPa); R-3m → C2/m above ~25 GPa.
* **Shinozaki, Goto et al., ChemRxiv (2021)†**: thermoelectric study. Holes ≈ 1×10²¹ cm⁻³ at 300 K, attributed to Sn vacancies.
* **Rong et al., Sci. Rep. 7, 6133 (2017), DOI 10.1038/s41598-017-05386-x†.**
  * ARPES finds three Γ-centred bands crossing E_F (doped surface).
  * Read as band inversion at Γ, near the topological critical point.
  * LDA gives a TI; **mBJ gives a trivial insulator**.
* **Eisenmann & Klein, Z. Anorg. Allg. Chem. 598, 93 (1991)†** (COD 1008468; our structure): a = 4.204, c = 26.728 Å, room temperature.
* Relatives:
  * **EuSn₂As₂** (Li et al., PRX 9, 041039 (2019), arXiv:1907.06491): hole-doped, bands shifted ~0.18 eV relative to DFT.
  * **EuSn₂As₂** (Khizanishvili et al., arXiv:2606.00337, STM): (2.2 ± 0.2)% Sn vacancies.
  * **NaSn₂As₂** (Arguilla et al., ACS Nano 2017, arXiv:1710.09059): 2D semimetal, p-type.
  * **EuSn₂P₂** (Gui et al., ACS Cent. Sci. 2019, arXiv:1903.03888).
* **→ Takeaway:** every grown ASn₂Pn₂ crystal so far is a **p-type metal from Sn vacancies**. For a detector this is the main
  materials risk, and it is a synthesis/defect problem rather than a band-structure one. The DFT gap (ours: 39–45 meV with
  r²SCAN+SOC) is untested by experiment. Defect formation energies (V_Sn) and growth under Sn-rich conditions are the next question.

### F2. Other first-principles studies

* **Inzani et al., PRR 3, 013069 (2021)** (in `docs/Semiconductors/`). Table I, SrSn₂As₂:
  PBE 0 | PBE+SOC 57 meV | HSE06 29 meV | HSE06+SOC 70 meV.
  * BaSn₂As₂: PBE+SOC 54 meV, HSE06+SOC 112 meV.
  * SrSn₂P₂: HSE06+SOC 198 meV.
  * PBE+SOC gives a TI with Z₂ = (1;000); HSE06+SOC is trivial.
  * Quoted velocities v_xy = 3.1×10⁻⁴ c and v_z = 2.0×10⁻⁶ c. Our DFT (PBE and r²SCAN, two codes) gives v_z ≈ 5×10⁻⁴ c.
  * Their calculations used the PBE lattice; we showed this alone accounts for their 57 meV versus our 13 meV at the experimental structure.
* **Gibson et al., PRB 91, 205128 (2015), arXiv:1411.0005**: mBJ puts SrSn₂As₂ "very near the critical point"; listed as a 3D Dirac candidate.
* **Vidal, Zhang, Yu, Luo & Zunger, PRB 84, 041109 (2011), arXiv:1101.3734**: semilocal DFT gives false-positive TI
  assignments, and hybrids can give false negatives.
* **Pattern:** semilocal functionals give inverted bands; mBJ and HSE give trivial ones. Our r²SCAN+SOC is barely inverted
  (M = 0.023 eV), i.e. in between. The **JHU r²SCAN value of 20–30 meV** comes from the CCD-summary band plot (`docs/ccd_discovery_summary-2`), which **has no SOC** (T3); our r²SCAN+SOC at the experimental structure gives 39 ± 30 meV.

### F3. Efficient-but-accurate methods

* **Zero-point renormalisation (ZPR) of the gap.**
  * Zacharias & Giustino, PRB 94, 075125 (2016), arXiv:1604.02394 (one-shot special displacement method; Si ZPR 57 meV).
  * Zacharias & Giustino, PRR 2, 013357 (2020), arXiv:1912.10929 (theory).
  * The `ZG.x` source ships with our QE 7.3.1 (`EPW/ZG`) but is not compiled.
* **ZPR magnitudes in topological insulators.**
  * **Monserrat & Vanderbilt, PRL 117, 226801 (2016), arXiv:1608.00584**: Bi₂Se₃ family, ZPR 10–20 meV. Thermal expansion matters as much as e-ph coupling.
  * **Antonius & Louie, PRL 117, 246401 (2016), arXiv:1608.00590**: phonons can promote *or* suppress inversion.
  * Querales-Flores et al., PRB 101, 235206 (2020)† (SnTe).
  * Miglio et al., npj Comput. Mater. 6, 167 (2020)† (non-adiabatic effects in polar materials).
  * **→ For SrSn₂As₂, ZPR ~10–20 meV of either sign is comparable to the gap and belongs in the error budget.**
* **Hybrids cheaply.**
  * Lin, JCTC 12, 2242 (2016), arXiv:1601.07159 (ACE; on by default in QE).
  * QE HSE+SOC needs norm-conserving pseudopotentials (ours are ONCV FR). `nqx` can be reduced; use `exxdiv_treatment='vcut_ws'`.
* **DFT-1/2.**
  * Ferreira et al., PRB 78, 125116 (2008), arXiv:0808.0729.
  * Xie et al., arXiv:2503.20150 (cutoff radii predicted for high throughput).
  * Not validated for meV inverted gaps; treat as unvalidated.
* **Automated Wannierisation.**
  * SCDM: Damle et al., JCTC 11, 1463 (2015), arXiv:1408.4926; Damle & Lin, arXiv:1703.06958 (entangled bands).
  * **PDWF with SOC: Jiang et al., npj Comput. Mater. 11, 353 (2025), arXiv:2507.06840**: 100% success on 200 materials, band errors < 15 meV.
  * Background: Vitale et al., npj Comput. Mater. 6, 66 (2020)†; Pizzi et al., JPCM 32, 165902 (2020)† (Wannier90 v3); Tsirkin, npj Comput. Mater. 7, 33 (2021)† (WannierBerri).

### F4. DFT → DM-rate codes (what to reuse in our pipeline)

* **QEDark** — Essig et al., JHEP 05 (2016) 046, arXiv:1509.01598. QE, isotropic crystal form factor, no screening.
* **QCDark** — Dreyer et al., arXiv:2306.14944. All-electron, Gaussian basis (PySCF).
* **EXCEED-DM** — Trickle, PRD 107, 035035 (2023), arXiv:2210.14917.
  * Reads QE/VASP wavefunctions; includes screening, anisotropy (daily modulation) and absorption.
  * Griffin et al., PRD 104, 095015 (2021), arXiv:2105.05253: all-electron effects matter for deposits ≳ 10 eV.
* **SOC in EXCEED-DM: Chen et al., PRD 106, 015024 (2022), arXiv:2202.11716** (ZrTe₅). **Closest template to our problem.**
  * QE PBE+SOC with the gap scissored to the experimental 23.5 meV.
  * A dense "mini-BZ" k-grid around Γ for the low-energy part.
* **DarkELF** — Knapen et al., PRD 105, 015014 (2022), arXiv:2104.12786. Takes Im(−1/ε); assumes an *isotropic* ELF.
* **Anisotropic response and directionality.**
  * Boyd et al., PRD 108, 015015 (2023), arXiv:2212.04505.
  * Coskuner, Mitridate, Olivares & Zurek, PRD 103, 016006 (2021), arXiv:1909.09170.
* **→ Pipeline decision:** our `kp_response` + `rates` path is DarkELF-like (ELF-based, screening included) but anisotropic and
  inversion-aware, and costs minutes. Use EXCEED-DM (Chen et al. protocol) as the full-wavefunction cross-check for the final
  candidates, especially for ω ≳ 1 eV where the k·p model does not apply.


### F5. Method leads from a quick search (2026-10-17; verify before relying on numbers)
* **Dielectric-dependent hybrid on r²SCAN ("DD-r²SCANh").** Reported ~7% mean gap error (vs 27% for the PBE-based DD hybrid), good
  on narrow-gap Ge and InAs where PBE gives a metal (press summary only; paper not yet read). Attractive for us: α = 1/ε∞ ≈ 1/20
  for SrSn₂As₂ → very little exact exchange, so close to r²SCAN cost; and our calibration shows plain r²SCAN fails on InAs/PbTe ordering.
* **TB-mBJ** recommended for gaps in a 59-material benchmark (SCM/BAND), HSE06 similar at higher cost; SOC sizable for Cu and heavier.
  In a 298-material 2D benchmark (arXiv:2105.12167) GLLB-SC and mTASK were closest to G0W0, mBJ close behind (≈ HSE06).
* **1T′-WTe₂:** only HSE06+SOC opened the gap; the meta-GGA MVS was proposed as a cheap alternative (arXiv:2406.12124).
* **ML gap corrections** (learned corrections of semilocal gaps, ML exchange functionals at near-semilocal cost; arXiv:2104.14351,
  2303.00682, 2403.17002): promising for screening, none validated for SOC-driven meV gaps.
* **→ Next for the calibration set:** add TB09 (queued), then DD-hybrid/HSE06 at key k only (ACE, coarse q) on the cheapest
  materials, and compare against the measured gaps before applying anything to SrSn₂As₂.

## Cross-cutting lessons

1. **One response function controls standard DM–electron physics:** the ELF,
   Im[−1/ε(q,ω)]. Compute it, at finite q, with the correct gap, and with sub-gap
   artifacts removed.
2. **The in-medium (screening) effect decides the dark-photon channels.** Metals lose,
   and Dirac or narrow-gap semiconductors with small κ win.
3. **The threshold must sit between the thermal floor and the DM energy budget.**
   E_g ≈ 10–100 meV is the sweet spot for keV–MeV scattering and 10–500 meV absorption.
   This requires mK–K operation and very low subgap density of states.
4. **Kinematic matching:** electron velocities ~v_DM (v_F ≈ 10⁻⁴–10⁻³ c), or bound-state
   momentum spread ~m_χ v.
5. **Anisotropy gives daily modulation**, the background-free discovery handle.
6. **Defects decide whether a material works in practice** (ZrTe₅ residual carriers,
   BLG subgap states, Si dark current). Defect thermodynamics belongs in the screening
   loop.
7. **DFT gap uncertainty near band inversion is large** (a factor of several between
   functionals). It needs calibration against measured gaps of sister compounds.
8. **Structure and doping before functionals** (2026-10-17): at a band inversion the experimental internal coordinates and
   lattice move the gap as much as the functional does, and real ASn₂Pn₂ crystals are p-type metals from Sn vacancies.

## SPLENDOR (arXiv:2507.17782, LANL+, Aug 2025): narrow-gap Eu5In2Sb6 with cryoHEMT charge readout (read in full 2026-10-29)
- **Target.**
  - Eu5In2Sb6 is an orthorhombic Pbam Zintl compound with ρ = 6.77 g/cm³ and ~0.8 g crystals.
  - Gap: transport 60 meV (activated R and AC Hall); photoresponse 10–100 meV; DFT (WIEN2k PBE, SOC, 4f open-core) 20 meV indirect /
    40 meV direct, scissored +40 meV to 60 meV indirect and ~80 meV direct.
  - M-EELS and FTIR show an onset near 600 meV. The authors attribute it to cleave roughness, so the gap is unresolved.
  - Mobility is 5–50 cm²/Vs. The detector runs at 10 mK, where the VRH-extrapolated dark rate is ~1e-7 Hz/g.
- **Readout.** A two-stage cryoHEMT (10 mK buffer, 4 K gain) at 20±7 e⁻ measured on Si; the expected path is 5→3→2 e⁻, then cCPT
  quantum readout at 0.1 e⁻.
- **Rate.**
  - Standard dielectric formula R ∝ σ̄e ∫ q² |F|² Im(−1/ε_L) η(v_min); light mediator F = (α m_e)²/q².
  - SHM: v0 220, v⊕ 235, vesc 550 km/s. χ(ω,q) comes from Wannier tight binding, RPA Lindhard with a Hilbert-transform speed-up and
    no local fields.
  - Anisotropy gives a 23–36% daily modulation between 30 keV and 3 MeV.
- **Yield.** ⟨n⟩ = ω/(3 E_g). P = δ_{n,1} for E_g ≤ ω < 2E_g, otherwise Gaussian with F = 0.15.
- **Fig. 9 (the headline curve).**
  - Ideal setting: light mediator, 1 g yr, no background, 100% efficiency, single-e⁻.
  - Reach starts at ~18 keV, which is exactly the kinematic floor 2E_g/v_max² for 60 meV. The minimum is ~8e-39 cm² near 100 keV.
- **Realistic scenarios (Fig. 13).** Amplifier noise dominates low n_e, so sub-MeV reach needs the day/night modulation LLR, and the
  relic target needs sub-e⁻ readout, 100 g yr and 1e-7 Hz/g.
- **For us.** The leftward reach comes from the 60 meV gap (10x below SrCd2Sb2's 0.63 eV). Our SrSn2As2 k.p+DFT model (45 meV) put in
  their Fig. 9 setting gives 13 keV and ~4e-39 at 100 keV, consistent with their curve (latex/figures/splendor_compare.png).

## Andersson et al. 2020 (arXiv:2001.08910): Si and Ge projected sensitivity (read in full 2026-10-29)
- **Method.**
  - QEdark crystal form factors (Essig et al. 2016). Q = 1 + floor((E−E_g)/ε), with Ge E_g 0.67 / ε 2.9 eV and Si 1.11 / 3.6 eV
    (same as ours).
  - SHM with v0 230, v⊕ 240, vesc 600 km/s. The statistic is a likelihood-ratio discovery test (Z = 3, 5).
- **Setups.**
  - Si CCD: 0.1 and 1 kg yr; dark current 5e-3 and 1e-7 e/pix/day; single-pixel efficiencies 1, 0.62, 0.48, ...
  - Si HV: 10 kg yr. Ge HV: 50 kg yr, with the charge-leakage background measured by SuperCDMS.
- **Result.**
  - Above ~10 MeV, Ge HV at 50 kg yr only matches Si CCD at 1 kg yr. Per kg yr, Ge is no better than Si.
  - Below 10 MeV, Ge HV is worse, because the leakage background dominates.
  - The mass range is 1–1000 MeV, so the sub-MeV edge is not covered.
- **Consistent with our ideal_reach_check:** Ge ≈ Si above ~1 MeV. Their Si CCD at 1 kg yr and low dark current, Z=3, bottoms out at
  ~3e-41 (heavy) / ~1e-40 (light). Our ideal 3-event Si gives ~5e-42 / ~3e-41, which fits once efficiency and the discovery-vs-3-event
  difference are accounted for.

## Mei et al. 2017 (arXiv:1708.06594): Ge with impurity ionization and internal (avalanche) amplification (read in full 2026-10-29)
- **Concept.**
  - A 4 K high-purity Ge detector with ~3e10 cm⁻³ impurities.
  - Recoil phonons ionize shallow B/Al/Ga/P impurities (~0.01 eV). Avalanche gain K ~ 1e3 at ~1e4 V/cm gives a 0.1 eV threshold,
    not the 0.67 eV band gap.
- **DM-electron treatment.**
  - The electron recoil is modelled with an effective-Z_eff atomic picture. There is no crystal form factor, no screening and no loss
    function.
  - Only DM-nucleon scattering is computed in detail ("we only present ... DM-nucleon"). Electron curves are converted from it with
    σ̄e = 4 μ_χe²/μ_χN² σ_p.
  - Claimed ~5e-46 cm² at 1 MeV (light mediator, 1 kg yr). Every band-structure Ge or Si calculation (Essig 2016, DarkELF, ours) gives
    ~1e-39 there, so this is about 1e6 more optimistic. It is a detector-concept paper, not a Ge material-response result.
- **Relevance.** Its low-mass reach comes from the 0.1 eV threshold (impurity levels plus gain): 2E_th/v² ≈ 30 keV. This is the same
  "lower threshold → lower mass" kinematics, not a property of Ge's 0.67 eV gap.
