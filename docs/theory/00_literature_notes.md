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
  * SrSn₂Sb₂ and SrSn₂As₂: r²SCAN gaps of about 20–30 meV.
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
predicted gaps: r²SCAN gives 20–30 meV, HSE gives 70–200 meV. A *measured* gap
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
