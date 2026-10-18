# 02 — What makes a material sensitive to keV–MeV dark matter, and what to compute

This is the design brief for picking and engineering targets. It combines the
literature (`00_literature_notes.md`), the models (`01_light_dm_models.md`), our own
calculations (`03_calculations.md`, code in `src/dmtargets`) and the group's
candidate survey (`04_group_slides_review.md`).

---

## 0. The one equation to keep in mind

For spin-independent DM–electron scattering, everything the material contributes
enters through its loss function W(q,ω) = Im[−1/ε(q,ω)] and its density ρ_T:

R / kg = ρ_χ σ̄_e / (8π² α m_χ μ² ρ_T) ∫ dq q³ |F_DM(q)|² ∫_{E_th}^{½m_χv²} dω W(q,ω) η(ω/q + q/2m_χ).

For absorption of a dark photon of mass m, R/kg = ρ_χ κ² W(q→0, ω = m)/ρ_T.

From this, a sensitive target needs:
1. **Loss above threshold at the q, ω that the halo can reach** (kinematics).
2. **A threshold low enough to open the phase space, but well above the thermal floor**
   (gap).
3. **Little screening**: W ≈ Im ε/|ε|², so a large Re ε kills W.
4. **Few kilograms of "dead" mass**: the rate is per kg, so heavy spectator atoms dilute
   it.
5. **No events that look like signal**: thermal, defect, radioactive.

The criteria below follow from these. They are grouped as **gates** (pass/fail) and
**boosters** (continuous figures of merit to maximize).

---

## 1. Gates (a candidate must pass all of them)

### G1. Threshold in the useful window
* Scattering: m_χ,min = 2E_th/v_max². E_th of 100 meV gives 30 keV; 20 meV gives 6 keV;
  10 meV gives 3 keV.
* Absorption: m_A′,min = E_g.
* **Target window: E_g ≈ 10–100 meV** for the open freeze-in region (10 keV–1 MeV) and
  for dark-photon DM at 10–500 meV.
* 0.2–0.6 eV materials (SrCd₂Sb₂, PbS QDs) are the *near-term* step and cover the
  remaining 1–30 MeV windows.

### G2. Thermal floor — E_g / k_B T_op ≳ 125
Requiring fewer than about 1 thermally generated carrier per kg-yr (Shockley–Read–Hall
generation, τ = 1 ms, 1 kg) gives E_g/k_BT_max ≈ 118–135 over the whole range from 5 meV
to 1.1 eV. The value depends only logarithmically on effective masses and volume
(`figures/thermal_Tmax.png`).

| E_g | 10 meV | 20 meV | 50 meV | 100 meV | 200 meV | 0.41 eV | 1.12 eV |
|---|---|---|---|---|---|---|---|
| T_max | 0.96 K | 1.9 K | 4.6 K | 9.1 K | 18 K | 36 K | 97 K |

The same model gives 10⁻³–10⁻² e⁻/pix/day for a DAMIC-M pixel at 130 K. The measured
value is about 10⁻⁴–10⁻³, so the model is calibrated to within an order of magnitude.
**Consequence:** any target below about 50 meV is a dilution-refrigerator or ³He
detector. Readout must then be cryogenic (Skipper-CCD-like charge readout at 1 K is
unproven; TES/KID phonon sensors or SNSPD-like photon counters are natural).

### G3. Kinematic matching: v_F below the DM speed ("Cherenkov condition")
For interband transitions near a Dirac point or Kane band edge, v_min ≥ v_F.
**If the band velocity exceeds v_DM,max ≈ 2.6×10⁻³ c, near-threshold scattering is
kinematically forbidden.** We verified this numerically: zero rate for v_F = 4×10⁻³ c.
* This *excludes classic narrow-gap Kane semiconductors* (InSb, HgCdTe, InAs, with
  P ≈ 8–9 eV·Å, so v ≈ 4–5×10⁻³ c) as scattering targets, even though their gaps are
  small. They remain fine for absorption.
* Equivalent rule of thumb: with E = √(Δ² + v_F²k²), the band-edge mass is
  m* = E_g/(2v_F²). **v_F ≲ 10⁻³ c means m*/m_e ≳ E_g / 1 eV.** "Heavy" Dirac fermions
  relative to their gap are needed.
* The optimum is v_F ≈ (1–5)×10⁻⁴ c (§2, B1).
* **Layered (quasi-2D) Dirac systems partly evade the condition.** Only q_∥ costs
  kinematics, at the price of a q_∥²/q² factor. This is one reason the layered
  SrSn₂As₂ model performs well.

### G4. Fermi level in the gap; residual free carriers ≲ 10¹⁴ cm⁻³
* Free carriers screen. A residual electron density n with m* ≈ 0.05 and κ ≈ 30 gives
  a plasma frequency ω_p ≈ 10 meV × √(n/10¹⁷ cm⁻³). At 10¹⁷ cm⁻³ (as-grown ZrTe₅) the
  plasmon sits right in the signal region. Free-carrier (Drude) absorption is also a
  background for absorption searches.
* **Requirement:** n_free ≲ 10¹⁴–10¹⁵ cm⁻³ (ω_p ≲ 1 meV), with E_F mid-gap at T_op.
* This is a **defect-chemistry** requirement: native-defect formation energies, the
  Fermi-level pinning (charge-neutrality) level, and compensation by dopants.

### G5. Low subgap density of states
Urbach tails, disorder islands and dangling bonds put states inside the gap. They
lower the effective threshold, add dark counts, and trap signal charge.
* Bilayer graphene shows that the electrostatic and dielectric environment decides this
  (graphite vs Si gates).
* For bulk crystals the figure of merit is the Urbach energy E_U ≪ E_g, together with
  trap density and capture cross sections (DLTS, PL, photo-Hall).

### G6. Intrinsic radioactivity ≲ 10 mBq/kg (`dmtargets.radioactivity`)

| Source | Activity |
|---|---|
| ¹¹³Cd (all Cd compounds) | 0.7–1.2 Bq/kg |
| ¹¹⁵In (In compounds, incl. SPLENDOR's Eu₅In₂Sb₆) | 30–150 Bq/kg |
| ⁴⁰K (KNa₂Bi, CsK₂Sb, both high-throughput "winners") | ≈ 4–7 kBq/kg |
| ¹³⁸La (LaBr₂) | ≈ 400 Bq/kg |
| ¹⁴⁷Sm (Sm compounds) | ≈ 4×10⁴ Bq/kg |
| ¹⁷⁶Lu, ⁸⁷Rb, ¹⁸⁷Re | similarly bad |
| modern Pb | ²¹⁰Pb (needs ancient Pb) |
| Bi, Te, Eu, Hf | negligible |

**Sn, Sr, Ba, Ca, Mg, Zn, As, P, Sb, Se, Zr, Hg and Yb are clean.** This is a cheap
filter to run first.

### G7. Realizability
Thermodynamic stability (E_hull ≲ 25 meV/atom against *all* polymorphs, phonon
stability), plus a known or plausible growth route to mm–cm single crystals or thick
films. Air and moisture stability, toxicity (Hg, As, Tl) and cost also count.

---

## 2. Boosters (continuous figures of merit)

### B1. Dirac/band velocity near the optimum, v_F ≈ 1–5×10⁻⁴ c
Scan with gap 20 meV, light mediator (`figures/dirac_vF_kappa_scan.png`):
* The optimum v_F rises slowly with gap and mass: about 1.6×10⁻⁴ c at 10–100 keV,
  about 4×10⁻⁴ c at 1 MeV, and about 8×10⁻⁴ c for 200 meV gaps.
* Below the optimum, self-screening (α̃ = gα/κv_F > 1) and shrinking phase space
  reduce the rate. Above it, kinematics does.
* Tuning knobs: buckling or bilayer height in the Sn–Pn honeycomb (Inzani: buckling is
  linear in v_F), strain, and A-site size.

### B2. Small background dielectric constant κ = ε∞ (from the non-Dirac bands)
**Scattering reach degrades about as κ^1.7.** *(Refined 2026-10-17, T5: the exponent depends on mass and mediator, p ≈ 1.2–2 for light-mediator scattering, ≈2 heavy, ≈0.7 absorption.)* At 20 meV and 100 keV the reach goes from
1.0×10⁻⁴² (κ = 3) to 1.9×10⁻⁴² (10), 5.9×10⁻⁴² (30), 3.5×10⁻⁴¹ (100) and 2.5×10⁻⁴⁰ cm²
(300). This is the single largest swing among realistic parameters.
* ZrTe₅ (κ_xx ≈ 190–310) loses to an otherwise similar low-κ material for this reason: about 40× in our κ scan
  (κ 30 → 300 at 20 meV, 100 keV); the "≈100×" seen against the layered SrSn₂As₂ row also reflects that row's v_z → 0 assumption.
* There is a tension (Moss/Penn rule: small gaps go with large ε∞). The way out is a
  gap that is *topological or SOC-driven* rather than set by the average bonding gap,
  i.e. a few inverted bands near E_F on top of an otherwise wide-gap, low-polarizability
  host.
* **ε∞ must be computed early**, by DFPT with a hybrid-corrected gap. A PBE gap that is
  too small inflates ε∞.

### B3. Low mass density and few spectator electrons
The rate is per kg. At fixed W, R ∝ 1/ρ_T. Heavy SOC atoms (Bi, Pb, Te, Sn) are needed
to make the gap, but every gram of them dilutes the rate. **Prefer light A-site cations
and pnictogens (Mg/Ca over Ba, P/As over Sb/Bi) once the gap is set.** Typical spread:
BNQ-TTF at 1.6 g/cc vs Yb₃PbO at about 10 g/cc, a factor of 6 in rate at equal W.

### B4. Degeneracy g and its trade-off
Valley and cone multiplicity g raises Im ε (more channels) but also raises Re ε
(self-screening). For our layered SrSn₂As₂ model, going from g = 2 to 6 made the light-
mediator reach *worse* by 1.4–2× for m_χ ≲ 100 keV (and ~1.1× better above 1 MeV), while it improves the heavy mediator (larger q). It
is not a free win.

### B5. Direct gap with a strong dipole edge (absorption)
Dark-photon absorption ∝ W(0, m) = Im ε/|ε|². A direct gap with a large interband
momentum matrix element gives a sharp, strong onset. Van Hove singularities or flat
bands just above the gap give spectral peaks, i.e. *mass-selective* sensitivity, as in
the high-throughput study. Anisotropy does **not** produce modulation in absorption
(Geilhufe 2020).

### B6. Anisotropy, for directional and daily-modulation discovery
Large ratios between v_F,i and between κ_ii give O(10–50%) daily modulation
(ZrTe₅, BNQ-TTF, LiMoO₂, graphite). For a modulation amplitude A, a 3σ detection needs
N ≈ 9/A² events. Layered Sn pnictides (v_z/v_∥ ~ 10⁻²) are extreme, which is good for
directionality, and the crystals cleave along the layers, which helps orientation.

### B7. Tunability through a topological critical point
A continuous knob (alloy x, strain, gate field) that drives E_g through zero lets us
*dial* the threshold and calibrate. Examples: Na₃(Sb,Bi), Cd₃(As,P)₂, (Pb,Sn)Te,
Bi₁₋ₓSbₓ, SrSn₂(As,P)₂, (Ca,Sr,Ba)Sn₂As₂, Mg₃(Sb,Bi)₂, bilayer graphene. Near the
critical point the dispersion is Dirac-like and v_F is set by the hybridization, so
this is also a v_F knob.

### B8. Readout compatibility
* **Charge readout:** high mobility and long lifetime (μτ), low trap density, ohmic or
  blocking contacts, full depletion at cryogenic T. The binding energy of hydrogenic
  shallow dopants, E_I = 13.6 eV·(m*/m_e)/ε², must exceed k_BT_op so carriers freeze
  out.
* **Phonon readout:** high Debye temperature, long athermal phonon lifetimes, good
  acoustic match to TES/KID films.
* **Photon readout:** radiative recombination with high quantum yield (narrow-gap
  scintillation is hard, because Auger recombination dominates).

### B9. Bonus channels
* Polar optical phonons (large Born charges, high ω_LO) add sensitivity to nucleophilic
  and Migdal processes in the same crystal.
* Magnetic order (Eu²⁺ compounds) adds magnon and spin-dependent channels.

---

## 3. A figure of merit to rank candidates

FoM = η_sc + η_abs, kept only if gates G1–G7 pass, where

* η_sc = −∫_{3 keV}^{1 MeV} log₁₀ σ̄_e^reach(m) d log₁₀ m (light mediator), and
* η_abs = −∫_{10 meV}^{1 eV} log₁₀ κ^reach(m) d log₁₀ m.

Both reaches are computed from the material's own ELF, which is how Griffin+ 2025
built their η. T_op from G2 is reported alongside and is not folded in: a 1 K detector
and a 10 K detector are different experiments.

---

## 4. What to compute — a DFT/many-body checklist for each candidate

**Structure and stability**
1. Relax every relevant prototype (e.g. R-3m SrSn₂As₂-type *and* P-3m1
   CaAl₂Si₂-type), with vdW corrections for layered phases and SOC on.
2. Compute E_hull against competing phases and phonons (Γ and full BZ), using
   MatterSim/MLIP prescreening, then DFT.

**Gap ladder near band inversion**
3. Compute the gap at each level and report Z₂ and band character at each:
   PBE+SOC → r²SCAN+SOC → HSE06+SOC → dielectric-dependent hybrid (α = 1/ε∞) →
   G₀W₀@HSE (if feasible).
4. Calibrate the protocol on measured sisters:

   | Compound | Measured gap |
   |---|---|
   | Eu₅In₂Sb₆ | 60 meV |
   | SrCd₂Sb₂ | 0.63 eV |
   | SrCd₂As₂ | ≈ 0.2 eV |
   | BaCd₂As₂ | ≈ 0.4 eV |
   | ZrTe₅ | ≈ 20–25 meV |

5. Compute dE_g/dε (strain) and dE_g/dx (alloy, using SQS or CPA rather than VCA).
6. Estimate the zero-point and temperature renormalization of the gap (e–ph, or a
   frozen-phonon/Allen–Heine estimate). It is often tens of meV, which is comparable to
   the gap itself.

**Low-energy band parameters**
7. Wannierize (Wannier90) and extract:
   * the Dirac/band-edge velocity tensor v_F,ij, valence and conduction separately;
   * the cone/valley multiplicity g;
   * the linear-dispersion cutoff Λ (where |E − E_lin| > 10%);
   * effective masses;
   * band-edge orbital character.

**Dielectric response**
8. ε∞ tensor (ion-clamped DFPT with the corrected gap) and ε₀ (with phonons); Born
   charges Z*; ω_TO and ω_LO.
9. q → 0 loss function on a **dense Wannier-interpolated k-mesh** (smearing ≪ E_g; the
   tetrahedron method), masked below E_g, compared with FTIR once crystals exist. This
   gives the dark-photon absorption rate directly.
10. Finite-q loss function, RPA with local-field effects (GPAW, Yambo or BerkeleyGW), or
    the electron-wavefunction response (QEDark / EXCEED-DM) for non-standard operators
    and spin-dependent responses (arXiv:2510.25835). Use a q-grid that resolves
    q ≲ 2π/a (sub-keV), and keep the full q̂ dependence for daily modulation.

**Defects and doping**
11. Formation energies of native defects and likely impurities (HSE, finite-size
    corrected); position of the pinned E_F; which dopant compensates. This is G4.

**Thermal and practical**
12. n_i(T) from the computed DOS, T_op from G2, and the intrinsic radioactivity of the
    composition (G6).
13. Feed (9)–(10) to `src/dmtargets` (or DarkELF) to get η_sc and η_abs.

**Hand-offs to experiment**
* FTIR absorption edge and Urbach energy.
* Hall carrier density and mobility at 2–300 K.
* ARPES for v_F and band inversion.
* Low-T photoconductivity spectra to check for a subgap response.

---

## 5. Where the candidate families stand

| Family | G1 gap | G3 v_F | B2 κ | G4 defects | G6 activity | Notes |
|---|---|---|---|---|---|---|
| ***A*Sn₂Pn₂ (A = Ca, Sr, Ba; Pn = P, As, Sb)** | 20–200 meV (functional-dependent) | 3×10⁻⁴ (∥), quasi-2D | *unknown — compute* | unknown | clean | **Lead family.** Tunable by A and Pn alloying across the critical point. Layered: directional. |
| (Ca,Sr,Ba,Yb)Zn₂(Sb,Bi)₂, **Mg₃(Sb,Bi)₂** | tunable 0.5 eV → 0 | ? | moderate | p-type tendency | clean | Light, mature growth (thermoelectrics). Recommended addition. |
| SrCd₂Pn₂, *A*Cd₂As₂ | 0.1–0.6 eV | — | — | — | **~1 Bq/kg** | Calibration crystals; intermediate-gap near-term targets. |
| SrHg₂As₂ | ~0 (Dirac-like) | ? | ? | ? | clean | Cheap Dirac check. Hg handling. |
| ZrTe₅ / HfTe₅ | 20–35 meV | 0.5–3×10⁻³ (anisotropic) | **≈ 100–300 (bad)** | n ≈ 10¹⁷ (bad) | clean | Best-studied, but κ and defects hurt. |
| Na₃Bi / Na₃(Sb,Bi) | tunable | ~10⁻³ / 3×10⁻⁴ | ? | air-sensitive | clean | Composition-tunable Dirac. |
| (Pb,Sn)Te, (Pb,Sn)Se | tunable 0–0.3 eV | ~1.5×10⁻³ | ε∞ ≈ 30–40, ε₀ ≈ 400+ | well controlled | ²¹⁰Pb | Mature IR material; v_F at the edge of G3. |
| InSb, HgCdTe, InAs | 0.1–0.4 eV | **4–5×10⁻³ (fails G3)** | 12–16 | excellent | In: 120 Bq/kg | Absorption only. |
| Organic Dirac (BNQ-TTF) | ~10 meV (strained, assumed) | 1–2×10⁻⁴ | 6–19 | ? | clean | Best model reach and very light, but unproven gap and crystal size. |
| Bilayer graphene | 0–120 meV gated | 3×10⁻³ (in-plane) | hBN ~4 | ultraclean possible | clean | No mass (2D). A demonstrator, not a kg target. |
| Shallow-donor hosts (Ge:Sb, GaAs:Si, Si:P) | 6–45 meV | n/a (bound states) | 12–16 | mature | clean | **Most mature technology.** Mott density limits target mass per volume. |
| PbS QDs on CCDs | 0.7–1.5 eV (size) | — | — | traps | ²¹⁰Pb | Near-term integration. Thresholds still ≥ the 1–3 MeV regime. |
