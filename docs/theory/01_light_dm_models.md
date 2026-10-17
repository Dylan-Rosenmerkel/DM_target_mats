# 01 — Light dark matter (keV – GeV): the models I care about and what they ask of a target

*Scope:* the dark matter (DM) candidates in the **keV–1 GeV** range (scattering) and the
**meV–10 eV** range (absorption) that are well motivated **and** whose detection rate is
set by the electronic response of a solid. For each one I give:
* the Lagrangian,
* the observable,
* where it stands experimentally (late 2026),
* **which material property controls the rate.**

Conventions: natural units (ħ = c = 1). The halo is the Standard Halo Model (SHM) with
v₀ = 220 km/s, v_E = 232 km/s, v_esc = 544 km/s and ρ_χ = 0.3 GeV/cm³; some papers use
0.4, which rescales rates. The numerical values below come from `src/dmtargets` (see
`docs/theory/03_calculations.md`).

---

## 1. Why sub-GeV, and why electrons

* **Lee–Weinberg:** a thermal relic coupled through the weak force must have
  m_χ ≳ 2 GeV. Below that mass, DM with the observed abundance needs **new light
  mediators**, i.e. a *hidden sector* (Boehm & Fayet 2004; Pospelov, Ritz & Voloshin
  2008; Essig, Mardon & Volansky 2012).
* **Nuclear recoils fail at light masses.** The energy a DM particle can give a nucleus is
  E_NR ≈ 2μ²v²/m_N. For m_χ = 10 MeV on Si that is only about 8 meV (about 0.8 eV at 100 MeV), and it is quenched
  further. Electrons are light, so DM can transfer *all* of its kinetic energy to an
  electron while the lattice absorbs the momentum (Graham, Kaplan, Rajendran & Walters
  2012). The maximum electronic energy deposit is

  ω_max = ½ m_χ v_max²,  v_max = v_E + v_esc ≈ 776 km/s = 2.59×10⁻³ c.

* **Absorption.** A bosonic DM particle of mass m deposits its whole rest energy, ω = m,
  with momentum q = m v ≈ 10⁻³ ω. The target behaves as a *photodetector* at the
  frequency ω = m.

### Energy budget vs. threshold (computed, `s1_kin_thermal.py`)

| Threshold E_th | Example target | Lightest DM that scatters | Lightest DM absorbed |
|---|---|---|---|
| ≈4.8 eV (E_g + ε_eh = 1.1 + 3.6–3.8 eV: 2e⁻ threshold in Si; 3.6 eV is the mean energy per pair) | Si CCD, 2-electron analysis | ≈1.4 MeV | 3.6 eV |
| 1.12 eV | Si band gap | 334 keV | 1.12 eV |
| 0.67 eV | Ge | 200 keV | 0.67 eV |
| 0.41 eV | PbS (bulk, 300 K; 0.29 eV at 4 K → 87 keV) | 122 keV | 0.41 eV |
| 70 meV | SrSn₂As₂ (HSE06+SOC, Inzani 2021), BLG gated | 21 keV | 70 meV |
| 20 meV | ZrTe₅, SrSn₂Sb₂ (r²SCAN) | 6 keV | 20 meV |
| 10 meV | Ge:Sb donor, BNQ-TTF (strained) | 3 keV | 10 meV |
| 1 meV | Al superconductor (2Δ_Al ≈ 0.36 meV) | 0.3 keV | 1 meV |

**Every factor of 10 in threshold buys a factor of 10 in the lightest reachable mass.**
The cosmological floor for thermal-like DM is a few keV (warm DM / Lyman-α), so the
useful region ends at thresholds of order meV.

Momentum scales: q ~ m_χ v₀ is 0.73 keV for m_χ = 1 MeV and 7 eV for 10 keV. Compare
the atomic scale 1/a₀ = αm_e = 3.7 keV and typical Brillouin-zone (BZ) sizes 2π/a of
1–3 keV. **Sub-MeV DM probes the long-wavelength (q ≪ 2π/a) electronic response**
(the optical and near-optical limit), which is why low-energy band structure (Dirac
cones, band edges, dopant levels) controls everything.

---

## 2. Benchmark A — Fermion or scalar DM through a **kinetically mixed dark photon** *(primary benchmark)*

L ⊃ −(ε/2) F_μν F′^μν + ½ m_A′² A′² + g_D A′_μ J^μ_χ  (α_D = g_D²/4π)

DM–electron scattering is described by a reference cross section and a form factor:

σ̄_e = 16π μ_χe² α α_D ε² / [(αm_e)² + m_A′²]²,
F_DM(q) = [(αm_e)² + m_A′²] / (q² + m_A′²).

* **Heavy mediator** (m_A′ ≫ αm_e): F_DM = 1. This is the **thermal freeze-out**
  benchmark. Because the CMB excludes s-wave annihilation into SM particles for
  m_χ ≲ 10 GeV, the viable versions are:
  * complex scalar DM (p-wave annihilation),
  * Majorana fermion (p-wave),
  * pseudo-Dirac / inelastic DM with mass splitting δ,
  * asymmetric DM.

  DAMIC-M (2025) excludes the complex-scalar freeze-out line for 2.9–21.5 MeV. With
  other bounds included, only a window near 25 MeV is left open. Majorana and inelastic
  lines sit at smaller σ̄_e and remain open over much of the range.
* **Ultralight mediator** (m_A′ ≪ keV): F_DM = (αm_e/q)². This is the **freeze-in**
  benchmark: DM is never in equilibrium and is produced by SM²→χχ̄ (and plasmon decay),
  which predicts a definite σ̄_e(m_χ). DAMIC-M excluded freeze-in for 3.5–490 MeV.
  SENSEI, SuperCDMS-HVeV, XENON and PandaX cover pieces of the band above about 1 MeV.

**The open frontier for this benchmark is m_χ ≲ 1–3 MeV.** Accounting for plasmon-decay
production (Dvorkin, Lin & Schutz 2019; 2021), the freeze-in line continues down to
about 10 keV, where warm-DM limits take over. Reaching it requires E_th ≲ 0.1–0.01 eV.

**What the material controls.** In-medium screening enters through the loss function
(Hochberg+ 2021; Knapen+ 2021):

R = (ρ_χ σ̄_e)/(m_χ ρ_T μ² 8π²α) ∫dq q³ |F_DM(q)|² ∫dω W(q,ω) η(v_min),
with W = Im[−1/ε(q,ω)] and v_min = ω/q + q/2m_χ.

* For the **light mediator**, |F_DM|² ∝ q⁻⁴ overcompensates the q³ phase space (net q⁻¹, so small q dominates). The rate is
  dominated by the **smallest q and ω allowed**, i.e. by the response just above the
  gap at q ≈ ω/v.
* Screening is essential. In a metal or superconductor, Re ε ~ k_TF²/q² is huge at
  small q, so W is tiny: the dark photon acquires an in-medium mass. **Semimetals,
  Dirac materials and narrow-gap semiconductors do not screen** (Π_L ∝ q², from the Ward
  identity; Hochberg+ 2018).
* A **small background ε∞** is favoured (W ≈ Im ε/|ε|²).

This is **my primary benchmark**. It is the most predictive (definite cosmological
targets), it is directly what Skipper CCDs measure, and it is where narrow-gap
materials beat every other technology.

---

## 3. Benchmark B — **Dark-photon dark matter** (absorption) *(co-primary)*

The same kinetic mixing, but the A′ *is* the DM. It is produced by misalignment, or more
robustly by inflationary fluctuations of a massive vector (Graham, Mardon & Rajendran
2016), with m_A′ anywhere from 10⁻²⁰ eV upward.

The rate per target mass is

R = (ρ_χ/ρ_T) κ² Im[−1/ε(ω = m_A′, q ≈ 0)].

(Here κ is the kinetic mixing; the literature uses ε or κ.) In-medium effects are
automatic: κ²_eff = κ²/|ε|².

* The material property is the **optical loss function at ω = m_A′**. It can be
  measured directly with FTIR or ellipsometry, so calibration is possible.
* For m_A′ below the gap, the only absorption channels are phonons (polar optical,
  multiphonon), free carriers and defects, all of which are backgrounds or other
  physics. **The gap sets the lowest mass at which the electronic channel is
  available.**
* The window from 10 meV to 1 eV is bounded mostly by stellar cooling (Sun, RG, HB) at
  κ ~ 10⁻¹²–10⁻¹⁴, so there is a lot of open space below. Our Dirac benchmark reaches
  κ ≈ 10⁻¹⁵ in 1 kg-yr (see `03_calculations.md`).
* Daily modulation is absent for unpolarized DM (Geilhufe+ 2020), so the background
  model must be good.
* A complementary readout is **conversion at dielectric interfaces** followed by a
  single-photon counter (the DPHaSE powder haloscope, Koppell+ 2025). The material
  figure of merit there is interface area times (Δε)², with low optical loss.

---

## 4. Benchmark C — **Axion-like particle (ALP) DM coupled to electrons**

L ⊃ (g_aee/2m_e) ∂_μa ē γ^μ γ⁵ e. Absorption proceeds through the axioelectric effect,

R = (ρ_χ/ρ_T)(3m_a²/4m_e²)(g_aee²/e²) Im ε(m_a).

There is **no in-medium suppression**, because the pseudoscalar does not mix with the
photon. The rate is ∝ Im ε (equivalently ∝ σ₁), not Im(−1/ε). Large conductivity and
large electron phase space win, so superconductors and metals do better than Dirac
materials here. Red-giant and white-dwarf cooling bound g_aee ≲ 10⁻¹³. ALPs mainly test
that the materials framework is complete. They are not a design driver for us.

---

## 5. Benchmark D — **Electric / magnetic dipole DM** *(JHU-flavoured secondary)*

L = −(i/2) χ̄ σ^{μν}(μ_χ + d_χ γ⁵) χ F_μν (Graham, Kaplan, Rajendran, Walters 2012).

* Dipoles arise at one loop from heavy charged states, d_χ ~ e g²/(8π² M). They are
  natural for **asymmetric DM**, which carries a conserved charge.
* A small coupling g can push the dipole scale up to about 10³ TeV, while
  δm_χ ~ g² M/16π² stays small.
* EDM scattering has |F_DM|² ∝ 1/q² (photon propagator times the q of the dipole
  vertex), between the heavy- and light-mediator cases. MDM is suppressed by a further
  v² factor, about α² in the bound-electron picture.
* EDM is mediated by the photon, so in-medium screening applies just as for the dark
  photon. The material ranking is the same as Benchmark A, with somewhat more weight at
  larger q.
* Low binding energy helps twice: kinematics, and the form factor at q_min. Annual
  modulation is ≈ 6% (Graham+ 2012).

---

## 6. Benchmark E — **Millicharged DM / ultralight-mediator DM**

A particle with charge Q e behaves exactly like Benchmark A with m_A′ → 0 and
σ̄_e ∝ Q². Constraints: SN1987A, RG/WD/HB cooling at small masses, CMB and BBN
(N_eff). Freeze-in production fixes Q(m_χ). A fraction f_χ ≲ 0.4% of DM can also be
strongly interacting and thermalized in the Earth. That gives a **slow, terrestrial
population with T ≈ 300 K (k_BT ≈ 26 meV; mean kinetic energy 3k_BT/2 ≈ 39 meV)** that only targets with
≲ 100 meV thresholds can see (see Das+ 2024 and references there).

---

## 7. Benchmark F — **Nucleophilic / hadrophilic scalar mediators** (phonons, Migdal)

These are for completeness: they are outside an electronic-excitation program but in
the same materials toolbox.
* For m_χ ≲ 10 MeV, nuclear couplings excite **single optical phonons** (in polar
  crystals) or **multiphonons**.
* The material response is the phonon dynamic structure factor: Born effective charges
  Z*, the ω_LO–ω_TO splitting, ε∞ and ε₀, and Debye–Waller factors.
* The **Migdal effect** turns a nuclear recoil into an electronic excitation, with a rate
  ∝ the same ELF (Knapen, Kozaczuk & Lin 2021).

A target with a small gap *and* strongly polar optical phonons (large Z*, high ω_LO)
covers both electron- and nucleon-coupled DM in the same crystal. That is a useful
tie-breaker when choosing between candidates.

---

## 8. Model × material property map

| Model | Channel | Rate ∝ | Material properties that matter |
|---|---|---|---|
| A: DP mediator (light) | e⁻ scattering | ∫ W(q≈ω/v, ω) near threshold | small E_g; **v_F ~ 10⁻⁴–10⁻³ c**; small ε∞; no free carriers; low ρ_T; anisotropy (modulation) |
| A: DP mediator (heavy) | e⁻ scattering | ∫ q³ W(q,ω) up to ω_max | E_g ≲ ω_max; many states at q ~ keV; plasmon structure; low ρ_T |
| B: DP DM | absorption | W(0, ω = m) | E_g < m; strong direct-gap optical absorption onset (JDOS × dipole); small ε∞ |
| C: ALP DM | absorption | Im ε(0, m) | large σ₁; (superconductors and metals win) |
| D: dipole DM | e⁻ scattering | ∫ q W / q-weighted | as A, intermediate q |
| E: millicharge / terrestrial | e⁻ scattering | as A light, with low v | E_g ≲ 30–100 meV |
| F: nuclear scalar | phonon / Migdal | phonon S(q,ω); ELF | polar optical phonons, light ions, Z*, ε∞/ε₀ |

---

## 9. My ranking for this project

1. **A (light dark photon, freeze-in), 10 keV–1 MeV**: the cleanest theory target that
   is not yet tested. It needs exactly the 10–100 meV gap materials that the pnictide,
   Dirac and alloy route gives.
2. **B (dark-photon DM), 10 meV–1 eV**: the same crystals and the same loss-function
   calculations. The DFT can be checked against FTIR, which makes it the fastest route
   to a calibrated sensitivity estimate.
3. **A (heavy, freeze-out windows) and D (dipole), 1–30 MeV**: reachable with
   intermediate gaps (0.2–0.6 eV), e.g. SrCd₂Sb₂ (0.63 eV) and PbS QDs integrated on
   CCDs. This is the near-term deliverable for the JHU CCD program.
4. **E (terrestrial thermalized)**: a free by-product of any ≲ 50 meV detector.

---

## Key references
* Essig, Mardon, Volansky, PRD 85, 076007 (2012): sub-GeV direct detection via electrons.
* Essig et al., JHEP 05 (2016) 046: semiconductor targets; σ̄_e and F_DM conventions.
* Graham, Kaplan, Rajendran, Walters, Phys. Dark Univ. 1, 32 (2012): dipole DM, semiconductors (in `docs/`).
* Hochberg et al., PRD 97, 015004 (2018): Dirac materials (in `docs/`).
* Hochberg et al., PRL 127, 151802 (2021); Knapen, Kozaczuk, Lin, PRD 104, 015031 (2021): ELF formalism.
* Graham, Mardon, Rajendran, PRD 93, 103520 (2016): vector DM from inflation.
* Dvorkin, Lin, Schutz, PRD 99, 115009 (2019): freeze-in via plasmon decay; warm-DM limits.
* DAMIC-M, arXiv:2503.14617 (2025): hidden-sector benchmarks (in `docs/`).
* Geilhufe, Kahlhoefer, Winkler, PRD 101, 055005 (2020): anisotropic Dirac; absorption modulation (in `docs/`).
* Koppell et al., arXiv:2506.00115 (2025): DPHaSE dielectric powder haloscope (in `docs/`).
