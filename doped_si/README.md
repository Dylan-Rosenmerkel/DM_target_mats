# `doped_si/`: doped silicon as a low-threshold DM target (the dopant is the target)

_Notes, 2026-11-03. Separate topic from `millicharge/`._

**Paper:** P. Du, D. Egaña-Ugrinovic, R. Essig & M. Sholapurkar, *Doped Semiconductor Devices for sub-MeV Dark Matter Detection*,
arXiv:2212.04504, PRD 109, 055009 (2024). Read in full (text in the session scratchpad).

## What the paper proposes

- **Shallow dopants as hydrogen atoms.** A shallow donor (P, As, Sb) or acceptor (B) in Si binds its extra carrier in a
  hydrogen-like state. The binding is scaled down by the effective mass and the dielectric constant (m* ≈ 0.3 m_e, ε ≈ 11.7):
  - E_I = 13.6 eV × (m*/m_e)/ε² ≈ 10–100 meV (Si:P measured 45 meV);
  - Bohr radius a* ≈ 2.5 nm.
- **Low threshold.** Ionizing the dopant, by promoting its electron to the conduction band, needs only E_I ≈ 45 meV instead of the
  1.1 eV gap. Below E_I, bound–bound and impurity-band transitions also respond. The DM target is the dopant electrons, not the
  silicon valence band.
- **Response.**
  - They build the loss function of Si:P from a hydrogenic effective-mass model plus measured optical data (n_D = 1.8×10¹⁸ and
    3.4×10¹⁷ cm⁻³).
  - Benchmark: Si:P, n_D = 10¹⁸ cm⁻³, E_I = 45 meV, m* = 0.3 m_e.
  - n_D is chosen to maximise the number of target electrons while staying below the Mott–Anderson metal–insulator transition
    (MIT) at n_c ≈ 3×10¹⁸ cm⁻³ for uncompensated Si:P.
- **Reach.**
  - Light-mediator DM–electron scattering and dark-photon absorption.
  - 100 g·day with zero dark counts covers the whole unconstrained sub-MeV freeze-in region.
  - 1 g·day with SENSEI-like dark counts (450 per g·day) already tests unconstrained cross-sections.
- **Device concept: a "doped Skipper-CCD".**
  - **Collect electrons, not holes:** the bulk is heavily n-doped, and the device must collect electrons from ionized donors.
    Current SENSEI/DAMIC CCDs collect holes, and their bulk doping is only ~10¹¹ cm⁻³.
  - **Block hopping conduction:** add an undoped blocking layer between the doped absorber and the readout, the
    Blocked-Impurity-Band (BIB) principle from infrared detectors (~80% quantum efficiency at ~1 V).
  - **Cold operation:** keep the dopants neutral by running cold. Thermal emission ⟨σv⟩ N_c e^(−E_I/kT), with
    ⟨σv⟩ ≈ 7×10⁻⁶ cm³/s for Si:P, gives 1 e⁻/kg/yr at **T ≈ 5 K**.
  - **Metal gates:** conventional CCDs stop working below ~70 K because the polysilicon gates freeze out. Use metal gates instead,
    as in MOS devices.
  - **Remaining dark counts:** leakage through the blocking layer, trap release, and hopping (exponentially suppressed at lower
    n_D).

## Your question: heavily doped Si and low temperature, and can it be "overdoped"?

**The direction is opposite to what one might hope: doping does not let silicon run colder, it forces it to.** The dopant level is
a small "gap", and like any small gap it is thermally emptied unless the device is cold. The table uses the paper's detailed-balance
rate with N_c = 2.8×10¹⁹ (T/300)^{3/2} cm⁻³.

| Target | Threshold | Lightest DM mass (2E/v²_max) | T for 1 e⁻/kg/yr thermal |
|---|---|---|---|
| Si (gap) | 1.12 eV | 316 keV | ~100–150 K (Skipper-CCD regime) |
| Si:P / Si:B, 10¹⁸ cm⁻³ | 45 meV | **13 keV** | **5.7 K** (paper: 5 K) |
| Si:As | 54 meV | 15 keV | 6.9 K |
| Si:Bi | 71 meV | 20 keV | 9 K |
| Si:In (deeper acceptor) | 156 meV | 44 keV | ~20 K |
| Ge:Ga, 10¹⁶ cm⁻³ | 11 meV | 3 keV | 1.5 K |
| Si:Te, hyperdoped 10²⁰ (deep donor) | ~0.20 eV | 57 keV | ~25 K |
| Si:S / Si:Se, hyperdoped 10²⁰ | ~0.31–0.32 eV | ~90 keV | ~40 K |

These are order-of-magnitude temperatures. The deep-level lines assume a capture ⟨σv⟩ ~ 10⁻⁸ cm³/s, and the true values vary by
orders of magnitude.

**"Overdoping" past the MIT gives a metal, not a better target.**
- **Why:** above n_c (≈3.7×10¹⁸ cm⁻³ for Si:P, ≈4×10¹⁸ for Si:B) the dopant wavefunctions overlap (a* n_c^{1/3} ≈ 0.26). The
  impurity band merges with the conduction band and becomes metallic, so there is no threshold at all.
- **Consequence:** degenerately doped Si does conduct at millikelvin temperatures, which is why it is used for contacts, electrodes
  and cryogenic CMOS. As a charge-detection target it has no gap, its "dark current" is the Fermi sea, and it can't count single
  electrons.
- **Sweet spot:** just below the MIT (~10¹⁸ cm⁻³), cold.
- **Hopping:** close to the MIT, hopping conduction between neutral dopants grows quickly. That is what the BIB blocking layer has
  to stop, and why the paper says the optimal n_D must be measured.

**"Oversaturated" Si: hyperdoping beyond solubility.**
- **Making it:** ion implantation followed by nanosecond pulsed-laser melting traps chalcogens (S, Se, Te) or Ti at
  10²⁰–10²¹ cm⁻³ (0.1–1 at.%), far above equilibrium solubility.
- **What it does:** these are deep donors (~0.2–0.3 eV). At such densities they form an intermediate band and push an insulator→metal
  transition near ~10²⁰ cm⁻³ (S: a few 10²⁰). This is the physics of "black silicon" sub-gap infrared absorbers.
- **For DM:** it is a real **middle ground**. A threshold of ~0.2–0.3 eV gives a kinematic floor of ~60–90 keV, between Si's
  316 keV and shallow dopants' 13 keV. The operating temperature is ~25–40 K instead of 5 K: still below the 70 K CCD
  polysilicon-gate limit, but within reach of cryocoolers, not dilution refrigerators.
- **Caveats:**
  - laser-hyperdoped layers are only ~100 nm–1 µm thick, so the target mass is tiny;
  - the material is defect-rich (traps, dark counts);
  - its electrical uniformity is poor.

## How this connects to our pipeline

1. **Same formalism.** A doped target is described by a loss function W(q, ω) = Im[−1/ε]. Du et al. build it from the hydrogenic
   model plus optical data, with Si's lattice dielectric response as background. Packaged as a dmtargets `mrp.h5`, it plugs
   directly into:
   - the CCDarkSens `elf` backend (DM–electron scattering, light and heavy mediator);
   - the ideal-detector reach (SPLENDOR-style comparison).

   The pieces to add are a `from_hydrogenic_dopant(n_D, E_I, m*, ε, optical_data)` adapter in `dmtargets.material_response` and a
   yield model. For a single ionized dopant, P(n_e = 1) = 1 below 2E_I, and electron multiplication is negligible at these
   energies.
2. **Compared with our intrinsic narrow-gap candidate SrSn₂Sb₂ (32 meV):**
   - SrSn₂Sb₂'s target density is ~10²³ valence electrons/cm³, against 10¹⁸ dopant electrons. The response at the threshold is far
     larger, with no hopping or blocking-layer problem.
   - It needs similar temperatures (32 meV gives ~4–5 K for the same dark rate) and has no mature device technology. Doped Si, by
     contrast, inherits the decades-old BIB and Si process technology.
3. **Suggested next step (cheap):** build the Si:P (10¹⁸) response from the hydrogenic model, run the same ideal-detector and CCD
   analyses, and put doped Si, SrSn₂Sb₂, SrSn₂As₂ and Eu₅In₂Sb₆ on one plot. The temperature column above should go
   into the report as the operating-cost axis.

## References
- Du, Egaña-Ugrinovic, Essig & Sholapurkar, arXiv:2212.04504, PRD 109, 055009 (2024).
- BIB detectors: Petroff & Stapelbroek, US patent 4,568,960 (1986).
- BIB dark-current model: arXiv:2507.14923 (2025).
- Si:P metal–insulator transition: Mott–Anderson, n_c ≈ 3.7×10¹⁸ cm⁻³.
- Hyperdoped Si: S- and Se-hyperdoped insulator-to-metal transitions (Winkler et al., PRL 106, 178701 (2011); Ertekin et al.).

## Follow-up (2026-11-03): heavy doping, operating temperature and carrier mobility

**What sets the operating temperature: the threshold, not the mobility.**
- To keep thermal ionization below ~1 e⁻/kg/yr, the dopant threshold must be about 90 kT. This ratio is the same one that puts Si's
  1.1 eV gap at ~130 K.
- So the threshold and the operating temperature scale together: E_th ≈ 90 kT gives m_min ≈ 180 kT/v²_max.
  - At 130 K: E_th ≈ 1 eV and m_min ≈ 300 keV. That is Si's own gap, so doping gains nothing at CCD temperatures.
  - At 70 K: ≈ 0.55 eV, a mid-gap deep level that destroys carrier lifetime.
  - At 5 K: ≈ 45 meV and 13 keV (Si:P).
- There is no doping that gives a low threshold *and* runs at Skipper-CCD temperatures.

**Mobility at the doped-detector operating point (T ≈ 5 K, dopants neutral).**
- Phonon scattering is frozen out, so a liberated electron scatters mainly off the *neutral* dopants. The Erginsoy rate gives
  μ_N = e/(20 ħ a* N_D), with a* ≈ 2.4 nm, independent of T.

| N_D (cm⁻³) | μ (cm²/V·s) at ~5 K | Compared with a Skipper-CCD at 130 K (μ_h ≈ 3000, μ_e ≈ 11 000) |
|---|---|---|
| 10¹⁶ | ~32 000 | higher |
| **10¹⁷** | **~3 200** | **≈ CCD hole mobility** |
| 3×10¹⁷ | ~1 100 | 3× lower |
| 10¹⁸ (Du et al. benchmark) | ~320 | ~10× lower |

- **So yes:** at N_D ≈ 10¹⁷ cm⁻³ the mobility matches a Skipper-CCD's.
- **Cost:** that is 10× fewer target electrons than the 10¹⁸ benchmark, but hopping conduction is exponentially weaker, so the
  dark current falls.
- **The real limits on mobility are not temperature:**
  1. *Compensation.* Opposite-type impurities N_A leave N_A ionized donors. At 5 K, ionized-impurity scattering is strong
     (μ_I ∝ T^{3/2}/N_I): N_A ~ 10¹⁵ cm⁻³ gives μ ~ 300 cm²/V·s. Compensation must be ≲ 10¹⁴ cm⁻³.
  2. *Field.* At 5 K a liberated electron reaches 45 meV in a modest field and impact-ionizes neutral donors. Impurity breakdown in
     Si:P at liquid-helium temperatures happens at only ~10–100 V/cm, against ~100–1000 V/cm across a CCD. Either the field is
     kept low (with slower collection; diffusion is also tiny, D ≈ 0.16 cm²/s against 34 at 130 K, so charge clouds stay compact),
     or the avalanche is used as **gain**. The latter is the Solid-State Photomultiplier (Si:As impurity-band avalanche, Petroff
     et al. 1987), which counts single infrared photons at ~7 K and is a possible single-electron readout for a doped target.
- **Gates:** polysilicon gates and the buried channel freeze out below ~70 K, so a cold doped CCD needs metal gates (Du et al.) or
  a degenerately doped (above the MIT, metallic) gate and channel stack. *That* is where "over-doped" silicon helps: as the
  electrodes, not the target.

## Hydrogenic Si:P response builder and back-of-envelope reach (2026-11-03)

**Response builder:** `doped_si/hydrogenic.py` implements `elf_hydrogenic` and `build_package`, Du et al.'s Eq. 12 packaged as a
dmtargets `mrp.h5`.
- **Validation at q → 0:** within 0.86–1.07 of Du et al.'s Mermin fit to Si:P optical data (n_D = 1.8×10¹⁸) for 50–200 meV, and
  0.72 at 300 meV.
- **Caveat on the parameters:** they are not self-consistently hydrogenic. a* = 23 a₀ with m* = 0.3 implies an 86 meV binding,
  against the 45 meV used, so the continuum oscillator strength is 0.30 instead of hydrogen's 0.435. The local-field factor 2.2 is
  tuned to the optical data, so the q → 0 normalisation is right, but the finite-q shape is model-dependent.

**Reach:** `doped_si/estimate_reach.py` → `results/reach.{json,png}`.
- **Method:**
  - target = dopant electrons plus the Si valence band;
  - CCDarkSens `elf` backend;
  - one electron per dopant ionization;
  - counting statistics (90% CL);
  - CCDarkSens standard halo.
- **Light mediator** (σ̄_e, cm²):

| Exposure, dark counts | Lightest m_χ | 30 keV | 100 keV | 1 MeV | Below the freeze-in line |
|---|---|---|---|---|---|
| 1 g·day, 450 DC/g·day (SENSEI@MINOS level) | 16 keV | 4e-36 | 4e-36 | 2e-34 | no |
| 100 g·day, 0 DC | 16 keV | 3e-39 | 3e-39 | 1.5e-37 | 38 keV–320 MeV |
| 1 kg·yr, 0 DC | 16 keV | 9e-43 | 9e-43 | 4e-41 | 16 keV–1 GeV |
| 1 kg·yr, 0 DC, n_D = 10¹⁷ | 16 keV | 9e-42 | 9e-42 | 3e-40 | 16 keV–1 GeV |
| 1 kg·yr, undoped Si | 366 keV | – | – | 2e-39 | 0.64 MeV–1 GeV |

- **Agreement with the paper:** this reproduces Du et al.'s statements. 100 g·day covers the unconstrained sub-MeV freeze-in
  region, and 1 g·day at SENSEI's dark-count level tests new cross-sections without reaching freeze-in.
- **Heavy mediator:** the dopant channel is weak, ~10⁻³²–10⁻³⁶ at 30–300 keV for 1 kg·yr. The dopant form factor falls off at
  q ≳ 1/a*, and heavy-mediator scattering needs large q.
- **This is not a new result:** it reproduces the published estimate with our tools, adds the n_D = 10¹⁷ (CCD-like mobility)
  case, and puts it in the CCDarkSens halo convention.
