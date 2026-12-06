# Non-standard DM / BSM signals for a Si Skipper-CCD experiment (DAMIC-M, SENSEI, Oscura)

Literature survey, compiled 2026-12-06. Goal: list models that a Si Skipper-CCD experiment could test but that are
**not** part of the standard DAMIC-M/SENSEI analysis set. That standard set is DM-e⁻ scattering via heavy or light
mediator, hidden-photon DM absorption, ALP absorption, Migdal, millicharged particles, and WIMP-nucleon scattering.

**How this was checked.** Formulas were copied from the arXiv HTML (LaTeXML) versions, with the paper's own equation
numbers ("Eq. (n) of arXiv:XXXX"). Journal references come from the arXiv `journal_ref` field. INSPIRE could not be
reached from this session (network block), so a reference marked *[journal not listed on arXiv]* may still be published.

**Markers.**
- **[UNVERIFIED]**: I could not confirm the claim from a primary source.
- **[OUR NOTE]**: my own reduction or derivation. It is not taken from the cited paper and must be checked before use.

## 0. Common framework: what "expressible through the loss function" means

The reference formula is the dielectric (energy-loss-function, ELF) rate of Hochberg, Kahn, Kurinsky, Lehmann, Yu
(arXiv:2101.08263, PRL 127, 151802). Eq. (1) there:

    Γ(v_χ) = ∫ d³q/(2π)³ |V(q)|² [ 2 (q²/e²) Im( −1/ε(q, ω_q) ) ],   with  ω_q = q·v_χ − q²/(2m_χ)

Eq. (2) there defines the loss function:

    W(q,ω) ≡ Im(−1/ε(q,ω)) = Im ε(q,ω) / |ε(q,ω)|²

The formula assumes (i) the interaction Hamiltonian is H_int = Σ_i V(r_χ − r_i), so V depends only on electron
positions (no spin, no momentum), and (ii) perturbation theory holds. Any model that reduces to a *density* coupling
is therefore "ELF-ready". Only two things change from model to model:
1. the potential |V(q,ω)|²;
2. the kinematic line or region in the (q, ω) plane that the incoming particle can reach.

Catena & Spaldin (arXiv:2402.06817) generalize this to every NR-EFT operator using generalized susceptibilities
χ_{j_α j_β}. Their Eq. (62):

    1/ε_r(q,ω) = 1 − (4πα/q²) χ_{n0† n0}(q,ω)

Their result for non-spin-polarised, nearly isotropic targets such as Si: only χ_{n0n0}, χ_{jM jM} (paramagnetic
current) and Δχ_{jM n0} receive in-medium (screening) corrections. The spin-current responses χ_{j5 j5} are
**unscreened**. For factorised spin wavefunctions they reduce to Tr(σ·σ) × the *unscreened* density response
(Eq. (140) there). In practice:
- spin couplings need **Im ε**, not Im(−1/ε);
- paramagnetic-current couplings need, in addition, a *transverse* current response.

Kramers-Kronig relations put a material-independent upper bound on these rates: Catena & Iglicki (arXiv:2501.18261)
for scattering, Backes, Catena, Krämer (arXiv:2512.03801) for solar dark-photon absorption.

Below, each model is classed as:
- **ELF** – rate = Hochberg Eq. (1) with a model-specific V and kinematics;
- **ELF+Imε** – also needs the unscreened response Im ε (spin couplings);
- **beyond** – needs response functions that are not in ε(q,ω).

## 1. Baseline: what Skipper-CCD collaborations have already published (establishes "not typically considered")

### DAMIC-M

| arXiv | Journal | What it covers |
|---|---|---|
| 2302.02372 | PRL 130, 171003 (2023) | First DAMIC-M DM-e⁻ limits: 85.23 g·d, heavy and ultralight mediator, 0.53–1000 MeV. |
| 2307.07251 | PRL 132, 101006 (2024) | Daily modulation, 0.53–2.7 MeV DM, dark-photon mediator (Earth-shielding modulation). |
| 2503.14617 | PRL 135, 071002 (2025) | LBC, ~1.3 kg·d, 2–4 e⁻ pattern search. DM-e⁻ heavy/light mediator 1–1000 MeV; **hidden-photon DM absorption** (strongest for 2.5–24 eV, rate from the complex refractive index of Si at 130 K); **Migdal** (strongest for 1–35 MeV, rate from the dielectric lookup table of Knapen et al.). |
| 2511.13962 | *[journal not listed on arXiv]* | Daily modulation, 1.257 kg·d LBC, 0.53–2 MeV, dark-photon mediator. |
| 2607.09352 | *[journal not listed on arXiv]* | **Solar-reflected DM** (SRDM), ~1.3 kg·d, heavy and ultralight mediator, dielectric screening treated explicitly. Reaches σ̄_e ~ 3.16×10⁻³⁷ cm² at 0.1 MeV. So SRDM is **no longer "not considered"** for DAMIC-M. |

DAMIC at SNOLAB: 1611.03066 (PRL 118, 141803) hidden-photon DM; 1907.12628 (PRL 123, 181802) DM-e⁻; 2007.15622
(PRL 125, 241803) WIMP-nucleus; 2306.01717 (PRD 109, 062007) **confirms the low-energy bulk excess**, ~7 events/kg·d at
~80 eVee (see §12).

### SENSEI

| arXiv | Journal | What it covers |
|---|---|---|
| 1804.00088, 1901.10478, 2004.11378 | PRL 125, 171802 (2020) for 2004.11378 | DM-e⁻ and hidden-photon absorption (MINOS). |
| 2312.13342 | *[journal not listed on arXiv]* | SNOLAB, 100.72 g·d; DM-e⁻ and DM-nucleus. |
| 2410.18716 | *[journal not listed on arXiv]* | 1e⁻ rate 1.39×10⁻⁵ e⁻/pix/day; light mediator, **dark-photon DM absorption**, SRDM (light mediator). QEDark and QCDark responses. |
| 2510.20889 | *[journal not listed on arXiv]* | Diurnal modulation search. Amplitude < 6.8 e⁻/g/day. |
| 2305.04964 | *[journal not listed on arXiv]* | Millicharged particles from the NuMI beam. |

### CONNIE / Atucha-II (reactor Skipper-CCDs)

2403.15976: CEνNS with a 15 eV threshold plus a light Z′; 1910.04951 (JHEP 2020, 54): light scalar/vector mediators
(pre-skipper); 2405.16316: **reactor-produced millicharged particles** via the plasmon peak. Theory recast 2601.07448:
reactor ALPs (Primakoff) seen through **plasmon** excitation in CONNIE/Atucha data.

### Conclusion of the baseline

As far as I can find, none of these has a collaboration (CCD) analysis: fermionic absorption; NR-EFT operators beyond
O1 (dipoles, anapole, spin couplings); inelastic/exothermic DM; cosmic-ray-boosted DM; solar emission of dark photons,
scalars or ALPs; scalar or B−L vector absorption; Earth-bound relics; keV bound-state lines; anisotropy-induced
modulation.

For several of these, **theorists** have recast public SENSEI or DAMIC-M data; each section names them.

## 2. Fermionic absorption DM: χ + e⁻ → ν + e⁻

**Papers.**
- Dror, Elor, McGehee, arXiv:1905.12635 (PRL 124, 181301) and arXiv:1908.10861 (JHEP 02 (2020) 134): nuclear targets.
- Dror, Elor, McGehee, Yu, arXiv:2011.01940 (PRD 103, 035001): electron targets.
- Ge, He, Ma, Sheng, arXiv:2201.11497: full EFT operator basis on electrons *[journal not listed on arXiv]*.

**Lagrangian.** Eqs. (1)–(2) of arXiv:2011.01940:

    O_V = (1/Λ²) (χ̄ γ^μ P_{L,R} ν)(ē γ_μ e)
    O_S = (1/Λ²) (χ̄ P_{L,R} ν)(ē e)

The reference cross section is σ_e ≡ m_χ²/(4πΛ⁴).

**Kinematics.** The DM (at rest, mass m_χ) converts its rest mass into a neutrino. Eq. (6) there:

    q = m_χ + E_B^{nl} − E_R

So the momentum transfer is fixed, q ≈ m_χ (keV–MeV), almost independent of the halo velocity. The rate is
"velocity-distribution-free".

**Rate (atomic targets, as published), Eqs. (7), (9), (10), (11) of arXiv:2011.01940:**

    (7)  d⟨σ_ion^{nl} v⟩/dE_R = |M̄|²/(64π m_χ m_e²) · (q/E_R) |f_ion^{nl}(k′,q)|² Θ(q)
    (9)  d⟨σv⟩_V/dE_R ≃ σ_e/(8 m_e² m_χ²) (q/E_R)|f_ion|² Θ(q) × [2m_e m_χ(2m_e+m_χ) − 2m_e² q − q²(2m_e+m_χ)]
    (10) d⟨σv⟩_S/dE_R ≃ σ_e q²/(4 E_R m_χ²) |f_ion|² Θ(q)
    (11) dR/dE_R = N_T (ρ_χ/m_χ) Σ_nl d⟨σ_ion^{nl} v⟩/dE_R

**Signal in Si.**
- For m_χ ≫ binding energies, the deposit peaks near the free-electron recoil, E_R ≈ m_χ²/(2m_e): m_χ = 3 keV →
  ≈ 9 eV (≈ 2–3 e⁻); 10 keV → ≈ 98 eV (~26 e⁻); 50 keV → ≈ 2.4 keV.
- The spectrum is a broad Compton-profile-like (Bethe-ridge) peak, not a line.
- Dror et al. (footnote 4 of 2011.01940): detectors with lower electron-recoil thresholds "may probe DM as light as
  the phase-space packing bound, m_χ ≲ 190 eV".

**Dielectric expressibility.** [OUR NOTE]
- At leading NR order both O_V (through ēγ⁰e) and O_S (through ēe) couple to the electron **number density**. The
  electron side of the rate is therefore the dynamic structure factor S(q,ω) ∝ q² Im(−1/ε(q,ω)).
- The rate is Hochberg Eq. (1) evaluated on the kinematic *line* ω = m_χ − |q|, i.e. q ≈ m_χ, instead of a
  velocity-integrated region. |V|² is a constant ∝ 1/Λ⁴ times a lepton-trace factor.
- For m_χ ≲ 5 keV the line passes through q ≲ 5 keV, the region where the Si ELF still shows the 16.7 eV plasmon and
  screening matters (the plasmon cut-off is q_c ~ 3–5 keV, per arXiv:2401.11971 Fig. 1 and arXiv:2002.06937).
- For larger m_χ, |ε| → 1, ELF ≈ Im ε, and atomic shells (L ≈ 100 eV, K ≈ 1.8 keV) dominate. DFT-ELF tables then
  need all-electron/core states up to q of tens of keV (QCDark, arXiv:2306.14944; arXiv:2603.12326).
- The exact normalization must be matched to Eqs. (9)–(10) above.

**Existing limits (all non-Si).**

| Experiment | arXiv | Journal | Result |
|---|---|---|---|
| PandaX-4T (electrons) | 2206.02339 | PRL 129, 161804 (2022) | 0.63 t·yr. Strongest for 25–45 keV (axial-vector) and 35–50 keV (vector) DM. |
| PandaX-4T (nuclei) | 2205.15771 | *[journal not listed on arXiv]* | — |
| CDEX-10 Ge (electrons) | 2404.09793 | PRD 113, 032011 (2026) | 205.4 kg·d, 160 eVee threshold. First semiconductor search. |
| PICO-60 (nuclear) | 2504.13089 | — | — |

Further bounds:
- Ge-He-Ma-Sheng fit to XENON1T and PandaX-II data;
- supernova and geochemical bounds on charged-current operators, Bell, Newstead, Verde, arXiv:2612.00994 (Dec 2026);
- the DM-decay constraints (χ → νγ, νγγ) discussed in 2011.01940 §III, which are severe and model-dependent.

**I found no Si / Skipper-CCD limit** (arXiv search for fermionic absorption with silicon, skipper or SENSEI returned
nothing).

**Why DAMIC-M.**
- Xe S2-only and Ge thresholds (≳ 100–200 eV) lose sensitivity for m_χ ≲ 10–15 keV, where E_R ≲ 100–200 eV.
- A Si Skipper-CCD with a 1–2 e⁻ threshold reaches m_χ down to ~2 keV. In that region it would be the leading
  direct probe.
- The rate is independent of the halo velocity, so it is robust.
- Implementation is ELF-native.
- Caveat: cosmological viability of keV fermionic DM (Lyman-α, decays) must be checked per UV model.

## 3. Generalized DM–electron couplings: dipoles, anapole, NR-EFT operators O1–O15

**Papers.** Catena et al. arXiv:1912.08204 (atoms; Phys. Rev. Research 2, 033195); arXiv:2105.02233 (crystals,
QEdark-EFT; Phys. Rev. Research 3, 033149); arXiv:2210.07305 (spin-0, 1/2, 1 models); Catena & Spaldin arXiv:2402.06817
(linear response, screening); Kuwahara, Wang, Yuan arXiv:2602.06861 (JHEP 07 (2026) 138; dark-photon-mediated dipoles in
semiconductors); Emken, Essig, Kouvaris, Sholapurkar arXiv:1905.06348 (JCAP 09 (2019) 070; electric dipole with Earth
shielding).

**Lagrangians.** Eqs. (27)–(29) of arXiv:2105.02233:

    L_anapole  = (g/2Λ²) χ̄ γ^μ γ⁵ χ ∂^ν F_μν
    L_magnetic = (g/Λ)  ψ̄ σ^{μν} ψ F_μν
    L_electric = (g/Λ)  i ψ̄ σ^{μν} γ⁵ ψ F_μν

**NR matching.** Eqs. (33)–(35) there, with q_ref = α m_e:

| Model | Non-zero couplings |
|---|---|
| anapole | c8^s = 8e m_e m_χ g/Λ², c9^s = −8e m_e m_χ g/Λ² |
| magnetic dipole | c1^s = 4e m_e g/Λ, c4^s = 16e m_χ g/Λ, c5^ℓ = 16e m_e² m_χ g/(q_ref² Λ), c6^ℓ = −16e m_e² m_χ g/(q_ref² Λ) |
| electric dipole | c11^ℓ = 16e m_χ m_e² g/(q_ref² Λ) |

Electric-dipole amplitude, Eq. (32) there:

    M_electric = (eg/Λ)(16 m_χ m_e/q²) i q·(ξ† S_χ ξ) δ^{λ′λ}

**Rate.** Eq. (36) there:

    R = n_χ N_cell/(128π m_χ² m_e²) ∫ d(ln ΔE) ∫ d³q (1/q) η̂(q,ΔE) Σ_l Re(R_l* W_l)

The five crystal responses W_1…W_5 (Eqs. (37)–(42)) are built from the scalar overlap f′ (Eq. (13), the usual
e^{iq·x} overlap) and the vector overlap **f**′ (Eq. (14), with an extra (k+G)/m_e, i.e. ∇/m_e, insertion):
B_1 = |f′|², B_2 = (q/m_e)·f′ **f**′*, B_3 = |**f**′|², B_4 = |(q/m_e)·**f**′|², B_5 = i(q/m_e)·[**f**′ × **f**′*].
W_1 is the standard crystal form factor.

**Dielectric expressibility.**
- **Electric dipole** couples only to the density (O11 with δ^{λ′λ}), so it is fully **ELF**.
  - [OUR NOTE] Normalizing M by 4m_χ m_e and spin-averaging ⟨|q·S_χ|²⟩ = q²/4 gives
    |V(q)|² = 4e²g²/(Λ² q²). This is a 1/q² potential, intermediate between heavy (q⁰) and light (q⁻⁴) mediators.
    Plug it into Hochberg Eq. (1).
  - Catena–Spaldin (Fig. 3–4 of 2402.06817) show that screening changes the electric-dipole Si/Ge reach at O(1)
    level.
- **Magnetic dipole**:
  - the c1 term is density, so ELF;
  - c4 and c6 are spin–spin, so they need the unscreened Im ε (via Tr σσ);
  - c5 involves v_el^⊥ (paramagnetic current), so it needs the current response, longitudinal part ∝ ELF and
    transverse part.
  - Classification: **ELF+Imε+transverse**.
- **Anapole** (O8 ∝ S_χ·v⊥, O9 spin):
  - Catena–Spaldin find in-medium corrections **negligible** here, because the rate is dominated by the unscreened
    transverse current response and the spin response.
  - In practice it can be implemented as Im ε × kinematic factors (isotropic small-q limit ε_T ≈ ε_L) or taken from
    QEdark-EFT.
  - Liang et al. (arXiv:2608.20715) show the transverse ELF in Si is 4–6 orders below the longitudinal one in the
    plasmon regime. Transverse effects matter only for ω ≲ 1 eV, which is below the 1e⁻ threshold.

**Existing limits.**
- 2105.02233 Fig. 9: recast of **SENSEI@MINOS** and EDELWEISS for anapole, magnetic and electric dipole. Quote:
  "SENSEI@MINOS provides the strongest constraints on DM masses below 5 MeV, with EDELWEISS taking over for sub-MeV".
- XENON10, XENON1T and DarkSide-50 for atoms (1912.08204).
- Heavy-DM nuclear limits: Kumar et al., arXiv:2509.24938.
- No collaboration analysis.

**Why DAMIC-M.** The 2025 LBC data are much stronger than SENSEI@MINOS (2020). The electric dipole needs only a
re-weighted ELF integral (low effort, immediately competitive), and its 1/q² enhancement favours the lowest e⁻ bins.

## 4. Bosonic DM absorption beyond the kinetically mixed dark photon

**Main paper.** Mitridate, Trickle, Zhang, Zurek, arXiv:2106.12586, "Dark Matter Absorption via Electronic
Excitations" *[journal not listed on arXiv; I believe it is JHEP 2021 — UNVERIFIED]*. EXCEED-DM absorption module:
arXiv:2210.14917 (PRD 107, 035035).

**Lagrangian.** Eq. (3) of 2106.12586:

    L_int = g φ ψ̄ψ                              (scalar,       g = d_φee √(4π) m_e/M_Pl)
          = g φ ψ̄ iγ⁵ ψ ≃ −(g/2m_e)(∂_μφ)(ψ̄γ^μγ⁵ψ)  (pseudoscalar, g = g_aee)
          = g φ_μ ψ̄ γ^μ ψ                        (vector,       g = κe)

Note the vector entry couples the vector **directly** to the electron current. This covers L_e-type and B−L-type
vectors (electron part), not only kinetic mixing.

**General rate.** Eq. (22):

    R = −(ρ_φ/ρ_T)(1/ω²) Im( Π_φφ + Π_φA Π_Aφ/(m_φ² − Π_AA) )

**Vector.** Eqs. (39)–(40):

    R_vector = −κ² (ρ_φ/ρ_T) Im(1/ε) = κ² (ρ_φ/ρ_T) (1/|ε|²) σ_1/m_φ        at ω = m_φ, q = 0

This is **ELF at q→0**: Im(−1/ε(0, m_φ)). For B−L or L_e vectors replace κe → g. Existing DAMIC-M and SENSEI
hidden-photon limits translate directly.
- [OUR NOTE] The nucleon couplings of B−L add only negligible phonon-absorption terms for m ≳ eV.
- Fifth-force and equivalence-principle tests constrain B−L strongly. [UNVERIFIED: no comparison made here.]

**Pseudoscalar.** Eqs. (46)–(47):

    R_ps = −g_aee² (ρ_φ/ρ_T)(3m_φ²/4m_e²)(1/q²) Im Π_{1,1}  =  (g_aee²/e²)(ρ_φ/ρ_T)(3 m_φ σ_1/(4 m_e²))

This is Im ε (unscreened, σ_1 = ω Im ε). It is the standard case.

**Scalar.** Eqs. (55)–(56):

    R_scalar ≃ −d_φee² (4π m_e²/M_Pl²)(ρ_φ/ρ_T)(1/m_φ²) Im Π_{v̄²,v̄²},     v̄² ≡ ½ v^j v^j = −∇↔²/(8m_e²)

- The authors: this term "is not directly proportional to the photon absorption rate and is unscreened".
- The LO term ∝ ELF is screened and suppressed by q²/m_φ².
- **Classification: beyond.** Π_{v̄²,v̄²} needs DFT velocity-squared matrix elements (EXCEED-DM).
- Gelmini, Takhistov, Vitagliano (arXiv:2006.13909, PLB 809, 135779) treated only the plasmon-mixing (LO)
  suppression; Mitridate et al. argue this underestimates the rate.

**Spin-coupled vector DM.** Example: the dark magnetic moment L = (μ/2)V_μν ē σ_μν e, quoted in An et al.,
arXiv:2006.13929. It couples to spin, so the rate goes through the unscreened spin response, i.e. Im ε-like.
[OUR NOTE; no Si calculation found.]

**Signal.** A mono-energetic deposit ω = m_φ. In Si: 1.2 eV ≲ m ≲ ~100 eV gives 1–25 e⁻. The vector rate has a dip
at the plasmon (Fig. 2 of 2106.12586).

**Limits.** Scalar: dominated by equivalence-principle and stellar bounds [UNVERIFIED in detail]; Si projections only
(2106.12586 Fig. 3).

**Why DAMIC-M.** The vector B−L / L_e case is free (re-label the existing limit). The scalar case is new but
high-effort, and probably not competitive with fifth-force tests.

## 5. Solar emission of light bosons absorbed in Si (solar dark photons, longitudinal and transverse; solar ALPs/scalars)

**Papers.** An, Pospelov, Pradler arXiv:1304.3461 (PRL 111, 041302; XENON10 limit κ·m_V < 3×10⁻¹² eV); An,
Pospelov, Pradler, Ritz arXiv:2006.13929 (PRD 102, 115022; XENON1T S2-only update); Bloch et al. arXiv:1608.02123 (dark
absorption incl. solar dark photons); Backes, Catena, Krämer arXiv:2512.03801 (Kramers-Kronig optimum, Si/Ge rates);
Alonso-Álvarez & Curtin arXiv:2412.06883 ("dark astronomy", with a **SENSEI** recast for a dark-radiation flux).

**Lagrangian.** Eq. (1) of 2512.03801:

    L = −¼F² − ¼V² − (κ/2)F_μν V^μν + (m_V²/2)V_μ V^μ + e J_em·A

**Detector absorption.** Eqs. (13)–(16) of 2512.03801:

    Γ_{T,L}^{abs,V} = −κ_{T,L}² Im Π_{T,L}/ω
    Π_L = q²(1−ε_r),   Π_T = ω²(1−ε_r)

    Γ_L^{abs,V} = (κ² m_V²/ω) Im(−1/ε_r)                                (15a)
    Γ_T^{abs,V} = (κ² m_V⁴/ω) Im(−1/((ε_r−1)ω² + m_V²))                 (15b)

    n = ∫_{ω_min}^{ω_max} (ω dω/|q|) [ dΦ_L/dω Γ_L + dΦ_T/dω Γ_T ]       (16)

The solar flux is Eq. (9):

    dΓ^{Prod,V}_{T,L}/(dω dV) = κ_{T,L}² (e^{ω/T}−1)⁻¹ √(ω²−m_V²)/(2π²) (−Im Π_{T,L})

with κ_{T,L}² = κ²m_V⁴/((m_V² − Re Π_{T,L})² + (Im Π_{T,L})²) (Eq. (4)). Solar plasma Im Π_{L,T} come from Eqs. (11)–(12).

**Dielectric expressibility.** **ELF exactly** for the longitudinal mode, and ε at q ≈ √(ω²−m²) for the transverse
mode. It is the optical-limit ELF along ω ∈ [m_V, ~keV].

**Signal.** A continuum, not a line. For m_V ≪ ω_p,⊙ the longitudinal flux dominates and peaks at ω ~ 10–100 eV
(An et al. 2020; 2412.06883), i.e. 3–30 e⁻ in Si.

**Limits.** XENON10 and XENON1T recasts (above); XENON1T S2-only (arXiv:2112.12116, PRD 106, 022001); SENSEI recast for
dark radiation (2412.06883); helioscope proposals (arXiv:2611.13073). **No collaboration skipper-CCD solar dark photon
limit found**; a web search returned none.

**Why DAMIC-M.**
- Low effort: the ELF at q≈0 is already in the hidden-photon pipeline. Only the solar flux table (BS05 model) and the
  continuum convolution are needed.
- Xenon's larger exposure likely wins for m_V ≳ 10 eV.
- Si's 1.2 eV threshold matters for the soft longitudinal flux at small m_V and for ω ~ 1–12 eV, which is below Xe
  ionization.
- [OUR NOTE] Worth a quick projection before deciding.
- Solar **ALPs** (g_ae, axio-electric, σ ∝ Im ε via Eq. (47)) and solar **scalars** need the same flux machinery.
  For them xenon and stellar bounds dominate.

## 6. Boosted / fast DM sub-populations (cosmic-ray boosted, supernova-ν boosted, leptophobic loop, SIDM)

**Key ELF paper.** Liang, Su, Wu, Zhu, arXiv:2401.11971 (PRL 134, 071001 (2025)), "Plasmon-enhanced direct detection
method for boosted sub-MeV DM".

**Lagrangian.** L ⊃ g_χ χ̄γ^μχ A′_μ + g_e ēγ^μ e A′_μ.

**Relativistic ELF rate and flux**, Eqs. (4), (5), (6), (1) of 2401.11971:

    (4) Γ(p_χ) = ∫ d³Q/(2π)³ |V(Q,ω)|² [ 2 (Q²/e²) Im(−1/ε(Q,ω)) ],   ω = √(p_χ²+m_χ²) − √(|p_χ−Q|²+m_χ²)
    (5) |V(Q,ω)|² = π σ̄_χe [(2E_χ−ω)² − Q²] / (4 μ_χe² E_χ(E_χ−ω)) · |F_DM(q)|²
    (6) dR/dω = ∫ dT_χ/ρ_T ∫ dΩ/4π (dΦ_χ/dT_χ)(E_χ/p_χ) Γ(p_χ) δ(E′_χ − E_χ + ω)
    (1) dΦ_χ/dT_χ = D_eff (ρ_χ/m_χ) ∫ dT_e (dσ_χe/dT_χ)(dΦ_e^LIS/dT_e),   D_eff = 8.02 kpc

Here F_DM = (q₀²+m_A′²)/(q²+m_A′²) with q² = −(ω²−Q²) (Eq. (3)).

**Signal.** The plasmon needs v ≳ 6.5×10⁻³ (E_p/16 eV), Eq. (24) of arXiv:2002.06937. Boosted sub-MeV DM therefore
puts a **resonant 16.7 eV peak (4–5 e⁻)** into the Si spectrum. This is a direct, ELF-native signature.

**Limits (theorist recasts of CCD data).**
- 2401.11971: SENSEI@SNOLAB 534.9 g·d (3–6 e⁻); 3–20× stronger than XENON1T S2 for 1 keV–1 MeV, light mediator.
- Supernova-ν-boosted DM (Sun et al., arXiv:2501.07591); **leptophobic** DM whose hadronic-loop electron coupling
  excites plasmons (Gong et al., arXiv:2510.18338); **light SIDM** boosted by cosmic rays, using SENSEI and **DAMIC-M**
  public data (Yang et al., arXiv:2608.01305).
- Related: millicharged cosmic rays (arXiv:2010.11190, PRD 103, 075029); SRDM with dark photons (arXiv:2404.10066);
  inelastic SRDM (arXiv:2604.21996).

**Dielectric expressibility.** **ELF (fully)**, with relativistic kinematics. The ELF is needed up to Q ~ 10s of keV
and ω up to ~100 eV.

**Why DAMIC-M.**
- DAMIC-M has already built SRDM with screening (2607.09352), so the step to a CR-boosted or SN-ν-boosted flux is
  just a different flux file.
- The plasmon peak sits in the 4–5 e⁻ bins, where DAMIC-M backgrounds are tiny (1 candidate at 4 e⁻ in 2503.14617).

## 7. Inelastic, exothermic and composite DM (down-scattering, luminous DM, bound-state formation, dark atoms)

### 7a. Inelastic DM–electron scattering (up- or down-scatter)

**Paper.** Gu, Wu, Zhu, arXiv:2203.06664 (PRD 106, 075004), "Detection of inelastic DM via electron recoils in
SENSEI".

**Lagrangian.** Eqs. (1)–(2):

    L ⊃ (ε/2) F^μν F′_μν,   L_D ⊃ χ̄(iD̸ − m_χ)χ − (δ/4)(χ̄^c χ + h.c.)

giving χ_{1,2} with m_{χ2} − m_{χ1} = δ.

**Kinematics.** Eq. (8): q²/(2m_χ) − q·v + δ + ΔE_e = 0. Eq. (11):

    v_min = |(ΔE_e + δ)/q + q/(2m_χ)|

The maximum up-scatter splitting is ≈ 100 eV (Eq. (12)).

**Dielectric expressibility.** **ELF exactly**: Hochberg Eq. (1) with ω → ω + δ in the energy-conservation delta, i.e.
v_min shifted. [OUR NOTE]
- Down-scattering (δ < 0) deposits up to |δ| even for slow DM. The region q ~ |δ|/v sits at lower q than in elastic
  scattering, where screening and the plasmon tail matter.
- Gu et al. used DFT crystal form factors f_c(q,ΔE) without screening, and found down-scattering "more strongly
  constrained".

**Signal.** For |δ| ~ 3–20 eV with small m_χ: a quasi-line at ω ≈ |δ| broadened by q·v. It gives 1–5 e⁻ for DM masses
**below** the elastic kinematic threshold (sub-MeV).

**Limits.** SENSEI@MINOS recast (2203.06664); xenon (XENON1T-excess literature). No DAMIC-M analysis.

**Why DAMIC-M.** Lowest effort of all non-standard models: one extra parameter δ in the existing ELF/QCDark pipeline.
It opens the sub-MeV mass range.

### 7b. Luminous / de-exciting DM

**Papers.**
- Eby, Fox, Harnik, Kribs, arXiv:1904.09994: χ1 up-scatters in Earth, then χ2 → χ1γ inside the detector. Gives a
  mono-energetic photon with strong sidereal modulation.
- Baryakhtar, Berlin, Liu, Weiner, arXiv:2006.13918: primordial, Sun-up-scattered and Earth-up-scattered excited
  states. The de-excitation signal is an electron or photon line at δ.

**Signal in Si.** A line at ω = δ (eV–keV), absorbed with the photoabsorption coefficient, ∝ Im ε(0,δ)·δ. Lines below
~100 eV are absorbed within nm–µm, so they land in the CCD bulk and surface.

**Dielectric expressibility.** The photon absorption probability is Im ε at q≈0. The de-excitation rate itself is a
model property, not a detector property. **ELF/Imε (trivial)**.

**Why DAMIC-M.** A generic "line search" in the 1–100 e⁻ range, with sidereal-modulation timing (Eby et al.), costs
little extra effort. Model space is limited by xenon above ~keV.

### 7c. Bound-state formation with nuclei

**Paper.** Berlin, Liu, Pospelov, Ramani, arXiv:2110.06217.

**Setup.** A dark photon of 10–100 MeV with ε ~ 10⁻³ binds DM to **heavy** nuclei, releasing keV lines. Binding to
light elements is forbidden. XENON1T sets f_χ ≲ 10⁻¹⁸–10⁻¹².

**Si relevance.** Si (Z = 14) is light, so binding is likely forbidden. [OUR NOTE] Low relevance.

### 7d. Dark atoms / composite / nuggets

No Si-specific electron-recoil calculation was found in this search. **[UNVERIFIED / not covered.]**
- Thermal composite DM at LZ: arXiv:2611.21737 (xenon).

## 8. Earth-bound / thermalized strongly interacting relics

**Papers.** Neufeld, Farrar, McKee arXiv:1805.08794 (capture and thermalization of 0.6–6 m_p DM in the Earth);
Pospelov & Ramani arXiv:2012.03957 (PRD 103, 115031; Earth-bound mCPs, overdensities up to 10¹⁴); Berlin, Liu, Pospelov,
Ramani arXiv:2302.06619 (terrestrial density of strongly coupled relics); McKeen et al. arXiv:2202.08840 (PRD 106,
035011; underground accelerators); Budker et al. arXiv:2108.05283 (ion traps); Ema, Pospelov, Ray arXiv:2402.03431
(reactor-neutron up-scattering, then CEvNS detectors); Berlin, Bogorad, Graham, Ramani arXiv:2510.25834 (electrostatic
accumulation).

**Signal problem.** The thermal energy is T⊕ ~ 25 meV, far below the Si gap (1.1 eV). There is no direct signal unless
the relic is accelerated or annihilates.
- Pospelov–Ramani §VI, Eq. (30): an electrostatic accelerator gives εeΔV > E_thr.
- Eq. (31) gives the accelerated flux:

      Φ[E>E_thr] = 2π r L (1 − E_thr/(εeΔV)) (f_Q η ρ_Q/m_Q) v_th × Min[1, r εeΔV/(L√(T E_thr))]

- Accelerated mCPs then lose energy in Si through exactly the **ELF stopping power**: Kurinsky et al. Eq. (13), with
  α → ε²α and v set by ΔV.
- [OUR NOTE] The CCD substrate bias (45 V in the DAMIC-M LBC, from 2607.09352) gives εe×45 V, below threshold for
  any allowed ε. A dedicated high-voltage accelerator in front of a CCD would be needed.

**Dielectric expressibility.** **ELF** for the energy loss of the accelerated mCP (Bethe/EELS form). The flux model is
external.

**Why DAMIC-M.** Only as a dedicated set-up (an LSM electrostatic accelerator plus CCD). Not with existing data.
**Low priority.**

## 9. Plasmon-mediated signals in Si (ω_p ≈ 16.7 eV)

**Papers.**
- Kurinsky, Baxter, Kahn, Krnjaic, arXiv:2002.06937 (PRD 102, 015017): proposed plasmon excitation as a common origin
  of the ~10 Hz/kg excesses in semiconductor detectors.
  - Scenario 1: nuclear recoil → plasmon.
  - Scenario 2: direct excitation by fast light-mediator DM. Eq. (13):

        P(E) = (α/π²) ∫ d³q (1/q²) Im{−1/ε(E,q)} δ(E − q·v + q²/2m_χ)

    Eq. (14):

        dR/dE = (fρ_χ/(m_χ ρ_T)) (2κ²α_D/π) S(E) ∫_0^{q_c} (dq/q) η(v_min(q,E)),
        v_min = E/q + q/(2m_χ)  (Eq. (15)),   q_c ~ 2π/a ~ 5 keV

    Eq. (17) gives the total rate R ≈ (3/π)(fρ_χ/(m_χ ρ_T v)) κ²α_D E_p log(m_χ v²/E_p). The EELS form is
    Eq. (25): dP/dtdω = (e²/2π²v) Im{−1/ε(ω)} log(2E₀/ω).
- Kozaczuk & Lin, arXiv:2003.12077 (PRD 101, 123012): computed nuclear-recoil plasmon bremsstrahlung. It is "4–5
  orders of magnitude smaller than that for elastic scattering". This **disfavours Scenario 1** as an explanation of
  ~10 Hz/kg.
- Plasmon kinematic condition: v ≳ 6.5×10⁻³. Halo DM (v ≲ 2.6×10⁻³) cannot excite it directly; fast sub-populations
  can (§6).
- Lasenby & Prabhu, arXiv:2110.01587: sum-rule bounds on ELF-mediated rates.

**Dielectric expressibility.** **ELF**: the plasmon is the peak of Im(−1/ε).

**Status.**
- Current Skipper-CCD single-electron rates are far below ~10 Hz/kg (= 864 /g/day): SENSEI reports 39.8 e⁻/g/day
  in 2410.18716. This kills the original excess interpretation for the e⁻ channel. [OUR NOTE; the conclusion
  is mine.]
- Plasmon-resonant signals remain valuable as a **signature** of fast sub-populations (§6) and of reactor mCPs or ALPs
  (§11).

## 10. Daily modulation and directionality

**Two different physics origins.**
1. **Earth-shielding** for strongly interacting DM: Emken et al. 1905.06348 (JCAP 09 (2019) 070); Emken, Kouvaris,
   Shoemaker 1702.07750 (PRD 96, 015018); DAMIC-M 2307.07251 and 2511.13962; SENSEI 2510.20889. This is **already
   covered** by both collaborations.
2. **Crystal anisotropy** of the response:
   - Boyd, Hochberg, Kahn, Kramer, Kurinsky, Lehmann, Yu, arXiv:2212.04505: anisotropic dielectric formalism;
   - Al-Adulrazzaq et al., arXiv:2607.06005: anisotropic ELF for Si and GaAs. They find the modulation is "on the order
     of 1% in the electron recoil case" because the Si ELF is "nearly isotropic". The Migdal modulation comes only from
     the quadrupole ELF component;
   - organic crystals: Blanco et al. 2103.08601 (PRD 104, 036011); 2D targets: Hochberg et al. 1606.08849 (PLB 772, 239).

**Dielectric expressibility.** **ELF**, with the full anisotropic tensor ε(q,ω) and a spherical-harmonic expansion.

**Why DAMIC-M.** A ~1% effect in cubic Si is unobservable at current statistics. **Low priority** for Si. It is
relevant to the material-discovery side of this project (anisotropic targets).

## 11. Other BSM signals in Skipper-CCDs (reactor, beam, neutrino, sterile ν)

**Reactor CEvNS + BSM (CONNIE, Atucha-II, proposed vIOLETA).**
- CONNIE light mediators: 1910.04951 (JHEP 2020, 54); 2403.15976 (15 eV threshold, Z′).
- vIOLETA projections for neutrino magnetic moment and light mediators: Fernandez-Moroni et al. 2108.07310 and
  2009.10741 (weak mixing angle).
- Reactor mCPs: 2405.16316, which uses the plasmon-enhanced cross section, i.e. the ELF.
- Reactor ALPs through plasmon excitation: 2601.07448.

**Beam millicharged particles.** SENSEI at NuMI (2305.04964); 1 kg Skipper-CCD NuMI proposal (2304.08625); electron
beam dump (2412.09652).

**Solar-neutrino BSM.**
- Schwemberger & Yu, arXiv:2202.01254: neutrino magnetic moment and light (pseudo)scalar/(axial)vector mediators in
  Si, Ge, GaAs, Xe and Ar. Constraints from SENSEI and EDELWEISS.
- At low E_R the free-electron ν-e cross sections need bound-electron (ELF-like) corrections. [OUR NOTE; formulas not
  copied here.]

**keV sterile-neutrino DM.**
- Campos & Rodejohann, arXiv:1605.02918 (PRD 94, 095010): inelastic ν_s–bound-electron scattering. "Not competitive
  with astrophysical constraints from X-ray data".
- The ν_s → νγ decay line at m_s/2 would appear as an X-ray line, but X-ray telescopes dominate.

**Not found / not pursued.** PBH signals in CCDs; "dark Compton" (φ e → γ e) for keV–MeV bosons in Si. Neither was
located in this search. **[UNVERIFIED]**

**Why DAMIC-M.** Underground at LSM there is no reactor or beam. Only the solar-ν channel applies, and kg-scale
exposure is too small for it (the solar-ν floor needs ≳ 100 kg·yr, Oscura-scale). [OUR NOTE] **Low priority** for
DAMIC-M; relevant for Oscura and for CONNIE/vIOLETA.

## 12. Low-energy excesses and secondary-radiation backgrounds (background, not signal)

- DAMIC at SNOLAB bulk excess, 2306.01717 (PRD 109, 062007): "~7 events per kg-day and electron-equivalent energies of
  ~80 eV, whose origin remains unknown".
  - Interpretation as isospin-violating or spin-dependent 2–4 GeV WIMPs: Chavarria et al., arXiv:2308.12176.
  - Whether the DAMIC-M LBC sees the same excess: **[UNVERIFIED — not checked]**.
- EXCESS workshop: arXiv:2202.05097 (SciPost Phys. Proc. 9, 001), covering CONNIE, CRESST, DAMIC, EDELWEISS, MINER,
  NEWS-G, NUCLEUS, RICOCHET, SENSEI and SuperCDMS.
- Secondary radiation:
  - Du, Egaña-Ugrinovic, Essig, Sholapurkar, arXiv:2011.13939 (PRX 12, 011009): Cherenkov, transition radiation and
    luminescence from high-energy tracks;
  - arXiv:2310.03068: dedicated (Skipper-)CCD simulation (Cherenkov, recombination luminescence, partial charge
    collection) that quantifies these backgrounds for the SENSEI MINOS data.
- **Status: background.** Any non-standard model predicting 1–2 e⁻ events must be fit against this background, not
  against zero. For lines and plasmon peaks at 4–5 e⁻ (§6, §7) the background is much smaller.

## 13. Ranked table: most promising for DAMIC-M vs. effort in a loss-function framework

Effort scale:
- **low**: existing ELF(q,ω) table + new |V|² or kinematics only;
- **medium**: also needs Im ε, an external flux, or large-q/core ELF;
- **high**: needs non-dielectric response functions (new DFT matrix elements).

| Rank | Model (section) | Response needed | DAMIC-M novelty / competitiveness | Effort | Key arXiv |
|---|---|---|---|---|---|
| 1 | Inelastic / exothermic DM–e⁻ (down-scatter) (§7a) | ELF, shifted v_min | No collaboration result; theorist SENSEI@MINOS recast only. Opens sub-MeV masses. | **low** | 2203.06664, 2101.08263 |
| 2 | Electric-dipole DM (§3) | ELF, \|V\|² ∝ 1/q² | Only a 2021 SENSEI@MINOS recast; DAMIC-M 2025 data much stronger. | **low** | 2105.02233, 2402.06817 |
| 3 | CR- / SN-ν-boosted DM incl. leptophobic loop and SIDM (§6) | ELF to Q ~ 10s keV, relativistic | Plasmon peak in 4–5 e⁻ bins (near zero background). Theorist recasts exist; DAMIC-M SRDM pipeline reusable. | **low–medium** (flux files) | 2401.11971, 2501.07591, 2510.18338, 2608.01305 |
| 4 | Fermionic absorption χe→νe (§2) | ELF on line q ≈ m_χ − ω; core states for m_χ ≳ 2 keV | **No Si limit exists.** Unique for m_χ ≈ 2–15 keV (below Xe/Ge thresholds). Needs UV-model viability check. | **medium** | 2011.01940, 2404.09793 |
| 5 | Solar dark photons, longitudinal + transverse (§5) | ELF at q≈0 (L) and ε (T); solar flux | No collaboration CCD limit; Xe probably stronger for m ≳ 10 eV; Si wins at the lowest masses. | **low–medium** | 2512.03801, 2006.13929, 1304.3461 |
| 6 | Magnetic-dipole / anapole / spin-dependent EFT (§3) | ELF + Im ε + transverse current | Theorist recast only. Physically motivated. | **medium** | 2105.02233, 2402.06817, 2602.06861 |
| 7 | Vector DM with direct e⁻ coupling (B−L, L_e) (§4) | ELF at q=0 (identical to dark photon) | Trivial relabelling g = κe of the existing limit. Fifth-force bounds likely stronger. | **low** | 2106.12586 |
| 8 | De-excitation / luminous DM lines (§7b) | Im ε(0,δ) (absorption depth) | Generic line search plus sidereal timing; model space limited by Xe above keV. | **low** | 1904.09994, 2006.13918 |
| 9 | Scalar DM absorption (§4) | Π_{v̄²v̄²}: **beyond** ε | New in Si, but EP/fifth-force bounds dominate. | **high** | 2106.12586, 2006.13909 |
| 10 | Anisotropy-induced daily modulation (§10) | anisotropic ELF tensor | ~1% in Si: not observable. | **medium** | 2607.06005, 2212.04505 |
| 11 | Earth-bound mCPs / strongly coupled relics (§8) | ELF stopping power + accelerator | Needs a dedicated HV set-up; no signal in existing data. | **high** (experimental) | 2012.03957, 2302.06619 |
| 12 | Solar-ν BSM, keV sterile ν, reactor/beam BSM (§11) | ELF/Imε at low E_R | Exposure- or site-limited for DAMIC-M; relevant for Oscura and CONNIE. | **medium** | 2202.01254, 1605.02918, 2403.15976 |

Already done by DAMIC-M, so excluded from the ranking:
- SRDM (2607.09352);
- Earth-shielding daily modulation (2307.07251, 2511.13962);
- hidden-photon absorption and Migdal (2503.14617).

## References

(First author et al., title, journal, year, eprint. "—" means no journal reference is listed on arXiv; publication
status not verified.)

**Framework and dielectric response**
1. Y. Hochberg et al., "Determining Dark Matter-Electron Scattering Rates from the Dielectric Function", PRL 127, 151802 (2021), arXiv:2101.08263.
2. R. Catena, N. Spaldin, "Linear response theory for light dark matter-electron scattering in materials", —, 2024, arXiv:2402.06817.
3. R. Catena, M. Iglicki, "A general upper bound on the light dark matter scattering rate in materials", —, 2025, arXiv:2501.18261.
4. Z.-L. Liang et al., "Dielectric Response for Light Dark Matter Direct Detection Beyond the Longitudinal Approximation", —, 2026, arXiv:2608.20715.
5. C. Dreyer et al., "All-electron dark matter-electron scattering with random-phase approximation dielectric screening and local field effects", PRD 114, 035003 (2026), arXiv:2603.12326.
6. C. E. Dreyer et al., "Fully ab-initio all-electron calculation of dark matter–electron scattering in crystals with evaluation of systematic uncertainties", —, 2023, arXiv:2306.14944.
7. T. Trickle, "EXCEED-DM: Extended Calculation of Electronic Excitations for Direct Detection of Dark Matter", PRD 107, 035035 (2023), arXiv:2210.14917.
8. N. Taufertshöfer et al., "Excitonic contributions to dark matter-electron scattering", —, 2025, arXiv:2507.14345.
9. R. Lasenby, A. Prabhu, "DM-electron scattering in materials: sum rules and heterostructures", —, 2021, arXiv:2110.01587.

**Fermionic absorption**
10. J. A. Dror, G. Elor, R. McGehee, "Direct Detection Signals from Absorption of Fermionic Dark Matter", PRL 124, 181301 (2020), arXiv:1905.12635.
11. J. A. Dror, G. Elor, R. McGehee, "Absorption of Fermionic Dark Matter by Nuclear Targets", JHEP 02 (2020) 134, arXiv:1908.10861.
12. J. A. Dror et al., "Absorption of Sub-MeV Fermionic Dark Matter by Electron Targets", PRD 103, 035001 (2021), arXiv:2011.01940.
13. S.-F. Ge et al., "Revisiting the Fermionic Dark Matter Absorption on Electron Target", —, 2022, arXiv:2201.11497.
14. P. Cox, M. J. Dolan, J. Wood, "Absorption of Fermionic Dark Matter via the Scalar Portal", PRD 109, 095013 (2024), arXiv:2308.00309.
15. D. Zhang et al. (PandaX-4T), "A Search for Light Fermionic Dark Matter Absorption on Electrons in PandaX-4T", PRL 129, 161804 (2022), arXiv:2206.02339.
16. L. Gu et al. (PandaX-4T), "First search for the absorption of fermionic dark matter with the PandaX-4T experiment", —, 2022, arXiv:2205.15771.
17. J. X. Liu et al. (CDEX), "First search for light fermionic dark matter absorption on electrons using germanium detector in CDEX-10 experiment", PRD 113, 032011 (2026), arXiv:2404.09793.
18. N. F. Bell, J. L. Newstead, M. B. G. Verde, "Fermionic Dark Matter Absorption: Supernova Bounds and the Geochemical Ceiling", —, 2026, arXiv:2612.00994.

**General EFT / dipoles**
19. R. Catena et al., "Atomic responses to general dark matter-electron interactions", Phys. Rev. Research 2, 033195 (2020), arXiv:1912.08204.
20. R. Catena et al., "Crystal responses to general dark matter-electron interactions", Phys. Rev. Research 3, 033149 (2021), arXiv:2105.02233.
21. R. Catena et al., "Dark matter - electron interactions in materials beyond the dark photon model", —, 2022, arXiv:2210.07305.
22. T. Kuwahara, J.-C. Wang, S.-R. Yuan, "Direct Detection and Cosmological Constraints of Dark Matter with Dark Dipoles", JHEP 07 (2026) 138, arXiv:2602.06861.
23. T. Emken et al., "Direct Detection of Strongly Interacting Sub-GeV Dark Matter via Electron Recoils", JCAP 09 (2019) 070, arXiv:1905.06348.
24. J. Kumar et al., "Direct detection of electromagnetically interacting ultraheavy dark matter", —, 2025, arXiv:2509.24938.

**Bosonic absorption and solar emission**
25. A. Mitridate et al., "Dark Matter Absorption via Electronic Excitations", — (journal UNVERIFIED), 2021, arXiv:2106.12586.
26. G. B. Gelmini, V. Takhistov, E. Vitagliano, "Scalar Direct Detection: In-Medium Effects", PLB 809, 135779 (2020), arXiv:2006.13909.
27. Y. Hochberg, T. Lin, K. M. Zurek, "Absorption of light dark matter in semiconductors", PRD 95, 023013 (2017), arXiv:1608.01994.
28. I. M. Bloch et al., "Searching for Dark Absorption with Direct Detection Experiments", — (JHEP 2017, 87 per DAMIC-M citation; UNVERIFIED), 2016, arXiv:1608.02123.
29. H. An, M. Pospelov, J. Pradler, "Dark Matter Detectors as Dark Photon Helioscopes", PRL 111, 041302 (2013), arXiv:1304.3461.
30. H. An et al., "New limits on dark photons from solar emission and keV scale dark matter", PRD 102, 115022 (2020), arXiv:2006.13929.
31. T. M. Backes, R. Catena, M. Krämer, "A strategy for optimal material identification in solar dark photon absorption", —, 2025, arXiv:2512.03801.
32. G. Alonso-Álvarez, D. Curtin, "Dark Astronomy with Dark Matter Detectors", —, 2024, arXiv:2412.06883.
33. E. Aprile et al. (XENON), "Emission of Single and Few Electrons in XENON1T and Limits on Light Dark Matter", PRD 106, 022001 (2022), arXiv:2112.12116.
34. J. Frerick, "Long(itudinal) live the helioscope: novel bounds on solar dark photons from conversion on reflecting surfaces", —, 2026, arXiv:2611.13073.

**Boosted DM and plasmons**
35. Z.-L. Liang et al., "Plasmon-enhanced Direct Detection Method for Boosted sub-MeV Dark Matter", PRL 134, 071001 (2025), arXiv:2401.11971.
36. J.-W. Sun et al., "Probing Supernova Neutrino Boosted Dark Matter with Collective Excitation", —, 2025, arXiv:2501.07591.
37. Y. Gong et al., "Direct Detection of Leptophobic Dark Matter with Electronic Collective Excitations", —, 2025, arXiv:2510.18338.
38. W.-N. Yang et al., "Direct Detection of Light Self-Interacting Dark Matter via Electronic Collective Excitations", —, 2026, arXiv:2608.01305.
39. T. Emken, R. Essig, H. Xu, "Solar reflection of dark matter with dark-photon mediators", —, 2024, arXiv:2404.10066.
40. H. An, H. Nie, "Solar Reflection of Inelastic Dark Matter", —, 2026, arXiv:2604.21996.
41. R. Harnik et al., "Millicharged Cosmic Rays and Low Recoil Detectors", PRD 103, 075029 (2021), arXiv:2010.11190.
42. N. Kurinsky et al., "A Dark Matter Interpretation of Excesses in Multiple Direct Detection Experiments", PRD 102, 015017 (2020), arXiv:2002.06937.
43. J. Kozaczuk, T. Lin, "Plasmon production from dark matter scattering", PRD 101, 123012 (2020), arXiv:2003.12077.
44. S. Knapen, J. Kozaczuk, T. Lin, "The Migdal effect in semiconductors", PRL 127, 081805 (2021), arXiv:2011.09496.
45. K. V. Berghaus, R. Essig, M. H. McDuffie, "The Migdal effect in Semiconductors for the Effective Field Theory of Dark Matter Direct Detection", —, 2026, arXiv:2603.13052.

**Inelastic and composite DM**
46. Y. Gu, L. Wu, B. Zhu, "Detection of Inelastic Dark Matter via Electron Recoils in SENSEI", PRD 106, 075004 (2022), arXiv:2203.06664.
47. J. Eby et al., "Luminous Signals of Inelastic Dark Matter in Large Detectors", —, 2019, arXiv:1904.09994.
48. M. Baryakhtar et al., "Electromagnetic Signals of Inelastic Dark Matter Scattering", —, 2020, arXiv:2006.13918.
49. A. Berlin et al., "Low-Energy Signals from the Formation of Dark Matter-Nuclear Bound States", —, 2021, arXiv:2110.06217.

**Earth-bound relics**
50. D. A. Neufeld, G. R. Farrar, C. F. McKee, "Dark Matter that Interacts with Baryons: Density Distribution within the Earth…", —, 2018, arXiv:1805.08794.
51. M. Pospelov, H. Ramani, "Earth-bound Milli-charge Relics", PRD 103, 115031 (2021), arXiv:2012.03957.
52. A. Berlin et al., "The Terrestrial Density of Strongly-Coupled Relics", —, 2023, arXiv:2302.06619.
53. D. McKeen et al., "Accelerating Earth-Bound Dark Matter", PRD 106, 035011 (2022), arXiv:2202.08840.
54. D. Budker et al., "Millicharged dark matter detection with ion traps", —, 2021, arXiv:2108.05283.
55. Y. Ema, M. Pospelov, A. Ray, "Probing Earth-Bound Dark Matter with Nuclear Reactors", —, 2024, arXiv:2402.03431.
56. A. Berlin et al., "Electric Accumulation of Millicharged Particles", —, 2025, arXiv:2510.25834.

**Modulation and directionality**
57. C. Boyd et al., "Directional detection of dark matter with anisotropic response functions", —, 2022, arXiv:2212.04505.
58. A. Al-Adulrazzaq et al., "Anisotropic electron scattering and Migdal effect in semiconductor detectors", —, 2026, arXiv:2607.06005.
59. C. Blanco et al., "Dark Matter Daily Modulation With Anisotropic Organic Crystals", PRD 104, 036011 (2021), arXiv:2103.08601.
60. Y. Hochberg et al., "Directional Detection of Dark Matter with Two-Dimensional Targets", PLB 772, 239 (2017), arXiv:1606.08849.
61. T. Emken, C. Kouvaris, I. M. Shoemaker, "Terrestrial Effects on Dark Matter-Electron Scattering Experiments", PRD 96, 015018 (2017), arXiv:1702.07750.

**Neutrino and other BSM**
62. T. Schwemberger, T.-T. Yu, "Detecting Beyond the Standard Model Interactions of Solar Neutrinos in Low-Threshold Dark Matter Detectors", —, 2022, arXiv:2202.01254.
63. M. D. Campos, W. Rodejohann, "Testing keV sterile neutrino dark matter in future direct detection experiments", PRD 94, 095010 (2016), arXiv:1605.02918.
64. G. Fernandez-Moroni et al., "The physics potential of a reactor neutrino experiment with Skipper-CCDs: Searching for new physics with light mediators", —, 2021, arXiv:2108.07310.
65. A. Aguilar-Arevalo et al. (CONNIE), "Search for light mediators in the low-energy data of the CONNIE reactor neutrino experiment", JHEP 2020, 54, arXiv:1910.04951.
66. A. A. Aguilar-Arevalo et al. (CONNIE), "Searches for CEνNS and Physics beyond the Standard Model using Skipper-CCDs at CONNIE", —, 2024, arXiv:2403.15976.
67. A. A. Aguilar-Arevalo et al. (CONNIE, Atucha-II), "Search for reactor-produced millicharged particles with Skipper-CCDs at the CONNIE and Atucha-II experiments", —, 2024, arXiv:2405.16316.
68. Y. Gong et al., "Constraints on Axion-Like Particles with the Silicon Detector at a Nuclear Reactor", —, 2026, arXiv:2601.07448.
69. S. Perez et al., "Searching for millicharged particles with 1 kg of Skipper-CCDs using the NuMI beam at Fermilab", —, 2023, arXiv:2304.08625.
70. R. Essig et al., "Probing Millicharged Particles at an Electron Beam Dump with Ultralow-Threshold Sensors", —, 2024, arXiv:2412.09652.

**Backgrounds and excesses**
71. P. Du et al., "Sources of Low-Energy Events in Low-Threshold Dark Matter and Neutrino Detectors", PRX 12, 011009 (2022), arXiv:2011.13939.
72. P. Du et al., "Low-Energy Radiative Backgrounds in CCD-Based Dark-Matter Detectors", —, 2023, arXiv:2310.03068.
73. P. Adari et al., "EXCESS workshop: Descriptions of rising low-energy spectra", SciPost Phys. Proc. 9, 001 (2022), arXiv:2202.05097.
74. A. E. Chavarria et al., "The DAMIC excess from WIMP-nucleus elastic scattering", —, 2023, arXiv:2308.12176.

**Experimental results (Skipper-CCD)**
75. A. Aguilar-Arevalo et al. (DAMIC), "First Direct-Detection Constraints on eV-Scale Hidden-Photon Dark Matter with DAMIC at SNOLAB", PRL 118, 141803 (2017), arXiv:1611.03066.
76. A. Aguilar-Arevalo et al. (DAMIC), "Constraints on Light Dark Matter Particles Interacting with Electrons from DAMIC at SNOLAB", PRL 123, 181802 (2019), arXiv:1907.12628.
77. A. Aguilar-Arevalo et al. (DAMIC), "Confirmation of the spectral excess in DAMIC at SNOLAB with skipper CCDs", PRD 109, 062007 (2024), arXiv:2306.01717.
78. I. Arnquist et al. (DAMIC-M), "First Constraints from DAMIC-M on Sub-GeV Dark-Matter Particles Interacting with Electrons", PRL 130, 171003 (2023), arXiv:2302.02372.
79. I. Arnquist et al. (DAMIC-M), "Search for Daily Modulation of MeV Dark Matter Signals with DAMIC-M", PRL 132, 101006 (2024), arXiv:2307.07251.
80. K. Aggarwal et al. (DAMIC-M), "Probing Benchmark Models of Hidden-Sector Dark Matter with DAMIC-M", PRL 135, 071002 (2025), arXiv:2503.14617.
81. K. Aggarwal et al. (DAMIC-M), "Daily Modulation Constraints on Light Dark Matter with DAMIC-M", —, 2025, arXiv:2511.13962.
82. K. Aggarwal et al. (DAMIC-M), "Constraints on Sub-MeV Dark Matter from Solar Reflection with DAMIC-M", —, 2026, arXiv:2607.09352.
83. L. Barak et al. (SENSEI), "SENSEI: Direct-Detection Results on sub-GeV Dark Matter from a New Skipper-CCD", PRL 125, 171802 (2020), arXiv:2004.11378.
84. P. Adari et al. (SENSEI), "SENSEI: First Direct-Detection Results on sub-GeV Dark Matter from SENSEI at SNOLAB", —, 2023, arXiv:2312.13342.
85. I. M. Bloch et al. (SENSEI), "SENSEI at SNOLAB: Single-Electron Event Rate and Implications for Dark Matter", —, 2024, arXiv:2410.18716.
86. I. M. Bloch et al. (SENSEI), "SENSEI: A Search for Diurnal Modulation in sub-GeV Dark Matter Scattering", —, 2025, arXiv:2510.20889.
87. L. Barak et al. (SENSEI), "SENSEI: Search for Millicharged Particles produced in the NuMI Beam", —, 2023, arXiv:2305.04964.
88. D. Borah et al., "Light thermal dark matter models in the light of DAMIC-M 2025 constraints", —, 2025, arXiv:2509.16319.
89. M. Cirelli et al., "Direct and Indirect searches for DM-electron interactions in sub-GeV DM models", —, 2026, arXiv:2608.26467.
