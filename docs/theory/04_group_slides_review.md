# 04 — Review of the group materials-discovery slides (Jan 15 and May 15, 2026)

Source files: `docs/Group Meetings/materialsdiscovery_260115.pptx` and
`docs/Group Meetings/materialsdiscovery_260515.pptx`.

The decks hold the APL/JHU literature search, the modelling workflow, and a
substitution survey of band structures for *AM*₂*Pn*₂. This note does three things:
* records what is in the decks;
* reads the band-structure plots against the DM-target criteria in
  `02_material_criteria.md`;
* recommends what to do next.

> **Caveat on numbers.** The May deck gives band structures as images with no table of
> gaps. Values below are **read off the plots by eye (±30 meV)**. The functional is not
> stated on most slides; the Jan deck says the validation runs used r²SCAN with and
> without SOC. Treat every gap below as *qualitative* until the raw calculation output
> is collected.

---

## 1. January 15, 2026 deck: strategy and validation

**Screening philosophy.** The deck chooses *exploit* over *explore*:
* start from promising DM-target papers;
* make chemically sensible variations;
* spot-check with higher-fidelity DFT downstream of the existing high-throughput work;
* stay close to the experiment, e.g. SPLENDOR-like Zintl antimonides.

I agree with this choice. The high-throughput loss-function survey (Griffin+ 2025) is
limited by the size of the Materials Project dielectric set and by PBE gaps. The
narrow-gap regime we care about is exactly where PBE is least reliable.

**Workflow.**
1. Candidate compositions and structures: Inzani's *A*Sn₂As₂ (A = Mg, Ca, Sr, Ba) and
   SrSn₂P₂, plus new variants Na₁₋ₓSn₂P₂, MgSn₂P₂, CaSn₂P₂, BaSn₂P₂, mixed-A
   Sn₂P₂, and ML "chemical-similarity" suggestions.
2. Prescreen: availability and safety (avoid Li, Pb and Be). Stability check with
   MatterSim (planned).
3. Electronic structure: r²SCAN with and without SOC. Defects and doping later, via
   special quasirandom structures (SQS).

**Validation on Eu₅In₂Sb₆ (the SPLENDOR target).**

| Calculation | Indirect gap | Direct gap |
|---|---|---|
| Literature DFT | 20 meV | 40 meV |
| Our r²SCAN | 40 meV | 75 meV |
| Experiment | 60 meV | — |

**→ r²SCAN can underestimate a narrow Zintl gap by roughly a factor of 1.5–3.** Combined
with SrCd₂Sb₂ (0.56 eV calculated vs 0.63 eV measured), this gives two calibration
points. Both say r²SCAN gaps are lower bounds in this chemistry. *(Update 2026-10-17: the SrSn₂As₂ r²SCAN plot has no SOC — its gap is not a physical r²SCAN gap; T3.)* The 20–30 meV r²SCAN
gaps for SrSn₂(As,Sb)₂ in the CCD summary could therefore be 50–100 meV in reality,
which is consistent with Inzani's HSE06+SOC value of 70 meV for SrSn₂As₂. These two
regimes give very different DM reach (`03_calculations.md`).

**Synthesis reference.** Na₁₋ₓSn₂P₂ (Goto+ 2018) is made by solid-state reaction of
Na₃P + Sn + P at 400 °C in sealed quartz. It is air- and moisture-sensitive and must
be handled in a glovebox. This matters for detector integration: the Na-containing
members would need encapsulation.

**Extra reference in the deck that is not yet in `docs/`:** arXiv:2510.25835 (charge-
and spin-dependent DM responses beyond the dielectric function). Worth adding. It
matters for Eu-based (magnetic) candidates, see §3.

---

## 2. May 15, 2026 deck: substitution survey on *A*(*M*Pn)₂

**Plan stated in the deck.** Substitute same-oxidation-state species into Sr(SnAs)₂:
* A site: Eu²⁺, Yb²⁺, Sm²⁺.
* Sn site: Ni²⁺, Cu²⁺, Zn²⁺, Cd²⁺, Hg²⁺ (secondary: Fe²⁺, Co²⁺, Pd²⁺).
* Pn site: As → P and As → Sb for all.

The deck shows band structures for
* {Eu, Sm, Yb} × {Cd, Cu, Hg, Ni, Sn, Zn} × {As, P}, and
* Sr × {Cd, Co, Cu, Fe, Hg, Ni, Pd, Sn} × {As, P, Sb},

all on the rhombohedral (R-3m, SrSn₂As₂-type) k-path Γ–T–H₂–L–Γ–S₀–F–Γ. It also
reproduces DeStefano & Wang, PRB 103, 115207 (2021). Their PBEsol+SOC gaps for
*AE*Cd₂As₂ are about 0.17 eV (Ca), 0.10 eV (Sr) and 0.20 eV (Ba). The experimental
values are higher, about 0.2 eV (Sr) and 0.4 eV (Ba).

### 2a. Sr series, read from the plots

| Compound | What the plot shows | Gap (by eye) | DM-target verdict |
|---|---|---|---|
| **SrSn₂As₂** | Near-touching, band-inverted pair at Γ just above the dashed E_F | ≲ 50 meV | **Primary candidate.** The gap depends on the functional (see §1). |
| SrSn₂P₂ | Near-touching at Γ about 0.15 eV above dashed E_F; CB at L dips near the VB top | ~0 / slight overlap | Needs HSE. Inzani: 198 meV with HSE06+SOC. |
| SrSn₂Sb₂ | VB max at Γ (~+0.15), CB min at L (~+0.27); direct gap at Γ ~0.3 eV | ~0.1 eV indirect | **Does not match the "20–30 meV" in the CCD summary.** Check the functional and structure behind each number. |
| SrCd₂As₂ | CB min at Γ, VB max near Γ / Γ–S₀ | ~0.1 eV | Matches DeStefano (0.10 PBEsol). Measured ~0.2 eV. **Cd-113: 0.87 Bq/kg** |
| SrCd₂P₂ | Indirect (T → L) | ~0.6 eV | Intermediate gap. 1.1 Bq/kg (Cd-113) |
| SrCd₂Sb₂ | VB max near T, CB min at Γ | ~0.55 eV | Matches 0.56 r²SCAN / 0.63 eV measured. Crystals exist. 0.72 Bq/kg (Cd-113) |
| **SrHg₂As₂** | **Linear band crossing at Γ at E_F** | 0 (Dirac-like) | Interesting **Dirac reference**. Look for the SOC gap and strain or alloy (Hg→Cd) tuning. Toxicity/handling. |
| SrHg₂P₂ | Band overlap | metallic / semimetal | — |
| SrCu₂Sb₂ | VB at Γ and CB at L both near E_F | ≈ 0 (touching) | Semimetal. Cu here is formally Cu⁺, so the Zintl count does not close (§2c). |
| SrCu₂As₂, SrCu₂P₂ | Band overlap 0.1–0.3 eV | semimetal | Not suitable |
| Sr(Fe,Co,Ni,Pd)₂Pn₂ | Many bands through E_F | metal | **Not suitable.** Open d shells. These are the known ThCr₂Si₂-type metals and superconductor parents (e.g. SrFe₂As₂). |

### 2b. Eu, Sm, Yb series

Every Eu, Sm and Yb compound shows a **set of flat bands pinned at or just below E_F**:
the 4f manifold. In plain DFT the partly filled 4f⁷ (Eu²⁺) shell, and the 4f¹⁴ shell
of Yb²⁺ (which hybridizes too strongly without a correction), are put at E_F. **These
plots cannot be read for gaps.** Needed:
* **DFT+U** with U ≈ 5–8 eV on the 4f shell, or treat the 4f in the core (open-core);
* spin-polarized FM and AFM orderings for Eu²⁺;
* SOC.

Experiment shows that several of these are semiconductors once the f states are
handled correctly. EuCd₂As₂, for example, was proposed as a magnetic Weyl semimetal
but has been measured to be a semiconductor with a gap of roughly 0.7–0.8 eV. Yb²⁺
zinc and cadmium antimonides are known p-type thermoelectrics with gaps of a few
tenths of an eV.

The **dispersive bands away from the f manifold look a lot like the Sr analogues.**
EuSn₂As₂, SmSn₂As₂ and YbSn₂As₂ all show the same Γ-point inverted pair as SrSn₂As₂.
EuSn₂As₂ is in fact a known intrinsic magnetic topological insulator, which supports
this reading.

### 2c. Chemistry rule exposed by the survey

The *A*²⁺(*M*₂*Pn*₂)²⁻ layer is a Zintl phase. It is a closed-shell semiconductor only if
*M* is **d⁰, d¹⁰ or s²-lone-pair**: Mg²⁺, Zn²⁺, Cd²⁺, Hg²⁺, Sn²⁺ (and Mn²⁺ d⁵, which
is magnetic). Ni²⁺, Co²⁺, Fe²⁺ and Pd²⁺ (open d) and Cu (d¹⁰ only as Cu⁺, which
breaks the count) give metals. The survey confirms this cleanly. **Restrict future
*M*-site substitutions to the closed-shell set.**

### 2d. Structure-type issue

The deck itself says SrCd₂Pn₂ "supposedly should be P-3m1". That is correct:
* Zn, Cd, Mg and Mn compounds (SrCd₂Sb₂, SrZn₂Sb₂, EuCd₂As₂, YbZn₂Sb₂, Mg₃Sb₂, …)
  adopt the **CaAl₂Si₂ type (P-3m1)**, with one *M*₂*Pn*₂ slab per cell.
* The Sn compounds adopt the SrSn₂As₂ type (R-3m, Sn–Pn honeycomb bilayers).

The Cd, Zn and Hg band structures computed in the R-3m cell are therefore those of a
*hypothetical polymorph*. The real gap can differ a lot; compare 0.1 eV (R-3m SrCd₂As₂)
with DeStefano's P-3m1 result.

**Fix:** relax both prototypes for every composition, keep the lower-energy one (E_hull
from both), and plot P-3m1 band structures on the hexagonal path Γ–M–K–Γ–A–L–H–A.

---

## 3. Material-level red flags from `dmtargets.radioactivity`

Intrinsic activity of the element mix only (no U/Th/K contamination):

| Family | Activity | Source | Implication |
|---|---|---|---|
| *A*Sn₂Pn₂ (A = Na, Ca, Sr, Ba, Yb) | ~0 | — | Clean |
| *A*Zn₂Pn₂, SrHg₂As₂, SrCu₂Sb₂ | ~0 | — | Clean |
| Eu compounds | ≈ 3 mBq/kg | ¹⁵¹Eu α (4.6×10¹⁸ yr) | Acceptable |
| ***A*Cd₂Pn₂, EuCd₂As₂, YbCd₂As₂** | **0.7–1.1 Bq/kg** | ¹¹³Cd β⁻ (Q = 324 keV) | About 6×10⁴ decays/kg/day. Fine for prototyping. A kg-scale low-background detector needs ¹¹³Cd-depleted Cd, or accepts masking dead time. |
| ***Sm* compounds** | **3–5 × 10⁴ Bq/kg** | ¹⁴⁷Sm α (15% abundance) | **Disqualifying.** Drop Sm²⁺ from the plan. Sm²⁺ is also redox-unstable. |
| Eu₅In₂Sb₆ (SPLENDOR) | 33 Bq/kg | ¹¹⁵In β⁻ | Worth flagging to SPLENDOR. Fine for a sub-gram demonstrator. |

Pb is already avoided in the deck. If Pb compounds come back, modern Pb carries
²¹⁰Pb (22 yr), so ancient Pb would be required.

---

## 4. Recommendations (in priority order)

1. **Pin down the SrSn₂As₂ / SrSn₂Sb₂ gaps.**
   * Run HSE06+SOC and a dielectric-dependent hybrid (α = 1/ε∞) on the r²SCAN
     geometry, plus G₀W₀@HSE if affordable.
   * Benchmark the same protocol on Eu₅In₂Sb₆ (60 meV), SrCd₂Sb₂ (0.63 eV) and
     SrCd₂As₂ (~0.2 eV).
   * Report Z₂ at each level.
   * In parallel, the most decisive experiment is **FTIR absorption on grown crystals.**
2. **Compute the DM-relevant parameters for the shortlisted gapped compounds**:
   * ε∞ tensor (DFPT, ion-clamped) — **the reach depends on it about as strongly as on
     the gap** (`03_calculations.md`, §3);
   * Dirac velocity tensor v_F, cone multiplicity g, linear-range cutoff Λ;
   * q → 0 loss function on a dense (Wannier-interpolated) k-mesh, masked below the
     gap.
3. **Alloy tuning on the Sn side, not the transition-metal side.** Sr(Sn₁₋ₓ…)₂ is limited
   by the closed-shell rule. Better knobs within one prototype:
   * Pn alloying SrSn₂(As₁₋ₓPₓ)₂ and SrSn₂(As₁₋ₓSbₓ)₂;
   * A-site alloying (Ca, Sr, Ba)Sn₂As₂, which tunes buckling and hence v_F (Inzani);
   * strain.
   These cross the topological critical point continuously. Use SQS or VCA+CPA, and
   note that the CPA vs VCA critical x can differ by a factor of 2 (Pulkkinen 2025).
4. **Add the CaAl₂Si₂-type Zintl family with closed-shell M and no Cd**, e.g.
   (Ca, Sr, Ba, Yb)Zn₂(Sb, Bi)₂, and in particular **Mg₃(Sb₁₋ₓBiₓ)₂**:
   * Mg₃Sb₂ is a semiconductor (gap of a few tenths of an eV) and Mg₃Bi₂ a
     topological nodal-line semimetal, so the alloy tunes the gap through zero in one
     well-grown structure type;
   * light (low ρ_T, good per-kg rate), no intrinsic radioactivity, and mature crystal
     growth from the thermoelectrics community.
5. **Redo Eu and Yb with DFT+U and magnetism before drawing conclusions.** Eu²⁺
   compounds bring magnons and spin-dependent DM responses (cf. arXiv:2510.25835) as a
   bonus channel. Their magnetic order also makes the electronic gap temperature- and
   field-dependent, which complicates the thermal-noise budget.
6. **Drop Sm** (radioactivity) and **Fe/Co/Ni/Pd/Cu** (metallic). Keep Cd only for
   calibration crystals (SrCd₂Sb₂) unless isotopically depleted Cd is affordable.
7. **SrHg₂As₂** is a cheap check: an apparent Dirac crossing at E_F in a simple
   stoichiometric compound. Compute SOC and HSE to see whether a small gap opens, and
   get v_F. Mercury handling is a lab-safety question for Nick and George.
