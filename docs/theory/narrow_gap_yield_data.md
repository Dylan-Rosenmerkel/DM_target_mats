# Narrow-gap pair-creation data: measured benchmarks for the cascade Monte Carlo

Purpose: collect **measured** numbers that can test the impact-ionization cascade (`src/dmtargets/ionization.py`,
`CascadeELF`) for gaps of 0.03–0.6 eV, where silicon data says nothing. Companion to `yield_model_next.md`.

Compiled 2026-11-25. Every value below has a citation. Each row also states how well it was checked:

- **[FT]** read in the full text (arXiv PDF) during this search; the quoted text is copied from the PDF.
- **[ABS]** taken from a publisher or index abstract as returned by a search engine. The full text was **not** read.
  Check it before using the number quantitatively.
- **[2nd]** a value reported in a later paper's summary of the original work, with that later paper read in full text.
- **[CALC]** a theoretical or semi-empirical number (listed for context, not as a benchmark).

Network note: in this session only arXiv (and nothing else) could be fetched. ScienceDirect, Springer, Wiley, AIP, IOP,
ADS, OSTI, PMC, NTRS, the Kyoto University repository and the White Rose/Lancaster e-print servers were all unreachable.
Every [ABS] item therefore still needs a full-text check.

Gap conversions use E_g = 1.240 eV·µm / λ_cutoff. They are approximate (the cutoff is the 50 % response point and sits a
little below E_g).

---

## 1. Impact-ionization threshold energies (initiating carrier)

| Material | T, E_g | Threshold | Ratio E_th/E_g | Type | Source |
|---|---|---|---|---|---|
| InSb | 77 K, E_g ≈ 0.228 eV | "An accurate threshold value of 243 meV ± a few meV is given for the main process" (electron-initiated) | ≈ 1.07 | **[CALC]** semi-empirical, from a review of measured band-structure data; not a direct measurement | R. G. van Welzenis, *Appl. Phys. A* **26**, 157–163 (1981), "Thresholds for impact ionisation in InSb at 77 K", doi:10.1007/BF00614750 [ABS] |
| InSb | 300 K, E_g ≈ 0.17–0.18 eV | Photon-energy thresholds of the quantum efficiency: calculated ≈ 0.44 eV and 0.62 eV, "in reasonable agreement with measured values of 0.47 eV and 0.60 eV" | photon ≈ 2.7 E_g and 3.5 E_g | measured photon thresholds of the QE rise (the paper's own calculation vs. earlier measurement) | A. R. Beattie, *J. Phys. Chem. Solids* **23**, 1049–1056 (1962), "Quantum efficiency in InSb", doi:10.1016/0022-3697(62)90122-1 [ABS, wording from a search-engine summary of the abstract; verify] |
| InSb | 77 K | "Measurements of InSb internal quantum efficiency versus photon energy show two distinct thresholds", attributed to conduction-electron and light-hole impact ionization | — (numbers only in the paper) | measured QE(hν) plus model | A. R. Beattie, "Influence of the L-conduction band on the internal quantum efficiency of InSb" (1982; OSTI ETDE record 6133474); companion: A. R. Beattie, *phys. stat. sol. (b)* **111**, 1982, "Impact ionisation and quantum efficiency in InSb", doi:10.1002/pssb.2221110115 [ABS] |
| InSb (THz-driven) | 80 K and 200 K, ε_g ≈ 0.17–0.23 eV | Not measured: the paper **assumes** "the threshold energy ε_th ≈ ε_g", with quadratic scaling above it. It measured a carrier-density increase "ΔN/N of 700 % at 80K" | (assumed 1) | field-driven multiplication, not a threshold measurement | M. C. Hoffmann et al., *PRB* **79**, 161201(R) (2009), arXiv:0812.4754 [FT] |
| InSb (THz-driven) | 300 K | Model uses "the minimum energy ε_th = 0.17 eV" (= E_g) | (assumed 1) | model input; measured multiplication > 10 at the highest fields | S. Biasco et al., *PRB* **106**, 235201 (2022), arXiv:2208.07392 [FT] |
| Hg₁₋ₓCdₓTe, electrons | 80 K, cutoffs 2.2–10.8 µm | Device literature (HgCdTe e-APDs; Kinch ballistic model) uses an electron threshold of about E_g. A review states "a threshold energy for impact ionization of about a bandgap energy E_g for the electrons and about 2·E_g for the holes". Empirical gain–bias fit: threshold **voltage** V_th = 6.8 E_g (in volts per eV of gap) across the 2.2–10.8 µm devices | ≈ 1 (model-level) | inferred from APD gain vs. bias (deterministic, single-carrier gain); a threshold *voltage*, not a measured energy | J. D. Beck et al., SPIE **5564** (2004), doi:10.1117/12.565142; M. A. Kinch, J. D. Beck, C.-F. Wan, F. Ma, J. Campbell, *J. Electron. Mater.* **33**, 630–639 (2004); M. A. Kinch, *J. Electron. Mater.* (2008) "A theoretical model for the HgCdTe electron avalanche photodiode", doi:10.1007/s11664-008-0439-y [ABS/2nd via reviews] |
| Hg₁₋ₓCdₓTe, holes | x ≈ 0.7 (Δ_so ≈ E_g) | "the threshold energy for hole-initiated impact ionization (E_ih) reaches the smallest possible value (E_ih = E_g)" when the split-off energy equals the gap | 1 (resonant case) | band-structure argument, used to explain SWIR hole APDs | quoted in reviews of HgCdTe APDs (e.g. *Opt. Quant. Electron.* 2020, doi:10.1007/s11082-020-02290-z) [ABS] |
| n-HgCdTe | low T | Hot-electron relaxation through impact ionization into traps, from photo-excited (laser) studies; value not retrieved | ? | measured | D. G. Seiler, J. R. Lowney, C. L. Littler, I. T. Yoon, M. R. Loloee, *J. Vac. Sci. Technol.* (1991), "Photoexcited hot electron relaxation processes in n-HgCdTe through impact ionization into traps" [bibliographic record only] |
| InAs | 300 K, E_g ≈ 0.35–0.36 eV | Gain from electron-initiated ionization "detectable at electric fields below 10 kV cm⁻¹ with useful gain observed at biases below 10 V". No threshold **energy** was found in the accessible text. (A search summary attributed "≥ 0.36 eV, the bandgap energy … the ionization threshold appears to be soft" to a Sheffield paper; this could not be confirmed and may be conflated with a 0.36 eV dark-current activation energy from Ker et al. 2012.) | ≈ 1 (expected) | measured ionization coefficients from APDs | A. R. J. Marshall, C. H. Tan, M. J. Steer, J. P. R. David, *APL* **93**, 111107 (2008), doi:10.1063/1.2980451; A. R. J. Marshall, J. P. R. David, C. H. Tan, *IEEE TED* (2010), doi:10.1109/TED.2010.2058330; earlier coefficients: Mikhailova et al. (Sov. Phys. Semicond.) [ABS] |
| PbTe / PbSe | — | **No measured carrier-initiated threshold found.** For photon-initiated thresholds in bulk PbSe/PbS, see Section 2. | — | — | — |

Context, not data: van Welzenis's 243 meV at 77 K (1.07 E_g) and the HgCdTe e-APD picture (E_th ≈ E_g) both reflect the
same physics. In very non-parabolic, light-electron/heavy-hole Kane bands the momentum-conserving electron threshold sits
just above E_g, unlike the ≈ 1.5 E_g of the parabolic, equal-mass estimate. The cascade MC should reproduce E_th ≈ (1.0–1.1)
E_g for electrons in InSb and HgCdTe (x ≈ 0.2–0.3) once a momentum-conserving threshold is in place (plan item 2 in
`yield_model_next.md`).

---

## 2. Photon quantum yield (pairs per absorbed photon) in narrow-gap photodetectors

| Material, device | E_g, T | Where the yield exceeds 1 | Yield values quoted | Type | Source |
|---|---|---|---|---|---|
| HgCdTe, JWST NIRSpec H2RG, **5 µm cutoff** | E_g ≈ 0.25 eV (cryogenic; T not retrieved) | "quantum yield exceeds unity for photon energies Eγ > (2.65 ± .2)Eg" ("This corresponds to λ ≲ 2 µm for NIRSpec's 5 µm cutoff HgCdTe") → onset ≈ 0.66 eV | Per Givans et al. [FT]: the Rauscher fit "implies a quantum yield … of 1.65 at 600 nm and 1.27 at 1 µm (photon energy of 5× the band gap energy …)"; NIRSpec arrays "show a ∼30% probability [of 2 pairs] at E − E_t = 0.6 eV". Full curve: Rauscher et al. Fig. 7 (figure only) | measured (QE vs. λ) | B. J. Rauscher et al., *PASP* **126**, 739 (2014), "New and Better Detectors for the JWST Near-Infrared Spectrograph", doi:10.1086/677681 [ABS for the 2.65 E_g quote; values at 600 nm and 1 µm are 2nd via Givans et al.] |
| HgCdTe, NIRSpec flight system | 5 µm cutoff | "The PCE contribution from the detector array exceeds unity at wavelengths below 1.4 µm due to multiple electrons being released for sufficiently energetic photons." | — | measured (system throughput) | P. Jakobsen et al., *A&A* **661**, A80 (2022), doi:10.1051/0004-6361/202142663, arXiv:2202.03305 [FT] |
| HgCdTe, H2RG, **5.5 µm cutoff** | E_g ≈ 0.226 eV | Apparent QE > 1 "between 1.4 µm and 2.4 µm", interpreted as quantum yield > 1. Summaries report a "kink" in the yield near 0.65 eV, close to the free-particle impact-ionization energy ≈ 2.8 E_g ≈ 0.63 eV used in the paper | (values in figures) | measured; the authors' two-state yield model fails at longer λ | P. R. McCullough, M. Regan, L. Bergeron, K. Lindsay, *PASP* **120**, 759–776 (2008), "Quantum efficiency and quantum yield of an HgCdTe infrared sensor array", doi:10.1086/590161 [ABS; the 0.65 eV/2.8 E_g detail is from search summaries, verify] |
| HgCdTe, Roman H4RG-10, **2.5 µm cutoff** | E_g ≈ 0.50 eV (cryogenic; T not retrieved) | "we observe a threshold at λ⁻¹ ≈ 1.2 µm⁻¹ (λ ≈ 830 nm), where the photon has approximately 3 times the band gap energy" (≈ 1.49 eV) | "at 500 nm or 0.6 eV above threshold, the probability of collecting 2 holes is only ∼4%". At 500 nm: "ω ∼ 3.5 − 3.9%". The yield peaks at λ⁻¹ ∼ 1.8 µm⁻¹ (≈ 560 nm) and then falls, which the authors attribute to absorption in the wider-gap buffer layer | measured (flat-field correlations) | J. J. Givans et al., *PASP* (2022), doi:10.1088/1538-3873/ac46ba, arXiv:2110.08155 [FT] |
| InSb photodiodes/photoconductors | 0.17–0.23 eV | Two thresholds in QE(hν) (see Section 1: measured ≈ 0.47 and 0.60 eV at 300 K) | values in the papers only | measured | A. R. Beattie (1962, 1982) as above; J. Tauc & A. Abrahám, *Czech. J. Phys.* (1959), "The quantum efficiency of the internal photo-electric effect in indium antimonide"; J. Tauc, M. Šmirous, A. Abrahám, *Czech. J. Phys.* (1954) [bibliographic only] |
| **PbS** bulk (commercial polycrystalline photocells/films) | E_g ≈ 0.41 eV, 300 K | "emerging from a threshold ħω ≈ 2eV" (≈ 4.9 E_g) | "rising approximately linearly to y_cm^bulk ≈ 2 at ħω = 6eV". Original abstract: quantum sensitivity "roughly constant for wavelengths greater than 0.6 µ, but rises linearly with photon energy at shorter wavelengths". Caveats from Nair et al.: films not characterized, possible oxidation, sensitivity to systematic errors | measured photoconductive response, 0.2–2.0 µm | A. Smith & D. Dutton, *J. Opt. Soc. Am.* **48**, 1007–1009 (1958), "Behavior of lead sulfide photocells in the ultraviolet" [ABS]; numbers via G. Nair et al., *PRB* **78**, 125325 (2008), arXiv:0806.1966 [2nd, FT] |
| **PbSe** and PbS bulk (~1 µm single-crystal films, ultrafast THz) | PbSe E_g ≈ 0.28 eV, 300 K | Experimentally observed activation energy threshold (AET) for CM in bulk PbSe ≈ **6 E_g** (≈ 1.7 eV) | QE vs. pump energy in the paper's figure only. "QE for both materials [PbS, PbSe] are approximately the same". CM per photon energy is more efficient in bulk than in nanocrystals of the same material | measured (THz photoconductivity) | J. J. H. Pijpers, R. Ulbricht, K. J. Tielrooij, A. Osherov, Y. Golan, C. Delerue, G. Allan, M. Bonn, *Nature Phys.* **5**, 811–814 (2009), doi:10.1038/nphys1393 [ABS]; "6E_g" via K. A. Velizhanin & A. Piryatinski, *PRB* **86**, 165319 (2012), arXiv:1110.4135: "there is a disagreement between the calculated, 3.7E_g, and experimentally observed, 6E_g, AET" [2nd, FT] |
| InAs | 0.35 eV | **No measured photon quantum-yield curve found.** | — | — | — |

### Mean pair-creation energy implied by photon data
None of the sources above quotes ε from photon data. The high-energy slopes are too short to define ε: PbS rises about
linearly to 2 pairs at 6 eV, about 3 eV per extra pair above the 2 eV onset, but that is not an asymptotic ε.

---

## 3. Mean e–h pair creation energy ε with ionizing radiation

| Material | E_g, T | ε measured | Notes | Source |
|---|---|---|---|---|
| Hg₁₋ₓCdₓTe, "8 HST WFC3 1.7 µm flight grade detectors" (substrate removed) | E_g ≈ 0.73 eV (just **above** the 0.6 eV target range), 145 K | "each Kα X-ray generates 2273 ± 137 electrons, which corresponds to a pair-production energy of 2.61 ± 0.16 eV" (⁵⁵Fe, weighted mean X-ray energy 5.9375 keV). ε/E_g ≈ 3.6 | "The uncertainties are dominated by our knowledge of the conversion gain". The value agrees with Alig & Bloom, ε = 2.73E_g + 0.55 (≈ 2.54 eV), "within a few percent". Average of 8 detectors, 2 excluded | O. D. Fox et al., *PASP* **121**, 743–754 (2009), arXiv:0906.0579 [FT] |
| InSb | 0.17 eV (300 K), ≈ 0.23 eV (≤ 77 K) | **No measured ε found.** The Kyoto group's InSb detectors (pn junctions, LPE crystals) resolve ²⁴¹Am alphas and ³He(n,p) products. Reported (LPE p-InSb, search-engine abstract summary): 5.5 MeV alpha energy resolution improved from 2.9 % to 2.4 % with applied bias, and 1.8 % at 24 and 42 K (5.486 MeV). The accessible material gives the gap-based expectation of better resolution than Ge, not an ε. | The pulse height versus a Ge or Si reference in these papers could yield ε. The repository PDFs (Kyoto KURENAI) were unreachable. | Kanno group, Kyoto (author list not verified), *Rev. Sci. Instrum.* **73**, 2533 (2002); **74**, 3968 (2003) ("operating temperatures up to 115 K", doi:10.1063/1.1599067); **76**, 023102 (2005); **78**, 056103 (2007); LPE InSb: *Nucl. Instrum. Meth. A* (2014), doi:10.1016/j.nima.2013.11.037; *NIM A* "Performance estimation of InSb compound semiconductor detectors as a function of active area using alpha particles" (ScienceDirect PII S0168900213015763) [ABS] |
| HgCdTe, 2.5 and 5 µm cutoff | 0.25–0.50 eV | **No published ε found.** ⁵⁵Fe events are routinely recorded in Teledyne H2RG/H4RG arrays (Mosby et al. 2020, *JATIS* **6**, 046001, arXiv:2005.00505), but they are used for gain and IPC with ε assumed. | Candidate measurement: ⁵⁵Fe peak in substrate-removed 2.5/5.3 µm arrays with gain set by photon transfer | — |
| InAs, PbTe, PbSe, PbS | — | **No measured ε found.** Klein's compilation (C. A. Klein, *J. Appl. Phys.* **39**, 2029 (1968)) and Alig & Bloom (*PRL* **35**, 1522 (1975)) may include a few narrow-gap points; their tables were not accessible here. | Check Klein 1968 Table I | — |

---

## Notes and caveats for using these as MC benchmarks

1. **HgCdTe is the only narrow-gap system with modern, quantitative, absolute yield data**, from astronomy arrays:
   - The 5 µm NIRSpec curve (E_g ≈ 0.25 eV) gives onset 2.65 ± 0.2 E_g, QY = 1.27 at 5 E_g and 1.65 at ≈ 8.3 E_g, and
     P(2 pairs) ≈ 30 % at 0.6 eV above onset. This sits in the target gap range.
   - The 2.5 µm Roman curve (E_g ≈ 0.50 eV) gives onset ≈ 3 E_g and only ≈ 4 % at 0.6 eV above onset. Its suppression
     is probably a device artifact (absorption in the wide-gap buffer). Do not use the blue end without modelling that layer.
   - The two disagree when scaled by E_g. That disagreement is itself a test: the MC should *not* predict pure E_g scaling,
     because the E₁ critical point and the higher bands do not scale with x.
2. The photon onset (2.65–3 E_g) is much higher than the carrier threshold (≈ E_g). This is expected: the photon energy is
   split between electron and hole by the optical joint DOS, and only the electron (light mass) can ionize near E_g. The
   MC must reproduce both numbers, which makes them a good joint test of the energy-partition step and the threshold.
3. Lead salts: the bulk PbSe/PbS onset is high (≈ 6 E_g, Pijpers 2009; ≈ 2 eV ≈ 5 E_g in old PbS photocells). This is
   attributed to the asymmetric, mirror-like L-valley bands. It is a useful, quite different test case from the Kane-band
   III-Vs and HgCdTe.
4. InSb QE(hν) data exist (Tauc & Abrahám 1959; Beattie 1962/1982) but only as figures in old papers. The two
   thresholds (≈ 0.47 and 0.60 eV at 300 K) are the only numbers retrieved, and only from an abstract summary.
5. ε for genuinely narrow gaps (< 0.6 eV) appears **not to have been measured** in the literature reachable here. The
   closest is 1.7 µm HgCdTe (E_g ≈ 0.73 eV): ε = 2.61 ± 0.16 eV.
6. Temperature: the astronomy arrays run at about 40–145 K. The PbS, PbSe and old InSb data are at 300 K. The MC must use
   E_g(T) for each.

## Summary: what is usable as a quantitative benchmark

| Priority | Benchmark | Quantity for the MC | Status |
|---|---|---|---|
| **A** | Fox et al. 2009 (HgCdTe, 1.7 µm, 145 K) | ε = 2.61 ± 0.16 eV at E_g ≈ 0.73 eV (high-energy limit, X-ray) | full text checked; slightly above the target gap range |
| **A** | Rauscher et al. 2014 (HgCdTe, 5 µm, E_g ≈ 0.25 eV) | QY onset (2.65 ± 0.2) E_g; QY(5 E_g) ≈ 1.27; QY(≈8 E_g) ≈ 1.65 | onset from the abstract; QY values via Givans et al. (full text). Digitize Fig. 7 of Rauscher for the full curve |
| **A−** | Givans et al. 2022 (HgCdTe, 2.5 µm, E_g ≈ 0.50 eV) | onset ≈ 3 E_g (≈ 1.49 eV); P(2) ≈ 4 % at 0.6 eV above onset | full text checked; blue end affected by the buffer layer |
| **B** | Pijpers et al. 2009 (bulk PbSe/PbS, 300 K) | CM onset ≈ 6 E_g in PbSe; QE(hν) in a figure | onset via a second-hand full-text quote; needs the Nature Phys. figure |
| **B** | Smith & Dutton 1958 (PbS photocells) | onset ≈ 2 eV; QY ≈ 2 at 6 eV, about linear | old, uncharacterized films; qualitative check only |
| **C** | van Welzenis 1981 / Beattie 1962, 1982 (InSb) | electron E_th ≈ 243 meV ≈ 1.07 E_g (77 K, semi-empirical); QE thresholds ≈ 0.47 and 0.60 eV (300 K) | abstracts only; needs full text |
| **C** | HgCdTe and InAs e-APDs | E_th ≈ E_g for electrons (model-level); V_th = 6.8 E_g gain fit | indirect; tests transport plus threshold, not ε |
| — | ε for InSb, InAs, Pb salts, HgCdTe with E_g < 0.6 eV | none measured (found) | **gap in the literature**: a real opportunity for a measurement |

Recommended next actions:
- With network access to ScienceDirect, Springer, Wiley, AIP and ADS, get the full texts of Rauscher 2014 (Table 2 and
  Fig. 7), McCullough 2008, Pijpers 2009, Beattie 1962/1982, van Welzenis 1981 and Kanno 2002–2007. Digitize the QY curves.
- Run the cascade MC for HgCdTe at x ≈ 0.30 (5 µm) and x ≈ 0.44 (2.5 µm), PbSe and InSb. Compare: (i) the photon-QY
  onset and slope, and (ii) ε at X-ray energies, against Fox 2009 at x ≈ 0.55.
