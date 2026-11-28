# Near-threshold charge yield: what we use now and how to improve it

## What the pipeline uses now (`src/dmtargets/ionization.py`, `CascadeELF`)

A Monte Carlo of the hot-carrier cascade, built from the target's own DFT:

1. **First pair.** A deposit E creates one e-h pair. The excess E - E_g is shared between electron and hole in proportion to the joint
   density of states (DFT DOS).
2. **Competition.** Each carrier above threshold either impact-ionizes or emits an optical phonon.
   - **Impact ionization:** the rate is Γ_ee(E) = v(E)/λ(E), where λ is the inelastic mean free path from the material's own loss
     function (Ritchie/Penn dielectric formalism, the same ELF used for the DM rates). The energy lost per event is drawn from the ELF,
     so plasmons are included and decay into pairs.
   - **Phonon emission:** Γ_ph = π D² g(E - ħω)/(ρ ω), a deformation-potential rate with an energy-dependent DOS.
3. **The one free parameter.** D, a single phonon coupling constant, is fitted once to the measured high-energy pair energies of Si,
   Ge, GaAs, diamond and CdTe (3.8 % rms, 4.3 % leave-one-out).

The result is P(n_e | E) for each material. It replaces CCDarkSens's default: Si's p100K table, rescaled to other gaps with
ε = 2.67 E_g + 0.87 eV.

## Known weaknesses (including for Si)

| Issue | Why it matters near threshold |
|---|---|
| **Validation is against a model.** Our Si check is the p100K table, which is the Ramanathan–Kurinsky model (PRD 102, 063026, 2020), tuned to room-temperature photon quantum-yield data and extrapolated to 100 K. | No direct test against low-temperature, low-energy data. |
| **Random-k approximation.** Rates use the DOS only, with no momentum conservation. | In Si the real impact-ionization threshold is ~1.2–1.5 E_g, set by energy *and* momentum conservation on the real bands, not E_g. That shifts P(n ≥ 2 \| E) at 2–6 eV, the region light DM probes. |
| **Initial e/h energies come from the JDOS.** | A DM deposit at momentum q creates pairs with a q-dependent energy split; light and heavy mediators differ. Photon data (q ≈ 0) does not test this. |
| **One phonon constant D for all materials and energies.** | e-ph coupling is material- and band-specific (polar Fröhlich in III-Vs and Zintl compounds, intervalley in Si). D absorbs all of it. |
| **Temperature.** The gap and phonon occupations are taken at one temperature. | The measured Si ε rises from ~3.65 eV (300 K) to ~3.75 eV (100 K); the near-threshold shape moves with the gap. |
| **Fano factor.** It is predicted, not fitted. | Skipper-CCD measurements of ε and F in Si (Rodrigues et al.) are a direct test that we have not yet made. |

## Plan (ordered by payoff per effort)

1. **Si data benchmark (cheap; do first).** Collect direct measurements and compare the cascade with each:
   - photon quantum yield 3–50 eV (Canfield et al. 1998; Scholze et al. 1998/2000), checking the temperatures;
   - the Skipper-CCD ε and Fano factor (Rodrigues et al. 2021) and any low-T, low-energy pair-creation data from SENSEI/DAMIC-M;
   - the same comparison for p100K.

   This quantifies the "discrepancies even for Si" and tells us which physics item below matters most.
2. **Momentum-conserving impact-ionization threshold (moderate).** Use the DFT band structure on a dense k-grid to find, for each
   carrier energy, whether an energy- *and* momentum-conserving ionizing transition exists (Kane-type threshold). Replace the hard
   E_g threshold with this E_th(E) and the random-k Φ with the k-resolved final-state count. Validate on Si (the literature
   threshold is ~1.1–1.8 eV above E_g depending on direction).
3. **q-resolved initial state (moderate).** The response code already has band-resolved transitions. Tabulate the electron and
   hole energy distribution per (q, ω), so the cascade starts from the actual DM-produced pair. Run separate yield tables for
   heavy and light mediators.
4. **First-principles electron-phonon rates (large).** Replace D with DFT e-ph scattering rates (GPAW e-ph or EPW-style). This
   removes the last fitted constant; it is the step that makes the model predictive for new materials such as SrSn2As2 or ZrTe5.
5. **Temperature dependence.** Use the measured or ZPR-corrected gap at the operating temperature and phonon occupations at T.

Tests for every step: the 5-material pair-energy fit must not degrade, the Si Fano factor must stay near the measured value, and
the Si near-threshold curve must move towards the data from step 1, not towards p100K.

## Further improvements (added 2026-11-25, after the Lewis 2025 benchmark and the momentum-conserving threshold)

| | Improvement | Why | Cost |
|---|---|---|---|
| a | Vertical first pair for photon benchmarks | Photons create the first pair by a k-conserving optical transition; the cascade uses the JDOS split, so the Lewis comparison mixes a first-step error into the cascade test | small (optical transition energies from the DFT bands) |
| b | DM first pair from the q-resolved transitions (step 3) | DM transfers momentum; the e/h energy split differs from photons and between heavy and light mediators | moderate |
| c | Screened-Coulomb matrix element in the momentum-conserving rate | Constant \|M\|² overweights large momentum transfers; \|M\|² ∝ 1/(q² ε(q))² keeps it one FFT convolution | moderate |
| d | Momentum-conserving energy split after an ionization | The products' energies currently come from the JDOS; near threshold they are fixed by momentum conservation | moderate |
| e | Narrow-gap physics: discrete phonon steps (ħω ~ E_g), phonon absorption at T, thermal carriers; validate on HgCdTe/InAs avalanche-photodiode data | Our main targets have E_g of 30–630 meV, where the continuous-loss picture and Si-only validation are weakest | moderate |
| f | Uncertainty band from a fit with the measurement errors | Replace leave-one-out variants by a posterior over D and the threshold, propagated to the limits | small |
| g | First-principles e-ph rates (step 4) and a full-band Monte Carlo tracking k | Removes the last fitted constant; carriers keep their momentum between collisions | large |


## Round 7 result (2026-11-28)
Momentum-conserving impact-ionization factors (own DFT bands, 5 materials) change the Si near-threshold p2 by <= 0.015 (Lewis chi2 125 -> 118 with D fitted to pair energies). Fitting Lewis with one D pushes pair energies 9-16 % high (Si, Ge, GaAs). So the impact-ionization threshold is ruled out as the cause of the Lewis deficit; next suspects: the photon first-pair split / hole branch, surface or recombination losses specific to the Lewis measurement, temperature dependence. (Diamond factor-window bug fixed on the way: emax >= 2 Eg.)
