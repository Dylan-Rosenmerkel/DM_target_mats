# Physics audit of the Auger calculation (direct + phonon-assisted), 14 Dec 2026

Scope: `direct_eeh.py`, `phonon_auger.py`, `epw_wannier.py`/`wannier_gauge.py` (ingredients), `analyze_pa.py` (extrapolation),
and how the result enters the collection model (`predict_cce` Auger law, explainer Sec. "Step 4a").

## 1. Bottom line

* The **formulas and code are right** where they could be checked: prefactor, spin counting, momentum bookkeeping,
  the four phonon legs with direct and exchange pairings, energy denominators, phonon occupations, gauge consistency.
  The direct coefficient agrees with an independent route (QE wavefunctions) and with the published calculation.
* The **temperature dependence of the phonon-assisted part is physical**: it falls from 300 K to 135 K by 0.47, exactly
  what the population of the 17 meV transverse-acoustic phonons gives (0.51).
* Three things limit how far the result can be trusted **as an input to the collection model**, in order of importance:
  1. **The calculated total is ~3x below the measured 300 K coefficient** (physical units: 0.84 vs 2.8 x 10^-31 cm^6/s).
     The model applies the *calculated* 135 K / 300 K ratio to the *measured* size, which silently assumes the missing
     two thirds have the same temperature dependence. If the missing part is temperature-independent, the ratio is
     ~0.89, not 0.68 (and the 50 % depth moves by about +0.07 um).
  2. **Impurity-assisted Auger is not included.** In this layer (10^19 - 2.5 x 10^20 phosphorus/cm^3) the screened
     potential of the ionized donors supplies momentum as effectively as phonons, or more, for momentum transfers below
     ~0.5 1/A. It is temperature-independent and grows with doping: a strong candidate for both the missing magnitude and
     the flat temperature dependence measured by Dziewior and Schmid.
  3. **The eta -> 0 extrapolation at 135 K is fragile**: the eta range (5-40 meV) straddles kT = 11.6 meV, where the
     assumed form a/eta + b is not guaranteed; the result moves by up to 3x between fit forms at 10^20.

## 2. What was checked and is correct

| item | how checked | result |
|---|---|---|
| Prefactor C = (pi/4 hbar) <...>, A^6 -> cm^6 | re-derived from R = (1/V)(2pi/hbar) sum f f (1-f)(1-f)|M|^2 delta with n = (2/V) sum f | correct |
| Coulomb element m_d = sum_G W(k1-k3+G) rho_31(G) rho_42(-G) | re-derived from Bloch functions, k4 unfolded | correct, signs of G consistent |
| Spin counting [|Md-Mx|^2 + |Md|^2 + |Mx|^2] | second-quantized derivation, unordered initial pairs | correct; published values carry an extra factor 2 |
| Valley classes 1/6, 1/6, 4/6; electron pool = half box with bands 4-5 | symmetry (bands 4 and 5 mirror at X); n_check vs target density | correct |
| Hole statistics (Boltzmann, VBM = 0, top three bands) | code | correct for minority holes |
| Phonon-assisted amplitude: 4 legs x (direct, exchange), denominators E_i - E_int + i eta | second-order perturbation theory, each time ordering | correct; momentum of each intermediate state and W argument checked leg by leg |
| Emission and absorption share g(k, Q); occupations N and N+1 | e-ph Hamiltonian g c+ c (b_Q + b+_-Q) | correct |
| Gauge: g and Bloch functions use the same U(k); phonon-eigenvector phase common to all legs | code | interference between legs is gauge-invariant |
| Wavefunctions off the coarse grid | norm within 0.5 %; overlaps with QE >= 0.983 (median 0.9995) | correct |
| Direct C, Wannier vs QE route on identical triples | `check_wfc_route.py` | ratio 0.97 (xx), 1.00 (xy) |
| Direct C vs Bushick & Kioupakis (300 K, 10^18) | published counting | 9.0 vs 8.6 x 10^-32 (5 %) |
| Classes with no direct process show no 1/eta divergence | x-x class: C_pa independent of eta (3.2 x 10^-33 at all eta) | exactly as resonance theory predicts |
| e-ph matrix elements localized (6^3 q grid adequate) | decay.epmate/epmatp | ~500x decay across the supercell |
| No free-carrier screening of W | electron plasma energy (0.2 eV at 10^20) << energy transfer (1.1 eV): electrons cannot follow | appropriate |

## 3. Issues that change numbers

### 3.1 Absolute size vs measurement, and what the model assumes  (largest effect)
* In physical units, calculated total at 300 K / 10^18: 0.84 x 10^-31 (direct 0.41 + phonon-assisted 0.42).
  Measured (Dziewior-Schmid, degenerate n-Si): 2.8 x 10^-31; at 10^18 the measured value is even higher (Coulomb
  enhancement, Altermatt: x1.4). The explainer's phrase "1.7 x 10^-31 in the published counting, below 2.8" compares a
  convention-dependent number with a physical one; the correct statement is "3.3x below" (or 1.7x if the published
  counting were the correct one; our derivation says it is not).
* The model uses C(135 K, n) = C_meas(300 K) x C_calc(135 K, n) / C_calc(300 K). This is right only if whatever is missing
  from the calculation scales like what is in it. Bracketing:

  | assumption about the missing ~2/3 | C(135 K)/C(300 K) at 10^19 |
  |---|---|
  | scales like the calculated total (current default) | 0.68 (ours), 0.66 (published model) |
  | temperature-independent (e.g. impurity-assisted, Sec. 3.2) | ~0.89 |
  | measured directly (Dziewior-Schmid, 77-400 K) | ~1.0 |

  The collection model's "Auger constant in temperature" variant (+0.10 um at 50 %) is the upper bracket.
* The 300 K reference is at 10^18, where the measured value is Coulomb-enhanced and the calculation is not; the
  reference should be at the doping of the measurement (>= 5 x 10^18). Queued: 300 K at 10^19 and 10^20
  (`run_auger_conv.sh`).

### 3.2 Impurity-assisted Auger is missing
* Same diagrams as the phonon-assisted process with g replaced by the screened Coulomb potential of one ionized donor,
  times the donor density, elastic (omega = 0), no phonon occupation.
* Order of magnitude (effective coupling squared per unit cell, momentum transfer q):

  | | q = 0.3 1/A | 0.5 1/A | 1.0 1/A |
  |---|---|---|---|
  | donors, 10^19 cm^-3 | 6 x 10^-3 eV^2 | 9 x 10^-4 | 6 x 10^-5 |
  | donors, 10^20 cm^-3 | 4 x 10^-2 | 7.5 x 10^-3 | 6 x 10^-4 |
  | phonons (|g| ~ 50 meV, 2N+1 ~ 1.6) | 4 x 10^-3 | 4 x 10^-3 | 4 x 10^-3 |

  Comparable to or larger than the phonon channel at the doping of the collection layer, and temperature-independent.
  Can be computed with the existing code (swap g for V_imp rho_mn(Q)); this is the most important missing piece.
* **Implemented** (`phonon_auger.py --mode imp`, 14 Dec). First test, 135 K / 10^19, k = 60: perpendicular-valley class
  1.4 x 10^-33 cm^6/s, eta-independent (phonon-assisted: 1.9 x 10^-32); opposite valleys negligible (needs large Q,
  where the donor potential is weak); same valley dominated by the resonant 1/eta part, finite part not yet resolved.
  So at 10^19 it is probably a <~10 % correction; the order-of-magnitude table above overstates it because most of the
  needed momentum is large. It scales with the donor density: production runs at 10^19, 3 x 10^19, 10^20 (135 K) and
  300 K queued (`run_auger_imp.sh`).

* PRODUCTION RESULT (Dec 15, k = 1500, eta 5-40 meV), in units of 1e-33 cm^6/s, fit a/eta + b:
  135 K: 1e19 -1.4 +- 2.4; 3e19 0.4 +- 1.5; 1e20 3.3 +- 2.6. 300 K / 1e19: 1.4 +- 3.2.
  - All are consistent with zero. They are below about 5e-33 at 2 sigma, i.e. under 10 % of the total (~6e-32 at 135 K)
    even at 1e20.
  - Impurity-assisted Auger does NOT close the gap to the measured coefficient, nor the temperature ratio.

### 3.3 eta extrapolation
* The resonant part (a real phonon scattering followed by a direct Auger event) gives a/eta; the finite part b is the
  phonon-assisted coefficient. The form a/eta + b + O(eta) assumes the density of on-shell intermediate states is smooth
  on the scale of eta. Thermal initial energies smooth it on the scale kT: 26 meV at 300 K, but only 11.6 meV at 135 K,
  inside the fitted eta range 5-40 meV. Band-edge (square-root) structure then adds eta^-1/2-type terms.
* Symptom: 135 K / 10^20: b = 1.9 x 10^-32 (a/eta + b) vs -0.5 x 10^-32 (a/eta + b + c eta); xy class 1.5 vs 0.6.
* Because the bias is temperature-dependent it goes straight into the 135/300 ratio.
* Fix: the convergence run (eta down to 2.5 meV, 3x samples, correlated bootstrap) and quoting the spread of fit forms
  (with c eta, with c eta^1/2) as a systematic error.

### 3.4 Normalization of the phonon-assisted code by its own resonant part
* The coefficient a of the 1/eta divergence must equal C_direct x <hbar Gamma_1 + ... + hbar Gamma_4>/2, with Gamma_i the
  phonon scattering rates of the four particles. Fitted: a / C_direct = 29 meV at 135 K / 10^19.
  `check_resonant.py` computes the right-hand side from the same g. RESULT (96 direct-event states, 24 triples, 1200 final
  states per particle): predicted <sum hbar Gamma>/2 = 32.7 +- 1.2 meV against fitted 29.1 meV, so they agree to 11 %.
  Per particle: electrons 1 and 2 (at the band edge) 0.5 and 1.25 meV; hole 3 12.9 meV; hot electron 4 (about 1 eV) 50.7 meV.
  - This rules out a factor-2 or sqrt(2) error in g, in the phonon occupations, in the 4-leg sum or in the 2 pi/hbar
    bookkeeping of the phonon-assisted code. All of these would scale a and b together.
  - The 11 % residual is within the eta-fit systematic of Sec. 3.3: a and b are anti-correlated in the fit.
  - Remaining caveat: this checks the resonant (on-shell) part only. Errors that live only off-shell, such as the
    number of intermediate bands, are not tested. Those need the intermediate-band convergence run.
  Output: results/check_resonant_135_1e19.json.

* CONVERGENCE RESULT (Dec 15, 135 K / 1e19: 3x samples, eta down to 2.5 meV, correlated bootstrap): b = 2.51 +- 0.17;
  with c eta 2.44 +- 0.64.
  - The two fit forms now agree, so the 135 K value is settled at 2.5 +- 0.2 (earlier 2.07 +- 0.35 / 1.78 +- 2.2).
  - The open fit-form spread is now at 300 K: 4.25 vs 6.33 at 1e19, 5.19 vs 9.56 at 1e20 (a/eta + b vs with c eta).
    300 K needs the same convergence run.
  - Totals (direct + phonon-assisted, our counting = physical), 1e-32:
    - 135 K / 1e19: 3.33 + 2.51 = 5.84;
    - 300 K / 1e19: 4.03 + 4.25 = 8.28 (10.4 with c eta).
  - Ratio 135/300 = 0.71 (0.56 with the c eta form at 300 K), against about 1 measured (Dziewior & Schmid).
  - Absolute 300 K: 0.83-1.04e-31 against 2.8e-31 measured, i.e. 2.7-3.4x low.

## 4. Missing physics with smaller expected effect

| item | expected effect | direction / temperature dependence |
|---|---|---|
| Spin-orbit coupling absent in the Auger bands (split-off band 44 meV down) | 10-20 % on C; < 5 % on the 135/300 ratio | split-off holes depopulated at 135 K |
| Intermediate states limited to the 8 Wannier bands (off-resonant higher bands missing) | probably < 20 %, would raise phonon-assisted part | test: QE route with more bands on a few samples |
| PBE band shape 1.1 eV above the conduction minimum (final state 4); scissor only shifts | 10-30 % on C (final density of states) | weak in temperature |
| Valence screening static (eps(0) = 11.7; at 1.1 eV eps = 12.3) | rate -10 % | none |
| No quadrupole (long-range) correction to g | small: Auger needs large Q | none |
| Electron-hole Coulomb enhancement | x1.4 at 10^18 / 300 K, ~1 at >= 10^19 (screened) | larger at low T, low n: matters only in the deep, defect-dominated part of the layer |
| Measured high-doping trend C ~ n^-0.35 (Kerr-Cuevas) not reproduced (calculated C flat in n) | factor ~2 between 10^19 and 10^20 | affects the region within 0.5 um of the contact |

## 5. Numerics

* Statistical errors: direct 2-3 %, phonon-assisted 15-20 % (k = 2000); Gaussian delta converged to 2 % (6 vs 12 meV).
* Error on the extrapolated b previously ignored that all eta values reuse the same samples; fixed (correlated bootstrap,
  `phonon_auger.py`, 14 Dec).
* The importance weight P ignores |g|^2 and the resonance, so variance grows as eta -> 0; acceptable down to 2.5 meV
  with k = 6000.

## 6. Actions, in order

1. Read the normalization check (Sec. 3.4).
2. Implement impurity-assisted Auger in `phonon_auger.py` (mode `imp`), run at 135 K and 300 K for 10^19 and 10^20.
3. Convergence run + fit-form systematics for b (queued).
4. 300 K at 10^19 / 10^20 as the reference (queued); take the ratio at fixed density.
5. Update the collection model: C(135 K, n) from the calculated total including impurity-assisted, with the bracket of
   Sec. 3.1 as its systematic; correct the explainer's absolute comparison.
6. Electron-mobility check of the 12^3 couplings (EPW job running).

## Dec 16: Coulomb (e-h correlation) enhancement, coulomb_enh.py -> results/coulomb_enh.json, figures/pcc_coulomb_enh.png
Screened (Thomas-Fermi, Fermi-Dirac electrons) e-h attraction, continuum Sommerfeld factor |psi(0)|^2, thermally averaged;
e-e repulsion and excitons left out (upper estimate at high n, lower at low n). Sommerfeld check exact.
- g at 1e19 / 3e19 / 1e20: 2.68 / 2.05 / 1.73 (135 K), 2.97 / 2.19 / 1.75 (300 K). Not 1 at high n: the screening length
  (a*/4 - a*/8) still leaves (1 + 2/(kappa a*))^2-type enhancement. Altermatt's empirical g = 1 there by construction (C0 absorbs it).
- Absolute: 300 K / 1e19 calc 0.77e-31 -> 2.3e-31 with g (measured 2.8): most of the ~3x gap.
- T dependence: g(135)/g(300) = 0.90 at 1e19, 0.99 at 1e20 -> makes the ratio slightly lower, not flatter.
- Open: dynamic screening (Lindhard, weaker than TF at q ~ 1/a* -> more enhancement), e-e repulsion (less), excitons < 1e18.
