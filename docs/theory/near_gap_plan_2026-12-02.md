# Near-gap physics from first principles: what is new, what is missing, and how it enters the chain (2026-12-02)

User request (2026-12-02): limits for new materials without experimental input; continue the near-gap first-principles work,
validate it, and insert it into dmchain. Companion to `yield_model_next.md` (yield items a–g) and the Si phonon-assisted result in
`first_principles_directions_2026-11-26.md`.

There are two near-gap problems, on two sides of the rate:

| | Side | What goes wrong near the gap | Status today |
|---|---|---|---|
| **A** | **Signal**: the loss function W(q, ω) | Indirect-gap materials (Si, Ge, SiC, many Zintls) have no momentum-conserving transitions between E_g and the direct gap at the small q that light DM transfers. The physical strength there is **phonon-assisted**. RPA-DFT has no phonons; what it shows there is broadening leakage. | Si only, from **measured** absorption (`si_phonon_assisted_elf.py`): limits ×2–14 stronger at 0.4–0.8 MeV. Not predictive, and not in the chain. |
| **B** | **Response**: P(n_e \| E), the charge yield | How the first pair shares its energy (depends on q, so heavy and light mediators differ), the impact-ionization threshold, and the phonon losses of carriers near threshold. | In the chain: `CascadeELF`, one fitted constant D (5 materials, 4.3 % LOO). First-principles pieces exist outside the chain (`first_pair.QSplit`, `ii_kspace`, `eph.py`). |

## 1. Literature check (2026-12-02): what is already published

| Topic | Published | What is still ours |
|---|---|---|
| Pair energy from the loss function + e-ph rates | **Nielsen & Fischetti, arXiv:2610.16949 (Oct 2026)**: full-band MC, DFPT/EPW e-ph, TDDFT loss function; ε for AlN, SiC, Si (3.10 → 3.50 eV with GW/BSE), SiO₂. No P(n_e \| E), no Fano factor, no first pair, no dark matter, no narrow gap. Notes: `lit_nielsen_fischetti_2026.md`. | The **distribution** P(n_e \| E) and the Fano factor, near threshold, for dark-matter targets, automated for any material, validated on 5 pair energies plus the Si Fano factor and near-threshold yield. |
| DM rates with all-electron RPA + local fields | **QCDark2**, Dreyer, Essig, Fernández-Serra, Hott, Singal, PRD 114, 035003 (2026), arXiv:2603.12326. Si, Ge, GaAs, SiC, diamond. Yield: a phenomenological Si model (Ge: step formula). | A material-specific yield, and new materials end to end. |
| DM rates from material response functions | Hochberg, Khalaf, Lenoci, Ovadia, arXiv:2510.25835 (2025): all non-relativistic operators from charge/spin responses; Pr, WSi, Si, Al. Lindhard-model dielectric. No near-gap treatment, no yield. | n/a |
| Near-gap DM–electron response | Knapen, Kozaczuk, Lin, arXiv:2101.08263: near-gap effects "difficult to model"; suggest measurements. Hochberg, Lin, Zurek, arXiv:1608.01994: DM **absorption** near the gap is phonon-assisted. | **Phonon-assisted DM–electron scattering at finite q from first principles**: I found no published calculation. Not yet a claim: needs a fuller search (INSPIRE, citations of 1608.01994 and 2101.08263) before any write-up says "first". |
| First-pair energy split for DM vs photons | Not found. | `first_pair.QSplit` (vertical / light ~q⁻³ / heavy uniform). Same caveat: search more before claiming it. |
| Phonon-assisted optical absorption from first principles | Noffsinger et al., PRL 108, 167402 (2012): Si, Wannier-interpolated e-ph + second-order perturbation theory. Zacharias & Giustino, PRB 94, 075125 (2016): **special displacement method** (one supercell with special displacements gives the indirect absorption, Si/C/GaAs, arXiv:1604.02394; theory arXiv:1912.10929). | These are the methods for A; extending them from photons (q ≈ 0) to DM momentum transfers is the new part. |

## 2. Plan for A: phonon-assisted loss function, no measured input

**Physics.** At second order, a DM collision with momentum q can excite (n k) → (m k+q+Q) by absorbing or emitting a phonon (Q, ν):

    W_PA(q, ω) ∝ Σ_{k,Q,ν,n,m} |Σ_j [ g_{mj,ν}(k+q, Q) ρ_{jn}(k, q) / (ε_jk+q − ε_nk − ω ∓ ħω_Qν) + ρ_{mj}(k+Q, q) g_{jn,ν}(k, Q) / (ε_jk+Q − ε_nk ∓ ħω_Qν) ]|²
                 × (n_Qν + ½ ± ½) δ(ε_m,k+q+Q − ε_nk − ω ± ħω_Qν)

with ρ the density matrix elements ⟨m k+q| e^{iq·r} |n k⟩ that the response code already uses, and g the e-ph matrix elements that
`dmtargets.eph` already computes (GPAW finite displacement, LCAO). At q → 0, ρ reduces to the dipole matrix element and this becomes
the Hall–Bardeen–Blatt / Noffsinger optical formula, so measured absorption validates it directly.

**Two routes, both with existing code:**

| Route | How | Cost | Use |
|---|---|---|---|
| **A1 (main)**: second-order perturbation theory | `eph.py` g (Si: done on 7³ k and q; optical branches validated against the fitted D to 13 %) + density matrix elements from GPAW pair densities; only optical-ish modes need converged g (the acoustic ASR artefact matters: see HANDOFF, queue 29, so apply an acoustic sum-rule correction or a long-wavelength acoustic model first) | moderate; scales with N_k × N_Q × bands² | production for indirect-gap targets |
| **A2 (cross-check)**: special displacement (ZG) supercell | build the ZG-displaced supercell at T, run the **existing** response stage on it (no new physics code: the supercell folds Q into Γ, so phonon-assisted transitions appear as ordinary ones) | one supercell response per material (Si 3×3×3 conventional = 216 atoms is heavy on 4 cores; start at 2×2×2, 64 atoms, check convergence) | independent check of A1, no matrix-element bookkeeping |

**Validation (in order; each must pass before the next):**
1. **Si optical (q → 0), T = 135 K and 300 K**: ε₂(ω) from A1 against the measured indirect absorption (Rajkanan–Singh–Shewchun α(E, T), already in `subgap_light.alpha_rss`) over E_g–3 eV. Pass: within ×1.5 between 1.2 and 2.5 eV, with the right temperature dependence (the phonon-absorption branch freezes out). Noffsinger got this level.
2. **Ge optical** (indirect L, E_g 0.74 eV, direct Γ 0.89 eV: a narrow window, a harder test), against Macfarlane et al. absorption.
3. **A2 vs A1 at finite q** for Si: tests the finite-q extension where no data exist, and the "q-independent below 1 Å⁻¹" assumption of the measured-absorption estimate.
4. **Si limits**: A1 package vs the measured-absorption package (expected: same ×2–14 at 0.4–0.8 MeV if the estimate was right; the max()/q-independence made it an upper estimate).

**Chain insertion.** A `phonon_assisted` stage after `response` (MPI, optional):
- `phonon_assisted: {enabled: auto, T_K: 135, ...}`. `auto` runs it only when the gap is **indirect** by more than the phonon energy: validate's k_vbm ≠ k_cbm and (direct − indirect gap) > ~0.05 eV. That information is already in validation.json now (k_vbm, k_cbm, direct, indirect).
- Adds W_PA(q, ω) to the packaged response for E_g < ω < E_direct (the region where RPA has only leakage); above the direct gap the RPA term already dominates. Same scissor as the response.
- Reuses the e-ph displacement runs with the yield work (B3), so the supercell cost is paid once per material.

## 3. Plan for B: near-threshold yield without the fitted constant

| Step | What | Validation | Chain insertion |
|---|---|---|---|
| **B1** First pair from the DM transitions (items a, b) | `first_pair.QSplit` already samples (E_e, E_h) for vertical, light, heavy; feed `CascadeELF(first_pair=)` | photons: vertical split vs Lewis 2025 / Canfield near-threshold p2 (the Lewis deficit is still open after round 7; the photon first pair is the prime suspect) | `ionization.first_pair: auto` → separate tables per mediator (CCDarkSens already takes a table per card) |
| **B2** Acoustic sum-rule fix of the e-ph coupling | the finite-displacement LCAO acoustic g violates the ASR (×41 → ×96 with a bigger basis): correct it (subtract the uniform-translation response) or use a deformation-potential acoustic model from the same calculation | Si: all-branch rates within ~20 % of the optical-only result plus the known acoustic rate; ε(150 eV) back near 3.9 eV | prerequisite for B3 and A1 |
| **B3** First-principles phonon rates replace D | `eph.py` energy tables → `CascadeELF(phonon_rates=)`; per material, from the same displacement runs as A1 | the 5-material pair energies **without** fitting (pass: rms ≲ 8 %, vs 3.8 % fitted), Si Fano, Lewis p2; Nielsen–Fischetti's 3.50 eV (GW/BSE) as the external reference | `ionization.phonons: first_principles` (D stays the fallback when the displacement runs fail or are too large) |
| **B4** Narrow gap (item e) | discrete phonon steps when ħω ~ E_g, phonon absorption at T | HgCdTe / InAs avalanche data; ZrTe5 and SrSn2As2 are the targets that need it | automatic when E_g < ~10 ħω_LO |

## 4. Order of work (proposed)

1. B2 (acoustic sum rule): small, and A1 and B3 both need correct g.
2. A1 at q → 0 for Si, then step 1 of the A validation (measured absorption). This is the decisive test for the near-gap signal.
3. A1 at finite q + A2 cross-check for Si; then the Si limits with the first-principles W_PA.
4. Ge (A validation step 2, and B3 on a second material).
5. Chain stages: `phonon_assisted` (auto on indirect gaps), `ionization.phonons: first_principles`, `ionization.first_pair: auto`.
6. Literature: a proper INSPIRE search on phonon-assisted DM–electron scattering and on DM first-pair energy splits before any
   "new" claim in the write-up.
