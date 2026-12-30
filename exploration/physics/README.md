# Physics explorations

Five questions the repository left open and one from the literature, worked through to a number, and a list of those that remain. Every result comes from a
script here; run it from this folder with the project environment (`source scripts/env.sh`).

| Question | Answer | Script |
|---|---|---|
| Can GPAW's spin-orbit coupling be trusted for Pb and Bi? | Yes, with the ZORA operator and at least 100 empty bands. The mean disagreement with Quantum ESPRESSO falls from 71 to 16 meV. | `soc_zora.py`, `soc_zora_report.py` |
| How good are our targets compared with the best material physics allows? | At best they reach 0.3 to 0.9 % of the limit set by causality and electron number. SrSn2As2 reaches 0.2 % at 100 keV, where Si, Ge and SrCd2Sb2 see nothing. | `sum_rule_bound.py` |
| Do thin Ge layers in Si follow one simple rule? | Yes. One square well of 0.88 eV, fitted to four DFT runs, gives 0.551 eV for Ge8; DFT gives 0.544 eV. | `thin_wells.py` |
| Why does the GW answer for SrSn2As2 keep moving with the k-point grid? | The bands swap character closer to Γ than any grid can see. With that part integrated separately the drift stops. GW does not decide the band order: it lands on the transition, not far beyond it. | `gw_zero_momentum.py` |
| Can a resonant neighbour raise the critical temperature of a superconductor? | Not if it responds causally: the attraction gets weaker. The published formula predicts hundreds of kelvin. Our derivation, unreviewed. | `antishielding.py` |
| How many electrons does a struck nucleus shake loose in a crystal (Migdal effect)? | Fewer than the formula in use says: a quarter in silicon, 50 to 70 % in diamond and germanium. Two independent programs agree for silicon and diamond. Our analysis, unreviewed. | `migdal_coherence.py` |

## 1. Spin-orbit coupling of heavy elements

**The problem.** `data/benchmarks/soc_correction.json` found GPAW wrong by -281 meV for PbTe and +160 meV for Bi2Se3, and the project
has added a correction from Quantum ESPRESSO (QE) ever since.

**The cause.** GPAW adds the coupling after the electron cycle, with the operator (1/r) dV/dr **L·S**. Close to a heavy nucleus this grows
as 1/r^3 without limit. The ZORA form multiplies it by [1 - V/2mc²]^-2, which switches it off where the electron is relativistic.
A second, smaller effect: the coupling mixes in empty bands, and a dozen of them are not enough for 6p elements.

![Difference from Quantum ESPRESSO for eight crystals](figures/soc_zora.png)

| meV, GPAW minus QE | GaAs | InAs | Ge | InSb | GaSb | SnTe | Bi2Se3 | PbTe | mean size |
|---|---|---|---|---|---|---|---|---|---|
| Default operator, 12 empty bands | 3 | -1 | 14 | -29 | -37 | 42 | 160 | -281 | 71 |
| ZORA, 160 empty bands | 9 | 7 | 19 | 4 | -7 | 1 | -38 | 45 | 16 |

**What to do with it.** Use `soc_eigenstates(calc, zora=True)` (GPAW 26.11 or later). DFT Studio does. For Pb and Bi keep one QE run as a
check: 40 meV is still a large part of a 190 meV gap. PbTe is not fully converged at 160 empty bands (the gap still moves by 15 meV from
100 to 160, towards QE). The SrSn2As2 results of the project are not affected: its correction was 5 to 9 meV.

**Not shown.** The table takes the *change* between the operators from a cheaper grid (6x6x6, 350 eV) and adds it to the project's
reference values (8x8x8, 600 eV).

## 2. How far from the best possible target?

**The idea.** The crystal enters the electron-recoil rate only through its loss function W(q, ω) = Im[-1/ε] ≥ 0. Two sum rules hold at
every momentum, whatever the material: ∫W/ω dω ≤ π/2 (causality) and ∫W ω dω = π ω_p²/2 (number of electrons). The largest rate
compatible with both is a linear program with two constraints, which can be solved exactly. The approach is that of
[Lasenby and Prabhu](https://arxiv.org/abs/2110.01587); a first-principles version appeared as
[arXiv:2608.05282](https://arxiv.org/abs/2608.05282), of which only the abstract was read here. New here is the comparison with this
project's own computed targets.

![Computed rate divided by the sum-rule limit](figures/sum_rule_bound.png)

**What it says.**

- No target tested exceeds 1 % of the limit for either mediator, except the idealised carrier gas below, at 1.4 %.
- The reason is where the loss sits, not how much there is. At 1 keV/c the materials use 81 to 85 % of the causality limit, but almost all
  of it is the plasmon at 15 to 20 eV. Slow dark matter cannot reach that. In SrSn2As2 only 0.7 % of the limit lies within reach at 100 keV.
- Below 1 MeV the electron-number rule never matters. The best rate per kilogram then depends on the mass density alone, not on
  the chemistry. A light, small-gap material is better than a heavy one with the same spectrum.
- The ideal is one sharp loss peak near 0.1 to 0.3 eV. The natural candidate is the plasmon of a dilute carrier gas. For silicon doped
  with 10^20 donors per cm³ the limit fraction at 100 keV is 0.7 % (light mediator) and 1.4 % (heavy), 4 to 8 times better than SrSn2As2.
  But it has no gap, so the excitation cannot be collected as charge in a CCD: a calorimeter would be needed.

**So a better material is possible in principle, but it will not come from band-structure tuning of a clean semiconductor alone.** Within that
class SrSn2As2 is already the best of the four below 1 MeV.

**Checks.** The bound agrees with an independent solver (scipy `linprog`) to 5 parts in 10^4 at 48 combinations of mass, gap and momentum.
All stored loss functions obey both rules. The electron count includes valence and shallow d shells; deeper shells need more energy than
dark matter below about 100 MeV carries.

**Not included.** Phonons, spin-dependent interactions, and finite temperature. The carrier gas is an isotropic Mermin model with a
damping of 45 meV.

## 3. Thin germanium layers in silicon

`research/interfaces/dft/sige_well.py` computes the hole barrier of a few Ge layers inside Si, each run taking hours. A square well with one
common depth, fitted to three runs with pure Ge and one with alternating layers, describes them:

![Barrier against the number of layers](figures/thin_wells.png)

| | Ge1 | Ge2 | Ge4 | S8 | Ge8 | S16 |
|---|---|---|---|---|---|---|
| Used in the fit | yes | yes | yes | yes | no | no |
| DFT, isolated well (eV) | 0.026 | 0.115 | 0.300 | 0.198 | **0.544** | not computed |
| Square well, project's hole mass (eV) | 0.029 | 0.104 | 0.290 | 0.198 | **0.551** | 0.32 |
| Range over all fits (eV) | | | | | 0.53 to 0.65 | 0.32 to 0.36 |

**The test.** Ge8 agrees to 0.007 eV with the well that uses the project's hole mass (0.277 m_e). The upper end of the range came from a fit
with a free mass, which preferred 0.147 m_e and gave 0.650 eV. So Ge8 also speaks for the heavier mass: refitted with Ge8 included, the
free mass becomes 0.25 m_e.

**How blind it was.** The prediction was made without knowing the DFT value, but not before it existed. The result was committed on another
branch at 20:02 UTC on 2026-12-22; the prediction was computed at 20:05, in a checkout that did not have that commit.
An earlier version of this page said "before the runs finished". That was wrong.

**Why it matters.** The barrier sets the threshold and the operating temperature (about T = barrier / 5.9 meV). The model turns
hours of DFT into a design curve between 0.03 and 0.55 eV. It says nothing about the signal: according to `research/interfaces/README.md`, wells
with a barrier of 0.3 eV or more stay below today's limits, so the useful end of the curve is the thin one.

## 4. Resonant antishielding: can a neighbour raise the critical temperature?

**Status: our own derivation, not reviewed by anyone.** Read it as an argument to be checked, not as a settled result.

**The idea being tested.** [Kempa and Naughton](https://arxiv.org/abs/2408.03288) propose placing a superconductor next to a medium, for example a
metal-organic framework, whose dielectric function ε(ω) passes through zero near the phonon energies. They divide the Eliashberg function
α²F(ω) by |ε(ω)|², which is large near the zero, and find much higher critical temperatures. We know of no experiment that confirms it.

**What we asked.** The lattice contributes to the interaction in proportion to φ/ε², a product of response functions. Such a product is fixed by
its values at imaginary frequencies, the only ones that enter the Eliashberg equations. There every passive medium has ε(iν) ≥ 1. So the
attraction λ(iν) becomes λ(iν)/ε(iν)², which is smaller at every frequency. Using |ε|² instead of ε² keeps the enhanced part of the spectrum and
drops the negative part that belongs to it.

![Spectrum, critical temperature and pairing by the neighbour](figures/antishielding.png)

| Critical temperature (K), μ* = 0.10 | Alone | Formula with the modulus, highest value | Causal form, resonance of strength 1 |
|---|---|---|---|
| Aluminium | 1.18 | 242 (damping 1 meV), 17 (10 meV) | below 0.8 at every energy tried |
| MgB2, isotropic | 18.7 | 842 (damping 1 meV), 179 (10 meV) | below 2.0 at every energy tried |

- In a model of two oscillators that can be solved exactly, the attraction next to the resonance is 0.012 of the bare interaction; alone it is
  0.048. The causal form gives 0.0125. The formula with the modulus gives 0.030 to 0.29 and grows without limit as the damping shrinks.
- The neighbour can also pair the electrons through its own vibration. With this included, a weak resonance still lowers the critical
  temperature of MgB2 at all energies from 10 to 500 meV and all Coulomb couplings up to 1/2 (right panel).

**What could still rescue the effect.** The argument assumes a passive neighbour in equilibrium, one dielectric function without dependence on
momentum, and first order in the lattice response. It says nothing about surroundings that change the phonons, the charge density or the
density of states. DFT Studio offers both forms on the results page of every superconductivity run, so the claim can be tried on any material.

## 5. Is SrSn2As2 inverted? What GW really says

**The question.** SrSn2As2 is a topological insulator if two bands at Γ, 23 and 24, are in inverted order. PBE says they are. GW moves band 24
against band 23 by an energy d, and the order becomes normal once d is below -0.165 eV. The project computed d on three grids, saw it grow with
every step and extrapolated to about -0.3 eV: "leans normal, not settled".

**The cause of the drift.** In the plane of the layers the two bands exchange their character only 0.045 1/Å from Γ (left panel). A grid point
stands for a cell of 0.2 to 0.4 1/Å, so each grid treats that whole cell as inverted. The Coulomb interaction, which goes as 1/Q², is strongest
exactly there. Denser grids help slowly: halving the error takes eight times as many k-points.

**The way out.** The missing piece is an integral over overlaps of ordinary DFT states, which are cheap. We computed them at 987 momenta, evaluated
the integral once with the points and weights of each GW run and once accurately, and corrected the runs by the difference. Nothing is fitted to
the GW results.

![Overlaps near the zone centre, exchange, and GW shift before and after the correction](figures/gw_zero_momentum.png)

**The test.** Pure exchange has nothing that could be adjusted. As computed it varies by 1.3 eV between the grids 3³ and 8³ in GPAW and by 0.9 eV
between 4³ and 8³ in Yambo. Corrected, the values stay within 0.07 and 0.02 eV, and the two codes agree to 0.1 eV.

| GW shift d (eV) | 4³ | 6³ | 8³ | Old 1/K fit |
|---|---|---|---|---|
| GPAW, full frequency, as computed | -0.120 | -0.172 | -0.209 | -0.29 |
| corrected | **-0.096** | **-0.091** | **-0.102** | |
| GPAW, plasmon pole, as computed | -0.070 | -0.150 | -0.194 | -0.31 |
| corrected | -0.045 | -0.069 | -0.088 | |
| Yambo, plasmon pole, as computed | -0.073 | -0.100 | -0.123 | -0.17 |
| corrected | -0.138 | -0.154 | -0.168 | |

**A second check.** New GPAW runs that treat exchange and correlation alike, with a small cutoff of 50 eV, give +0.131, +0.100 and +0.049 eV on the
grids 3³, 4³ and 6³; corrected +0.014, +0.002 and -0.010 eV. The 6³ value was predicted before that run had finished, +0.04 to +0.06 eV. This is weaker
evidence than it sounds: carrying on the trend of the coarser grids would have given 0.06 to 0.07 eV.

**What it says.**

- The extrapolation to -0.3 eV is wrong. The full-frequency runs no longer drift, and with the step to infinite cutoff (-0.049 eV, from the
  project's 6³ run at 150 eV) GPAW gives **d = -0.145 ± 0.03 eV**. The transition is at -0.165 eV.
- Yambo ends on the other side: -0.17 eV, and about -0.20 eV with the known steps to more bands (-0.02) and full frequency (-0.015).
- **One-shot GW therefore does not decide the order.** It puts the material on the transition, within about 0.04 eV.
- The starting point matters as much. GW took its filled states from PBE, inverted near Γ, and that alone favours the inverted order by 0.017 eV.
  From a normal start the same estimate would be -0.18 eV instead of -0.145 eV, on the other side of the transition.

**What would settle it.** A self-consistent calculation (QSGW), started once from each order, with this correction; or a measurement: ARPES
on a cleaved surface, or how the gap responds to strain. Denser one-shot runs will not.

**For other materials.** Every GW gap of a crystal with inverted bands has this problem. Give exchange and correlation the same treatment
(`integrate_gamma='WS'` in GPAW). The default averages over a sphere instead of the flat cell of this lattice, and the sum over the 4³ grid then
comes out 0.4 eV too large before screening. DFT Studio does, and
warns when the gap before the correction is below 0.3 eV.

**Not included.** The corrected plasmon-pole values still drift by 0.03 to 0.04 eV, more than their error bars, which contain only the choice of
the dielectric constant and of the cutoff in momentum. The correction uses the static ε(Q), and only the part of the interaction without
local fields. Yambo's treatment of ε at Q = 0 was inferred from its input files, not from its code. The uncertainty of ±0.03 eV is a
judgement, not a standard deviation. Nobody has reviewed this section.

## 6. The Migdal effect in a crystal: the waves of the field do not add up one by one

**The question.** Dark matter that couples to nuclei gives an atom a push of a few eV to keV, too little to see. Now and then the push shakes
an electron loose, and that a Skipper-CCD can count. How often? The project's Higgs-portal limits below 100 MeV rest on the answer.

**The formula in use.** The moving ion drags its field along. [Knapen, Kozaczuk and Lin](https://arxiv.org/abs/2011.09496) write the field as
a sum of waves K = q+G and add up what each wave does alone, which needs only the loss function:

    dP/dω = (4α/ω⁴) ∫ d³K/(2π)³ Z² |v·K|²/K² Im[-1/ε(K, ω)]

**What is missing.** The waves K and K+G have a fixed relation: they come from one ion, and the electrons it shakes are bound to that ion.
Dropping the cross terms is exact only if the ion sat anywhere in the cell with equal probability. Close to the nucleus the field is strong,
but the outer electrons oscillate there, and the contributions of large K cancel. This is the reason why pseudopotentials work.

**The calculation.** We took the matrix elements of the whole field between Kohn-Sham states, screened by the electrons (random phase
approximation), in two programs that share no code and no atomic data:

- DFT Studio with GPAW: all-electron field inside the atoms, true nodes of the wave functions.
- `migdal_coherence.py`: a small plane-wave program with norm-conserving pseudopotentials; the operator is the gradient of the pseudopotential.

![Whole field divided by the published formula for three crystals](figures/migdal_coherence.png)

| Whole field / published formula | 4 eV | 5 eV | 7 eV | 10 eV | 15 eV | 20 eV | 25 eV |
|---|---|---|---|---|---|---|---|
| Silicon | 0.23 | 0.23 | 0.24 | 0.25 | 0.29 | 0.40 | 0.35 |
| Diamond | 0.62 | 0.62 | 0.66 | 0.68 | 0.64 | 0.53 | 0.50 |
| Germanium | 0.65 | 0.59 | 0.55 | 0.56 | 0.57 | 0.63 | 0.70 |
| GaAs, Ga atom | 0.64 | 0.62 | 0.54 | 0.52 | 0.57 | 0.67 | 0.69 |
| GaAs, As atom | 0.90 | 0.78 | 0.63 | 0.60 | 0.64 | 0.65 | 0.85 |
| Silicon, LDA: GPAW | 0.24 | 0.24 | 0.25 | 0.27 | 0.29 | 0.39 | 0.36 |
| Silicon, LDA: independent | 0.22 | 0.22 | 0.23 | 0.25 | 0.29 | 0.40 | 0.36 |
| Diamond, LDA: GPAW | 0.66 | 0.67 | 0.72 | 0.71 | 0.66 | 0.51 | 0.53 |
| Diamond, LDA: independent | 0.66 | 0.68 | 0.72 | 0.69 | 0.64 | 0.51 | 0.52 |

**What it says.**

- Silicon is hit hardest: the whole field gives a quarter of the published chance from 4 to 15 eV, and 35 to 40 % at 20 to 25 eV.
- There is no common factor. Diamond, germanium and gallium arsenide keep 50 to 70 %, the arsenic site up to 90 %.
- The two programs differ by at most 20 % in the chance itself and by at most 10 % in the ratio. This was tested for silicon and diamond. Germanium and GaAs come from
  GPAW alone: the small program did not reach a stable density for germanium with its 3d electrons.
- The project's `research/ldm_models/ldm/higgs_portal.py` uses the published formula and lets the charge grow from 4 to 14 near the nucleus. For silicon it is
  then 5 to 7 times above the whole field, so the Migdal limits there are too strong by about that factor. **They were not changed**: that should wait for
  a second pair of eyes.

**How sure is it?** The step from single waves to the whole field is textbook perturbation theory, and two programs agree. What they share: LDA
or PBE states, no attraction between electron and hole, a nucleus that recoils freely (recoil far above the phonon energies), and no electrons from
the core. Below about 4 eV the k-point grids are too coarse for a firm ratio. Nobody has reviewed this section. Two web searches (December 2026) found no
paper that makes the point; work from this year still uses the formula ([Si and GaAs](https://arxiv.org/abs/2607.06005),
[effective operators](https://arxiv.org/abs/2603.13052)). Only their summaries were read. Ask one of the authors before building on it.

## Open questions found while reading the repository

Ordered by what they would change. The first column says where the question comes from.

| Where | Question | What would answer it |
|---|---|---|
| `near_gap_plan_2026-12-02.md` | Phonon-assisted dark-matter scattering at finite momentum | Special-displacement supercells; the momentum-resolved response is now one click in DFT Studio |
| `HANDOFF.md`, band order | Is SrSn2As2 inverted (r2SCAN) or trivial (TB09)? The reach changes by up to 2.5 times for a light mediator above 30 keV | Not one-shot GW (section 5). Self-consistent GW started from each order, or ARPES |
| `tb09_code_check_notes.md` | TB09 is lost when bands are read at fixed density | Wannier interpolation of the electron cycle's own grid |
| Section 2 above | Does a doped narrow-gap crystal combine a carrier plasmon with a usable gap? | Rate Lab with a two-component response; then the Auger lifetime |
| `rate_validation_darkelf.md` | Directional rates: Si changes by less than 0.1 % through the day. Do organic crystals do better? | TDDFT with every momentum for one molecule (done for benzene), then the crystal |

## Noticed, not changed

`docs/theory/near_gap_plan_2026-12-02.md`, line 21, quotes "Knapen, Kozaczuk, Lin, arXiv:2101.08263". That number belongs to Hochberg et al.;
the paper by Knapen, Kozaczuk and Lin is 2101.08275. arXiv could not be opened from this machine, so which of the two contains the quoted
words is still to be checked.
