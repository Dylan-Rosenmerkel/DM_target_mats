# Physics explorations

Three questions the repository left open and one from the literature, worked through to a number, and a list of those that remain. Every result comes from a
script here; run it from this folder with the project environment (`source scripts/env.sh`).

| Question | Answer | Script |
|---|---|---|
| Can GPAW's spin-orbit coupling be trusted for Pb and Bi? | Yes, with the ZORA operator and at least 100 empty bands. The mean disagreement with Quantum ESPRESSO falls from 71 to 16 meV. | `soc_zora.py`, `soc_zora_report.py` |
| How good are our targets compared with the best material physics allows? | At best they reach 0.3 to 0.9 % of the limit set by causality and electron number. SrSn2As2 reaches 0.2 % at 100 keV, where Si, Ge and SrCd2Sb2 see nothing. | `sum_rule_bound.py` |
| Do thin Ge layers in Si follow one simple rule? | Yes. One square well of 0.88 eV, fitted to four DFT runs, gives 0.551 eV for Ge8; DFT gives 0.544 eV. | `thin_wells.py` |
| Can a resonant neighbour raise the critical temperature of a superconductor? | Not if it responds causally: the attraction gets weaker. The published formula predicts hundreds of kelvin. Our derivation, unreviewed. | `antishielding.py` |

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

## Open questions found while reading the repository

Ordered by what they would change. The first column says where the question comes from.

| Where | Question | What would answer it |
|---|---|---|
| `near_gap_plan_2026-12-02.md` | Phonon-assisted dark-matter scattering at finite momentum | Special-displacement supercells; the momentum-resolved response is now one click in DFT Studio |
| `HANDOFF.md`, band order | Is SrSn2As2 inverted (r2SCAN) or trivial (TB09)? The reach changes by up to 2.5 times for a light mediator above 30 keV | A hybrid or GW run with ZORA coupling, now that the coupling itself is no longer the largest error |
| `tb09_code_check_notes.md` | TB09 is lost when bands are read at fixed density | Wannier interpolation of the electron cycle's own grid |
| Section 2 above | Does a doped narrow-gap crystal combine a carrier plasmon with a usable gap? | Rate Lab with a two-component response; then the Auger lifetime |
| `rate_validation_darkelf.md` | Directional rates: Si changes by less than 0.1 % through the day. Do organic crystals do better? | TDDFT with every momentum for one molecule (done for benzene), then the crystal |

## Noticed, not changed

`docs/theory/near_gap_plan_2026-12-02.md`, line 21, quotes "Knapen, Kozaczuk, Lin, arXiv:2101.08263". That number belongs to Hochberg et al.;
the paper by Knapen, Kozaczuk and Lin is 2101.08275. arXiv could not be opened from this machine, so which of the two contains the quoted
words is still to be checked.
