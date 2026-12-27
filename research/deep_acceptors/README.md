# Deep acceptors in silicon: a sub-gap dark-matter target without an interface (2026-12-22)

Research only: nothing here touches CCDarkSens or `src/`.

## The idea in plain terms

Every interface route tried so far (`research/interfaces/`) has the same two problems: the hole must cross a junction whose bands
do not line up, and the absorber is a film a thousand times thinner than the CCD. The user's own suggestion (2026-12-20: "like doping
with full intermittent layers of a dopant material?") points to the way out, with one change: **spread the dopant through the whole
wafer, and choose a deep acceptor.**

- An acceptor atom (indium) at low temperature holds one hole, bound by E_A = 0.156 eV.
- Dark matter that deposits more than 0.156 eV frees that hole. The hole is **already in silicon's valence band**, so the p-channel
  Skipper collects it. No junction, no band offset, no lattice mismatch, and it is all Si(100).
- The threshold is 0.156 eV instead of 1.17 eV. DM-electron scattering reaches 47 keV instead of 349 keV.
- Temperature sets the price: E_A must be ~6.5 meV per kelvin, or thermal holes swamp the signal.

Layers (delta doping) are worse than uniform doping: solubility caps the dopant count either way, and a dense sheet lets holes hop
between neighbouring atoms, which adds dark current.

## What is new and what is not

- **Not new:** doped Si as a sub-MeV target, and a doped Skipper-CCD, were proposed by Du, Egana-Ugrinovic, Essig and Sholapurkar
  (PRD 109, 055009; arXiv:2212.04504) for shallow n-type phosphorus (45 meV). They need T ~ 5 K and name the obstacle themselves:
  "conventional CCDs cannot operate at temperatures below ~70 K due to carrier freeze-out". Infrared CCDs on an extrinsic (Si:Ga, Si:In)
  substrate with a clean epitaxial layer for the CCD were patented in the 1970s (US 4,190,851; 4,142,198; 4,197,553).
- **Not found in our searches (three web searches, not a full literature review):** deep acceptors as the dark-matter target, the
  threshold-temperature trade-off, or their use with a hole-collecting Skipper. Do a proper INSPIRE search before claiming novelty.

## Expose cold, read warm (2026-12-22, second step): the CCD no longer sets the temperature

`device.py`, `scripts/cold_warm.py` -> `results/cold_warm.md`, `figures/cold_warm_bands.png`, `figures/switchable_reach.png`.

**Problem.** The dopant has to be cold (In 23 K, Ga 10 K, B 6 K), but a CCD cannot move charge below ~70 K.
**Way out.** Exposure and readout do not have to happen at the same temperature. Put a thin, lightly doped n layer between a standard
p-channel CCD and the doped target:

`gates | oxide | p channel | n epi, 30 um, 1e13 cm-3 | p-type Si:B, Si:Ga or Si:In, 650 um | back contact`

1. **Expose cold, barrier open.** The holes are frozen on their atoms, so the target is an insulator and the back bias (~73 V, SENSEI
   uses 70 V) pulls any freed hole through the n layer into the pixel, where it waits.
2. **Close the barrier, warm to 100-135 K, read as usual.** Warm, the target is an ordinary conducting p-type wafer. The n layer is then
   a 0.6-0.8 eV wall that keeps its holes out (< 1e-7 per pixel per day). The stored holes sit behind a 3 eV wall.
3. **Cool down, open, repeat,** about once a week (~6 J per gram of Si per cycle).

**The barrier is also an on/off switch for the target.** Closed while cold, holes freed in the target are recaptured and never
arrive, while the CCD, its clocks, its front layer and its amplifier behave exactly as before. Alternating on and off measures the
front-side background in the same device. This replaces the assumption "background known to 1 %" at no cost in reach (x1.02 in kappa).
What it does not remove is anything made inside the target: dark current of the dopant, infrared photons, Cherenkov light.

**What it buys: shallow dopants.** Their absorption cross section is ~7 (Ga) to ~17 (B) times indium's, and it peaks where
existing limits are weakest.

| target | exposed at | best gain on existing dark-photon limits (kappa) | better than all limits | gain if every event is counted as signal |
|---|---|---|---|---|
| Si:B, 0.5-2e16 cm-3 | 6 K | x24 - x49 at 0.045 eV | 0.045 - 0.14 (0.17) eV | x3.3 - x6.8 |
| Si:Ga, 0.9-3.9e16 | 10 K | x12 - x26 at 0.072 eV | 0.072 - 0.20 (0.23) eV | x1.7 - x3.6 |
| Si:In, 0.25-1.1e17 | 23 K | x1.6 - x3.2 at 0.21 eV | 0.17 - 0.23 (0.16 - 0.49) eV | below 1 |

One 1.39 g CCD, one year, half of it "on", SENSEI's 1.39e-5 e/pixel/day plus 2.9e-5 e/pixel per weekly image. Boron at 5e15-2e16 cm-3
is an ordinary 1-3 ohm cm p-type wafer (float-zone, for the low donor content). Lightest DM by scattering: 13 keV (B), 21 keV (Ga).

**A trap found on the way.** The acceptors next to the n layer stay ionised when the target freezes, and this frozen sheet holds the
barrier shut until the field in the target exceeds F0 (430-810 V/cm). With an n layer of 1e14 cm-3 it would take ~175 V. Hence the
light doping (1e13), and the bias must be lowered in steps during cool-down so that only the barrier needed at each temperature is left.

**The number that decides everything: dark current of the frozen target.** Thermal emission is negligible, but real Si:As infrared
arrays do not reach it: JWST/MIRI measures 0.07 e/s per 25 um pixel at 5e17 cm-3 and 6.7 K, 13 orders of magnitude above thermal. It
rises faster than the doping, as expected if neighbouring dopants overlap, so we dilute by 10-100x; the ranges above are two readings
of the MIRI numbers (overlap radius fitted, 41 A, or calculated, 19 A). Two arrays cannot prove that dilution works. To keep the
"every event counted" gain, the target must stay below ~2e-4 (B, pessimistic doping) or ~6e-5 (Ga) holes/pixel/day.
**First experiment: the dark current of a 1 ohm cm float-zone p-type wafer at 4-6 K.**

Also unverified: impact ionisation of shallow boron at 1 kV/cm, hole capture below 70 K (T^-1.5 assumed; collection 0.35 for B,
0.51 for Ga at 1e13 donors), and what thermal cycling does to the stored holes. Novelty: Du et al. suggest metal gates against
freeze-out; the 1970s Hughes patents run the CCD itself cold. We found no expose-cold/read-warm scheme in a handful of searches, which is
not a proof of novelty.

## Can it survive the dark counts? (`dark_model.py`, `scripts/dark_budget.py`, `results/dark_budget.md`)

![budget](figures/dark_budget.png)

Goal: every source below 1.4e-5 holes/pixel/day (SENSEI's rate). Targets: Si:B 1e16 cm-3 at 5 K, Si:Ga 2e16 cm-3 at 8.5 K, both with 1e13 donors and 1 kV/cm.

| source | size without care | what fixes it |
|---|---|---|
| Heat, isolated dopants | 4e-13 (B), 5e-13 (Ga) | nothing needed |
| Weakly bound holes (a dopant next to a stray charged donor) | 2e-8 (B), 4e-10 (Ga) | cool slowly: 1 h instead of 1 min per 10 % of temperature gives 10x. At 5e16 boron it grows to 6e-7 |
| Field pulling holes off the dopant | negligible at 1 kV/cm | keep every edge below ~3 kV/cm (B), ~7 kV/cm (Ga) |
| Warm light | must be blocked: walls below 10 K (B) or 16 K (Ga); room-temperature light suppressed to 1e-23 | closed cold box, no line of sight, filtered wires |
| Clock-induced charge | 4e-6 at one image per week | few long images; tri-level clocks give another 7x |
| **Edge of the back contact** (n+ or metal directly on the doped target) | **1 (B), 0.07 (Ga)** | a ~5 um lightly doped p layer (1e15 or less) under the contact: below 1e-15. Over-biasing alone does not cure it |
| **Light made by passing particles (Cherenkov, below the gap)** | **1.8e-4 (B), 8e-4 (Ga) at 140 dru** with clear faces | a light-absorbing doped back: 4.7e-5 / 1.4e-4, i.e. goal met below ~40 dru (B) or ~14 dru (Ga). Masks around tracks gain less than 2x (next section) |

- **The infrared arrays' dark current is probably not our limit.** They are doped 50x more heavily, so holes hop and refill the weak sites for ever.
  At 1e16 a weak site cannot be refilled: it fires once. This is a model result and needs the wafer test.
- **The largest dark source is particle light.** It is made in the target, so the on/off switch does not remove it. It scales with the high-energy
  event rate, which the same CCD measures. Next section: tracking the light in the real layer stack.
- **Recipe:** float-zone wafer, ~1e16 boron or 2e16 gallium, donors <= 1e13; n+ back contact, thick enough to absorb infrared light (~200 um, graded from 3e18), on a ~5 um spacer of p <= 1e15; cool over hours with the field off; switch the field on,
  dump the first image; expose about a week at 1 kV/cm; close the barrier; warm; read; alternate with barrier-closed weeks.
- **Why the back contact matters** (`contact.py`, `scripts/back_contact.py`, `results/back_contact.md`): a contact that blocks holes leaves a thin charged sheet in the
  target, and the sheet freezes in when the target freezes. Its field adds to the exposure field, so dopants at its edge sit in 5-6 kV/cm and slowly lose their holes to
  the CCD: ~1 hole/pixel/day in the first week, five orders above the goal, at any temperature because it is tunnelling. The edge field falls as the square root of
  the doping, and tunnelling is exponential in it, so a lightly doped spacer removes it. Boron needs <= 1e15 (2e15 passes only with the standard tunnelling mass);
  gallium tolerates 5e15. A 2 kV/cm over-bias for 1 h still leaves 2e-4 (B) and 1e-2 (Ga). A p+ contact would need a hole barrier above 29 meV (B) or 48 meV (Ga),
  which heavy doping does not guarantee, so it is not the safe choice. In the closed, warm state an n+ contact holds the target within ~1 V of the back bias.
  Mean-field model, WKB tunnelling without the Coulomb correction; the first test wafer should include a contact without spacer as a check.
- **Not modelled:** clusters of three or more dopants, stress and surface defects, heat from the warm-up cycle.
- Check: the model's Fermi level at T -> 0 is 0.98 e^2 N^(1/3)/eps (0.61 e^2/(eps r_s)), the textbook value for weak compensation.

## Light from particle tracks (`track_light.py`, `scripts/track_mask.py`, `results/track_mask.md`)

![track light](figures/track_mask.png)

Every electron above 23 keV makes infrared Cherenkov light in silicon, about 20 photons below the gap per event for a background that is flat to
1 MeV. Silicon's high index traps this light: it bounces between the faces until something absorbs it. If that is a boron or gallium atom, a hole
appears that looks like a signal. A Monte Carlo follows the electrons, the light cone and the reflections from the real layers.

| faces of the wafer | Si:B, holes/pixel/day at 140 dru | meets the goal below | Si:Ga | meets the goal below |
|---|---|---|---|---|
| clear oxide on both | 1.8e-4 | 11 dru | 8.0e-4 | 2 dru |
| polysilicon gates, 1 um n+ back | 6.8e-5 | 29 dru | 3.0e-4 | 6 dru |
| polysilicon gates, thick doped back (20 um at 3e18, then 200 um at 1e19) | 4.7e-5 | 41 dru | 1.4e-4 | 14 dru |

- **Masks around tracks hardly help.** The trapped light travels many millimetres sideways: with clear faces 80 % of the holes appear more than 2 mm from
  the track. Even with the thick doped back a mask that costs half the exposure gains 1.3-1.8x in rate. This corrects our earlier list, which named masks as a fix.
- **A doped back is the better fix.** Free electrons absorb infrared light and cannot send a hole to the CCD. Doped silicon has almost the same index as the
  target, so the light enters it instead of being reflected. It does not weaken the signal, which is absorbed locally in the target.
- **What it means for the wafer.** With 50 dru, one image per week and a mask that keeps half the exposure: boron 1.2e-5 (meets the goal), gallium 3.7e-5 (2.7x too high). Gallium needs ~20 dru.
- **Main uncertainty: the energy spectrum of the background.** Light grows as the square of the event energy. If the events stop at 0.4 MeV instead of 1 MeV the rate falls 6.5x.
- **Not included:** tracks inside the inactive doped back (their light can enter the target unseen; at most ~20 % more), light made in nearby transparent parts,
  lattice absorption (would help), and the gate stack is a generic one (100 nm oxide, 300 nm poly at 1e20, 1 um glass), not the real device's.
- Checks: electron range at 0.1 and 1 MeV within 8 % of the values I know from the NIST tables, light threshold 23.4 keV, total reflection beyond 17 degrees, black and mirror limits.

## Nuclear recoils through phonons (`scripts/phonon_channel.py`, `results/phonon_channel.md`)

A recoil makes 64 meV optical phonons, and one of them can ionise boron (45 meV); Mei et al. (arXiv:1708.06594) proposed the same for Ge.
At 2e16 boron a phonon of the right momentum does so with ~1 % probability before it decays, but only 1 in ~500 has the right momentum:
1e-5 holes per phonon. Reach with the switched target: 6e-34 cm2 at 30 MeV and 1.6e-34 at 100 MeV per nucleon. The same
formula overshoots the measured Raman broadening of Si:B by x5, so these may be x5 optimistic. Better than the direct limit
of 4e-32 at 87 MeV quoted in a search summary (paper not checked), but particle-physics arguments already disfavour > 1e-36 below 100 MeV (arXiv:2512.20825).
**Verdict: a by-product of a boron target, not a reason to build one.**

## First step: Si:In read at its own temperature (`results/reach.md`, `scripts/reach.py`; one 1.39 g CCD for one year)

These numbers use the full solubility of In (2.7e17 cm-3) and no overlap dark current; the section above replaces them for planning.

1. **Temperature ladder** (`figures/temperature_ladder.png`), thermal holes = SENSEI's measured 1.39e-5 e/pix/day: In 0.156 eV 23 K,
   Tl 0.246 eV 37 K, Zn 0.319 eV 50 K, Cu 0.430 eV 72 K (at only 1e14 cm-3), Au 0.62 eV 98 K. At 70 K the acceptor must sit at
   ~0.46 eV; at 135 K at ~0.89 eV.
2. **Dark photons** (`figures/absorption_reach.png`): Si:In (2.7e17 cm-3) goes below every existing limit from 0.16 to 0.71 eV, by up
   to x6.8 in kappa at 0.21 eV, **if the background is known to 1 %**. If every single-hole event is counted as signal it does not
   beat them (1-5x short over 0.2-0.6 eV, more above). Without background the reach is ~1e-13.
3. **DM-electron scattering** (`figures/scattering_reach.png`): the only signal below ~0.4 MeV, and better than undoped Si below
   ~0.8 MeV (light mediator): 0.7-1.1e-35 cm2 at 0.27 MeV for 3 events. With SENSEI's background known to 1 % multiply by 138: then it
   is only comparable to solar-reflection bounds (Du et al. Fig. 2), so scattering needs a lower background or ~100 g yr.
4. **One figure of merit for every route** (volume x loss function x collection): a whole Si:In wafer beats one type-II interface by
   1000-2000x and matches a 1000-period type-II superlattice that nobody can yet grow. **Corrected 2026-12-22:** an earlier version said a
   PtSi film is >4000x weaker. That used the metal's own screening. A film thinner than its skin depth feels the in-plane field of the silicon
   around it, so with its measured infrared efficiency it is only ~20x (0.5 eV) to ~200x (0.3 eV) weaker, and stacks of thin
   layers are serious candidates: see `../interfaces/results/effective_qe.md`.

## Checks

| Check | Model | Reference |
|---|---|---|
| Completeness sum rule, orthogonality | 1 within 0.5 % | exact |
| Both limits of the Coulomb + central-cell solver | within 5-7 % | hydrogenic and zero-range closed forms |
| Si:In absorption peak, position | 0.31 eV | 0.30 eV (Messenger & Blakemore 1971) |
| Si:In absorption peak, height | 5.5e-17 cm2 | 3.3e-17 and 1.55e-16 cm2 (two experiments, x5 apart) |
| Si:Tl absorption peak, height | 3.5e-17 cm2 | 2.6e-17 cm2 |
| Si:In detector, temperature where thermal = 1e16 /cm2/s generation | 60 K | response falls ~10 % at 55 K, more at 70 K |
| Si:P light-mediator reach, 1 kg yr | 1.9e-42 cm2 at 0.06 MeV | ~6e-43 (Du et al. Fig. 2, read by eye) |

The Coulomb model fails one test: for In it puts the absorption peak at threshold and 2-11x too high; experiment has it at 2 E_A. So
absorption uses the measured strength with the zero-range shape, and scattering uses both models scaled to the measured strength as a
bracket (they agree within ~2x for a light mediator below ~1 MeV; for a heavy mediator above ~1 MeV they differ by up to 100x and the
Coulomb table is cut off in momentum, so do not use that corner).

## What could kill it

1. **Readout below 70 K.** Solved on paper by "expose cold, read warm" above. Otherwise: buried channels freeze out: CTI 5e-5 at 77 K, 3e-3 at 55 K in one PtSi-CCD study; a
   surface p-channel device reached 1.8e-4 near 50 K. Ways out: a ~0.46 eV acceptor (queue 90), a surface channel, or a separate
   cold readout chip bonded to the Si:In target.
2. **Compensation.** Ionised acceptors recapture the holes. Collection over 650 um is 0.97 / 0.75 / 0.17 for donor densities of
   1e12 / 1e13 / 1e14 cm-3. US 4,246,590 reports a very large rise in donor compensation of Si:In after CCD fabrication.
3. **The dopant must stay out of the channel.** An empty In atom in the CCD channel would trap signal holes for years at 23 K. The
   target needs an undoped epitaxial or bonded front layer.
4. **New backgrounds.** Thermal photons (surroundings colder than 35 K for In) and sub-gap Cherenkov light (~320 photons/cm of
   relativistic track, absorbed within ~1 mm) become single holes. The 1.39e-5 rate is measured in undoped CCDs, not in doped ones.
5. **Assumed, not measured:** capture cross section below 70 K (T^-1.5 from the measured 2e-13 cm2; x10 changes T_max by only 1 K for In),
   photoionisation of Zn, Cu, Au, and usable concentrations.

## Next steps

1. Absorption and overlap of B, Ga and In from the real valence bands (6-band k.p with a central-cell term), to replace the one-mass
   model and the 19-41 A overlap bracket.
2. Queue 90 (running after queue 89): PBE 64-atom levels of 13 impurities (`dft/acceptor_levels.py`), calibrated on B, Al, Ga, In, Tl.
   Status 2026-12-26: the five calibration levels come out 0.01-0.07 eV too low against indium (B worst), in the right order. **First blind test: Zn 0.29 eV, measured 0.319 eV.** Heat and light thresholds differ by only 0.01-0.03 eV for all of them. Cd, Cu, Au (tests) and Be, Hg, Mg, Ag follow. Table: `results/dft_levels.md`.
   **Cutoff (2026-12-26): 60 Ry is too low for the total energies of d electrons** (metals: Cd 2.7, Zn 0.9, In 0.02 eV per atom from 90 Ry; 90 Ry is converged). Cd comes out at 0.44 eV, close to the 0.46 eV aim; a review quotes 0.55 eV from Hall effect and photoconductivity (only the search extract was readable). **Checked at 90 Ry: the error cancels.** The energy difference moves by -38 (Ga), -38 (Zn) and -35 meV (Cd), the forces in the 60 Ry geometries stay at 0.01 eV/A. From the gallium marker: Zn 0.301 eV (measured 0.319), **Cd 0.458 eV**; from indium 0.288 and 0.445 eV (indium moves by -37 meV). The 0.55 eV of the review is 0.1 eV higher than the calculation and has to be read in the original.
   **Second blind test: Cu 0.399 eV, measured 0.430 eV.** Zn and Cu both come out 0.031 eV too low (indium marker), so the best estimate for Cd is 0.445 + 0.031 = **~0.48 eV** at the time (two test points). **Third blind test: Au 0.560 eV, measured 0.62 eV (0.060 too low).** The miss grows with depth, so Cd is most likely at **0.48-0.50 eV** (a line through Zn, Cu and Au gives 0.49 eV). The straight-line fit to the five shallow acceptors makes the deep ones worse (Cu 0.384 eV): use the marker value for deep levels, not the `calibrated` column.
   **Fourth test: Ag 0.546 eV.** DLTS puts the silver acceptor at Ec - 0.54 to 0.55 eV, that is ~Ev + 0.62 to 0.63 eV with a gap of 1.17 eV: 0.08 eV too low. A line through the four tests puts Cd at 0.49 eV (0.48-0.50 unchanged).
   **Hg 0.464 eV (In marker, 90 Ry; 0.477 from Ga): second candidate next to Cd.** With the correction from the four tests ~0.50-0.52 eV. Heat and light thresholds differ by 0.037 eV (Cd 0.040). No measured value found yet.
   **Fifth test: Be 0.148 eV, measured 0.191 eV (0.043 too low).** All five tests are low by 0.03-0.08 eV; a line through them gives Cd 0.50 and Hg 0.52 eV.
   **Mg 0.430 eV (corrected ~0.48 eV): right depth on paper**, but magnesium in silicon is known mainly as an interstitial donor, so only its substitutional share would count; the solubility runs compare both sites.
   **Solubility (queue 95, `dft/solubility.py`, substitutional site, relative to In = 2.7e17 cm-3, at 1550 K, factor ~10 uncertain):** Zn 1.6e17, Cu 4.5e16, Be 2.9e16, Hg 5e15 (upper limit),
   Cd 2e15, Mg 1e15 cm-3. The three levels near 0.46 eV come with ~100 times fewer atoms than In; **Zn (0.319 eV) is the best compromise so far.**
   Queue 95 is complete (`results/solubility.md`). Neutral X between the silicon atoms, relative to X on silicon sites at 1550 K: In 6e-10, Hg 1e-6, Cd 4e-5, Au 5e-5, Be 0.04, Zn 0.05, Ag 0.13,
   **Mg 2.4 and Cu 20: most Mg and Cu does not act as an acceptor** (as known for Cu, and Mg is known as an interstitial donor): Mg is out. Zn (E_int - E_sub = 0.41 eV) is close enough that the
   charged state decides: **with Zn 2+ included 98 % of the zinc is on silicon sites at 1550 K (intrinsic Fermi level; >= 97 % with the charged energy 0.3 eV lower).** Reference: exact potential average
   (`far_potential`; the grid average of `v_far` was off by 0.25-0.4 eV for relaxed atoms), agrees with the shift of the silicon bands to 0.05 eV.
   **Zn, Cd and Hg boil below the doping temperature**, so the solubility next to the metal needs a sealed tube: at 1350 K and 1 atm Zn 3e16 (1.5e17 at 4.4 atm), Cd 8e13, Hg 7e12 cm-3.
   **Zinc is the best of the deep dopants; Cd and Hg are out in practice.** What zinc buys is temperature, not sensitivity (`results/reach.md`, dark photon at 0.5 eV, one CCD-year, known background):
   Si:In 1.5e-12 at 23 K, Si:Tl 3.5e-12 at 37 K, Si:Zn 6.5e-12 at 49 K (3e16 cm-3; ~3e-12 with 1.5e17 from a sealed tube) against 2.9e-12 for the best existing limit. The optical cross section of Zn is
   assumed (mean of In and Tl). **Indium stays the first choice wherever 23 K is possible.**
   A ~0.46 eV acceptor is no longer required; mid-depth levels would allow warmer, simpler cryogenics.
3. 2D device model: pixel wells during warm-up, charge sharing, bias sequence through freeze-out.
4. Proper novelty search (INSPIRE, patents) before any claim.

## Sources
- Beryllium acceptor in Si, 191 meV (and 145 meV from a complex): Crouch et al., Phys. Rev. B 5, 3111 (1972), https://scilit.net/publications/69c0b85974901af80cf6c96a7cfa0f19
- Silver acceptor in Si, Ec - 0.55 eV: https://www.fkf.mpg.de/51404/kk208.pdf ; Ec - 0.54 eV: https://scilit.com/publications/5940c648974da52fb8c337e6bbbf0fc5 (values read from search extracts).

- Du et al.: [arXiv:2212.04504](https://arxiv.org/abs/2212.04504). SENSEI at SNOLAB single-electron rate:
  [PRL 134, 161002](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.134.161002).
- In cross section: [Messenger & Blakemore, PRB 4, 1873](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.4.1873);
  [JAP 54, 3926](https://pubs.aip.org/aip/jap/article-abstract/54/7/3926/12663/Measurement-of-concentration-and-photoionization?redirectedFrom=PDF).
- In hole capture: [Phys. Rev. 173, 767](https://journals.aps.org/pr/abstract/10.1103/PhysRev.173.767).
- Tl: [APL 33, 294](https://pubs.aip.org/aip/apl/article-abstract/33/4/294/526273/Infrared-excitation-spectrum-of-thallium-doped?redirectedFrom=PDF);
  [DTIC ADA120720](https://apps.dtic.mil/sti/tr/pdf/ADA120720.pdf).
- Zn: [OSTI 7242063](https://www.osti.gov/servlets/purl/7242063). Cu: [OSTI 1535768](https://www.osti.gov/pages/servlets/purl/1535768).
  Au: [arXiv:1403.6306](https://arxiv.org/abs/1403.6306).
- Infrared-array dark current: [MIRI detectors, arXiv:1508.02362](https://arxiv.org/abs/1508.02362); [Si:As test devices, arXiv:0807.1410](https://arxiv.org/abs/0807.1410).
  Leakage at the contacts of a cold silicon detector: [SuperCDMS HVeV, arXiv:2509.03608](https://arxiv.org/abs/2509.03608).
- Extrinsic IR CCDs: [US 4,190,851](https://patents.google.com/patent/US4190851). Low-temperature CCD transfer:
  [NJIT thesis 3066](https://digitalcommons.njit.edu/theses/3066).
- MIRI dark current: [arXiv:1508.02362](https://arxiv.org/abs/1508.02362). SENSEI spurious charge:
  [arXiv:2605.30281](https://arxiv.org/abs/2605.30281); 70 V bias: [arXiv:2410.18716](https://arxiv.org/abs/2410.18716).
- Ga cross section 5e-16 cm2: [Logan, 1976 CCD conference](https://www.imagesensors.org/Past%20Workshops/Dick%20Bredthauer%20Collection/1976%20CCD%20Conference%20Scotland/1976%2016%20Logan.pdf).
- Phonon ionisation in Ge: [Mei et al., arXiv:1708.06594](https://arxiv.org/abs/1708.06594). DM-nucleon theory bound: [arXiv:2512.20825](https://arxiv.org/abs/2512.20825).
- Limits: AxionLimits (O'Hare), including [JWST, arXiv:2402.17140](https://arxiv.org/abs/2402.17140).

Most of the numbers above come from abstracts and search summaries, not from the full papers.
