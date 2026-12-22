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

## Results (`results/reach.md`, `scripts/reach.py`; one 1.39 g CCD for one year)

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
   1000-2000x, a PtSi film by >4000x, and matches a 1000-period type-II superlattice that nobody can yet grow. Thin interface films cannot
   compete on target volume, whatever their band line-up. That is why FeSi2 stack II moved to the back of the queue.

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

1. **Readout below 70 K.** The main problem. Buried channels freeze out: CTI 5e-5 at 77 K, 3e-3 at 55 K in one PtSi-CCD study; a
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

1. **Queue 90 (running after queue 89):** PBE 64-atom levels of 13 impurities (`dft/acceptor_levels.py`): calibrate on B, Al, Ga, In,
   Tl; test on Zn, Cu, Au; predict Cd, Be, Hg, Mg, Ag. Goal: a neutral acceptor near 0.46 eV with a small optical-thermal shift.
2. Hydrogen-passivated double acceptors (Zn-H, Cd-H): one level each, possibly in the right place.
3. First-principles form factor of In and Tl (supercell wavefunction, real valence bands) to replace the two-model bracket and test
   the x5 disagreement between the two measured In cross sections.
4. Device model: undoped front layer on Si:In, field and hole drift at 23-70 K.

## Sources

- Du et al.: [arXiv:2212.04504](https://arxiv.org/abs/2212.04504). SENSEI at SNOLAB single-electron rate:
  [PRL 134, 161002](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.134.161002).
- In cross section: [Messenger & Blakemore, PRB 4, 1873](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.4.1873);
  [JAP 54, 3926](https://pubs.aip.org/aip/jap/article-abstract/54/7/3926/12663/Measurement-of-concentration-and-photoionization?redirectedFrom=PDF).
- In hole capture: [Phys. Rev. 173, 767](https://journals.aps.org/pr/abstract/10.1103/PhysRev.173.767).
- Tl: [APL 33, 294](https://pubs.aip.org/aip/apl/article-abstract/33/4/294/526273/Infrared-excitation-spectrum-of-thallium-doped?redirectedFrom=PDF);
  [DTIC ADA120720](https://apps.dtic.mil/sti/tr/pdf/ADA120720.pdf).
- Zn: [OSTI 7242063](https://www.osti.gov/servlets/purl/7242063). Cu: [OSTI 1535768](https://www.osti.gov/pages/servlets/purl/1535768).
  Au: [arXiv:1403.6306](https://arxiv.org/abs/1403.6306).
- Extrinsic IR CCDs: [US 4,190,851](https://patents.google.com/patent/US4190851). Low-temperature CCD transfer:
  [NJIT thesis 3066](https://digitalcommons.njit.edu/theses/3066).
- Limits: AxionLimits (O'Hare), including [JWST, arXiv:2402.17140](https://arxiv.org/abs/2402.17140).

Most of the numbers above come from abstracts and search summaries, not from the full papers.
