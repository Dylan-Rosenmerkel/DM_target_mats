# Interfaces: from an absorber to Si through engineered buffer layers

Goal (user, 2026-12-09): a materials stack that takes charge **safely from SrSn2As2 to Si**, with the material transition as
smooth as possible, and a model of the charge lost on the way. The device is one-sided: `SrSn2As2 | L1 | L2 | ... | Si`. The carrier
produced in the absorber is collected after it has drifted into the Si CCD. This folder is research only: it touches neither
CCDarkSens nor `src/`.

Status: tier 0 (screening) and the transport model are built and tested. The DFT band-offset tool is written and
validating on Si/Ge (queue 65). The interface builder for Si(111)|SrSn2As2(0001) works: it finds a 77-atom cell with 3.75% strain.
**All SrSn2As2 numbers below rest on an *estimated* electron affinity (±0.5 eV). The DFT offset of Si|SrSn2As2 is the next
thing that matters.**

## 1. What makes an interface good (basic)

The DFT pieces explain why a carrier crosses an interface or not:

1. **Band offsets.** dEc and dEv between the two materials. Electrons roll down in Ec and holes float up in Ev. A carrier that must
   *climb* a step dE crosses by thermal emission at a rate of about exp(-dE/kT). At 135 K, kT = 11.6 meV, so a 0.15 eV step
   suppresses crossing by e^-13 ≈ 2e-6.
2. **Lattice match.** Strain and misfit dislocations. Dislocations are recombination centres, so a mismatched interface eats charge.
3. **Interface states / recombination.** Dangling bonds trap carriers, described by a surface recombination velocity S (cm/s).
4. **Chemistry.** The layers must not react or interdiffuse. The drag-method barriers of `dft/pb_migration` can be reused here.

Key physics: the energy difference between the absorber's band edge and Si's is fixed by the two end materials. Intermediate
layers cannot remove that climb. They can only split it into small steps, or into a continuous slope (a compositional
**grade**). An electric field then carries the carrier up the slope, which works once q·E·L_grade > dE. A staircase of abrupt
steps does *not* work at 135 K unless every step is ≲ 2–3 kT (~30 meV).

## 2. Pipeline

| Tier | What | Code | Cost |
|---|---|---|---|
| 0 | Database: 33 curated materials + 6 alloy families (54 compositions); chi from literature or calibrated Butler–Ginley | `ifx/materials.py`, `data/materials_seed.json` | seconds |
| 0 | Band alignment (electron-affinity rule; DFT overrides) | `ifx/align.py` | — |
| 0 | Lattice matching on (001)/(111)/(110)/(0001) facets, coincidence cells (pymatgen ZSL) | `ifx/lattice.py` | — |
| 0 | Stack search: minimise the largest barrier for the chosen carrier, then the summed barriers, then strain | `ifx/stack.py` | ~1 min |
| 1 | DFT valence offset of a (001) superlattice, Van de Walle–Martin lineup (QE, PBE) | `dft/qe_offset.py` (queue 65) | hours |
| 1 | General coherent interface builder (any facets, e.g. Si(111)/SrSn2As2(0001)) | `dft/build_interface.py` | minutes + DFT |
| 2 | Charge transport through the stack: drift–diffusion (Scharfetter–Gummel), thermionic emission at abrupt steps, S at interfaces, bulk lifetime, applied drive; collection probability φ(x) by the adjoint method | `ifx/device1d.py` | seconds |
| driver | `python scripts/pipeline.py all` → `results/` | `scripts/pipeline.py` | ~3 min |

Tests: `cd research/interfaces && python -m pytest tests -q`. The 9 tests include the analytic diffusion solution
cosh(x/L_d)/cosh(L/L_d), zero loss without recombination, grading beating an abrupt step, and the EA-rule Si/Ge value.

The Materials Project extension (`load()` reads `data/mp_candidates.json` if present) needs an MP API key. None is
configured, so the database is the curated seed. To extend it, set a key for api.materialsproject.org and add a fetch step,
`mp_api` `summary.search(band_gap=(0, 3), energy_above_hull=(0, 0.02), num_elements=(1, 3))`, mapped to the seed's fields.

## 3. First results (tier 0, 2026-12-09)

**SrSn2As2's band edges.** Electron affinity estimated at 4.56 ± 0.54 eV (Butler–Ginley calibrated on 23 materials; rms 0.54 eV).
Its 40 meV gap then sits *inside* Si's gap: a type-I alignment. Going to Si, an electron must climb **≈0.51 eV** and a hole
**≈0.57 eV**. Straight onto Si, the collection efficiency (CCE) is 0 for both carriers at 135 K, at any drive (`results/cce_*`).

**Stacks.** Searched with at most 3 intermediate layers and ≤4% strain per interface (`results/stacks_SrSn2As2.md`):

| Carrier | Example stack | Largest step |
|---|---|---|
| e | SrSn2As2 \| In0.3Ga0.7As \| In0.1Ga0.9As \| GaAs \| Si | 0.19 eV |
| h | SrSn2As2 \| Ga0.8In0.2Sb \| Si0.4Ge0.6 \| Si0.7Ge0.3 \| Si | 0.15 eV |

The search always fills every layer slot it is given. That is the minimax objective telling us the answer is a
**continuous grade**, not a staircase.

**Charge collection** (`results/cce_SrSn2As2_{e,h}.csv`). Settings: 5 µm absorber, τ = 100 ns, S = 1e4 cm/s, 135 K.

| Case | 1 V | 5 V | 20 V |
|---|---|---|---|
| direct SrSn2As2 \| Si | 0 | 0 | 0 |
| best stack, abrupt 50 nm layers | 0 | 0 | 0 |
| same stack, compositionally graded (0.3 µm each), electrons | 0 | 0.987 | 0.990 |
| same stack graded, holes | 0 | 0.965 | 0.981 |
| ideal single linear grade, 0.9 µm, e / h | 0 | 0.992 / 0.987 | 0.994 / 0.992 |

The threshold is sharp: CCE jumps from 0 to ≈1 once the field in the graded region exceeds dE/(q·L_grade). For example, a 0.51 eV
climb over 1 µm needs about 5 kV/cm. What remains is set by τ and S.


## 3b. Update 2026-12-10: Si(100), and transport across the interface

User: "Should be 100 Si. Then we can try to calculate the transport across."

**Orientation.** Skipper CCDs are made on Si(100) wafers. The stack search now fixes Si to (001) and grows every cubic
layer (001) on it (`--orientation '(001)'`, the default; `'any'` restores the free choice). Hexagonal and layered materials
(including SrSn2As2) can only sit on the square Si(001) net through a coincidence cell:

- **SrSn2As2(0001) on Si(100):** 54 atoms at 8.1% strain, or 201 atoms at 3.4% (`build_interface.py --sub-miller 1 0 0`).
  The 201-atom cell is beyond this machine. The 54-atom one is a feasible first DFT model; its strain is large.
- **Si(111), for comparison:** 77 atoms at 3.75% strain.

The square-on-hexagonal symmetry mismatch is itself a reason to put a buffer under SrSn2As2.

**Si(100) stack results** (`results/stacks_SrSn2As2.md`): the largest step rises from 0.15–0.19 to 0.25 eV, because fewer
layer pairs are allowed. The electron route now passes through ZnO | GaN (wurtzite on a square net). That is allowed by a
coincidence cell but is a poor growth choice on Si(100); a growth-compatibility filter is still a to-do. Graded versions of
these stacks still collect 0.94–0.98 at 5 V (`results/cce_*`).

**Transport across (new, `dft/qe_transmission.py`, queued after the Si/Ge offset in queue 65).** This is the ballistic
transmission T(E, k_par) from QE `pwcond.x` (Landauer–Büttiker), built here from the QE source.
- **Method:** the leads are one bulk period of each material, cut from the middle of each slab of the same self-consistent
  superlattice potential. Because both leads come from one calculation, they are automatically lined up.
- **What it adds to the offset:** in-plane momentum and symmetry matching. On Si(001) only 2 of the 6 conduction valleys
  project onto k_par = 0.
- **Next:** validate on Si/Ge(001) first. Then use the same route for Si(100)|SrSn2As2 with the 54-atom cell, which needs a
  periodic two-interface supercell (`CoherentInterfaceBuilder` with no vacuum).

## 3c. First DFT band offset: Si/Ge(001), 2026-12-10

`dft/qe_offset.py` (queue 65) on an 8+8 monolayer Si/Ge(001) superlattice, Ge pseudomorphic on Si
(PBE, PseudoDojo NC, 80 Ry, relaxed to 5e-4 Ry/bohr):

| quantity | value |
|---|---|
| a(Si), a(Ge) PBE | 5.469, 5.764 A; Ge strained in-plane by -5.1 %, c(Ge) = 5.965 A |
| Ev - Vbar (Si bulk / strained Ge) | 4.168 / 4.437 eV |
| potential step across the interface dV | 0.585 eV (plateau flatness 4 meV in each layer) |
| **dEv = Ev(Ge) - Ev(Si)** | **0.854 eV** (no spin-orbit) |

How it compares. For Ge strained on Si(001), Van de Walle & Martin (1986) give ~0.84 eV for the top valence band
(with spin-orbit), and later calculations and experiments give about 0.7-0.85 eV. Spin-orbit would add about
Delta0(Ge)/3 - Delta0(Si)/3 = 0.10 - 0.015 = +0.08 eV, so our full estimate is ~0.93 eV. That is on the high side of
the range, as expected for PBE, but well within the ~0.1-0.2 eV accuracy of the lineup method.
The tier-0 electron-affinity rule gave 0.51 eV for *unstrained* Ge, and the gap between the two is mostly the strain splitting of the
Ge valence band, which the tier-0 model ignores. The lesson for the buffer stacks is that strained layers need
DFT (or deformation-potential) corrections of a few tenths of an eV. The DFT offset is now in `results/dft_offsets.json`,
which `ifx.align.load_overrides` reads, so later stack searches use it in place of the EA rule.

Next in queue 65: ballistic transmission T(E) across the same interface with pwcond.x.

### Ballistic transmission across Si/Ge(001) (pwcond, first run)

`dft/qe_transmission.py` cuts the two leads (one bulk period of Si, one of strained Ge) out of the self-consistent
superlattice potential, so the two sides are automatically on the same energy scale. It then solves the scattering
problem at each energy E and in-plane momentum k_par (Landauer–Büttiker). First run: 3 irreducible k_par points of a
shifted 4x4 grid (Gamma-bar not included), 0.1 eV steps, E measured from the supercell Fermi level. It takes 15 min.

| E - E_F (eV) | +1.5 … +1.1 | +1.0 … +0.1 | 0 … -0.9 | -1.0 … -1.5 |
|---|---|---|---|---|
| T (k_par-averaged, summed over channels) | 0.35–0.41 | 0.01–0.26, structured | **0** | 0–0.58 |

How to read it:
- T = 0 from E_F down to -0.9 eV means the **Si lead has no propagating states at the sampled k_par** in that window.
  This is the Si gap as projected onto those k_par, and it is wider than the true indirect gap because Gamma-bar is missing.
- **The Ge lead has channels at almost every energy.** PBE closes the Ge gap, and the in-plane compressive strain
  closes it further, so strained Ge is (semi)metallic in PBE. This is the known DFT gap problem, not a property of real Ge.
- What pwcond *does* measure reliably is the **matching factor**: the fraction of incoming Si states that pass when
  the energy allows it. Here it is about 0.1–0.4, even well above every barrier. That is the part that k_par
  conservation and wavefunction symmetry decide, and the 1D thermionic model assumed it was 1.

So the plan is: band edges come from the DFT offset (section 3c) plus measured gaps; the transmission probability per
channel comes from pwcond. That probability will multiply the Richardson velocity in `ifx/device1d.py`.
A refined run is queued as queue 66: 8x8 grid including Gamma-bar (15 irreducible points), where the two kz valleys of Si(001) project.
It writes `results/transmission_SiGe001_g8.json`, with channel counts for each lead stored alongside T.

### Refined transmission (queue 66): 8x8 Gamma-centred k_par grid

With Gamma-bar included (15 irreducible k_par, 0.1 eV), the window where nothing is transmitted shrinks to E_F - 0.1 ... -0.6 eV.
That is about the PBE Si gap (0.6 eV): the projected gap is now right. Per available channel (T / min(N_Si, N_Ge)), the
interface passes **about 0.1-0.2 of the electrons 0.3-0.8 eV into the Si conduction band**, and about 0.5 close to the
band edges and well above them. Result: `results/transmission_SiGe001_g8.json`, which stores the channel counts per k_par and E.

## 3d. Stack optimisation with charge losses (2026-12-10)

New: `ifx/optimize.py` and `scripts/optimize_stacks.py`; results in `results/opt_SrSn2As2.{json,md}`. Losses now included:

| loss | model |
|---|---|
| misfit dislocations at an interface | Matthews-Blakeslee h_c; above it, one dangling-bond row per misfit line: S = sigma v_th f/(b a) (~1e5-1e6 cm/s) |
| threading dislocations in relaxed layers | Yamaguchi 1/tau = pi^3 D N_TD / 4; N_TD = 1e8 cm^-2 (abrupt), 1e6 cm^-2 (graded) |
| interface traps (coherent) | D_it = 1e11 cm^-2 eV^-1 over 0.4 eV, so S ~ 4e2 cm/s |
| thin spikes | WKB thermionic-field emission |
| levers | per-interface compositional grade (only inside one alloy family), doping-gradient field (0-4 decades), doping interface dipole <= 0.2 eV (Capasso 1985) |

Each design's charge is split into collected, back surface, each interface and each bulk layer; the fractions sum to 1.
Designs are searched with differential evolution.

**1. The first step out of the absorber decides everything.** CCE of absorber|X at 135 K and 5 V:

| first step (eV) | 0 | 0.04 | 0.08 | 0.10 | 0.15 | 0.20 |
|---|---|---|---|---|---|---|
| clean interface, S = 4e2 cm/s | 1.00 | 1.00 | 0.98 | 0.91 | 0.12 | 0.00 |
| misfit-relaxed, S = 7e5 cm/s | 0.79 | 0.49 | 0.03 | 0.01 | 0 | 0 |

The rule: the first abrupt step must be <= ~0.08 eV (about 7 kT), and the absorber interface must have few traps.
The 5 um absorber is always relaxed on a mismatched layer, so its interface is the misfit-relaxed row unless it is van der
Waals or lattice-matched.

**2. Best designs** (all losses on; graded interfaces in nm):

| wafer | carrier | stack | first step | abrupt | engineered (grades + doping) | + dipoles <= 0.2 eV |
|---|---|---|---|---|---|---|
| Si(001) | e | SrSn2As2 / ZnO / GaN / Si | 0.21 eV | 0.00 | 0.00 | **0.63** (ZnO, GaN 2 nm; dipoles 0.19, 0.20, 0.07 eV) |
| Si(001) | h | SrSn2As2 / WSe2 / Ge / SiGe / Si | 0.50 eV | 0.00 | 0.00 | 0.00 |
| Si(111) | e | SrSn2As2 / In0.6Ga0.4As / GaAs / GaAs0.7P0.3 / Si | **0.00** | 0.00 | **0.69** (InGaAs->GaAs grade 360 nm) | 0.69 |
| Si(111) | h | SrSn2As2 / Ga0.8In0.2Sb / InSb / Si0.4Ge0.6 / Si | 0.15 eV | 0.00 | 0.01 | 0.66 |

What this says:
- **On Si(001), which is the CCD, no database layer gives a small first step from SrSn2As2.** Electrons get through only if
  the optimiser thins ZnO and GaN to 2 nm (the lower bound), turning them into tunnelling spikes, and adds dipoles near the
  0.2 eV maximum at both interfaces. Treat this as "possible only with aggressive interface engineering", not as a design.
  Holes do not get through at all.
- **On Si(111), electrons have a clean route.** In0.6Ga0.4As sits at the same conduction-band energy as SrSn2As2, matches
  its (0001) face to 0.8 %, and grades through GaAs to GaAsP/Si. No dipole is needed.
- **The remaining ~30 % loss is in the absorber bulk.** Threading dislocations in the relaxed absorber cause it, not the
  buffer. CCE of the Si(001) electron design against the absorber's threading density:
  1e8 cm^-2: 0.62, 1e7: 0.84, 1e6: 0.86, 1e5: 0.87. Below 1e7 cm^-2, the ~13 % misfit-trap loss at the absorber interface is what remains.
- All of this rests on the **estimated** SrSn2As2 electron affinity (4.56 +- 0.54 eV). A 0.2 eV error moves the first step across the
  threshold, so the **DFT offset of SrSn2As2|X is now the most important missing number** (next step 2).

## 4. Next steps (in order)

1. **Validate the DFT lineup** on Si/Ge (queue 65), then GaAs/Ge (lattice-matched, well measured).
2. **The real number:** DFT offset of Si(111)|SrSn2As2(0001) (77-atom cell from `build_interface.py`). Do the same for the first
   layer of the best stacks on SrSn2As2. Then, on the SrSn2As2 side, apply a GW gap correction (we have GW for SrSn2As2).
3. **Multi-material stacks:** rerun the search with DFT overrides. Add chemistry (reaction energies; MP or our own DFT) and
   interdiffusion barriers (reuse `dft/pb_migration`).
4. **Charge loss:** first version DONE (section 3d). Still to do: D_it from a projwfc layer-resolved PDOS of the DFT interface,
   in place of the misfit-row estimate; the pwcond matching factor fed in via trans_list; SrSn2As2 mobility and lifetime in
   place of placeholders; and a search for (001) first layers whose edges lie within 0.08 eV of SrSn2As2 (including
   SrSn2As2-family alloys such as Sr(Sn,Pb)2As2 or SrSn2(As,P)2, which could grade the absorber side itself).
5. **Write-up:** LaTeX section in the logbook once the DFT offsets are in.

Caveats:
- The electron-affinity rule ignores interface dipoles (±0.1–0.3 eV) and strain shifts of the band edges.
- The alloy band edges interpolate linearly, with the gap bowing split evenly between Ec and Ev.
- Mobilities are room-temperature values.
- SrSn2As2's ε, masses and mobilities are placeholders.
- ZnO (wurtzite) shows up in one electron stack next to zincblende layers. That mix is allowed by the in-plane match but is
  unlikely to grow well; a growth-compatibility filter is a to-do.
