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

## 3e. Hole route, temperature limit, tunnel junctions and tunnel oxides (2026-12-10)

Code: `ifx/lowT.py` (dark current, triangular-barrier and oxide tunnelling, planar-doped dipoles). GeSn family added to the
database (`a-Sn` end member, Gamma/L gap model, Ev linear with +0.69 eV at a-Sn). `stack.search(absorber_strain=...)` lets the
absorber interface use a looser strain cap. `optimize.evaluate(screened_absorber=True)` cancels the drive field inside a
quasi-neutral absorber (diffusion only). Script: `scripts/hole_route.py` -> `results/hole_route.{json,md}`.

**Why holes matter.** Skipper CCDs are p-channel. Holes are collected in a buried channel near the front. The bulk is
high-resistivity n-type and fully depleted, and the back contact is a thin n+ in-situ-doped polysilicon layer
([SOAR backside contact, arXiv:2311.00813](https://arxiv.org/pdf/2311.00813);
[fully depleted CCD physics](https://ar5iv.arxiv.org/html/1403.6185)). An absorber at the back therefore has to hand
over **holes**, through an n-type, electron-reservoir side.

### Result 1 (decisive): the operating temperature is set by dark current, not by the interface

Every hole that the stack collects from the absorber, it collects whether the hole came from a DM event or from thermal
generation: both thermalise within ps. So the absorber's thermal generation times the CCE is the dark current, and no
interface design can remove it. With N_D = 1e17 cm^-3, tau = 1 us and 15 um pixels:

- **SrSn2As2 (Eg 0.04 eV), 2 um thick:** about 7e17 e/pix/day at 135 K. It stays below 1e-3 e/pix/day only for
  T <~ **10.6 K**. This agrees with the earlier sensitivity estimate in this repo (~4-5 K, with other parameters).
- **Intermediate layers must not be narrower in gap than the absorber.** Ge0.70Sn0.30 (Eg ~ 0) is ruled out at any
  temperature. Ge0.75Sn0.25 (0.10 eV) is fine up to 27 K, and Ge0.80Sn0.20 up to 55 K.

So the SrSn2As2-on-Si device is a **~10 K device**. The 135 K optimisations in 3d describe transport only. At 10 K, thermionic
emission over any step larger than ~2 kT = 1.7 meV is frozen out. Abrupt steps must vanish and **compositional grading is the
only transport mechanism that works**. A Si CCD operating at ~10 K is itself an open question: below ~70 K, dopant freeze-out
and slow trap emission degrade charge transfer (literature work on cryogenic p-channel CCDs sits at ~150 K). This is the main
system-level risk, and it belongs with the CCD group.

### Result 2: doping dipoles cannot remove an abrupt offset

(Sheets a few nm apart. Dipoles on neighbouring atomic planes are a different case: see "atomic dipole layers", 2026-12-22.)

A band discontinuity phi in front of a field E becomes a triangular barrier of width phi/(qE). Its WKB (Fowler-Nordheim)
transmission, for a hole mass of 0.3:

| step (eV) | field for T = 1/e | T at 3e5 V/cm (Si-safe) |
|---|---|---|
| 0.05 | 4e5 V/cm | 0.25 |
| 0.2 | 3e6 V/cm | 1e-5 |
| 0.6 (SrSn2As2 -> Si) | 2e7 V/cm | 7e-26 |

A depleted planar-doped dipole (Capasso-type,
[Bell Labs](https://www.nokia.com/bell-labs/publications-and-media/publications/doping-interface-dipoles-tunable-heterojunction-barrier-heights-and-band-edge-discontinuities-by-molecular-beam-epitaxy),
[US4686550](https://patents.google.com/patent/US4686550)) with 1-2e12 cm^-2 over 3-5 nm gives only 0.08-0.15 V at Si-safe
fields. This confirms the 3d cap: dipoles trim steps of <~0.1-0.2 eV but cannot do the alignment. The same applies to a
JPL-style delta-doped back surface
([Hoenk/Nikzad, US5376810](https://patents.google.com/patent/US5376810)): it controls the surface field but does not move a
heterojunction band offset.

### Result 3: a hole stack that works (Si(111) template)

`stack.search(carrier='h', graded=True, orientation='(111)')` finds, with zero abrupt barriers:

**SrSn2As2(0001) / Ge(1-x)Sn(x)(111), x = 0.25 (1.2 % strain; 0.5 % at x = 0.3) / grade GeSn -> Ge / Ge / graded SiGe -> Si(111)**

- Ge0.75Sn0.25's valence band lies 0.09 eV above SrSn2As2's, so holes drop into it. The rest of the 0.6 eV climb is spread over
  the GeSn and SiGe grades.
- On Si(001) no hole route exists. The hexagonal absorber has no coincidence cell under ~30 % strain on any (001) cubic face.
- **Field rule:** the drift field in every grade must exceed the grade's slope, dEv/L x eps/eps_Si. A typical CCD back-side
  field of 1.5 kV/cm needs ~10 um of SiGe grade. At 5 kV/cm, 3 um is enough. That is the usual ~10 %/um graded-SiGe buffer
  rate, and those buffers reach threading densities of mid-1e5 to 7e5 cm^-2
  ([Isaacson & Fitzgerald](https://www.cambridge.org/core/journals/mrs-online-proceedings-library-archive/article/mid10-cm2-threading-dislocation-density-in-optimized-highge-content-relaxed-graded-sige-on-si-for-iiiv-solar-on-si/8797F0AEFB10BEAAFC44B2E413A7B0F5);
  measured Ge/SiGe VBO: [arXiv:2603.18753](https://arxiv.org/pdf/2603.18753)).

CCE of the best (x, grade) combination at 10 K, 2-um absorber:

| E_Si | absorber carries the field | absorber screened (quasi-neutral) |
|---|---|---|
| 1.5 kV/cm | 0.78 | 0.15 |
| 5 kV/cm | 0.92 | 0.17 |
| 10 kV/cm | 0.95 | 0.17 |

The narrow-gap absorber is quasi-neutral (doped, or semimetallic) and screens the field, so the right-hand column is the
realistic one. **The stack is no longer the bottleneck; the absorber is.** Holes have to diffuse out of a relaxed absorber
with ~1e8 cm^-2 threading dislocations (82 % lost in the bulk). Thinning the absorber helps directly (10 K, 5 kV/cm,
screened): 0.2 um gives 0.85, 0.5 um 0.59, 1 um 0.33, 2 um 0.17. That trades target mass for CCE. The real fix is a
**high-quality absorber**, see Result 4.

### Result 4: tunnel oxides and wafer bonding: the lattice-free route

III-V/Si wafer bonding leaves a ~2 nm amorphous interface, and heavily doped p+GaAs/n+Si bonded interfaces conduct as tunnel
junctions ([Sci. Rep. 2, 349](https://doi.org/10.1038/srep00349);
[TCO-bonded III-V/Si](https://ar5iv.labs.arxiv.org/html/1505.05453)). Thin Al2O3/SiOx interlayers passivate while still
passing carriers by tunnelling
([Al2O3 tunnelling interlayers under MoOx](https://www.osti.gov/pages/biblio/1615673-aluminum-oxide-passivating-tunneling-interlayers-molybdenum-oxide-hole-selective-contacts);
[EPJ-PV 2024](https://www.epj-pv.org/articles/epjpv/pdf/2024/01/pv20240007.pdf)).

Model: a bulk-quality absorber (no misfit, no threading dislocations; for example, grown separately and transferred, or
exfoliated if the NaSn2As2-type vdW cleaving carries over, [arXiv:1710.09059](https://arxiv.org/pdf/1710.09059)) is bonded onto
the Ge0.75Sn0.25 top of the graded template through an oxide. Hole barrier = literature oxide/Si VBO + Ev(abs) - Ev(Si). The WKB
transmission per attempt enters as the interface transmission factor. Results at 10 K, 5 kV/cm, screened, 2-um absorber:

| oxide | 0.3 nm | 0.5 nm | 1.0 nm | 1.5 nm |
|---|---|---|---|---|
| HfO2 (2.6 eV) | 0.86 | 0.75 | 0.03 | 0 |
| Al2O3 (2.9 eV) | 0.85 | 0.65 | 0.008 | 0 |
| SiO2 (4.4 eV) | 0.83 | 0.48 | 0.001 | 0 |

A 2-um bonded absorber reaches 0.86 against 0.17 for the epitaxial one, as long as the bond oxide is <~0.5 nm. That is
sub-monolayer-to-monolayer territory, close to direct (oxide-free) bonding. The ~2 nm amorphous layers of ordinary bonding
would block holes completely, unless the layer is degenerately doped and conducts through gap states (as in the bonded TJs
cited above). **Best-in-class route: direct or monolayer-oxide bonding of a bulk-quality absorber onto a graded
GeSn/Ge/SiGe/Si(111) template.**

### Tunnel junctions: what they can and cannot do here

- An **interband (Esaki) tunnel junction cannot deliver a signal hole into the depleted CCD.** A TJ converts an electron
  current in one band into a hole current in the other, by exchanging carriers with a majority-carrier reservoir on each
  side. The CCD bulk is depleted and has no such reservoir. A TJ in the signal path would also connect the absorber's
  majority carriers to the Si, which acts as a forward-biased leak: dark current.
- Where TJs **are** useful:
  1. **The absorber's electron contact.** The absorber is the new back contact. Its electrons (from each pair) and its
     equilibrium charge have to go to the bias rail, and a p+/n+ TJ or a degenerate ohmic contact on the outer face does that
     without a wide-gap barrier. This replaces the n+ ISDP back contact.
  2. **Intraband tunnelling** (Result 4): thin bond oxides and amorphous bond layers are passed by tunnelling. That is the
     tunnelling that matters for signal transport, and it requires <~0.5 nm of oxide.
  3. **Thermionic-field emission** through 2-nm spikes (3d) at 135 K. At 10 K it is dead for anything over a few meV
     (Result 2).

### What this changes, and next steps

1. The device is a ~10 K device. **Ask the CCD group whether a Skipper CCD runs at ~10 K**, or whether the absorber can be
   thermally isolated on a separate cold stage. This decides the whole architecture.
2. Hole route: Si(111) graded GeSn/Ge/SiGe template, with x <= 0.25 at the top.
3. Absorber quality dominates. Either use a transferred, bulk-quality absorber bonded through <=0.5 nm oxide, or keep the
   epitaxial absorber thin (<= 0.5 um).
4. Still needed: the DFT offset of SrSn2As2|GeSn (the 0.09 eV alignment rests on the estimated chi of 4.56 +- 0.54 eV), low-T
   mobilities, and Sn segregation in GeSn (x = 0.25 on Si is metastable; the CVD record is ~18-22 % Sn,
   [RSC Nanoscale Adv. 2021](https://pubs.rsc.org/en/content/articlepdf/2021/na/d0na00680g)).

## 3f. Backside absorber on a thinned CCD: candidates, energy filter, and the DFT campaign (2026-12-10)

User plan: thin a working Skipper CCD, deposit a target on the back, and get the absorber's charge into the Si for readout.

**Three rules.**
- The offset has to point the right way for the collected carrier. A p-channel CCD collects holes, so the absorber needs
  Ev(X) <= Ev(Si) (a "deep" valence band). An n-channel CCD collects electrons, so it needs Ec(X) >= Ec(Si).
- The absorber's gap sets the operating temperature through dark current (§3e, `lowT.T_max`).
- The existing n+ poly / ITO back contact is a hole sink. It has to be removed, or replaced by the absorber stack acting as the
  bias contact.

**Candidates** (`scripts/backside_candidates.py` -> `results/backside_candidates.md`; electron-affinity rule now, DFT once
queue 67 lands):

| material | Eg | hole drop into Si | T_max (0.2 um) | deposition |
|---|---|---|---|---|
| Sb2Te3 | 0.21 | +0.42 | 53 K | vdW epitaxy / sputter, ~200-250 C |
| Bi2Se3 | 0.30 | +0.35 | 71 K | vdW epitaxy, MBE ~250-300 C, any orientation |
| InAs | 0.35 | +0.08 | 86 K | MBE ~400-450 C (11.6 % mismatch) or bonding |
| Bi2Te3 | 0.15 | +0.07 | 39 K | vdW epitaxy / sputter ~250 C |
| SnTe | 0.18 | +0.01 | 47 K | evaporation / MBE ~250 C |
| Ge (n-channel) | 0.66 | electron drop +0.05 | 151 K | low-T CVD / a-Ge |

**Energy-filter mode** (PtSi Schottky-barrier IR CCD precedent): use a thin absorber behind a deliberate barrier phi. Hot carriers
above phi cross into the Si; thermal ones from the reservoir are suppressed by exp(-phi/kT). The minimum barrier for
1e-3 e/pix/day, `lowT.phi_min`:

| T (K) | 135 | 100 | 77 | 40 | 20 | 10 |
|---|---|---|---|---|---|---|
| phi_min (eV) | 0.72 | 0.53 | 0.40 | 0.21 | 0.10 | 0.05 |

`lowT.fowler_yield` gives the internal-emission yield Y = C (E - phi)^2 / E.

**Experiment for the first device:** illuminate with sub-Si-gap infrared light (LEDs at 1.3, 1.55 and 2 um; Si is transparent
there). Every electron the Skipper counts then came from the absorber, so the transfer efficiency per absorbed photon is measured
directly. A Fowler plot (sqrt(Y E) against E) gives the barrier, and a temperature scan of the dark current (Arrhenius) gives it
a second way. Run a positive control first (PtSi, or Ge on the thinned back). Keep the process <= ~400 C after metallization.

**DFT campaign** (user, 2026-12-10: ZrTe5 paused, full DFT for the new materials and the interfaces).
- **Queue 67: absolute band edges vs vacuum.** `dft/qe_slab_ip.py` uses PseudoDojo v0.4 fully relativistic ONCV, 70 Ry,
  experimental lattices. It runs a bulk scalar-relativistic and a bulk SOC calculation (the SOC shift of the VBM; Si gives
  16 meV = Delta/3, as it should), then a symmetric slab (relaxed for Si; SCF only for Ge and the vdW tetradymites; no dipole correction, since symmetric slabs
  carry none and it stalled the Ge SCF), and the
  macro-average-to-vacuum lineup. Slabs: Si(111)-H and Ge(111)-H (8 bilayers), Bi2Se3 / Sb2Te3 / Bi2Te3 (4 QL), InAs(110)
  (9 layers), SnTe(001) (7 layers), and SrSn2As2(0001) (3 blocks, half-Sr faces, 2x1 cell). **Results so far** (PBE+SOC Ev vs vacuum): Si(111)-H
  -4.634 eV; Ge(111)-H -4.058 eV (Delta_SOC shift 0.101 eV; macro-average flatness 0.11 eV, so about ±0.05 eV). Natural
  Ev(Ge) - Ev(Si) = 0.49 eV (scalar-relativistic), 0.58 eV (with SOC). This matches the unstrained Si/Ge natural offset
  in the literature (about 0.5 eV, Van de Walle-Martin). The explicit superlattice value of 0.854 eV (queue 65) is NOT the
  same quantity: there Ge is pseudomorphic on Si (-4 % in-plane strain), which splits and raises the Ge VBM by several tenths
  of an eV. So the vacuum alignment passes the check for a relaxed Ge layer; strained layers need the strain shift added.
  Bi2Se3 (4 QL, unrelaxed, flatness 1 meV): Ev_vac = -5.68 eV (SOC lowers the VBM by 0.30 eV via the band inversion; PBE+SOC
  gap 0.29 eV vs 0.30 exp). With the experimental gap, Ec = -5.38 eV, i.e. electron affinity 5.38 eV, in line with the
  measured work function of n-type Bi2Se3 (about 5.4-5.6 eV). Against Si: hole drop +1.05 eV, and the Bi2Se3 conduction band
  lies 0.75 eV BELOW the Si valence band: a broken-gap (type III) natural alignment. Consequence: Si valence electrons
  spill into Bi2Se3 until the interface dipole and band bending cancel the overlap, leaving a hole-accumulated Si back
  surface (the same thing delta-doping does) and a degenerate n-type Bi2Se3 interface layer. Holes made in the absorber then
  drop into Si with no barrier; the open questions are how much of the overlap the interface dipole removes (queue 68,
  Bi2Se3|Si is first) and whether the degenerate electron layer kills hole lifetime in the absorber (Auger).
  Sb2Te3 (4 QL, flatness 2 meV): Ev_vac = -4.67 eV (SOC shift -0.23 eV; PBE+SOC gap 0.21 eV = exp), Ec = -4.46 eV. Against
  Si the valence bands line up within 0.03 eV (hole drop +0.03), and the Sb2Te3 conduction band sits inside the Si gap: a
  plain type-II/flat-VB alignment. Holes cross without a barrier but are not pulled across, so collection needs the drift
  field. Caveat: measured work functions of p-type Sb2Te3 (EF near the VBM) are about 4.9-5.0 eV, so PBE may place the VBM
  0.2-0.3 eV too high; if so, the true hole drop is +0.2-0.3 eV, closer to the EA-rule +0.42.
  **Builder bug found and fixed (2026-12-11):** `ase.build.surface` takes Miller indices in the basis of the cell it is
  given. With the primitive fcc cell, "(110)" is cubic (001) and "(001)" is cubic (111), so the first InAs slab was polar
  InAs(001) (In face / As face: a field in the vacuum, 1.4 eV macro ripple, a BFGS that never converged) and SnTe would have
  been polar (111). Now cubic (110) = primitive (1,1,2) and cubic (001) = primitive (1,1,0); a test checks every plane is
  stoichiometric. Si/Ge (111) and the hexagonal slabs were unaffected (primitive (111) = cubic (111)). Also: the converged
  InAs SCF wrote 2.5 GB of wavefunctions and filled the disk; slabs now use disk_io='nowf' (xml + charge density only).
  Bi2Te3 (4 QL, flatness 1 meV): Ev_vac = -5.05 eV (SOC shift -0.22; PBE+SOC gap 0.26 vs 0.15 exp), Ec = -4.90 eV with the
  exp gap. Against Si: hole drop +0.42 eV, and the Bi2Te3 conduction band lies 0.27 eV below the Si valence band, so like
  Bi2Se3 (but weaker) a broken-gap natural alignment.
  **Systematic caveat (all of the above):** these are PBE bulk band edges relative to the average potential. PBE puts the
  Si VBM too high: quasiparticle (GW) corrections lower it by about 0.4-0.5 eV (Si IP: PBE about 4.7-4.8 eV vs 5.1-5.2
  measured for comparable surfaces), while for the small-gap, heavy-element chalcogenides the GW VBM shift is smaller
  (about 0.1-0.2 eV). So the PBE hole drops into Si are probably 0.2-0.4 eV too large: Bi2Se3 +1.05 -> roughly +0.7,
  Bi2Te3 +0.42 -> roughly +0.1, Sb2Te3 +0.03 -> roughly -0.2 (a small barrier). Planned fix: a bulk G0W0 (or HSE) correction
  to [Ev - Vbar] for each material (yambo is installed; Si and the tetradymite bulks are small cells), applied after queue
  67. The interface dipoles (queue 68) are ground-state quantities and do not need this correction.
  **G0W0 correction started (queue 69, `dft/yambo_edge_shift.py`, 2026-12-11).** Si (6^3 k, 150 bands, 8 Ry screening):
  dEv = -0.67 eV, dEc = -0.10 eV, QP gap 1.28 eV on this grid (PBE 0.71; G0W0@PBE literature about 1.1-1.2 eV for the
  converged indirect gap). So Ev_vac(Si) moves from -4.63 to about -5.30 eV, i.e. the Si valence band is about 0.67 eV deeper
  than PBE says, and every hole drop X -> Si shrinks by 0.67 eV minus the absorber's own dEv. Queue 70 checks the
  convergence of the absolute Si shift (300 bands / 12 Ry, then 8^3 k). Bi2Se3, Bi2Te3, Sb2Te3 follow in queue 69.
  SnTe (nonpolar (001), 7 planes, relaxed to 0.005 Ry/bohr, flatness 0.08 eV): Ev_vac = -4.12 eV (SOC shift -0.02; PBE+SOC
  gap 0.32 vs 0.19 exp), Ec = -3.93 eV. Its valence band is 0.52 eV ABOVE that of Si (a hole barrier), and its conduction
  band 0.41 eV below that of Si: a straddling (type-I) lineup that traps both carriers in SnTe. SnTe therefore drops out of
  the table (filter: hole drop and electron drop both below -0.15 eV); the GW correction (dEv(Si) = -0.67) only makes the
  hole barrier larger. Its G0W0 shift is still computed (queue 70; PBE keeps a 0.42 eV scalar gap, so G0W0@PBE is sound).
  **Bi2Se3 G0W0 (queue 69, 4^3 k, 300 bands):** dEv = -0.91 eV, dEc = -0.54 eV at Gamma (scalar-relativistic gap 0.18 ->
  0.54 eV). The chalcogenide VBM drops MORE than that of Si (-0.67), not less as guessed above, so the GW-corrected hole drop
  Bi2Se3 -> Si grows from +1.05 to +1.29 eV (Ev_vac(GW): Si -5.30, Bi2Se3 -6.59 eV). backside_candidates.py now applies
  dEv(X) - dEv(Si) wherever both are available ("DFT+GW" in the table). Caveats: (i) the GW is scalar-relativistic, and in
  Bi2Se3 SOC inverts the Gamma edges, so the SR shift of the VBM is applied to an SOC VBM of partly different character;
  (ii) absolute shifts converge slowly (queue 70 tests Si). The guessed corrections for Bi2Te3/Sb2Te3 above are superseded;
  their G0W0 runs follow.
  **Bi2Te3 G0W0:** dEv = -0.82, dEc = -0.54 eV (SR gap 0.26 -> 0.54). GW-corrected hole drop Bi2Te3 -> Si = +0.57 eV
  (PBE +0.42); its conduction band then lies 0.42 eV below the Si valence band (broken gap).

  **Strong reverse bias (user question, 2026-12-11).** (1) Field lowering of the offsets is negligible: image-force lowering
  ~ sqrt(qE/4 pi eps) ~ 10 meV at 1e4 V/cm, tunnelling needs ~1e7 V/cm. (2) The degenerate tetradymites (~1e19 cm^-3)
  screen the field within nm, so holes still only diffuse in the absorber (thin layer, <= 0.2 um); only a low-doped film
  (eps ~ 100 helps: ~1 um depleted at 1e17 cm^-3 and 10 V) gets drift. (3) Decisive: under reverse bias a hole-transparent
  back contact is a hole injector. A broken-gap interface becomes a continuous interband-tunnelling source (no thermal
  activation), and a p-type absorber is a forward-biased p+ contact. Requirements: Ec(X) - Ev(Si) >= phi_min(T) (0.05 eV at
  10 K, 0.2 at 40 K) and an n-type or near-intrinsic absorber, i.e. 0 <= hole drop <= Eg(X) - phi_min. With GW, Bi2Se3
  (Ec 0.99 eV below Ev(Si)) and Bi2Te3 (0.42 below) fail; Sb2Te3 (PBE: +0.18 above) passes on alignment but grows p-type.
  Candidate to study: (Bi,Sb)2Te3, whose alloy ratio tunes both the alignment and the carrier type through neutrality.
  **Screen and alloys (added 2026-12-11).** `scripts/backside_candidates.py` now writes a reverse-bias table (inj =
  Ec(X) - Ev(Si), native carrier type, pass/fail at 10 K and 40 K). Current result: Bi2Se3, Bi2Te3 fail (broken gap),
  Sb2Te3 fails (p-type), InAs passes on the electron-affinity estimate only (DFT pending). (Bi1-ySby)2Te3 is computed in the
  virtual-crystal approximation: `qe_slab_ip.py --mat BST<y>` builds a mixed Bi/Sb pseudopotential with QE `virtual_v2.x`
  (keeps SOC) and Vegard lattice/internal parameters; gap interpolated linearly. GW for alloys is interpolated between the
  end members unless computed directly. **Queue 71** (after 68): BST y = 0.75, 0.90, 0.50, 0.25 slabs; Bi2Se3 6-QL
  thickness check (`--nql 6`); BST0.75 G0W0 (tests the interpolation); Sb2Te3 | Si(111)-H interface at fixed gap.
  **HSE06 for the PBE-gapless materials (added 2026-12-12).** PBE closes the InAs and Ge gaps, so G0W0@PBE is not usable
  there, and InAs is the one candidate that passes the reverse-bias screen (so far only on the electron-affinity estimate).
  `dft/hybrid_edge_shift.py` computes the bulk shift dEv = [Ev - Vbar]_HSE - [Ev - Vbar]_PBE (same structure, scalar-
  relativistic; Alkauskas et al. PRL 101, 046405 (2008) alignment), for Si, InAs, Ge. Offsets use dEv(X) - dEv(Si), both
  HSE; `backside_candidates.py` uses GW where available, else HSE. Si test (40 Ry): HSE gap 1.36 / 1.28 eV at q = 3^3 / 6^3,
  dEv = -0.38 / -0.32 eV (the literature HSE06 value is ~ -0.3). Production: k 6^3, q 6^3, 60/120 Ry, queue 70 (before the
  SnTe GW); a k6/q3 rerun of Si and InAs measures the q-grid error of the difference.
  InAs convergence (k 4^3, q 2^3): ecutfock 120 vs 240 Ry identical; ecutwfc 40/60/80 Ry -> HSE gap 0.47/0.75/0.76 eV, dEv
  -0.71/-0.68/-0.68 eV. The 40 Ry error is already in PBE (Gamma s-p inversion -0.52 eV at 40 Ry, -0.24 at 60, -0.22 at 70),
  so 60 Ry is converged to ~0.01 eV. The q grid matters more for the gap (40 Ry: 0.47 eV at q 2^3, 0.05 eV at q 6^3) than for
  dEv. At 80 Ry the HSE SCF stalled with fixed occupations (s/p states at Gamma swapping occupation); InAs and Ge now use 2 mRy
  MV smearing in both functionals (60 Ry results identical to fixed occupations). pw.x exits normally on a non-converged
  SCF, so every runner now checks for it (no existing result was affected).
  **InAs(110) result (2026-12-12 22:04 UTC, PBE+SOC, accepted geometry).** Ev_vac = -4.816 eV (dSOC +0.119; macro
  flatness 0.017 eV; vacuum levels equal to 1 meV): 0.18 eV *below* Si(111)-H (-4.634), so holes flow into Si. (The
  model-solid estimate I quoted from memory, InAs 0.4-0.5 eV above Si, is not borne out.) The screen now uses
  low-temperature gaps (`EG_LOWT`: InAs 0.417 eV vs 0.354 at 300 K; Vurgaftman et al. 2001): Ec(InAs) - Ev(Si) = +0.24 eV,
  so InAs passes at 10 K and, marginally, at 40 K (phi_min 0.21 eV). Pending: the HSE06 correction (test values suggest
  InAs moves ~0.1 eV down relative to Si: hole drop ~+0.27, barrier ~0.15 eV, i.e. pass at 10 K, fail at 40 K) and the
  ideal-surface comparison (queue 72).
  **InAs(110) ideal surface (queue 72, 2026-12-14 20:46 UTC).** Ev_vac = -4.458 eV on the unrelaxed slab (macro flatness
  0.023 eV, vacuum levels equal), 0.36 eV *above* the accepted partial relaxation (-4.816). The (110) buckling (As out,
  In in) is a surface dipole that lowers the valence-band top by 0.36 eV. If the relaxation moves the level monotonically,
  the error of stopping early is a fraction of 0.36 eV and its sign makes the vacuum-route hole drop larger, not smaller.
  The size of this shift is why the screen uses the explicit Si|InAs interface (hole drop -0.08 eV), which has no free
  surface; the candidates table is unchanged.
  **Sb2Te3 G0W0 (2026-12-12 22:47 UTC).** dEv = -0.703, dEc = -0.494 eV (gap 0.039 -> 0.248 eV, PBE -> QP). With GW,
  Sb2Te3 sits 0.07 eV below Si (hole drop +0.07) and its Ec 0.14 eV above Ev(Si), so the alignment alone would pass at 10 K
  (not at 40 K); it still fails because it grows natively p-type. The GW shifts of the three tetradymites are now all
  computed (dEv -0.91 / -0.82 / -0.70 for Bi2Se3 / Bi2Te3 / Sb2Te3), and the BST alloys interpolate between Bi2Te3 and Sb2Te3.
  **Si G0W0 convergence (queue 70, done 2026-12-13 03:52 UTC).** dEv / dEc / QP gap: k 6, 150 bands, 8 Ry (production)
  -0.669 / -0.099 / 1.275; k 6, 300 bands, 12 Ry: -0.731 / -0.131 / 1.306; k 8, 300 bands, 12 Ry: -0.743 / -0.148 / 1.207 eV.
  The Si valence-band shift is converged to ~0.07 eV at the production settings (more bands and a larger screening cutoff move
  it down; the k grid barely matters for dEv, while the gap moves with k because the Si CBM is off-grid). The tetradymites
  (300 bands, 8 Ry) will move the same way to some extent, so the GW offsets carry ~ +-0.07 eV from this; no verdict changes
  (Bi2Se3 / Bi2Te3 fail by 0.4-1 eV; Sb2Te3 fails on its p-type doping; with the converged Si value its barrier would be 0.21 eV).
  **SnTe G0W0 (queue 70, 2026-12-13 00:37 UTC; k 6^3, 200 bands, 8 Ry).** By band index at L: dEv -0.506, dEc -0.742, so the
  scalar-relativistic QP "gap" is -0.18 eV (PBE +0.06): GW swaps the order of the two states at L (SnTe's gap is the inverted
  L6+/L6- pair, and SOC is not in this G0W0), so the by-index shifts are not clean edge shifts (the VB shift varies from -0.99 to
  -0.51 eV over k). No conclusion depends on it: SnTe's valence band is 0.52 eV above Si's in PBE+SOC (+0.16 more with these GW
  shifts), so it traps holes, and it grows strongly p-type (Sn vacancies). Not added to the screen.
  **HSE06 production (queue 70, k 6^3, q 6^3, 60/120 Ry).** Si: dEv -0.319, dEc +0.255 (gap 0.706 -> 1.280). InAs (2 mRy MV
  smearing): dEv -0.476, dEc -0.136 (gap 0 -> 0.340; scalar-relativistic, so ~0.21 with SOC; expt 0.417 at low T). InAs moves
  0.157 eV down relative to Si: hole drop +0.34, Ec(InAs) - Ev(Si) = +0.08 eV -> passes at 10 K (needs 0.05; margin 0.03 eV),
  fails at 40 K. q-grid check (k6/q3 vs q6): Si dEv -0.382 / -0.319, InAs -0.524 / -0.476, but the difference that enters the
  offset is -0.141 / -0.157 eV, i.e. converged to ~0.02 eV (gaps: Si 1.355 / 1.280, InAs 0.455 / 0.340).
  Ge (23:48 UTC, 2 mRy MV smearing): dEv -0.494, dEc +0.137 (gap 0.029 -> 0.660, scalar-relativistic). Ge's valence band is
  now 0.40 eV above Si's (PBE+SOC: 0.58), so Ge still traps holes (hole drop -0.40); its conduction band is 0.02 eV below Si's.
  HSE lowers both InAs and Ge relative to Si by 0.16-0.18 eV; the same-direction shift is worth keeping in mind against the
  experimental Si/InAs offsets below.
  **Experimental cross-check (Si | InAs heterojunctions).** The measured valence-band offset is much smaller than our 0.34 eV:
  Bjork et al., APL 97, 163501 (2010) extract 130 meV from Si-InAs nanowire Esaki diodes (sign not checked here); Brenneis et al.,
  ACS Nano (2015), arXiv:1510.01143, get dEv ~ phi_B - V_oc ~ 0.4 - 0.38 ~ 0.02 eV, and their bulk electron-affinity sketch gives
  InAs 0.09 eV below Si. If InAs's valence band is 0.02-0.13 eV below Si's, Ec(InAs) - Ev(Si) = 0.29-0.40 eV at low T, which
  passes at 10 K and 40 K. Our ionization-potential route compares two differently terminated surfaces (Si(111)-H vs clean
  InAs(110)) and has no interface dipole, so a ~0.2 eV error there is plausible; the queue-72 Si(001)-H reference tests part of
  it, and an explicit Si | InAs(110) superlattice (nonpolar interface; `qe_offset.py` needs a (110) mode) would settle it. Both
  papers also find that mid-gap trap states at the 11.6 %-mismatched Si/InAs junction dominate transport (Bessire et al., Nano
  Lett. 11, 4195 (2011): trap-assisted tunnelling). For a CCD backside, where the target is ~1e-3 e/pix/day, such traps generate
  dark current, so the interface defect density, not the 0.1 eV alignment question, is likely what decides InAs.
  **Si | InAs(110) superlattice (queue 75; since 2026-12-13 02:20 UTC it runs first in lane A: 75 -> 72 -> 74 -> 68 -> 71 -> 73,
  because the Si(001)-H relaxation needs ~1.5 h per SCF next to the GW runs; 72 resumes from its last positions).** `qe_offset.py --orientation 110 --apar mean`: the
  nonpolar heterovalent (110) interface (each layer one cation + one anion, so equal Si-In and Si-As bonds), 4 + 4 two-layer
  cells (32 atoms), both sides strained to the mean in-plane lattice and relaxed; the strained lineup is converted to the
  natural offset with a site-potential correction (potential averaged in a 0.5 A sphere at each nucleus as a core-level
  stand-in, Delta_X = [Ev - Vsite]_eq - [Ev - Vsite]_strained); a "core route" taking the site potentials directly from the
  superlattice is the cross-check. Validation (25 Ry, Si | Si stretched 3 % along [110], atoms fixed): natural offset -0.004
  eV, core route -0.003 eV (exact answer 0), against a strained-lineup value of +0.092 eV, so the correction works. Two fixes
  came out of it: (1) the site potential is evaluated in Fourier space (sphere form factor); a sum over grid points inside the
  sphere scattered by +-0.3 eV between equivalent atoms; (2) the validation must keep atoms fixed, since a relaxed A | A'
  stack evens out the two strains. The same check runs at full cutoff for Si and AlAs after the production runs. The final
  number adds the bulk SOC (ip.json dSOC) and HSE (dEv(InAs) - dEv(Si) = -0.157 eV) corrections.
  **The direct stack failed in PBE, so the offset is now bridged through AlAs (2026-12-13 09:30 UTC).** At the mean lattice
  Si is stretched 6.6 % and InAs compressed 5.8 % in-plane, which leaves PBE gaps of only 0.19 and 0.04 eV. With PBE's natural
  offset (about -0.3 eV from the ionization potentials) and the strain shifts (Delta_Si -0.55, Delta_InAs -0.34 eV), the
  strained InAs conduction band sits ~0.45 eV below the strained Si valence band: a broken-gap (type III) stack, i.e. a metal.
  The overlap holds for any natural offset below about +0.16 eV, so for the IP-route and the experimental values alike, and a
  fixed-occupation lineup of a metal is not meaningful. (Correction, 14:55 UTC: a mid-relaxation lineup of +2.33 eV quoted
  here earlier is withdrawn. During a relax, pw.x writes the next step's positions into the xml before it writes that step's
  density. My snapshot therefore paired ions and electrons from different steps, and a 0.01 A shift of an InAs slab against
  frozen electrons alone moves the potential by ~2 eV. `dft/sl_snapshot.py` now resets the positions to the density's step.)
  The equilibrium-InAs strain shift Delta_InAs came from a reference SCF that stopped unconverged after 100 iterations (PBE
  gap 0.0; the convergence check was added after that run started). The AlAs | InAs leg recomputes that reference, and the
  overlap estimate gets rechecked then. Rechecked at 19:20 UTC: the AlAs | InAs leg's equilibrium InAs reference converged with cold
  smearing (13 iterations; the fixed-occupation run stalled at an SCF accuracy of 6e-9). It gives [Ev - Vsite]_eq = 80.243 eV,
  the same value as the stalled run, so Delta_InAs = -0.342 eV stands. The mean-lattice Si | InAs stack overlaps by 0.44 eV
  for the IP-route natural offset and by 0.18-0.29 eV for the experimental ones; it would need a natural offset above +0.16 eV
  to open. Changes in `qe_offset.py`:
  - local-TF mixing;
  - a cold-smearing fallback for gapless references (the VBM by band index is then still the p-like Gamma15 level);
  - conduction-band edges in every reference;
  - a `band_overlap` / `broken_gap` flag computed from the strained edges in the superlattice frame;
  - `--nk` and `--fthr`.

  Queue 75 now runs Si | AlAs and AlAs | InAs (110) at their mean lattices (mismatch 4.7 % and 7.7 %; AlAs, PBE gap ~1.4 eV,
  straddles both partners) and takes dEv(InAs - Si) = dEv(AlAs - Si) + dEv(InAs - AlAs). Natural offsets of nonpolar
  interfaces are transitive to ~0.05-0.1 eV. `scripts/si_inas_offset.py` adds the SOC and HSE corrections and prints both
  routes beside the IP route and the experiments.
  **Relaxation tail and the step cap (2026-12-13 16:30 UTC).** From step 12 on, the Si | AlAs relax crawled along a soft
  mode: the total force stayed at ~0.009 Ry/bohr, the largest component near 2.5e-3 (threshold 1e-3), and the energy fell
  0.15 mRy per step. Consistent snapshots (`dft/sl_snapshot.py`) moved the natural offset only from -0.454 eV at step 12 to
  -0.442 eV at step 14. `qe_offset.py` therefore caps the superlattice relax at 20 ionic steps (`--max-steps`), counted
  across restarts. A stopped relax resumes from its last printed positions, with the BFGS history file still in place.
  At the cap BFGS stops without moving the ions, so the density and positions on disk belong to the same step. Any other
  unconverged ending gets an SCF at the last positions. The result records `relax.converged`, the step count and the
  residual force. Si | AlAs was restarted at step 17 to finish under the cap.

  **Si | AlAs(110) result (17:25 UTC, leg 1 of the bridge).**
  - Setup: PBE a_Si 5.469 A, a_AlAs 5.728 A; a_par 5.599 A (mean); c_Si 5.415, c_AlAs 5.811 A. 4 + 4 cells (32 atoms),
    20 ionic steps, residual total force 0.0056 Ry/bohr (not converged to 1e-3).
  - Strained gaps: Si 0.45 eV, AlAs 1.18 eV. The stack is insulating (band overlap -0.45 eV, i.e. Si's edges inside AlAs's
    gap). The macroscopic average is flat to 0.014 / 0.011 eV in the slab middles.
  - dEv(AlAs - Si), natural: -0.362 eV. Core route: -0.391 eV. Strained (both at a_par): -0.476 eV. Strain corrections:
    Delta_Si -0.224, Delta_AlAs -0.110 eV.
  - So AlAs's valence band lies 0.36-0.39 eV below Si's in PBE (no SOC). For comparison, Si/GaAs is ~0 and GaAs/AlAs
    ~0.5 eV, which predicts ~0.5 eV.
  - The relaxation tail mattered more than the step 12 / 14 snapshots suggested. From step 14 to step 20 the natural route
    moved by +0.08 eV (-0.442 -> -0.362) and the core route by -0.005 eV (-0.386 -> -0.391), so the two routes went from
    0.06 eV apart to 0.03 eV apart. Take +-0.05 eV as the relaxation uncertainty of this leg.
  **AlAs | InAs(110) result and the Si | InAs verdict (2026-12-14, queue 75 finished 09:02 UTC).**
  - Setup: a_par 5.958 A (PBE a_AlAs 5.728, a_InAs 6.188). The strained InAs gap is 0.04 eV, and the fixed-occupation SCF
    stalled at 1.5e-4 Ry, so `relax_capped` falls back to cold smearing (Marzari-Vanderbilt, 0.005 Ry; marker `sl.smeared`).
    The relax was capped at 10 ionic steps (one smeared SCF ~8 min per iteration); the core-route lineup was stable to 0.01 eV
    from step 4.
  - dEv(InAs - AlAs): natural +0.488 eV, core route +0.529, strained +0.353; Delta_AlAs -0.321, Delta_InAs -0.186 eV;
    flat to 0.003 / 0.011 eV; band overlap -0.04 eV (just insulating).
  - Bridge (PBE, no SOC): dEv(InAs - Si) = -0.362 + 0.488 = +0.126 eV natural, +0.138 eV core route. With SOC (+0.103) and
    HSE06 (-0.157): **+0.072 / +0.084 eV**. Ec(InAs) - Ev(Si) = 0.489 / 0.501 eV (Eg(InAs, low T) 0.417 eV).
  - Validation at full cutoff (A | A stretched 3 %, atoms fixed; exact answer 0): Si natural -0.006, core -0.003 (strained
    lineup +0.089); AlAs natural +0.019, core +0.020 (strained +0.083). So the strain correction costs at most 0.02 eV per leg.
  - Verdict (`results/si_inas_offset.md`): the InAs valence band sits 0.07-0.08 eV ABOVE Si's, so holes made in an InAs
    backside layer would have to climb 0.07-0.08 eV to enter the Si: **fail** at 10 K and at 40 K. The injection barrier
    (0.49-0.50 eV against phi_min 0.05 / 0.21 eV) would pass. The two experimental estimates put the step on the other side:
    a hole drop of +0.13 eV (Bjork et al.) and +0.02 eV (Brenneis et al.).
  - Uncertainty: transitivity of the bridge 0.05-0.1 eV, Si | AlAs relaxation tail 0.05 eV, strain correction 0.02 eV, so
    about +-0.1 eV, which spans zero. Either way the hole step is within ~0.1 eV of zero, and InAs offers no robust downhill
    path for holes into Si. The mid-gap traps at the 11.6 %-mismatched interface (Bessire et al.) stay the likelier decider.
  **Candidates table now uses the explicit interface (2026-12-14).** `scripts/backside_candidates.py` takes an explicit
  interface offset, where one exists, in place of the vacuum (ionization-potential) route. For InAs it uses the AlAs bridge
  (mean of the natural and core routes, with SOC and HSE). The InAs row moves from hole drop +0.34 eV (vacuum route + HSE;
  pass at 10 K) to -0.08 eV (fail at 10 and 40 K). The 0.42 eV between the two routes is the interface dipole, which the
  vacuum route replaces by the two free-surface dipoles. It is a warning for the other vacuum-route rows: the tetradymite
  verdicts rest on margins of 0.4-1.3 eV (broken gap) and survive it, but Sb2Te3 (+0.07 eV) would not. Queue 68 computes
  those dipoles explicitly. The vacuum-route value stays in the json (`hole_drop_ip_route`) and in a note under the table.
  **Si(001)-H relax snapshots (queue 72).** `dft/slab_snapshot.py` is the slab version of `sl_snapshot.py`. It copies the
  running density, resets the xml positions to the step the density belongs to (Angstrom positions converted to
  fractional), runs pp.x and applies the `qe_slab_ip` lineup. SCF 7 (max force 0.007 Ry/bohr, threshold 0.003): Ev_vac =
  -4.569 eV with SOC, against -4.634 eV for Si(111)-H, so the (001)-H surface has a 0.065 eV smaller ionization potential.
  The two vacuum levels are equal (symmetric slab) and the macroscopic average is flat to 0.04 eV. A background loop
  snapshots every new SCF (`$DMT_WORK/interfaces/si001_snapshots.log`). Once Ev_vac is stable to ~5 meV between steps, the
  relax can be capped so the queue moves on.
  **Si(001)-H result (queue 72, 14:36 UTC, capped).** The relax was capped at 11 ionic steps (`slab.maxsteps`; final total force 0.0135 Ry/bohr, threshold 3e-3 per component). Ev_vac = -4.546 eV with SOC (snapshots: -4.569 at step 9, -4.563 at step 10), so the last steps still moved it by ~0.02 eV; take +-0.03 eV. The Si(001)-H 2x1 surface has a 0.09 eV smaller ionization potential than Si(111)-H (-4.634): the orientation uncertainty of the vacuum route is ~0.1 eV, and for a (001) CCD backside every vacuum-route hole drop into Si is 0.09 eV *larger* than the (111)-referenced table said (Si's valence band sits 0.09 eV higher; sign corrected 2026-12-14, and the table now uses Si(001)-H). Flatness 0.04 eV; the two vacuum levels agree.
  **SrSn2As2 slab OOM (queue 67, 23:17 UTC).** Killed (signal 9) in its first SCF: 30 atoms, 13 k, 70 Ry, pw.x estimate 9.9 GB
  at -nk 2 next to the HSE run on the 15 GB box. Rerun as queue 74 (between 72 and 68): `--nk 1` (estimate 7.0 GB), `--mem-gb 9`
  (qe_slab_ip.py waits for free RAM before each pw.x), one SCF on the ideal geometry (Eg ~0.04 eV fails the screen whatever the
  alignment, so relaxation, ~50 h here, is not worth it).
  **Si(100) only, and a wide screen (user, 2026-12-14: "we should not be considering anything other than 100 Si because that is
  what we have ... we need to do a wider screening of materials asap").**
  - Vacuum-route offsets now use Si(001)-H (Ev_vac -4.546 eV) as the Si reference: every vacuum-route hole drop is 0.09 eV larger
    than with Si(111)-H. Sb2Te3: hole drop +0.15, inj +0.06 eV (alignment passes at 10 K, not 40 K; still natively p-type).
  - Queue 68 (Si(111)-H vdW interfaces) is paused; queue 73 keeps only the Ge(001)-H slab. The half-Sr SrSn2As2 slab IP is
    excluded from the tables (`IP_UNUSABLE`); queue 78 runs the Sr-free, As-terminated slab (`qe_slab_ip.py --term As`).
  - **Wide screen** (`scripts/wide_screen.py`; 24 extra rows in `data/wide_screen_materials.json` + seed + alloys: 88 absorbers
    with Eg < Eg(Si)). The reverse-bias rules reduce to one: **Si's valence-band top must lie inside the absorber's gap**,
    Ev(X) <= Ev(Si) and Ec(X) - Ev(Si) >= phi_min(T), so chi(X) must fall in a window of width Eg - phi_min. With a Gaussian
    edge error sigma (EA rule: chi spread (+) 0.2 eV for the ignored interface dipole; DFT vacuum route 0.25; explicit 0.10),
    P(T) is the chance the true edges satisfy both. Consequence: the threshold can never be below phi_min(T) (0.05 / 0.21 /
    0.40 / 0.72 eV at 10 / 40 / 77 / 135 K), so a narrow-gap target needs a cold device, while a ~0.7-0.9 eV absorber could
    run at the normal CCD temperature.
  - Shortlist (P(10 K) >= 0.25, not natively p-type; `results/wide_screen.md`): In0.2Ga0.8As, In0.3Ga0.7As, Hg0.3Cd0.7Te, In0.4Ga0.6As, In0.5Ga0.5As, In0.6Ga0.4As, In0.7Ga0.3As, Hg0.4Cd0.6Te, In0.8Ga0.2As, MoTe2, In0.9Ga0.1As, beta-FeSi2, Hg0.5Cd0.5Te, FeS2, Si0.9Ge0.1, SnSe2, InAs0.9Sb0.1, Si0.8Ge0.2, Hg0.6Cd0.4Te. Leaders: In-rich InGaAs (EA rule,
    InAs-GaAs interpolation) and HgCdTe x ~ 0.6-0.7 (chi derived from CdTe and a 0.35 eV HgTe/CdTe valence offset). The
    Butler-Ginley rows (MoTe2, beta-FeSi2, FeS2) carry +-0.58 eV and only say "worth a DFT look".
  - InSb fails: its valence band is 0.35 eV above Si's by the EA rule, and ~0.65 eV with the explicit InAs result plus the
    InSb-InAs offset (0.59 eV, Vurgaftman et al. 2001); its gap also sits inside Si's, so it traps both carriers.
  - **Queue 79** puts InGaAs and HgCdTe on the explicit-interface footing of Si | InAs: (110) bridges AlAs | GaAs, InAs | ZnTe,
    CdTe | HgTe, ZnTe | CdTe (II-VI added to `qe_offset.py`), chained to the existing Si | AlAs and AlAs | InAs legs. Order:
    78 -> 79 -> 81 -> 80 -> 71 -> 73.
  - **First leg, AlAs | GaAs (2026-12-15 03:27 UTC):** dEv(GaAs - AlAs) = +0.447 eV natural (strained 0.446, core route 0.447;
    flatness 0.004/0.005; relaxed, converged). With Si | AlAs (-0.362): **Ev(GaAs) - Ev(Si) = +0.085 eV (PBE, no SOC)**, +0.18 with
    SOC (Delta0/3: GaAs 0.114, Si 0.016). Same route gave InAs +0.126 PBE, +0.072 after SOC and HSE. If GaAs's HSE shift is like
    InAs's (-0.16 relative to Si), GaAs lands at ~+0.03. So the DFT bridge puts the whole InGaAs series' valence band at or
    slightly *above* Si's (+0.03 to +0.07 +- 0.1 eV), about 0.3 eV higher than the EA rule (-0.32 to -0.09): a small hole step,
    a fail at 10 K if the sign holds. InGaAs (top of the EA-rule wide screen, P10 0.55-0.86) is therefore borderline, not a
    safe pick; `figures/band_alloy.png` panel (a) shows EA-rule edges and is too optimistic. **Queue 81** (new, after 79) computes
    the missing HSE06 shifts (GaAs, CdTe, ZnTe, HgTe; Si and InAs again as same-pseudopotential references, `hybrid_edge_shift.py
    --sr`, scalar-relativistic PseudoDojo set because pseudo-dojo.org refused the FR download).
  - **Second leg, InAs | ZnTe (2026-12-15 16:17 UTC):** dEv(ZnTe - InAs) = -0.170 eV natural (strained -0.171, core route
    -0.164; flatness 0.004/0.004). The fixed-occupation SCF stalled (InAs is gapless in PBE), so it was rerun with cold smearing;
    the relax stopped at the 4-step cap (total force 0.020 Ry/bohr, strain corrections < 2 meV). Chained through AlAs | InAs:
    **Ev(ZnTe) - Ev(Si) = -0.04 eV (PBE, no SOC)**, about +0.25 with SOC (Delta0/3: ZnTe ~0.30, Si 0.016). ZnTe's HSE shift
    (queue 81) would have to be ~0.25 eV more negative than Si's to put ZnTe's valence band below Si's. ZnTe is also natively
    p-type, so it stays a bridge to CdTe/HgTe, not a candidate absorber.
  - **Third leg, CdTe | HgTe (2026-12-16 02:52 UTC):** dEv(HgTe - CdTe) = +0.315 eV natural (strained +0.321, core route
    +0.311; flatness 0.001/0.006). Run on one k-pool (-nk 1, 11.7 GB) after -nk 2 was OOM-killed; relax stopped at the 4-step
    cap with total force 0.003 Ry/bohr. Spin-orbit splittings of the two are nearly equal (~0.9 eV), so SOC moves this little;
    measured values are ~0.35 eV. The ZnTe | CdTe leg (queue 79, now running) closes the chain to Si.
  - **Fourth leg, ZnTe | CdTe (queue 79, 2026-12-17 02:23 UTC):** dEv(CdTe - ZnTe) = -0.099 eV natural (strained +0.013,
    core route -0.074; flatness 0.030/0.041). Chain to Si (natural, PBE, no SOC): AlAs -0.362, InAs +0.126, ZnTe -0.044,
    CdTe -0.143, HgTe +0.172 eV. Adding SOC (Delta0/3: ~+0.3 eV for the tellurides, ~+0.015 for Si) puts CdTe ~+0.15 and
    HgTe ~+0.45 eV above Si's valence top, so any narrow-gap Hg(1-x)Cd(x)Te has its valence band above Si's: holes are
    trapped at the junction. HgCdTe in direct contact with Si(100) fails; the chain lane is closed.
  **Tunnel barriers from first principles (queue 80, user 2026-12-14: "Queue tunneling calcs").** `dft/qe_cbs.py`: complex
  band structure of each barrier with pwcond.x (ikind=0, k_par at Gamma-bar and the zone-boundary points; the slowest decay
  over k_par gives kappa(E) across the gap), a two-band (Franz) fit for the tunnelling mass, and the hole transmission
  exp(-2 kappa d) at the experimental Si valence-band offset and gap (PBE gaps are too small), next to the one-band WKB values
  of `scripts/hole_route.py`. Barriers (crystalline stand-ins, transport along z): SiO2 (alpha-quartz; Wyckoff setting checked:
  Si 4-fold, Si-O 1.604/1.613 A), Al2O3 (corundum), HfO2 (cubic), SrTiO3 (epitaxial on Si(001)), MgO, h-BN (vdW). Low-cutoff
  MgO test: Franz mass 0.39 m0. Order: 78 -> 79 -> 80 -> 71 -> 73. Next: transmission through explicit thin layers
  (absorber | n ML barrier | Si) with pwcond for the finalists.
  **SrSn2As2 slab result (queue 74, 2026-12-14 22:17 UTC; ideal geometry, half-Sr faces, 2x1, 30 atoms).** Ev_vac =
  -2.313 eV with SOC (dSOC -0.034; PBE gap SR/SOC 0.093/0.121 eV; flatness 0.034 eV; vacuum levels equal). The slab work
  function (V_vac - E_F) is 2.48 eV, close to that of Sr metal (~2.6 eV): the outermost layer is the half-monolayer of Sr,
  about 2 A outside the last As plane, and its electropositive surface dipole sets the vacuum level. Taken at face value the
  SrSn2As2 valence band would sit 2.3 eV above Si's (EA-rule estimate: ~0.6 eV above). That free-surface dipole does not
  survive at a bonded interface, so the vacuum route is not usable for SrSn2As2. Its offset needs the explicit interface
  (Si(111) | SrSn2As2(0001), 77 atoms, §3b; or a smaller first cell) or, as a cheaper bound, a second slab with Sn2As2-terminated
  faces. The tier-0 stacks keep the EA-rule value until then.
  **Sr-free SrSn2As2 slab (queue 78, 2026-12-15 00:08 UTC; As faces, As12Sn12Sr4, same cell and settings).** Ev_vac =
  -5.006 eV with SOC (flatness 0.089 eV, one bulk window), i.e. 0.46 eV *below* Si(001)'s -4.546, against -2.313 for the half-Sr
  faces. The two terminations differ by 2.69 eV, so the surface dipole, not the bulk, sets either number: the vacuum route
  only brackets SrSn2As2 (VB from 0.46 eV below to 2.2 eV above Si's). It does not matter for the screen: with Eg(exp) 0.04 eV
  < phi_min(10 K) 0.05 eV the window Eg - phi_min is empty at every temperature, so SrSn2As2 fails as an absorber on Si(100)
  whatever its offset (VB above Si: hole step; VB below: its gap lies below Ev(Si), broken-gap leak). No explicit interface queued.
  **InAs(110) geometry accepted (user, 2026-12-12).** The BFGS relaxation oscillated at total force 0.060-0.067 Ry/bohr for
  over 20 h; queue 67 now runs one SCF on the last positions (expected effect on Ev_vac: a few 10 meV).
  **GW restarts.** Yambo keeps each finished screening q-point (ndb.pp_fragment_N) and resumes from the next; one q-point of
  the tetradymites takes ~15 min, so only container windows longer than that make progress.
  **Other geometries (user, 2026-12-12: "Also work in other geometries").** The method's geometry assumptions are tested
  directly. (1) Si(001)-H 2x1 monohydride (`qe_slab_ip.py --surface 001`; dimers, one H per surface atom, 16 layers): CCD
  wafers are (001), so this is the real backside surface, while every Si reference so far is (111)-H; Ev_vac(Si_001) -
  Ev_vac(Si) is the orientation uncertainty of the ionization-potential route. (2) Ge(001)-H likewise: the Ge-Si offset from
  (001) slabs vs (111) slabs (0.49 eV SR) checks that the natural offset is surface-independent. (3) Ideal InAs(110) (`--label
  ideal --no-relax`) vs the accepted partial relaxation bounds the relaxation error. (4) Registry scan of the Bi2Se3 |
  Si(111)-H interface (`qe_vdw_interface.py --shift fx fy --label regN`): bottom Se on top of H and over the two hollow sites,
  at the relaxed distance; real vdW films are incommensurate, so the spread of D is the relevant uncertainty.
  **Queue 72** (between 67 and 68): Si(001)-H, ideal InAs; then **queue 74** (SrSn2As2 slab rerun). **Queue 73** (after 71): registry scan, Ge(001)-H, and the 170-atom
  Sb2Te3 | Si interface (moved from 71 so it no longer blocks the alloy runs).
- **Queue 68: explicit interfaces.** `dft/qe_vdw_interface.py`: Si(111)-H | absorber, PBE + D3, absorber relaxed on frozen
  Si. The interface dipole is D = (Vm_X - Vm_Si)_INT - [(Vm_X - Vvac)_X - (Vm_Si - Vvac)_SI]; the bulk references cancel.
  Cells come from a coincidence search: Bi2Te3 sqrt3 on Si 2x2 (+1.1 %, 78 atoms); Bi2Se3 1x1 on Si 1x1 (-7.3 %, 27 atoms,
  first look); Sb2Te3 sqrt7 on Si 3x3 (+2.1 %, large; later). Final offset = natural (queue 67) + D.

## 3g. Change of direction (user, 2026-12-16): fewer links, physically robust routes

User: drop the bridge-chain refinement (queue 81 cancelled; GaAs, Eg 1.42 eV, is no gain over Si), and list routes that are
physically sound. Two model results (no DFT) set the direction:

1. **Direct contact is a knife edge** (`scripts/inas_warm.py` -> `results/inas_warm.md`). InAs straight on Si, 77-100 K,
   tau 1 us, S 1e4 cm/s: a valence step of +0.05 eV collects 13-47 % of holes, +0.07 eV 1-8 %, 0 or below 97-99 %.
   Interface recombination beats thermal hopping, so the step must be below ~+0.02 eV. The other side (Si electrons spilling
   into InAs's conduction band) needs 0.415 eV + dEv > phi_min(T), i.e. T <~ 77 K at dEv = 0. Any narrow-gap absorber on
   Si has this ~0.02 eV upper edge; no calculation (+-0.1 eV) or growth step controls the alignment that precisely.
   Measured InAs/Si nanowire diodes give a valence offset of ~0.06-0.13 eV; the patent pair (CBO 0.81, VBO 0.06 eV) is
   self-consistent only with InAs's valence top below Si's. If confirmed, InAs works directly (97-99 %) at T <~ 55-70 K.
2. **A grade makes the alignment irrelevant** (`scripts/group4_grade.py` -> `results/group4_grade.md`). Ge (135 K) or
   GeSn (77 K, 0.45 eV) absorber -> graded SiGe -> Si(100): 0.87-0.98 collected once every graded segment is gentler than the
   field (step 0.5 eV: 10 um at 1.5 kV/cm, 3 um at 5 kV/cm); the abrupt Ge|Si step collects 0. Same physics as the graded
   InGaAsP layers that stop hole pile-up at the 0.4 eV InGaAs/InP valence step in avalanche photodiodes.

**Routes, ranked:** (1) group-IV graded template on Si(100), Ge or n-type GeSn absorber; (2) doped-Si absorber
(blocked-impurity-band type, B or Ga, ~0.045-0.07 eV ionisation, no heterojunction; Du, Egana-Ugrinovic, Essig, Sholapurkar,
arXiv:2212.04504), ~10 K; (3) InAs directly on Si(100) if the measured offset sign holds, with the interface termination
(As- or In-first) as a tuning knob (Si/Ge interlayers moved AlAs/GaAs offsets by up to +-0.4 eV, Sorba et al., PRB 43, 2450
(1991)); (4) a bulk-quality bonded or vdW absorber through <= 0.5 nm (lattice-free), on the graded template or with a
wide-gap hole-transport spacer when its bands sit too deep. Not useful: composition tuning of the absorber (cation swaps move
the conduction band, the anion fixes the valence band), Esaki junctions in the signal path, doping dipoles (3e).

**Queue:** 79 finishes its last link (ZnTe|CdTe), 81 cancelled, 80 (tunnel/bond-layer CBS) next, then a new queue 82: a
direct Si(100)|InAs cell with both interface terminations, and a narrow-gap vdW screen (black phosphorus, PtS2, PtSe2,
PdSe2, Te) against Si(100)-H in one cell each. Queues 71 ((Bi,Sb)2Te3, topological) and 73 (Si(111)) are parked behind 82.

**SrCd2Sb2 bulk (PBE, no SOC; 2026-12-17 00:00 UTC; `dft/srcd2sb2_bulk.py`, results/srcd2sb2_bulk.json).** Relaxed cell
a = 4.710 A, c = 7.725 A, z(Cd) 0.632, z(Sb) 0.246. PBE gap 0.06 eV indirect (VBM at Gamma, doubly degenerate Sb px/py; CBM on
Gamma-A at ~45% of the way to A), direct gap 0.17 eV; Gamma gap 0.30 eV, A gap 0.80 eV. PBE without SOC typically sits ~0.3 eV below
HSE06+SOC for antimonides, so this is consistent with the published 0.34 eV (HSE06+SOC, Pike et al. 2025), not with the optical
0.63 eV. **Alignment route (queue 82).** No vacuum slab: for the Zintl SrSn2As2 the half-Sr and As faces gave Ev_vac 2.7 eV apart
(3f), so a slab would not constrain a bonded junction. Instead `dft/bpe_align.py` places SrCd2Sb2 against Si through the bulk
branch-point (charge-neutrality) energy (Tersoff 1984; Schleife et al. 2009), the level that gap states pin at an interface,
which is also the natural model for a bonded, non-epitaxial junction. The same PBE treatment is checked against all six explicit
superlattice offsets we have (Si|Ge, Si|AlAs, AlAs|InAs, AlAs|GaAs, InAs|ZnTe, CdTe|HgTe), and the RMS residual is the error
bar. HSE06 edge shifts of SrCd2Sb2 and Si (same scalar-relativistic pseudopotentials) follow in the same queue. SOC is not yet
included (no fully relativistic Cd pseudopotential; pseudo-dojo.org refused the FR set); for an Sb-p valence top it would raise
Ev by ~0.1-0.25 eV (GaAs 0.11, GaSb ~0.25 by Delta0/3), which is applied as a range. Order now 79 -> 81 (stub) -> 82 -> 80 -> 71.
Lesson (2026-12-17): a 1-core side job next to a 4-rank queue run slowed the ZnTe|CdTe SCF ~10x (MPI ranks wait on the
descheduled one), so side jobs go into the queue.

**van der Waals lane, status (2026-12-17).** Done: Bi2Se3, Bi2Te3, Sb2Te3 (slab IPs + explicit Si(111)-H interfaces) all fail
(conduction band at or below Si's valence top: broken gap; metallic topological surfaces; Sb2Te3 p-type). Literature cut of the
narrow-gap list as BULK absorbers (a few-layer film has no target mass): PtSe2 and PdSe2 are (semi)metallic in bulk (their gaps
open only in mono/few layers); black phosphorus (0.3 eV) and Te (0.33 eV) have valence tops a few tenths of an eV above Si's
(work functions ~4.5 and ~4.95 eV vs Si's IP ~5.17 eV) and both grow p-type. PtS2 (0.25 eV indirect bulk) is the one left;
queue 82 stage 3 computes its Ev against vacuum (6-layer slab, D3, scalar-relativistic set; the vacuum route is sound for vdW
junctions) plus its HSE06 shift. General limit: an absorber with gap Eg needs phi_min(T) < Eg, so a 0.25-0.35 eV crystal works
only below ~40-50 K, and its valence top must land within Eg - phi_min (~0.1-0.15 eV at 20-40 K) below Si's.

**Queue 82 results (2026-12-17 04:01 UTC): SrCd2Sb2 and PtS2 both fail on Si(100).**
- *Branch-point alignment, validation:* rms 0.30 eV over the 7 explicit superlattice pairs (mean -0.14). The pairs inside the
  III-V/II-VI family agree to 0.03-0.21 eV, but the two pairs with Si are off by -0.56 (Si|Ge) and -0.38 eV (Si|AlAs): Si's
  branch point is the outlier, so a direct BPE line-up against Si is not trustworthy.
- *SrCd2Sb2:* direct BPE gives Ev - Ev(Si) = +0.02 eV (PBE; -0.11 to +0.27 over the (N_VB,N_CB) choices). Anchoring through the
  explicit chain instead (BPE to each validated material, then its superlattice offset to Si) gives +0.37 to +0.76, mean ~+0.55.
  HSE06 (SR set): dEv(SrCd2Sb2) - dEv(Si) = -0.531 + 0.382 = -0.15 eV; HSE gap 1.11 eV without SOC. SOC adds +0.1 to +0.25.
  Best estimate: the SrCd2Sb2 valence band sits ~0.3-0.7 eV ABOVE Si's, so holes are trapped in the absorber. The
  antimonide chemistry fits (Sb 5p valence bands are high, like GaSb and InSb). Fails for direct contact.
- *PtS2 (6-layer slab, D3, SR, vacuum route):* Ev_vac = -5.47 eV vs Si(001) -4.55 eV, Ev - Ev(Si) = -0.93 (PBE); HSE correction
  -0.298 + 0.382 = +0.08, so about -0.85 eV. With the 0.25 eV bulk gap its conduction band lies ~0.6 eV below Si's valence top
  (broken gap, like the tetradymites); even with the ~1 eV gap some older optical work reports, injection would be only ~0.1 eV
  (works only near 20 K, and then the gap is no smaller than Si's). Fails.
- *Bottom line:* no narrow-gap bulk absorber screened so far lines up with Si(100) by direct contact. The working routes stay the
  graded group-IV template (Ge, GeSn), the doped-Si blocked-impurity-band absorber, and InAs if the measured offset sign holds.

**Queue 80 results (tunnel/bond barriers, complex band structure, 2026-12-17 04:06 UTC).** Hole decay constant kappa at the
Si valence-band energy (gap-scaled to experiment) and transmission T = exp(-2 kappa d):
- SiO2 (alpha-quartz): kappa_h 6.8 /nm (one-band WKB 6.2), Franz mass 0.79; T(0.5 nm) ~ 1e-3. The native-oxide bond layer has to
  stay at or below ~0.5 nm.
- SrTiO3 (epitaxial on Si(001)): kappa_h 2.7 /nm, Franz mass 0.40; T(0.5 nm) 0.07. Most transparent of the set.
- MgO: Franz mass 0.36 (no Si valence-band offset in the table, so no T yet). h-BN: Franz mass 4.7 across the layers, nearly
  opaque per nm.
- Al2O3 (corundum; queue 83, 2026-12-18): kappa_h 11.1 /nm (raw PBE 9.1), Franz mass 2.4; T(0.3 nm) 1.3e-3, T(0.5 nm)
  1.5e-5, T(1 nm) 2e-10. Its hole barrier is lower than SiO2's (2.9 vs 4.4 eV) but the O-2p complex band is heavy, so it is
  the most opaque hole barrier of the set (one-band WKB, 5.2 /nm, badly underestimates it). An Al2O3 passivation interlayer
  passes holes by direct tunnelling only at about one monolayer (<= 0.3 nm); thicker films rely on defect-assisted transport.
  The earlier aborts were a QE 7.3.1 bug, not MPI: compbs_2 wrote a noins x ntot product into the ntot x ntot array vecaux
  (noins 414 > ntot 290 here). Found with a bounds-checked build; fixed by `scripts/patches/qe731_pwcond_compbs2.patch`,
  which `scripts/setup_env.sh` now applies when it builds pwcond. HfO2: not computable with PWCOND (the Hf pseudo has 4f,
  l=3 projectors: "four: ls not programmed").

**Queue 71 results (BST alloys, 2026-12-17 11:35 UTC).** (Bi(1-y)Sb(y))2Te3 slab IPs (VCA, SOC): Ev_vac -4.979 / -4.893 /
-4.79 / -4.72 eV for y = 0.25 / 0.50 / 0.75 / 0.90; Bi2Se3 6 QL = 4 QL (-5.682), so the slab IPs are converged in thickness.
G0W0 of BST0.75: dEv -0.727, dEc -0.501, QP gap 0.34 eV; the linear interpolation between Bi2Te3 and Sb2Te3 predicts -0.73,
so the interpolation holds. With the GW shifts (Si dEv -0.669): Ev - Ev(Si) = -0.30 (y 0.75) and ~-0.22 (y 0.90); with the
measured gaps (0.195 / 0.204 eV) the conduction band stays 0.01-0.11 eV below Si's valence top (broken gap). The alloys move
monotonically toward Sb2Te3, the best end member (Ec 0.14 eV above Ev(Si)), which grows p-type. The BST lane is closed.

**Operating temperature fixed: ~135 K (user, 2026-12-17). Correction: the graded Ge route does NOT work at 135 K.**
The grade collects holes only if it is depleted (it must carry the field), and a depleted layer generates n_i/(2 tau), not
the n_i^2/(N_D tau) of a doped quasi-neutral layer that the earlier T_max (Ge 151 K) assumed. At 135 K n_i(Ge) = 8e4 cm^-3 vs
n_i(Si) = 3e-3 cm^-3, so the Ge-rich end of the grade dominates (`scripts/dark_grade.py` -> `results/dark_grade.md`,
`figures/dark_grade.png`): a 3 um depleted grade gives 4.5e4 e/pix/day (tau 1 us) or 45 e/pix/day (tau 1 ms) at 135 K, against
a 1e-3 budget (SENSEI-class Skippers measure ~1e-4). It meets the budget only below 89-103 K. The undepleted Ge absorber itself
is fine (1e-6 e/pix/day). Keeping only Si-like material depleted (Eg >= 1.02 eV, x <= 0.33 even at tau 1 ms) leaves holes a
quasi-neutral climb of several tenths of an eV out of the Ge, which they cannot make (knife edge ~0.02 eV). Consequence: at
135 K no absorber screened so far can feed holes into a p-channel Skipper at its dark-current level. The physics floor is
phi_min(135 K) = 0.72 eV, and anything depleted needs Eg >~ 1.0 eV, so the most a 135 K absorber could lower the threshold is
from Si's 1.14 eV to ~1.0 eV. Narrow-gap absorbers need a colder device: Ge/GeSn grade <~ 90-100 K, InAs <~ 55-70 K,
PtS2/BST-class <~ 40 K, doped-Si BIB ~10 K.

**Colder operation is possible (user, 2026-12-17). What a Ge layer then buys (`scripts/ge_layer_gain.py` ->
`results/ge_layer_gain.md`, `figures/ge_layer_gain.png`).**
- Temperature: the depleted grade meets the 1e-3 e/pix/day budget below 82 / 85 / 89 K for generation lifetimes 10 ns / 100 ns
  / 1 us (Ge-on-Si diodes imply ~10-100 ns at TDD ~1e7 cm^-2; slow-graded buffers reach ~1e5-1e6). Design point ~80 K.
- DM-electron scattering (DarkELF GPAW loss functions, step ionization model; one SENSEI-size CCD, 675 um Si, 9.2 cm2):
  a Ge layer moves the lowest reachable mass from 0.35 to 0.22 MeV (n_e >= 1) and from 1.6 to 1.1 MeV (n_e >= 2). That gain
  sits on the steep kinematic edge, where one CCD-year reaches only ~1e-29 to 1e-33 cm2. Above ~0.5 MeV (n_e >= 1) or ~2 MeV
  (n_e >= 2) a 5 um layer adds 1-2 % (it is ~1-2 % of the CCD's mass; per kg Ge's rate is 0.4-1.5x Si's).
- Absorption of bosonic DM (dark photons, ALPs): Ge absorbs from ~0.74 eV (indirect) and strongly from its ~0.88 eV direct
  edge, Si only above ~1.16 eV, so a Ge layer opens the 0.74-1.16 eV mass window with single-electron events. This is the one
  place where a thin layer gives a qualitatively new reach (not yet computed: needs measured low-T Ge optical constants;
  the GPAW Ge table has no gap at q -> 0).
- Bottom line: a thin narrow-gap layer on a Si CCD is a small add-on for scattering. A real narrow-gap gain needs the narrow-
  gap material as the bulk target with its own charge readout (e.g. germanium CCDs).

**Ge-layer absorption window (2026-12-17, `scripts/ge_absorption_window.py`, `results/ge_absorption_window.md`, `figures/ge_absorption_window.png`).** Dark-photon absorption (w = m, one e-h pair per event) at 80 K, one SENSEI-size CCD-year, measured optical data: Si from the Franta 2017 temperature-dependent model (50/100 K); Ge from Nunley 2016 at 300 K, shifted by the direct-gap Varshni shift (+0.079 eV) with the phonon-assisted part halved (uncertain by about x2 in 0.74-0.88 eV). A 5 um Ge layer opens 0.734-1.11 eV, where the Si CCD sees nothing (Si needs w > Eg - hbar*Omega_TO = 1.11 eV at 80 K). Reach (kappa, rho_DM 0.45 GeV/cc as in AxionLimits): background-free (3 events) ~1e-13 at 0.9-1.15 eV, 2e-12 at 0.80 eV, 10x below the stellar bound (1.3-1.7e-12). With a SENSEI-class single-electron rate of 1e-4 e/pix/day (1.5e5 events per CCD-year; the 80 K grade adds only 2.8e-5 e/pix/day at tau 100 ns) the reach is 1.6-2.2e-12 if that background is known exactly, i.e. about the stellar bound, and 2.5-3.6e-11 if all 1e events are counted as signal (SENSEI-style). Background-limited kappa scales as (exposure)^(-1/4) (DC)^(1/4), so 100 CCD-years or a 10x lower 1e rate gains only ~3x and ~1.8x; a 10 um layer gains sqrt(2). So the window is real and fills the 0.82-1.29 eV gap between LAMPOST and DAMIC in direct DM searches, but with Skipper single-electron backgrounds it reaches only about the existing stellar bound. ALP (axio-electric) reach at 1 eV is g_ae ~1e-9, far above the red-giant bound 1.3e-13. Data: refractiveindex.info database and AxionLimits limit files (read via $REFIDX_DB, $AXIONLIMITS; default $DMT_WORK/ref).

**Ge(001)-H slab IP (queue 73, 2026-12-18).** The orientation check of the ionization-potential route is done
(36-atom H4Ge32 2x1 monohydride slab, PBE + SOC correction, relaxed to 3e-3 Ry/bohr per component). Ev_vac(Ge_001) =
-3.833 eV vs -4.058 eV for Ge(111)-H; Si gives -4.546 (001) vs -4.634 (111). The natural offset Ev(Ge) - Ev(Si) is
0.713 eV from the (001) pair and 0.577 eV from the (111) pair, so the surface orientation moves the IP-route offset by
0.14 eV, about twice the plateau noise of the Ge slabs (0.07-0.11 eV) and well inside the 0.30 eV rms of the BPE
validation. Either way the Ge valence band sits 0.6-0.7 eV above Si's, so bare Ge traps holes at a Si(001) interface;
the 80 K Ge option needs the graded SiGe buffer, as assumed in `dark_grade.py` and `ge_absorption_window.py`. No lane
verdict changes.

**80 K Ge stack design (`scripts/ge80_stack.py`, `results/ge80_stack.md`, `figures/ge80_stack.png`, 2026-12-20).** Ge 5 um ->
linear SiGe grade -> Si(100) at 80 K, scanning the Ge-Si valence step (0.3 / 0.5 / 0.7 eV, which brackets every DFT value),
the back-side field in the Si (0.5-5 kV/cm), the grade length (1-15 um), the lifetime and the Ge doping. Result:
- **Use the standard relaxed grade, 10 % Ge per um (10 um to pure Ge), and n-dope the Ge (~1e17).** With tau ~ 1 us
  (threading dislocations ~1e6 cm^-2) it collects 85-92 % of the Ge holes at 1-2 kV/cm for every step in the range, and
  adds 9e-6 e/pix/day at 80 K (budget 1e-4); it stays within budget up to 83 K. Fast 1-5 um grades lose: too little
  potential drop across the grade, and lifetimes of 10-100 ns cut collection to 25-85 %.
- **Depleted Ge does not work at 80 K:** n_i(Ge)/(2 tau) over 5 um adds 4e-4 to 4e-2 e/pix/day (T_max 72-78 K).
- **The field is the real requirement.** A fully depleted 675 um CCD has ~0.5 kV/cm at the back, where nothing above a 0.3 eV
  step collects even with a 15 um grade. The device needs >= 1-2 kV/cm at the back: a higher substrate bias or a thinner
  (~250 um) substrate. Payoff unchanged from the absorption-window analysis (dark-photon window 0.73-1.11 eV reaching about
  the stellar bound; +1-2 % on scattering).

**Queue 84 stage 1, silicide/chalcogenide BPE (2026-12-20).** Ev(X) − Ev(Si) from PBE branch points (main band-count choice; spread over choices in brackets): β-FeSi2 −0.32 (−0.18 to −0.34), 2H-MoTe2 −0.26 (−0.15 to −0.44), Mg2Si −0.09 (−0.09 to +0.65), CrSi2 +0.14 (−0.08 to +0.37), FeS2 −0.75 (−0.75 to −0.87). BPE rms vs explicit interfaces is 0.30 eV. With experimental gaps, Ec(X) − Ev(Si) ≈ 0.53 eV for β-FeSi2 and ≈ 0.64 eV for MoTe2, so both sit inside the 77–100 K window (φ_min 0.40–0.53 eV) and pass holes into Si; FeS2 (0.20 eV) only works at ≤ 40 K; CrSi2 traps holes; Mg2Si is undetermined (band-count spread 0.7 eV). HSE edge shifts (stage 2) follow. The FeSi2 nscf (10×10×8 k, 24 atoms) filled the disk with 3.4 GB of wavefunctions; nscf runs now use `disk_io='nowf'`.

**Queue 84 stage 2, HSE06 shifts (2026-12-20).** Adding dEv(X) − dEv(Si) to the branch-point offsets: Mg2Si −0.00 eV (HSE gap 0.64 eV, exp 0.77), MoTe2 −0.50, CrSi2 +0.09 (traps holes), FeS2 −1.49 (its conduction band falls below Si's valence band: fails). HSE06 badly overshoots the gaps of the d-electron compounds (CrSi2 1.37 vs 0.35 eV, FeS2 1.94 vs 0.95, MoTe2 1.62 on the k = 4 grid vs 0.88), so for them the Ev correction is an upper bound. MoTe2 on Si(001)-H is a van der Waals junction, where the vacuum (Anderson) rule applies rather than the branch-point rule, so queue 85 computes its (0001) slab ionization potential against the Si(001)-H slab. β-FeSi2 HSE pending.

**β-FeSi2 and MoTe2 survive (queues 84/85, 2026-12-20).** β-FeSi2's HSE shift equals Si's within 0.02 eV, so Ev(FeSi2) − Ev(Si) = −0.30 eV (branch point + HSE). An independent ab initio calculation of the lattice-matched β-FeSi2(100)/Si(001) interface found 0.39 eV with Si's valence band higher (Al-allak & Clark, Phys. Rev. B 64, 033311 (2001)). With the 0.85 eV gap, Ec(FeSi2) − Ev(Si) = 0.46–0.55 eV: inside the window at 77 K (φ_min 0.40 eV), marginal at 100 K (0.53 eV). Holes cross into Si with no barrier, so unlike Ge no graded buffer is needed. MoTe2 on Si(001)-H by the vacuum rule (4-layer slab, D3, SR, no SOC): Ev 0.06 eV below Si(001)-H in PBE, 0.30 eV below with the HSE shift (an upper bound for a d-band compound), so Ec − Ev(Si) = 0.58–0.82 eV. Queues 86–87 compute the explicit, relaxed β-FeSi2(100)/Si(001) stack (`dft/qe_fesi2_si.py`) for two interface models: I, full Si8 interface planes with every Fe 8-fold (96 atoms); and II, only the diamond-continuing half, with interface Fe 6-fold (88 atoms). Their energies, at the Si chemical potential, say which forms, and their lineups bracket the interface-structure error.

**Type-II / interface-transition screen (2026-12-20, user: thin layers in Si; screen hundreds of materials).** Across an X/Si interface an electron can jump from Si's valence band into X's conduction band (or above a metal's Fermi level), leaving the hole in Si for the p-channel. The threshold is then E_int = Ec(X) - Ev(Si) = IP(Si) - chi(X) (= phi_Bp for a metal), not Eg(X): X only needs a high electron affinity and a valence band below Si's. Dark current comes from the same step, so E_int >= phi_min(T) still holds: temperature sets the floor, layering removes the need for a narrow-gap X aligned with Si. The transition lives within ~1 nm of each interface, so a usable absorber needs many thin layers (superlattice) or a high-area interface; for metals it is internal photoemission (PtSi/IrSi Schottky-barrier IR CCDs). `scripts/type2_screen.py` (250 materials: 108 new oxides/chalcogenides/halides/nitrides/silicides in `data/type2_materials.json`, 23 silicides and metals with measured barriers, plus the seed, wide-screen and alloy rows) -> `results/type2_screen.{json,md}`. Lowest working threshold (P >= 0.5, not p-type): 20 K IrSi 0.16 eV; 40 K CdSe 0.22 and PtSi 0.22; 77 K NiSi2 0.42 (then CdS0.5Se0.5, NiSi, CoSi2, beta-FeSi2 ~0.45-0.5); 100 K TaSi2 0.53; 135 K SnS2 0.77 eV. The silicide barriers are measured (+-0.03-0.05 eV) and CMOS-standard; the semiconductor rows rest on electron affinities (+-0.3-0.5 eV) and go to DFT next. Queue 88 tests the interface absorption itself: eps2 of the FeSi2/Si stacks (which are 2.6 nm superlattices) vs bulk FeSi2.

**Type-II checks of the top semiconductor hits (queue 89, 2026-12-21).** The screen's semiconductor thresholds rest on literature electron affinities (+-0.2-0.3 eV). CdSe and CdS (the ends of the CdS(1-x)Se(x) family, 0.22-0.67 eV) get the same treatment as PtS2/MoTe2: Ev vs vacuum from a relaxed nonpolar zincblende (110) slab plus the HSE06 bulk edge shift, against Si(001) computed the same way; E_int = Ec(X) - Ev(Si) with the experimental gap. They run after the FeSi2/Si model-I absorption and before FeSi2 stack II. InSe and SnO2 need new slab builders and Fe2O3 needs DFT+U; they come next.

**FeSi2/Si explicit interface, model I (2026-12-21).** The relaxed 96-atom beta-FeSi2(100)/Si(001) stack (PBE, Si-site and Fe-site potential lineups) puts the FeSi2 valence-band top 0.155 eV ABOVE Si's (natural; +0.125 strained). Holes made in the film would be trapped, the opposite of the BPE/vacuum estimates (-0.30 to -0.39 eV), which leave out the interface dipole. HSE bulk edge shifts move it by only +0.02 eV. Interface model II (queue 89) shows whether this depends on the interface structure; until then FeSi2 is downgraded from 'pass' to 'fails in model I'. The superlattice absorption test runs only for a model whose valence band lies below Si's.

**Interface-free alternative and a common figure of merit (2026-12-22).** `research/deep_acceptors/` compares every sub-gap route by volume x loss function x collected fraction. A single type-II interface is ~1000-2000x below an indium-doped wafer (the PtSi film figure first given here, >4000x, was wrong: see "Interface methods on one scale" below); only a ~1000-period superlattice of that kind would match it. FeSi2 stack II and its absorption test therefore moved to queue 91, behind the acceptor-level screen (queue 90). CdSe/CdS still finish in queue 89.

**2026-12-22, CdSe checked with DFT.** Relaxed (110) slab with the three central planes fixed, plus the HSE06 edge shift (gap 1.74 eV, equal to
experiment; Ev shift -0.74 eV) and spin-orbit: Ev(CdSe) - Ev(Si) = -1.33 eV and an interface threshold E_int = 0.42 eV (literature
affinity gave 0.22 eV). CdSe on Si(100) therefore passes the window rule at 77 K (0.40 eV) but not at 100 K (0.53 eV), a thinner but
warmer option than hoped. CdS follows in the same queue. Note that exposure and readout may use different temperatures if a barrier layer
separates absorber and CCD (`research/deep_acceptors/README.md`, "Expose cold, read warm"): the window rule then applies to the
exposure temperature only. One CdSe interface is still ~1000x less target than a doped wafer.

**2026-12-22, CdS checked with DFT.** Same method as CdSe: Ev(CdS) - Ev(Si) = -1.66 eV and E_int = 0.76 eV (literature affinity gave 0.67 eV), so CdS on
Si(100) passes the window rule even at 135 K (0.72 eV), with a 56 % chance once the +-0.25 eV uncertainty is included. Mixing in Se lowers the threshold
continuously to 0.42 eV (CdSe, 77 K); the alloy values are interpolated, +-0.2 eV. Limits: the line-up is through the vacuum level, not an explicit
CdS|Si(001) interface (which moved FeSi2 by ~0.5 eV), and one film is still ~1000x less target than a doped wafer.

**Interface methods on one scale (2026-12-22).** `scripts/effective_qe.py` -> `results/effective_qe.md`, `figures/effective_qe.png`. A film thinner than
its skin depth feels the in-plane field of the silicon around it, so its dark-photon absorption follows from the infrared quantum efficiency that detector
papers measure. The earlier comparison used the metal's own screening and undervalued thin metal films by 200-2000x.

| method on Si(100) | expose at | best gain over today's limits (kappa, one CCD-year) | status |
|---|---|---|---|
| boron-doped SiGe layers, barrier 0.07 eV, 50 layers | 13 K | x1.8-3.2 at 0.14 eV (10 % or 2 % recapture per layer) | single layers and stacks were built as infrared detectors by JPL; **best interface candidate**; for thin wells see the direct calculation below |
| the same, barrier 0.15 / 0.30 / 0.45 eV | 26 / 51 / 76 K | x1.4 / x0.8 / x0.5 | warmer costs reach |
| InAs film, 5 um | ~50 K | x3.2 at 0.5 eV if every hole crosses | 11.6 % lattice mismatch: defects and their dark current decide; valence step +-0.1 eV |
| one PtSi film | 40 K | x0.2 | proven technology, too weak alone |
| one CdSe layer | 77 K | far below | threshold 0.42 eV is right, volume is not |
| layers on the walls of etched pores | as the coating | area x ~100 on paper | open problem: a freed hole keeps hitting the wall and is recaptured unless a field pushes it away |

For comparison, doped wafers: boron x31 (5 K), gallium x17 (8.5 K), indium x3.2 (23 K). The SiGe rows scale one layer's measured yield (0.1 % at 12 um, 5 % at 2 um) by
the number of layers a hole can cross; the recapture probability is assumed, not measured, and is what decides the method. A stack with a barrier below ~0.4 eV needs
"expose cold, read warm" as well. **Queue 92** computes the barrier from first principles for 1-8 layers of pure Ge and for 50 % SiGe in Si(001) (`dft/sige_well.py`).

Six wells (2026-12-22, PBE lineup, spin-orbit added as a perturbation; every stack keeps a gap and the spacer potential is flat to 2 meV):

| well in Si(001) | barrier in the calculation (eV) | barrier of a single, isolated well (eV) | cold enough for 50 layers (K) | hole state on Ge |
|---|---|---|---|---|
| 1 layer of Ge | 0.04 | 0.03 | 4 | 6 % |
| 2 layers of Ge | 0.13 | 0.12 | 20 | 23 % |
| 4 layers of Ge (0.45 nm) | 0.31 | 0.30 | 51 | 51 % |
| 8 layers of 50 % SiGe (1.0 nm) | 0.20 | 0.20 | 34 | 31 % |
| 8 layers of Ge (1.0 nm) | 0.54 | 0.54 | 92 | 78 % |
| 16 layers of 50 % SiGe (2.1 nm, 2026-12-28) | 0.32 | 0.32 | 54 | 44 % |

- The cell repeats the well every 3.4-4.4 nm. A weakly bound hole overlaps with the copies, which makes the barrier look too high; the correction k tanh(kL/2) = k0 matches a
  numerical square-well solution to 1 meV. Check: k0 per Ge layer is the same for 1 and 2 layers (0.041, 0.042 per A), as it must be for a very thin well.
- **Two layers of Ge are the most useful so far**: 0.12 eV, 20 K, and thinner than the 3-4 layers at which Ge on Si(100) starts to form islands, so they should grow flat.
- Same amount of Ge, spread out (8 layers of 50 %): 0.10 eV lower than 4 pure layers. PBE lineups are uncertain by ~0.1 eV, so the trend is safer than the values.
- **8 layers of Ge: 0.54 eV, 92 K, but no gain.** Doped with 1e12-1e13 holes per cm2 it reaches only x0.1-0.5 of today's limits (76-90 K). Warmer operation and signal pull in opposite
  directions: every well with a barrier of 0.3 eV or more stays below the limits. 8 pure layers also exceed the 3-4 layers at which Ge starts to form islands.
- 16 layers of 50 %: 0.32 eV, as deep as 4 layers of pure Ge. Also 0.3 eV or more, so below the limits; the verdict stays. The well series is complete.

**Signal of these thin wells, computed directly** (`qwell.py`, `scripts/well_stack.py`, `results/well_stack.md`). The SiGe rows in the table further up scale JPL's measured yield, but the
layers their papers describe are 40 nm or thicker, with ~1e20 boron per cm3, i.e. ~4e14 holes per cm2. A two-layer Ge sheet holds ~1e13 at most. So the thin wells were computed as a
quantum-well infrared detector: level with the doping included, bound-to-continuum absorption, thermal barrier, and recapture by optical phonons.

| two-layer Ge wells, holes per well | thermal barrier (eV) | T (K) | recapture per well | gain in kappa, 50 / 200 wells |
|---|---|---|---|---|
| 1e12 per cm2 | 0.11 | 19 | 1-6 % | x0.8-1.2 / x0.8-1.7 |
| 5e12 | 0.08 | 14 | 1-6 % | x1.6-2.3 / x1.6-3.3 |
| 1e13 | 0.04 | 7 | 1-5 % | x1.9-2.8 / x1.9-4.0 |

- Doping raises the signal but fills the well, so holes start closer to the edge and it must be colder. ~5e12 is the compromise.
- The recapture of 1-6 % is now calculated (optical phonons only; the range uses the common textbook coupling 6e8 eV/cm and about twice that, 13e8, as my own upper value). Before, 2-10 % was assumed.
- **Verdict: SiGe wells reach about as far as an indium-doped wafer (x3.2 at 23 K) but colder, and stay well below gallium (x17 at 8.5 K).** 50 wells at 5e12 hold 2.5e14 holes per cm2;
  a gallium wafer holds 1.3e15. They remain the best *interface* route, but not the best route.
- Model: one heavy-hole band, field along the growth axis only (transitions driven by the in-plane field would add signal), exchange left out of the temperature (conservative).
  Checks: sum rule, closed form of a zero-range well, two-dimensional exchange (`tests/test_qwell.py`).

Sources: layer thickness and doping of the JPL detectors ([MRS Proceedings](https://www.cambridge.org/core/journals/mrs-online-proceedings-library-archive/article/siliconbased-long-wavelength-infrared-detectors-fabricated-by-molecular-beam-epitaxy/81212B5CA7CDBA5DB8FDE7AEA6873137));
JPL SiGe/Si(100) detectors ([NTRS 19930054393](https://ntrs.nasa.gov/citations/19930054393), [OSTI 7300823](https://www.osti.gov/biblio/7300823));
PtSi ([US 5,648,297](https://patents.google.com/patent/US5648297)); hole capture depends on doping in Ge/Si detectors ([PMC4171572](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC4171572/)).

**2026-12-22, explicit contacts with a one-atom interlayer (queue 93, running after the SiGe wells).** All thresholds of the type-II screen, also the DFT
ones of CdS (0.76 eV) and CdSe (0.42 eV), come from vacuum levels. A real contact can move them by ~0.5 eV (it did for FeSi2). `dft/qe_contact001.py` builds
CdS and CdSe on Si(001) with the last silicon plane replaced by arsenic (towards Cd) or gallium (towards S or Se). Bond counting shows why: a Si-S bond holds 2.5
electrons and a Si-Cd bond 1.5, so a flat contact is charged, while one full As or Ga plane balances the bonds exactly. The two planes carry opposite dipoles, so
they should bracket the threshold and show how far the interlayer can tune it. Limits: film strained to Si by 8-12 % in the cell (corrected with the mean valence band), PBE dipole.
*Stopped the same day:* with one full As plane the CdS bands sit ~1.4 eV ABOVE silicon's, against 1.4 eV below in the vacuum route: a shift of ~+2.8 eV. The bands then overlap
(no PBE gap, -0.23 eV), so the run is not valid as a prediction of the contact (start geometry, fixed occupations); it shows the size of the effect. A complete As (or Ga) plane is far too strong.

**2026-12-22, new direction: atomic dipole layers (queue 94, `dft/qe_dipole001.py`).** Most narrow-gap absorbers fail on silicon for one reason: their valence band is above silicon's
and the holes stay in the film. Doped sheets a few nm apart cannot repair this at fields silicon survives (3e, Result 2). Charged sheets on *neighbouring atomic planes* can: acceptor atoms (Al, Ga) in the last
silicon plane, donor atoms (P, As) in the first film plane. Their electrons pair up in the bonds, and the bands jump by about 1.4 eV x coverage over 0.14 nm, too thin to stop a hole.
Order acceptor-then-donor pushes the film down, the reverse order pushes it up.
- Measured before: Ga-As sheets in germanium moved the bands by 0.35-0.45 eV, and the reversed order reversed the sign ([EPFL](https://infoscience.epfl.ch/record/90097?ln=en));
  Al-As gave 0.4 eV ([EPFL](https://infoscience.epfl.ch/record/90122?ln=fr)). Theory: [Peressi et al., PRB 43, 7347](https://link.aps.org/doi/10.1103/PhysRevB.43.7347).
  In experiments, stacking more sheets did not add up, so plan with one sheet and at most ~0.4 eV.
- What it would bring back (`scripts/dipole_targets.py`, `results/dipole_targets.md`; ideal film, rough absorption and trap lifetimes 1 us - 10 ns):

| film on Si(100) | Ev(film) - Ev(Si) now (eV) | shift needed (eV) | T (K) | gain in kappa, 5 / 20 um |
|---|---|---|---|---|
| InAs, 0.42 eV gap | +0.07 | -0.10 | 42-45 | x3.2 / x6.4 |
| InAs0.7Sb0.3, ~0.25 eV | +0.25 | -0.28 | 25-28 | x3.5 / x6.9 |
| InSb, 0.235 eV | +0.66 | -0.69 (more than measured so far) | 24-26 | x3.2 / x6.3 |
| Ge, 0.74 eV | +0.50 | -0.53 | 71-77 | below the limits |

- **First number (Al-P, half coverage, inside silicon, before relaxation): -0.68 eV**, equal to the point-charge estimate (0.69 eV), and the potential is flat to 1 meV on both sides.
  **Relaxed: -0.65 eV** (7 steps, forces below 1e-3 Ry/bohr, flat to 5 meV, stack gap 0.04 eV). The atoms barely move (Al-P 2.42 A, against 2.37 A for Si-Si), so relaxation takes away only 5 %
  and does not explain why experiments find 0.35-0.45 eV; mixing between the two planes during growth is the likely reason. In linear response InAs (-0.10 eV) needs ~8 % of a layer, Ge (-0.53) ~40 %.
- **InAs is the one to aim for**: it needs only a weak dipole, equals the indium-doped wafer at twice the temperature, and the whole film absorbs, not just ~1 nm at the contact. A gallium wafer (x17, 8.5 K) still reaches further.
- Risks: acceptors and donors must balance to well below 1 % of a layer (1e12 net charges per cm2 change the field by 1.5e5 V/cm); lateral fluctuations of the dipole; dislocations in a relaxed film (11.5 % mismatch for InAs).
- Consequence for every polar film on Si(100): the composition of the contact planes alone can move the line-up by >1 eV, so offsets from (110) or from the vacuum level are only the zero-dipole value.

**2026-12-22, the contact itself can supply the dipole (queue 94, `dft/qe_mixed001.py`).** A flat III-V|Si(001) contact is charged, because Si-P bonds hold 2.25 electrons
and Si-Ga bonds 1.75. One half-mixed plane repairs it, and there are two ways to do so: half of the last silicon plane replaced by the group-III atom, then the group-V plane
('group-III contact'), or the reverse ('group-V contact'). Both are neutral. Neither needs foreign atoms or a balance set by the grower.
- Point charges say that the two contacts lie a quarter of a full Al-P dipole below and above the (110) value: -0.3 eV (group-III) and +0.3 eV (group-V).
- For InAs this should be enough: +0.07 eV through the (110) face, and a shift of -0.10 is needed (numbers below).
- **Tested on GaP (2026-12-23), which fits silicon's lattice and keeps a PBE gap** (both contacts, 40 atoms, relaxed; gaps 0.62 / 0.35 eV, potentials flat within 12 meV):
  Ev(GaP) - Ev(Si) = **-0.62 eV through the gallium contact, 0.00 eV through the phosphorus contact: 0.61 eV apart** (0.68 before relaxation, point charges 0.73).
  PBE, no spin-orbit or many-body correction; both cancel in the difference.
- **Carried over to InAs** with 1/(eps a) (`qe_mixed001.py --summary`): the indium contact moves the film by -0.23 to -0.26 eV. InAs lands at Ev -0.19 to -0.16 and
  Ec(InAs) - Ev(Si) = 0.23 to 0.25 eV, which meets the dark goal up to 41-46 K. InAs0.8Sb0.2 also fits (Ev -0.07 to -0.04), InAs0.7Sb0.3 just misses, InSb is far off.
  The allowed shift for InAs has two ends: at least -0.10 (holes must flow) and at most about -0.26 at 41-46 K (else silicon electrons hop into InAs). We sit near the second end, and the starting
  value +0.07 is only good to +-0.1 eV; running colder widens the window (0.16 eV of barrier is enough at 30 K).
- **With indium and arsenic as the contact atoms the shift stays: -0.68 eV** (gallium contact -0.62). Raw value -0.58; the cell had started too tall and left the layers stretched by 1.5 % (Si)
  and 2.4 % (film), so both bulk references were recomputed at the relaxed spacing (`dft/strain_refs.py`). For the plain GaP contacts this correction is only 6 to 12 meV.
- **New concern: bound states at the contact (`dft/interface_states.py`).** The highest filled level at Gamma lies above silicon's bulk valence band: +0.09 eV (gallium contact), +0.31 (phosphorus),
  +0.37 (indium, with arsenic next). A filled state above Ev(Si) at the contact can catch a hole on its way into silicon. At 40 K a hole leaves a 0.09 eV trap within about a second, but stays in a 0.3 eV
  one. What counts is then the chance of being caught in one pass, which is small for a layer this thin in a strong field, but not yet calculated. The indium-arsenic layer is squeezed 10 % onto silicon's
  lattice here, which pushes hole levels up; in a relaxed InAs film it should lie lower. State maps of the other contacts are queued.
- **How often is a hole caught there? About 2-12 % per hole (`scripts/contact_capture.py`, estimate).** One hole band, a well on the two contact planes fitted to the bound level, one-optical-phonon
  emission (deformation potential 6.6-13e8 eV/cm). The layer is so thin that a passing hole is rarely caught, and the result hardly depends on the depth of the level (0.09-0.37 eV), the width of the
  well (2-8 A), the hole energy or the field (1-7 kV/cm); the phonon coupling dominates the error. A caught hole is lost for good from levels deeper than about 0.1 eV at 40 K. So the levels cost signal, a few
  per cent, and do not rule the contact out. Not included: polar phonons, patches, other capture routes.
- **What the levels must satisfy instead:** they must lie below the film's conduction band, or electrons spill from the contact into the film and leave it charged. For InAs that is Ec(InAs) - Ev(Si) = 0.22-0.24 eV.
  The gallium contact (0.09) passes; the In-As contact as computed on GaP (0.37, In-As planes squeezed 10 %) does not. Open: how far the level falls when the InAs film is relaxed.
- **Correction 2026-12-23: these depths are too large, because the silicon layer is only 1.2 nm thick.** The state maps show that the top filled pair (+0.09 gallium, +0.35/+0.37 eV indium) is the in-phase
  combination of the levels at both contacts, with weight all through the silicon (planes from contact to contact: 11 % ... 8 % ... 11 %); the out-of-phase partner lies at -0.65 / -0.50 eV. The coupling pushes the
  upper one up. A one-band model with two wells fitted to the upper level, then one contact between thick silicon and the film (rough: it misses the lower level by up to 0.6 eV):
  | contact | level in the cell | one contact, GaP film | one contact, film edge 0.19 eV below silicon (InAs) |
  |---|---|---|---|
  | gallium | +0.09 | 0.00-0.02 | 0.04-0.09 |
  | indium | +0.36 | 0.17-0.27 | 0.25-0.37 |
  A gallium contact would then hold a hole for 0.2 s at most at 40 K, and stay well below Ec(InAs) (0.22-0.24). DFT test running: the same contacts with 8 more silicon planes (`interface_states.py --thick 8`).
- **Thick-silicon test of the gallium contact (17 silicon planes, 2.4 nm): the model above was wrong for it.** The level does not sink, it sits at +0.115 eV (+0.09 in the thin cell), while the out-of-phase partner
  comes up from -0.65 to -0.26 eV as it should. Its weight falls by a factor 3 from the contact to the middle of the silicon, so it is a true bound state, spread over ~1 nm. Removing the coupling that is left gives
  0.08 eV; so **0.08-0.12 eV for one contact on a GaP film, and roughly 0.12-0.17 under an InAs-like film** (its band edge is closer). That still lies below Ec(InAs) (0.22-0.24), but a caught hole stays: at 40 K
  0.2 s for 0.09 eV, 20 min for 0.12, months for 0.15. The line-up itself is converged: the potential step changes by 5 meV between 9 and 17 silicon planes.
- **Thick silicon, indium contact: +0.38 eV, a deep level of a single contact** (weight falls by more than a factor 10 towards the middle of the silicon, so nothing is left to correct). It lies above Ec(InAs)
  (0.22-0.24 eV): as computed, electrons would leave the contact for the InAs film. The gallium contact (0.08-0.12) does not have this problem. Which atom makes the level deep, indium or arsenic, is
  the next run (`GaP_GaAs_III`: gallium in the mixed plane, arsenic next to it).
- **GaP|Si(110), the face without charged planes: -0.306 eV (at the materials' own lattice constants; -0.325 at the common one). The midpoint of the two Si(100) contacts is -0.308.** Independent geometry, same
  value: the contact term is +-0.31 eV around the non-polar value, as the charge count says, and the rule 'non-polar value -+ contact term' used for InAs and InAsSb holds for GaP. (Relaxation stopped after 7 steps on a
  soft shear mode, largest force component about 5e-3 Ry/bohr.)
- **Idea: start the InAs film with one Ga-P layer** (`Si | Si/Ga | P | Ga-or-In | As ...`). The shift comes from the charge count and stays (-0.62 against -0.68 eV with In-As), while the contact has the shallow gallium
  level. One layer (0.27 nm) is thin enough to tunnel through; a thick GaP layer would be a barrier (0.4 eV). First test: `GaAs_GaP_III`, a GaAs film (valence band higher than GaP) on one Ga-P layer.
- **The idea holds for a GaAs film on one Ga-P layer (`GaAs_GaP_III`, relaxed, stack gap 0.60 eV).** Two routes agree on the relaxed film: -0.27 eV through the atom potentials (`dft/core_route.py`, new) and -0.28 eV
  from the strain-corrected line-up (-0.21 for the squeezed film, -0.07 for removing the squeeze). GaAs starts at +0.06 to +0.085 eV through (110) (Si|AlAs + AlAs|GaAs), so **the shift is -0.33 to -0.36 eV**; scaling from GaP with
  1/(eps a) gave -0.29. The contact level sits at +0.13/+0.14 eV in the thin cell (+0.09 under GaP) and at **+0.15 eV with thick silicon** (+0.115 under GaP; some coupling is left, so one contact alone is a little lower).
  The film's higher valence band pulls the level up by 0.04 eV, as guessed. InAs lies higher than GaAs, so expect about 0.15-0.2 eV there: at the edge of the allowed 0.16-0.24 eV, not safely below it.
- **Consequence for InAs: scaled from GaAs instead of GaP the shift is -0.27 to -0.33 eV**, Ec(InAs) - Ev(Si) = 0.16-0.21 eV, dark goal met up to 29-39 K (from GaP: 0.22-0.24 eV, 40-44 K). Use the full span, 29-44 K, until an
  InAs-like film is computed. The room for the contact level shrinks as well: it must lie below 0.16-0.24 eV, and gallium's is at 0.08-0.14. A larger shift would help InAs0.7Sb0.3, which just missed with the GaP number.
- Trap for the atom-potential route: bulk and stack need the same plane-wave cutoff. For GaAs the bulk reference changes by 0.45 eV between 60 and 80 Ry (the mean-potential route: 1 meV); mixing them gave a false -0.72 eV.
- **Indium or arsenic? Both, indium more.** Gallium in the mixed plane with arsenic next to it (`GaP_GaAs_III`, relaxed): shift as before (-0.65 eV, atom route -0.64), level at +0.17/+0.18 eV in the thin cell. Same cell, same film:
  | mixed plane - next plane | Ev(film) - Ev(Si) | contact level, thin cell | one contact, thick silicon |
  |---|---|---|---|
  | Ga - P | -0.62 | +0.09 | +0.08 to +0.12 |
  | Ga - As | -0.65 | +0.18 | not run |
  | In - As | -0.68 | +0.36 | +0.38 |
  Arsenic instead of phosphorus costs 0.09 eV, indium instead of gallium another 0.18 eV. The shift hardly depends on the atoms (0.06 eV in all), the level does. So phosphorus first, and a light group-III atom.
- **Next: a boron contact (`--wet BP`: Si/B plane, then P).** Single acceptors in silicon follow the same order (B 45 meV, Al 69, Ga 73, In 155), so boron could give the shallowest level. It is also the contact a silicon lab knows how to make:
  [boron on Si(100) orders 2x1 and is fully active up to exactly half a layer](https://vufind.lboro.ac.uk/PrimoRecord/cdi_crossref_primary_10_1063_1_103785), the amount needed here, and the layer
  [survives under crystalline silicon](https://vufind-test.katalog.k.utb.cz/SummonRecord/FETCH-LOGICAL-c2941-9fdd4ce94f5cf7b5565b7fd0990e803d0ae8e1647a4e0d64f9cae348050484653). (Search summaries, papers not read. In the
  [surface structure](https://scilit.com/publications/a41d553e711914a27b3db6f5dd530bae) the boron sits one plane below the silicon dimers; with silicon left between B and P the dipole would be larger.) Aluminium (`--wet AlP`) runs after it.
- **Boron contact, relaxed (`GaP_BP_III`): no filled level above silicon's valence band.** The top filled state lies at -0.11 eV (gallium: +0.09 in the same thin cell), so there is nothing to trap a hole. In its place an EMPTY
  level appears at +0.17/+0.21 eV, half of it on the contact planes. An empty level cannot catch a hole. The shift is a little smaller: Ev(GaP) - Ev(Si) = -0.54 (strain route) to -0.57 eV (atom route), so the contact term is
  -0.24 to -0.27 instead of -0.31 eV; for InAs that gives a shift of about -0.18 to -0.28 eV and Ec(InAs) - Ev(Si) = 0.20-0.30 eV. Bonds: B-Si and B-P 2.09 A, the silicon beside boron is stretched (Si-P 2.41, against 2.32 with gallium).
  **Thick silicon (17 planes) confirms it:** the top filled states move to -0.06 eV and are ordinary silicon states (73 % silicon, contact at its share of the cell); the empty level sits at +0.20/+0.23 eV, 45 % on the contact.
  Limits: PBE places empty states too low, a GaAs film on the same contact is next, perfect order assumed.
- **The boron contact also works under a GaAs film (`GaAs_BP_III`, relaxed; stack gap 0.24 eV).** Thick silicon: top filled states at +0.03 eV, spread over silicon (52 %), film (28 %) and contact (20 %): the merged band edges (the squeezed GaAs
  layer has its own top at about +0.04 eV), which cannot hold a hole at 40 K. The empty level rises to +0.29/+0.31 eV (+0.20/+0.23 under GaP). Relaxed GaAs film: -0.22 eV by both routes, so the shift against (110) is -0.28 to -0.31 eV
  (gallium -0.33 to -0.36). For InAs: shift -0.18 to -0.28 eV, Ec(InAs) - Ev(Si) = 0.20-0.30 eV, and if the level keeps rising with the film's valence band it leaves the step: **37-54 K**. *(Withdrawn 2026-12-24: an indium film puts a filled level on this contact, see `InP_BP_III`.)*
  | contact | film | Ev(film) - Ev(Si), relaxed film | filled level (thick Si) | empty level (thick Si) |
  |---|---|---|---|---|
  | Ga - P | GaP | -0.62 | +0.12 | - |
  | Ga - P | GaAs | -0.27 | +0.15 | - |
  | B - P | GaP | -0.57 | none | +0.20 |
  | B - P | GaAs | -0.22 | none (+0.03) | +0.29 |
- **Boron must touch the phosphorus.** On the bare surface boron sits one plane below the top silicon atoms. If it stays there, the charge count triples the shift (mean film potential -0.75 instead of -0.25 of a full Al-P unit, about -0.9 eV): InAs would
  end up far too low.
  **Calculated (`GaP_BP_III_sub`, relaxed; stack gap 0.24 eV): Ev(GaP) - Ev(Si) = -1.06 eV,** contact term -0.75 eV, three times the -0.25 eV of boron next to phosphorus, as the charge count says. The empty level comes down to -0.01 eV, level with
  silicon's valence band: electrons from silicon would fall into it and leave holes behind. Buried boron must be avoided.
- **Aluminium contact (`GaP_AlP_III`, relaxed; stack gap 0.61 eV): the largest shift, and a shallow level.** Ev(GaP) - Ev(Si) = -0.76 eV (strain route) / -0.75 eV (atom route), level at +0.05/+0.06 eV in the thin cell. The group-III atom is a knob
  for the shift (contact term = distance from the (110) value -0.31 eV), all with the same film and thin cell, phosphorus next to the mixed plane:
  | mixed plane | contact term | filled level | empty level |
  |---|---|---|---|
  | Si/B | -0.25 | none (-0.11) | +0.17 |
  | Si/Ga | -0.31 | +0.09 | - |
  | Si/Al | -0.45 | +0.05 | - |
  For InAs, aluminium moves the bands too far: scaled, the shift is about -0.34 to -0.47 eV and Ec(InAs) - Ev(Si) only 0.02-0.14 eV. **Boron stays the choice for InAs (checkerboard order; rows see below);** aluminium suits a film that starts higher above silicon and still has a gap well above 0.3 eV.
- **Squeezed InAs is no test of InAs.** On silicon's lattice (-11.6 % in the plane, PBE height 6.93 A) the split p states cross the conduction band: the PBE gap is closed, and the film's upper valence levels are far above those of relaxed InAs. The
  GaAs film is the better stand-in: relaxed GaAs and relaxed InAs both sit about 0.1-0.2 eV below silicon on this contact.
- **Boron in rows (`GaP_BP_III_2x1`, relaxed; stack gap 0.32 eV): still no hole trap, but a larger shift.** In the checkerboard every phosphorus atom has one boron and one silicon neighbour. Boron on Si(100) is reported in a 2x1 order, i.e. in rows: at
  one contact of the cell each phosphorus then has two boron neighbours or none, at the other one of each. Top filled states at -0.16/-0.18 eV; empty level at +0.16 eV on the second contact and +0.27 eV on the first (thin silicon). Ev(GaP) - Ev(Si) =
  -0.66 (strain route) / -0.68 eV (atom route), against -0.54/-0.57 for the checkerboard; the two contacts of the cell differ by less than 0.03 eV (no field in the silicon). Contact term -0.35 to -0.37 eV; scaled to InAs a shift of -0.27 to -0.39 eV,
  Ec(InAs) - Ev(Si) = 0.10-0.22 eV and **19-40 K** (checkerboard 37-54 K). *(Withdrawn 2026-12-24: an indium film puts a filled level on this contact, see `InP_BP_III`.)* **The order of the boron matters for the temperature, not for the hole trap.**
- **Energies of the three boron arrangements (dense meshes, `dft/order_energy.py`; same atoms, two boron atoms in the cell, leftover strain removed):**
  | arrangement | energy against the checkerboard | contact term on GaP | levels in the gap (thin silicon) |
  |---|---|---|---|
  | checkerboard, boron next to phosphorus | 0 | -0.25 eV | empty +0.17 |
  | rows (2x1), boron next to phosphorus | +0.21 +- 0.12 eV | -0.36 eV | empty +0.16 / +0.27 |
  | checkerboard, boron one plane deeper | **-0.47 eV** | -0.75 eV | empty -0.01 |
  Checkerboard and rows are nearly equal (0.1 eV per boron atom), so expect both. **Boron prefers to sit one plane deeper, by 0.24 eV per atom, where the contact does not work.** A boron contact therefore needs growth so cold that boron cannot swap places with
  silicon, and a start surface without silicon on top of the boron. For now gallium is the safer contact for InAs if it stays in its plane (queued: `GaP_GaP_III_sub`, same for aluminium). Correction of two earlier notes: 'rows strongly preferred' and
  'checkerboard lower by 0.9 eV' both came from the coarse relaxation meshes, whose error between the two cell shapes is about 3 eV per cell.
- **The Al-P half layers hold no trap (state maps of `Si_AlP1_pn`, `Ge_AlP1_pn`).** In silicon the top filled states are ordinary silicon states (-0.06 eV, 82 % silicon). In germanium they sit at +0.11/+0.12 eV and spread over silicon (54 %) and film (28 %), the
  contact has no more than its share of the cell (18 %): the top of the squeezed Ge film, not a contact level. A dipole of two half planes a distance apart avoids the level that III-V contacts have.
- **Gallium and aluminium stay next to the phosphorus (relaxation-mesh energies, same cell shape and mesh; the dense meshes confirm all of them: B -0.24, Ga +0.66, Al +0.97 eV under GaP):**
  | atom | one plane deeper against direct contact, per atom | shift of GaP when deeper | levels when deeper (thin silicon) |
  |---|---|---|---|
  | B | **-0.27 eV** (dense, strain removed: -0.24) | -1.06 eV | empty -0.01 / +0.05 |
  | Ga | **+0.66 eV** | -1.10 eV | empty +0.16 / +0.26 |
  | Al | **+0.97 eV** | -1.14 eV | empty +0.10 / +0.23 |
  Under a GaAs film boron gains 0.26 eV per atom (dense), so its preference does not depend on the film.
  Only boron, the small atom, wants to go deeper. The buried Ga and Al start structures had no PBE gap, so they were relaxed with 5 mRy smearing; relaxed, both have a gap again (0.21 / 0.17 eV) and no filled level above silicon's valence band. Correction: the
  earlier note that buried gallium is as unusable as buried boron held for the unrelaxed structure only. It does not matter for InAs, since gallium will not go there. This is a comparison of two ordered end states, not of the barrier or of partial mixing.
- **Buried boron under GaAs (`GaAs_BP_III_sub`): Ev(GaAs) - Ev(Si) = -0.64 eV (film squeezed onto silicon), -0.72 eV (relaxed film).** Contact term -0.78 to -0.80 eV, not smaller than on GaP (-0.75), although 1/(eps a) predicts a smaller one. No filled level above
  silicon's valence band. The empty level sits at +0.02 / +0.08 eV: it rose by only 0.03-0.04 eV while the film's valence band rose by 0.42 eV, so it belongs to silicon and boron (91 % of its weight), not to the film.
- **Proposed film for buried boron: Ga(x)In(1-x)Sb instead of InSb.** Its valence band stays within 0.03 eV from InSb to GaSb (Vurgaftman et al. 2001) while the gap goes from 0.235 to 0.81 eV, so one contact fits all x and x sets the gap. Start Ev(film) - Ev(Si) = +0.63 to +0.66
  (+-0.1) eV; the contact term has two parts:
  | part | measured | for Ga(x)In(1-x)Sb |
  |---|---|---|
  | boron one plane deeper instead of at the contact | -0.52 eV (GaP), -0.50 eV (GaAs) | -0.50 to -0.52: charges inside silicon, so no dependence on the film |
  | boron-phosphorus contact | -0.25 (GaP), -0.28 to -0.31 eV (GaAs) | -0.18 to -0.31, lower end if it scales with 1/(eps a) |
  Sum -0.68 to -0.83 eV, so Ev(film) - Ev(Si) = -0.20 to -0.02 eV, +-0.1 eV from the start value (earlier, with everything scaled: -0.16 to +0.15). **The window needs a value below 0: likely, but not shown.** *Corrected on 2026-12-23, see the next item: more likely 0.00 +- 0.1 eV.* Highest temperature for the dark goal, from `scripts/contact_capture.py`, with the level at +0.07 eV
  (extrapolated from GaP and GaAs):
  | x (Ga) | gap (eV) | Ev(film) = 0 | -0.08 | -0.15 eV |
  |---|---|---|---|---|
  | 0 (InSb) | 0.23 | 31 K | 16 K | 14 K |
  | 0.4 | 0.37 | 55 K | 40 K | 28 K |
  | 0.5 | 0.42 (as InAs) | 64 K | 50 K | 37 K |
  | 0.6 | 0.48 | 75 K | 61 K | 49 K |
  At the gap of InAs this is warmer than InAs on gallium (29-39 K), without a hole trap, and boron sits where it wants to. **Thick silicon (17 planes, `GaAs_BP_III_sub_si17`): the empty level is at +0.06 / +0.12 eV, above silicon's
  valence band** (+0.02 / +0.08 with 9 planes), and the top filled state is an ordinary silicon state (-0.09 eV, 90 % silicon). So electrons from silicon do not fall in at low temperature. It also means that the level next to silicon's valence band under GaP came mostly from
  the thin silicon; buried boron fails for InAs because its shift is too large, not because of that level. With the same +0.04 eV, expect +0.09 to +0.11 eV under GaInSb: 43-46 K instead of 50 K for x = 0.5 at Ev = -0.08 eV. Open: (1) the shift under an antimonide. First try without result: squeezed by 12 %, GaSb has no PBE gap, and
  the AlSb stack starts inverted by 0.06 eV because squeezing lifts the top of AlSb's valence band 0.58 eV above the mean (GaAs 0.19). AlSb is relaxed with smearing now; InP on boron, both positions, tests whether the -0.5 eV holds for another film, (2) the level's
  position beyond PBE, (3) lattice mismatch 12-19 %: defects at the contact are not in these cells.
- **First antimonide on buried boron (`AlSb_BP_III_sub`): Ev(AlSb) - Ev(Si) = -0.45 eV (relaxed film, atom route; PBE, no spin-orbit).** The gap of the stack stays closed by 0.03 eV (squeezed film), but at Gamma filled and empty levels are still separated and the potential at
  the antimony planes is flat to 4 meV, so little charge has moved. Error from that estimated below 0.05 eV. **The shift does not depend on the film:** GaAs -> AlSb is +0.27 eV on buried boron and +0.28 eV in the literature ladder (Vurgaftman et al. 2001, spin-orbit removed); GaP -> GaAs +0.35
  against +0.38. So no 1/(eps a) scaling for this contact.
- **The shift of buried boron does not depend on the film: checked without silicon (`dft/film_offset.py`, 2026-12-24).** Two films that share an atom form a neutral contact without a dipole. Their step equals the difference of the same two films on buried boron:
  | pair (PBE, relaxed films) | without silicon | on buried boron |
  |---|---|---|
  | GaP -> GaAs | +0.338 eV | +0.348 eV |
  | GaP -> InP | +0.010 eV | +0.051 eV |
  InP first looked like an exception (0.27 eV below the literature ladder in PBE). It is not: the film-to-film step has the same value, so the deviation is one of PBE against the ladder, not of the contact.
- **InP on both boron positions (`InP_BP_III`, 2026-12-24): burying the boron adds the same shift under a third film, and removes a hole trap.**
  | film | boron next to P, Ev against Si (atom route) | boron one plane deeper | difference | top filled state, next to P / deeper (thin silicon) |
  |---|---|---|---|---|
  | GaP | -0.574 eV | -1.067 eV | -0.49 eV (strain route -0.52) | -0.11 / -0.25 eV |
  | GaAs | -0.223 eV | -0.719 eV | -0.50 eV (-0.50) | +0.02 / -0.22 eV |
  | InP | -0.502 eV | -1.016 eV | -0.51 eV (-0.51) | **+0.19** / -0.14 eV |
  Under an indium film the direct boron contact has a filled level 0.19 eV above silicon's valence band (38 % of its weight on 18 % of the cell; stack gap 0.11 eV). It does not follow the film's valence band (GaAs is highest there), but the size of the film's group-III atom and
  its squeeze. The same happened with an In-As layer under GaP (+0.37 against +0.09 eV). **Correction: "boron under InAs has no hole trap" was a conclusion from gallium films. It does not hold for an indium film, so the 37-54 K for InAs on the boron checkerboard are withdrawn.**
  InP is squeezed by 8 % here; in a relaxed film with misfit dislocations the level may lie lower. Buried boron stays free of filled levels above Ev(Si) under all four films (GaP, GaAs, InP; AlSb -0.06 eV), so the Ga(x)In(1-x)(As)Sb route is not affected.
  Open: the gallium contact under an indium film (`InP_GaP_III`, queued), which decides about InAs. If its level is deep as well: a thin GaP start layer between silicon and InAs, thin enough for holes to tunnel.
- **Ga(x)In(1-x)Sb estimate (`scripts/boron_films.py`): spin-orbit and the HSE shift calculated for each film (against Si: GaP -0.07, InP -0.02, AlSb -0.16, GaAs -0.21, InAs -0.14, InSb -0.11 eV).**
  | film on buried boron | Ev against Si (eV) | carried to GaSb / InSb with the literature ladder (eV) |
  |---|---|---|
  | GaP | -1.13 | +0.12 / +0.15 |
  | InP | -1.01 | -0.10 / -0.07 |
  | GaAs | -0.83 | -0.06 / -0.03 |
  | AlSb | -0.40 | -0.02 / +0.02 |
  So -0.10 to +0.15 eV, AlSb (closest in chemistry, shortest step on the ladder) about 0.00 +- 0.1 eV: at the edge of the window, not safely inside. The spread comes mostly from the ladder.
  The earlier -0.02 to -0.20 eV started from InAs (+0.07 eV) and was too optimistic.
  **Steps calculated directly (2026-12-24, `film_offset.py`, mean lattice): AlSb -> GaSb +0.383 eV (literature +0.38), AlSb -> InSb +0.405 eV (+0.41); PBE +0.351 / +0.313 before spin-orbit and HSE.** On buried boron that puts GaSb at -0.012 and InSb at +0.010 eV:
  the valence band moves by only 0.02 eV over all gallium contents, so the assumption behind this film holds, and it lands at 0.00 eV without the ladder. What is left is the AlSb stack on silicon (its gap is closed by 0.03 eV, error estimated below 0.05 eV) and the error of PBE + HSE.
  **At 0.00 +- 0.05 eV pure Ga(x)In(1-x)Sb is not a safe choice** (above 0, holes stay in the film). Next in queue 94: InAs|InSb, GaAs|InAs, GaAs|GaSb. They give the arsenic content from calculated steps, and a way from the clean GaAs stack to the antimonides that avoids AlSb.
  Accuracy: the AlSb|InSb cell was 0.4 % too short (E(c) scans afterwards: 25.79 instead of 25.68 A), which leaves 0.2 / 0.5 % vertical strain in the two films, estimated at 0.02 eV or less. The two films are also stretched and squeezed by 3 % in the plane; how well the atom route
  removes that is tested by the loop: GaSb -> InSb through AlSb (-0.04 eV in PBE) against the way through GaAs and InAs.
  **Loop check failed (2026-12-24 12:2x UTC): the 0.00 eV is open.** InAs -> InSb +0.261 and GaAs -> InAs -0.031 eV (PBE; +0.430 and +0.053 with spin-orbit and HSE). From the GaAs stack on buried boron (-0.828) that puts InSb at -0.35 eV, from the AlSb stack at +0.01 eV.
  A line-up of relaxed films cannot depend on the path, so one leg is wrong by up to 0.35 eV. An equal volume shift of the atom potential in all materials would cancel in this loop; what is left is a different shift in each material (AlSb on silicon is squeezed by 14 % in volume,
  GaAs by 5 %), the closed gap of the AlSb stack, or charge flowing between films without a PBE gap (InAs|InSb). `dft/site_deform.py` measures the first one in stacks of one material each; GaAs|GaSb gives a third way to the antimonides. Until then the arsenic numbers below are not to be used.
  Third way (12:36 UTC): GaAs -> GaSb +0.330 eV (PBE; +0.524 with spin-orbit and HSE, literature +0.77). Without silicon the loop closes: GaSb -> InSb is +0.022 eV by AlSb and -0.040 eV by GaAs and InAs. So the film steps, gapless films included, agree with each other to 0.06 eV,
  and the leg that does not fit is AlSb against GaAs on buried boron: +0.43 eV there, +0.08 to +0.14 eV by the films. GaSb on buried boron is -0.30 eV from the GaAs stack and -0.01 eV from the AlSb stack.
  **Cause found (2026-12-24 16:0x UTC, `dft/site_deform.py`): the potential at the atoms moves with the volume, differently in each material.** a_site in eV per unit volume strain: GaSb 1.84, GaAs 1.63 (1.82 on silicon's lattice), InSb 1.56, InAs 1.17, GaP 0.99, InP 0.77 (0.97), AlSb 0.61 (0.22).
  Squeezed films came out too low, by up to 0.09 eV (GaAs on silicon), and steps between films of different size too small. Corrected, with spin-orbit and HSE (`scripts/boron_films.py`):
  | step | before | corrected | literature |
  |---|---|---|---|
  | GaAs -> InAs | +0.05 | +0.18 | +0.21 |
  | GaAs -> GaSb | +0.52 | +0.70 | +0.77 |
  | InAs -> InSb | +0.43 | +0.52 | +0.59 |
  | AlSb -> GaSb | +0.38 | +0.38 | +0.38 |
  | AlSb -> InSb | +0.41 | +0.48 | +0.41 |
  | GaP -> GaAs | +0.29 | +0.37 | +0.47 |
  | GaP -> InP | +0.07 | +0.15 | +0.33 |

  Six of seven are within 0.1 eV of the literature, as is the loop (GaSb -> InSb +0.09 by AlSb, 0.00 by the arsenides). On buried boron: GaP -1.11, InP -0.94, GaAs -0.74, AlSb -0.34 eV. **GaSb -0.04 to +0.04, InSb -0.04 to +0.14 eV**, lower ends from GaAs, upper ends from AlSb; the 0.35 eV gap between the two ways is now 0.08 (GaSb) to 0.17 eV (InSb).
  Ga(x)In(1-x)Sb without arsenic therefore stays unsafe. For Ev = -0.10 eV it needs an arsenic share y = 0.12 to 0.29 (x = 0.5: 0.14 from GaAs, 0.26 from AlSb). Limits: a_site measured by stretching along z only and applied to the full volume strain; no bowing; AlSb stack on silicon without a gap.
  All contact values in the tables above are without this correction: add +0.01 (GaP), +0.09 (GaAs), +0.07 (InP), +0.06 eV (AlSb). InAs on the gallium contact becomes -0.11 (from GaP) and -0.10 eV (from GaAs), the two now agree.
  **Remedy: add arsenic (estimate from the literature ladder, 2026-12-23; calculated shares above).** Ga(x)In(1-x)As(y)Sb(1-y) with y = 0.2 lowers the valence band by about 0.13 eV (linear ladder; bowing not included) at a gap of about 0.48 eV for x = 0.5 (Glisson interpolation with the Vurgaftman bowings). With Ev = -0.08 to -0.15 eV and the level at
  +0.09 to +0.11 eV the limit is 41-57 K. The contact gives a fixed shift, the composition is tuned to it, so an error of 0.1-0.2 eV in the line-up can be corrected in growth. GaInAsSb is an established mid-infrared detector alloy.
- **New dark-current path: a contact level can be a stepping stone.** An electron can climb Ev(Si) -> level -> Ec(film) in two steps, and the rate follows the larger step, not the full height
  (`dark_steps`, `t_max` in `scripts/contact_capture.py`; capture probability 12 %, holes on the level limited by the charge that cancels a 5 kV/cm field). Highest temperature for the dark goal, in K:
  | Ec(film) - Ev(Si) | no level | level at 0.05 | 0.10 | 0.12 | 0.15 | 0.17 | 0.20 eV |
  |---|---|---|---|---|---|---|---|
  | 0.16 eV | 29 | 21 | 20 | 24 | 29 | 29 | 29 |
  | 0.20 eV | 36 | 28 | 20 | 24 | 30 | 33 | 36 |
  | 0.24 eV | 44 | 36 | 26 | 24 | 30 | 33 | 39 |
  | 0.30 eV | 54 | 46 | 37 | 34 | 30 | 33 | 39 |
  So a level in the middle of the step is the worst place, and the earlier T max (40-44 K, then 29-44 K) were too high for contacts with a level. **Gallium under InAs (level 0.15-0.2, step 0.16-0.24): 29-39 K.**
  **Boron under InAs (empty level 0.20-0.23 in thick silicon, step 0.20-0.30): 37-45 K**, up to 54 K if the true level lies higher than PBE puts it. A filled level with a small step up to Ec also loses its electrons quickly; the positive charge left behind would weaken the
  field in the film (not modelled yet). An empty level does not have this problem.
- Arsenic-first contact dropped (2026-12-23), second try stopped before it had a result: a group-V contact moves the film's bands up, the wrong way for InAs and GaInSb. The first try had no gap (4 meV) because of such a state; it runs again with better start bonds. GaP|Si(110) is running as an independent check of the midpoint (-0.31 eV).
- Measured GaP|Si offsets scatter between 0.3 and 1.1 eV
  ([Romanyuk et al.](https://pdf.arxiv.org/pdf/2206.08819), who also suspect the contact plane), about the spread expected for two contacts 0.6 eV apart; they themselves get 0.6 +- 0.1 eV on As-terminated Si(100).
  Earlier DFT is said to find a contact with a mixed Si/Ga plane the most stable ([Vienna group](https://uscholar.univie.ac.at/detail/o:936698.pdf), not read yet). Two neutral, inequivalent contacts are also what explained Ge between GaAs and AlAs ([Biasiol et al., PRL 69, 1283](https://dx.doi.org/10.1103/physrevlett.69.1283)).
- Open: whether growth gives one contact over the whole wafer (a patch of the wrong kind sits ~0.6 eV higher and traps holes), and whether the shift carries over to a relaxed, 11.5 % mismatched InAs film.

**2026-12-23, germanium with half an Al-P layer (queue 94).** Relaxed, stack gap 0.33 eV, corrected for 0.5 % leftover strain in the film (`dft/strain_refs.py`, -0.08 eV). Mean valence level of the
strained Ge film: -0.04 eV against silicon, and about +0.60 eV without the layer (older Si|Ge stack; a baseline with the same settings is queued). **The layer shifts germanium by about 0.65 eV, the same
as in pure silicon.** So its shift can be added to a line-up without recalculating it for each film. A relaxed Ge film (+0.50 eV) would end near -0.15 eV, where holes flow into silicon. Measured layers of this
kind reach only 0.35 to 0.45 eV, and Ge's gap keeps it below today's limits, so this is a test of the method.

**2026-12-24, the gallium contact under an indium film (`InP_GaP_III`), and what a deep level really costs.**
- Line-up of InP: -0.548 eV (strain route), -0.592 (atom route, before the volume correction). Carried to InAs with the corrected steps, **three films now give the same InAs|Si(100) line-up on the gallium contact: -0.112 (from GaP), -0.104 (GaAs), -0.103 eV (InP).**
  With the InAs gap of 0.42 eV, Ec(InAs) - Ev(Si) = 0.31 eV. The spread says nothing about errors all three share (PBE + HSE, the unstrained-film step), still of the order of 0.1 eV.
- The filled contact level sits at +0.26 eV (thin silicon; GaP +0.09, GaAs +0.13): indium makes it deep on the gallium contact too.
- **A deep level is not a dark-current problem.** The slower of the two steps Ev(Si) -> level -> Ec(film) sets the rate, so the worst level is the one halfway up. At 0.31 eV: 56 K without a level, 51 K for a level at 0.26, 30 K at 0.15, 41 K at 0.09 eV (`t_max`). The price is the holes it catches on the way to silicon:
  3 % (optical-phonon coupling 6.6e8 eV/cm) to 8 % (12e8), nearly independent of depth, one-phonon capture only (`capture`). Those holes are lost, not delayed: escape at 40 K takes longer than any exposure.
- So the thin GaP start layer planned for this case is dropped: a shallower level near 0.13 eV would lower the limit to about 34 K. By the same count InAs on the direct boron contact is not excluded by its level (+0.19 eV, 37 K), but by its line-up: -0.07 to -0.01 eV, too close to zero.
- One contact alone (8 more silicon planes): the filled level stays, at +0.28 eV (30 % on the contact planes); limit 55 K. The lowest empty level, +0.69 eV, is silicon's own (98 % in silicon).
- **Germanium without a layer (same settings, strain corrected): Ev(Ge) - Ev(Si) = +0.583 eV, with half an Al-P layer -0.043 eV: the layer moves germanium by -0.63 eV** (silicon against silicon -0.65). Mean of the three top bands of the squeezed film, no spin-orbit.
  The squeeze splits these bands; the top one lies 0.25 eV higher, so a thin squeezed film would still keep its holes. A thick film relaxes: from the usual +0.50 eV it would end near -0.13 eV, on the right side. **Calculated (`dft/ge_line_up.py`, volume shift 2.04 eV per unit strain, spin-orbit, HSE): relaxed Ge without a layer +0.61 eV, with half an Al-P layer -0.02 eV**: at the edge of the window, not safely inside. About 60 % of a layer would give -0.12 eV, if the shift grows in proportion to the coverage. A full Al-P layer would then be too much
  for germanium: about twice the shift puts its conduction band below silicon's valence band.
- **Without phosphorus (`InP_GaAs_III`): same line-up (InAs at -0.115 eV), but the filled level rises to +0.39 eV.** That is above the conduction band of InAs (Ec - Ev(Si) = 0.30 eV). Such a level empties into the film and leaves a positive sheet at the contact, which holes from the film have to cross.
  4e10 charges per cm2 already cancel the 5 kV/cm field. So there is an upper limit as well: **the contact level must lie below Ec(film).** With phosphorus it is at +0.26 to +0.28 eV under InP; arsenic further inside the film adds about +0.04 (GaP to GaAs film on the same contact), so for InAs it is at the limit, not safely below.
- Consequences: the plane that touches silicon should be phosphorus, not arsenic (a short phosphorus exposure before the InAs). And the thin GaP start is back as an option, against what is said above: a level near +0.1 eV costs temperature (34-41 K instead of 51-55 K) but keeps the contact neutral. `--start GaP` puts one gallium plane before the first indium plane (`InP_GaP_III_onGaP`, queued).
- **One gallium plane before the first indium plane (`InP_GaP_III_onGaP`): same line-up (InAs -0.106 eV), level down from +0.26 to +0.15 eV.** The contact stays neutral, but +0.15 eV is halfway up the 0.31 eV barrier, the worst place for the dark current: limit 30 K (37 K if the level is at +0.19 under InAs).
  So the first metal plane tunes the level without moving the bands. The best place is +0.20 to +0.27 eV (39-53 K), below Ec(InAs) with some margin; half a gallium plane lands there, see the next point.
- **Half a gallium plane (`InP_GaP_III_onGaP_half`) puts the level at +0.20 eV (single contact +0.22), line-up again unchanged (InAs -0.10 eV).** Levels, thin / single contact: indium +0.26 / +0.28, half gallium +0.20 / +0.22, gallium +0.15 / +0.17 eV: linear in the gallium share, 0.11 eV per plane.
  At +0.22 eV and a barrier of 0.31 eV the limit is 43 K, and the level is 0.09 eV below Ec(InAs), so the contact stays neutral. Under InAs itself the level may sit about 0.04 eV higher (about 50 K, but only 0.05 eV of margin). Al-P contacts lower the level towards silicon's valence band, but see the next point.
- **Aluminium in the contact and in the first film plane (`InP_AlP_III_onAlP`): level down to +0.04/+0.05 eV, but the line-up drops by 0.22 eV too. Not usable for InAs:** Ev(InAs) = -0.33 eV leaves a barrier of only 0.09 eV, with the level halfway up it (about 9 K). The contact atom sets the line-up (InAs: B -0.01, Ga -0.10, Al -0.33 eV), as under GaP.
- **Aluminium only in the contact (`InP_AlP_III`): InAs -0.245 eV, level +0.19 eV. Also not usable:** the barrier is 0.17 eV and the level lies at its top. So the contact atom moves InAs by -0.14 eV (Ga to Al) and an aluminium first plane by another -0.08 eV; for gallium instead of indium in that plane the line-up did not move.
- **Gallium in the contact, aluminium only in the first film plane (`InP_GaP_III_onAlP`): InAs -0.195 eV, level +0.08 eV.** As expected from adding the two effects (-0.19 eV). The barrier is 0.22 eV with the level near half height: about 22 K, worse than gallium in that plane, which lowers the level without moving InAs. Aluminium is out for InAs in every position.
- **HSE06 check of the level (`dft/contact_hse.py`, `results/contact_hse.json`): it moves by +0.03 eV only.** Relaxed half-gallium stack, same mesh for both functionals: level against bulk silicon +0.22 eV in PBE, +0.255 eV in HSE06. Against the nearest silicon-rich states of the stack the change is between -0.02 and +0.05 eV, so +-0.05 eV is a fair error. The gap at Gamma opens from 0.54 to 1.17 eV and all of that goes into the empty states.
  For a single contact this means about +0.25 instead of +0.22 eV: 49 K instead of 43 K at a barrier of 0.31 eV, but only 0.06 eV below Ec(InAs), and 0.02 eV if the level sits another 0.04 eV higher under InAs. **So the safer recipe has more gallium in the first plane, about three quarters (level +0.23 to +0.27 eV, 45 K or more, 0.04 to 0.08 eV below Ec(InAs)); a full gallium plane gives +0.20 to +0.24 eV (39-47 K) with 0.03 eV more margin.**
- **Squeezed InAs films directly on the contact (`contact_hse.py --film InAs`): these runs give upper limits for the contact level, not its value.** Top filled state against Ev(Si), PBE: half gallium plane +0.34 eV (HSE06 +0.37, again only +0.03 more), full gallium plane +0.31 eV, spacer of two gallium planes (`--ns 2`, 0.6 nm of GaP) +0.23 eV.
  Why only limits: squeezed by 11.6 % onto silicon, a thick InAs film would have its own valence top at +0.41 eV above Ev(Si) in these stacks; relaxed InAs has it at -0.10 eV. The top of the thin film therefore lies close to the contact level and the two mix. In the spacer stack the arsenic planes hold more of the state than any other planes. (First reading, corrected here at 12:5x UTC: 'the level is above Ec(InAs), so the half-gallium recipe fails'. That conclusion was premature.)
  **The spacer passes even as an upper limit:** +0.23 eV, about +0.26 eV with the HSE06 shift (+0.28 eV for a single contact), is still below Ec(InAs) = +0.31 eV. For the half and full gallium planes the limits (+0.37, +0.34 eV) decide nothing.
- **Which stand-in is right for relaxed InAs? InP.** Valence top of the squeezed film against Ev(Si), PBE, and contact level (one contact): GaP -0.59 / +0.12; InP on a full gallium plane -0.18 / +0.17; GaAs 0.00 / +0.16 eV. Squeezed InP sits where relaxed InAs does (-0.10), and between -0.6 and 0.0 eV the level moves by 0.06 eV only. So a full gallium plane should give +0.16 to +0.18 eV in PBE and +0.19 to +0.21 eV with the HSE06 shift under relaxed InAs: 37-41 K, 0.10 eV below Ec(InAs). Half a plane gives +0.26 eV: 51 K, but only 0.05 eV below Ec.
- **One arsenic plane after the gallium plane (`InP_GaP_III_onGaP_afterInAs`): the level rises from +0.15 to +0.24 eV.** So the estimate of +0.19 to +0.21 eV just above is too low for a real InAs film. With +0.02 eV for a single contact and +0.03 eV for HSE06, a full gallium plane ends between +0.20 and +0.29 eV, the upper end only 0.02 eV below Ec(InAs). The arsenic plane also lifts the thin film's own top state from -0.72 to -0.37 eV, and the four stacks with one gallium plane or half of one follow one rule: the contact level is pushed up by the film's top state, the more the closer that lies. The spacer weakens that push. **The spacer (two gallium planes) is therefore the recipe: +0.28 eV at most (0.23 PBE, +0.03 HSE06, +0.02 for a single contact, not counted in the bullet above).**
- **Thick film on the GaP spacer (`InP_GaP_III_onGaP2_afterInAs_nb17`, 8 metal planes, 56 atoms, relaxed): the contact level is at +0.15 eV in PBE, so about +0.20 eV with the HSE06 shift (+0.03) and the single-contact correction (+0.02). That is 0.11 eV below Ec(InAs): the contact stays neutral.** This is the closest stand-in for relaxed InAs so far: the film's own top state is a separate film state at -0.18 eV (relaxed InAs: -0.10 eV) and the level is again a contact state (51 % silicon, 23 % contact planes, 25 % film). Dark-current limit 39 K at +0.20 eV; 30 to 49 K for an error of 0.05 eV. The spacer itself is only a 0.6 nm barrier for holes.
- **The same thick film on one gallium plane (`InP_GaP_III_onGaP_afterInAs_nb17`): +0.23 eV in PBE, about +0.28 eV with both corrections, only 0.03 eV below Ec(InAs).** The dark current alone would allow about 54 K, but an error of 0.05 eV charges the contact. So the spacer is the choice: the second gallium plane lowers the level by 0.07 eV, so the spacer thickness is a knob for it.
  Summary for relaxed InAs on the gallium contact: one gallium plane +0.28 eV (margin 0.03 eV), two gallium planes +0.20 eV (margin 0.11 eV, 39 K).
- **Relaxed germanium on the three contacts, all corrections (`dft/ge_line_up.py`): +0.61 eV without a layer, +0.07 eV with a Ga-As half layer, -0.02 eV with Al-P.** Both layers bring relaxed germanium level with silicon.
- **Half layers of Ga and As inside silicon shift the bands by -0.62 eV, Al and P by -0.65 eV (relaxed, PBE).** The step comes from the charge transfer between the two planes, not from the chosen elements, as the point-charge estimate (-0.69 eV) says. So the pair can be chosen for growth.
  Under a squeezed germanium film (`Ge_GaAs1_pn`, strain corrected) germanium ends at +0.087 eV with a Ga-As half layer, against -0.043 eV with Al-P and +0.583 eV without a layer: a shift of -0.50 against -0.63 eV. So in germanium Al-P is the stronger pair. Ga-As layers are also the ones measured in germanium (0.35-0.45 eV): the calculation is now 0.05-0.15 eV above the measurement. Stack gap 0.26 eV.
- **Second route for the InP contacts (strain route against atom route):** `onGaP` -0.601 / -0.596 eV, `onGaP_half` -0.571 / -0.592 eV. They agree within 0.02 eV.
- **What can mismatch defects do to the dark current? A bound (`t_defects` in `scripts/contact_capture.py`): with the worst defects possible the InAs contact still meets the dark goal up to 29 K** (barrier 0.31 eV; 39 K with the spacer contact alone, 56 K with no level at all). Worst means a level at half height and every carrier that reaches the interface caught. The reason is detailed balance: a carrier climbs from Ev(Si) to Ec(film) through the defects with one step of at least half the barrier, whatever their number or energy. More defects do not lower it. A ladder of levels along a dislocation changes the prefactor only (about 28 K).
  Not covered by this bound: emission helped by tunnelling at high field, holes lost at the defects, and the charge the defects hold (1 % of the misfit sites charged is ~1e12 cm-2, enough to block or flood the contact). So for InAs the open question is charge and hole loss, not heat.
- **Charge of the mismatch defects (2026-12-29, `scripts/misfit_charge.py`, `results/misfit_charge.md`): left alone, it blocks an InAs contact.** InAs on GaP(001), our spacer, was measured: a sheet of 1e13 donors per cm2, fully ionised, the same for every film thickness, no freeze-out at 5 K; the authors place it at the crossings of the
  90-degree misfit dislocations (abstracts only: [MRS Proc.](https://resolve.cambridge.org/core/journals/mrs-online-proceedings-library-archive/article/unique-defectinduced-donor-structure-at-the-lattice-mismatched-inasgap-heterointerface/CBEFDB51C92F7A4FAC10F11F8A73AC7D), [JVST B 1999](https://acnpsearch.tweb-dev.unibo.it/singlejournalindex/64579075),
  [Purdue thesis](https://docs.lib.purdue.edu/dissertations/AAI3018201), [Tsukamoto 2001](https://research.engineering.ucdavis.edu/woodall/wp-content/uploads/sites/84/2016/02/tsukamoto2001.pdf)). The number of crossings for InAs on silicon is the same, 9e12 per cm2. Electrons gather there and the bands of the film bend down: a hill for holes.

  | donors left per cm2 | hill (eV) | holes that pass at 37 K |
  |---|---|---|
  | 1e13 (untreated) | 0.63 | 1e-9 |
  | 1e12 | 0.14 | 1 % |
  | 5e11 | 0.08 | 41 % |
  | 3e11 | 0.06 | 94 % |

  So 95 to 97 % of the charge must be cancelled with acceptors (beryllium in the InAs, or boron in the silicon next to it, which also gives a dipole of the wanted sign). Too many acceptors instead leave holes at the contact and flood it, so the window is a few per cent wide. Rough: Thomas-Fermi hill, one hole band at a time, recombination in the
  electron layer from textbook coefficients. **Films with less mismatch have fewer crossings: CuFeS2 4.6e11, with 20 % selenium 2.0e11 per cm2, inside the window without any treatment if each crossing gives one donor there too (not known).**
- **New candidate from this: germanium-tin (Ge with ~10-12 % Sn, gap ~0.5 eV) on the aluminium-phosphorus half layers.** That contact brings relaxed germanium level with silicon (-0.02 eV) without a trap; tin raises the valence top a little and makes the gap direct. No polar bonds, so no donors of the kind above; the films are grown on Si(100) by CVD today.
  To check: valence top against germanium (DFT), the p-type background of such films (must be doped over with donors), acceptor levels of dislocations in germanium.
  **Calculated (2026-12-29, `dft/gesn.py`, `results/dft_gesn.json`): 12.5 % tin raises the valence top of germanium by +0.165 eV** (superlattice in PBE +0.094, read at germanium and at tin sites within 3 meV; HSE06 +0.050; spin-orbit +0.021). On the aluminium-phosphorus half
  layers the film then lies at +0.14 eV: 0.17 eV too high, holes would stay in it. A fuller layer can take that back (gap 0.50 eV assumed):
  half a layer +0.14 / 0.64 eV (Ev / Ec), two thirds -0.23 / 0.27 eV; **about 0.6 of a layer puts the film at -0.03 / 0.47 eV, inside the window.**
  **The shift is proportional to the coverage (2026-12-29, `dft/coverage_check.py`, unrelaxed stacks, fine k-point grid):** silicon 0.49 eV at one third and 0.69 at half; germanium 0.47 and 0.66 eV. One third gives 7 % more than its share in both. So the amount of Al and P sets the line-up: 0.013 eV per 1 % of a layer.
  (A first run with a 1x3x1 grid gave 0.10 eV more for germanium at one third; the grid was too coarse.)
  **Two thirds of a layer, relaxed (`qe_dipole001.py --per3 --cov 2`, `ge_line_up.py`): relaxed germanium at -0.39 eV against silicon, a shift of -1.00 eV (half: -0.63), 19 % more than its share.** Part of this is the arrangement: aluminium and phosphorus in rows (this cell) give 7 to 9 % more than the checkerboard
  of the half layer. 
  **Half a layer in rows, relaxed: germanium at -0.19 eV, 0.17 eV lower than the -0.02 eV of the checkerboard.** GeSn would then sit at -0.02 / 0.48 eV on half a layer. In silicon rows give only 0.05 eV more, so the old checkerboard value for germanium (2x2x1 shifted points) is in doubt;
  it is being repeated with a finer grid (`--fine`). Until then the wanted coverage is 0.5 to 0.6.
  **Both half-layer values move with the k-point grid (unrelaxed stacks, `coverage_check.py`):** rows -0.268 (2x3) -> -0.212 eV (2x5), checkerboard -0.180 (2x2) -> -0.153 eV (3x3). At the finer grids rows are only 0.06 eV lower, as in silicon (0.05 eV).
  Corrected for the grid, relaxed germanium on half a layer in rows is at about -0.13 eV, not -0.19 eV, and the shift per layer (1.48 eV) agrees with the two-thirds result (1.50 eV). GeSn at -0.03 / 0.47 eV then wants **about 0.54 of a layer in rows**, a few % more as a checkerboard (superseded by the next table).
  **Third grid and the relaxed checkerboard (2026-12-29).** Each finer grid still raises the step by 0.02 eV; without a layer it does not move (+0.505 / +0.506 eV).

  | layer | step, unrelaxed, three grids (eV) | relaxed germanium, full result (eV) | corrected to the finest grid | shift per full layer |
  |---|---|---|---|---|
  | none | +0.505 / +0.506 | +0.61 | +0.61 | |
  | half, checkerboard | -0.180 / -0.153 / -0.132 | -0.054 (3x3x1) | **-0.03** | 1.29 eV |
  | half, rows | -0.268 / -0.212 / -0.192 | -0.188 (2x3x1) | **-0.11** | 1.44 eV |
  | two thirds, rows | (1x3 not run) / -0.457 / -0.433 | -0.390 (2x4x1) | **-0.37** | 1.46 eV |

  Rows are proportional to the coverage within 2 %. GeSn at -0.03 / 0.47 eV wants **0.56 of a layer in rows, 0.62 as a checkerboard**; the remaining grid error (~0.02 eV) is worth 0.01 to 0.02 of a layer. The arrangement matters as much as the coverage: 0.08 eV between the two at half a layer. The PBE gap of this stack is closed (-0.05 eV) with fixed occupations, one more reason for care.
  States at the contact (`interface_states.py`): the highest filled state lies +0.04 eV above silicon's valence band, half of it on the contact planes: a hole held there comes free within ~3e-9 s at 50 K. No deep trap. With thicker silicon (17 planes) it lies at +0.08 eV, again half on the contact: release in ~5e-6 s at 50 K, still harmless; a hole caught there can be lost to the film's electrons, as at the other contacts.
  **Do aluminium and phosphorus stay in their planes? (2026-12-29, `dft/misplaced.py`, germanium on silicon, half a layer, relaxed)**

  | change | cost | potential step (ideal -0.10 eV) |
  |---|---|---|
  | phosphorus one plane further into the germanium | +0.53 eV per atom | -0.47 eV |
  | aluminium one plane deeper in the silicon | +0.62 eV per atom | -0.57 eV |
  | the two swapped | **-0.04 eV per pair: no preference** | +1.18 eV |

  Atoms do not wander out of the double layer (1 in 4e4 at 300 C in equilibrium), but nothing in the energy fixes the order: it comes from the growth sequence only and lasts as long as the atoms cannot trade places. Swapped pairs in a share x of the layer reduce the shift by 2x.
  **During growth they want to float up (2026-12-31, `dft/surface_float.py`, slab with a free dimerised Ge(001) surface, one germanium plane over the Al-P half layer; energy per Al-P pair against both atoms in their planes):** P alone in the surface dimer +0.47 eV, Al alone -0.12 eV, **both together -0.44 eV** (an Al-P dimer).
  So the layer survives only if the atoms cannot trade places while the next plane is laid down. With 1e13 attempts per second and 10 s per plane the barrier must exceed about 1.2 eV at 150 C and 1.6 eV at 300 C (barriers not calculated). Cold growth is needed for GeSn anyway, to keep the tin in.
  Under three covering planes the pull is stronger (2027-01-02): P alone +0.26 eV, Al alone -0.09 eV, **both together -0.95 eV** per pair. Burying the layer does not stop it; only missing mobility does.
  Known remedies from delta-doped silicon: the first ~1 nm of the cover grown at room temperature (a "locking layer") holds phosphorus in place, at the price of about half the active carriers there ([Keizer et al., ACS Nano 9, 12537](https://doi.org/10.1021/acsnano.5b06299)); boron hardly floats and needs no such layer ([arXiv:1912.06188](https://arxiv.org/abs/1912.06188)). Both are for silicon covers, not germanium.
  **Boron-phosphorus instead (2027-01-02, one covering plane): both together -0.20 eV per pair (Al-P -0.44), B alone +0.36 (Al -0.12), P alone +0.04 (next to Al +0.47).** Boron stays where it is put; phosphorus is now the weak link: if it floats off alone, a charged boron layer stays behind. So a B-P layer halves the pull but still needs a cold start of the cover.
  **Gallium-arsenic floats most (2027-01-02, one covering plane): both together -0.77 eV per pair, Ga alone -0.38, As alone +0.04.** Order of the pull: B-P 0.20 < Al-P 0.44 < Ga-As 0.77 eV. Ga-As also shifts the bands less than Al-P, so it is out for germanium covers.
  Running: boron-phosphorus under three planes and the line-up with a boron-phosphorus layer.
  Rough limit from the measured diffusion of phosphorus in germanium (about 44 cm2/s exp(-2.85 eV / kT), from memory, to be checked): one jump takes ~1 year at 300 C, ~3 days at 350 C, ~1 h at 400 C. So keep everything after the contact at or below ~350 C. Drift to the surface during growth is not included.
  **Reach and dark current of the film (2026-12-29, `scripts/gesn_film.py`, `results/gesn_film.md`; gap, masses, absorption strength and mobility assumed, not calculated): on trench walls it gains, flat it does not.** Lifetime 1 ns, 50 K:

  | film | holes collected | gain at 0.6 / 0.8 / 1.0 eV | film's own dark limit (depleted / n-type) |
  |---|---|---|---|
  | flat 1 um | 45 % | x0.7 / x0.5 / x0.4 | 49 / 54 K |
  | 0.2 um on trench walls (50 um deep, every 2 um) | 94 % | **x3.2 / x2.2 / x1.6** | 47 / 54 K |

  Next to the half-selenium CuFeS2 (x1.4 / x2.5 / x3.3 on the same walls) it is better at low energy, worse at high energy. The film sets the temperature (~50 K), not the contact (64 to 71 K; 44 K with the worst defects).
  Doping: as grown the films are p-type and would pour holes into the silicon; they need n-type doping of about 1e17 per cm3, not much more (1e18 fills the light band and moves the edge up by 0.10 eV). Not counted: loss at the misfit dislocations of the contact (mismatch ~5.5 %).
- **Small-gap crystals that fit silicon (2026-12-30, `dft/si_lattice_screen.py`, `results/si_lattice_screen.json`).** An Al-P layer inside the silicon shifts any film's bands by 1.3 to 1.5 eV per full layer, so a wrong band position no longer excludes a material. What still selects: fit, gap, absorption, doping type, and whether the crystal exists.

  | crystal | structure | fit (PBE) | fit (measured) | PBE gap | smallest direct gap (PBE) |
  |---|---|---|---|---|---|
  | CoP3 (turned 45 deg) | skutterudite | -0.2 % | +0.3 % | -0.10 eV |  |
  | CrFeSi | half-Heusler | -2.2 % |  | -0.24 eV |  |
  | VFeP | half-Heusler | -2.4 % |  | 0.32 eV | 0.97 eV X |
  | FeS2 | pyrite | -1.3 % | -0.2 % | 0.33 eV |  |
  | VFeAs | half-Heusler | +0.6 % |  | 0.36 eV | 0.98 eV X |
  | NbFeP | half-Heusler | +1.6 % |  | 0.49 eV | 1.22 eV X |
  | VCoSi | half-Heusler | -0.9 % |  | 0.58 eV | 1.06 eV X |
  | ScNiP | half-Heusler | +3.9 % |  | 0.59 eV | 1.35 eV  |
  | ScCoS | half-Heusler | +2.4 % |  | 0.60 eV | 0.60 eV Gamma |
  | TiNiGe | half-Heusler | +3.5 % |  | 0.65 eV | 1.38 eV X |
  | VCoGe | half-Heusler | +0.8 % |  | 0.68 eV | 1.24 eV X |
  | TiNiSi | half-Heusler | +1.9 % |  | 0.76 eV | 1.32 eV X |
  | NbCoSi | half-Heusler | +2.9 % |  | 0.87 eV | 1.18 eV X |
  | CoAsS | pyrite | +2.0 % | +2.7 % | 0.91 eV |  |
  | CoPS | pyrite | -1.0 % | -0.2 % | 1.18 eV |  |
  | TiCoAs | half-Heusler | +2.5 % |  | 1.32 eV | 1.99 eV  |
  | TiCoP | half-Heusler | -0.3 % |  | 1.40 eV | 2.15 eV  |

  **VFeAs stands out: +0.6 %, gap 0.36 eV**, then VCoSi (-0.9 %, 0.58 eV), VFeP and NbFeP. Their gaps are indirect (top at L or W, bottom at X): good for scattering, weak absorption below ~1 eV. ScCoS is direct at 0.60 eV. The pyrites are known crystals but their real gaps are far larger (FeS2: PBE 0.33, measured 0.95 eV).
  **Published energies (Ma et al., PRB 95, 024411, arXiv:1610.02444, DFT) support VFeAs:** in the cubic form it is their lowest phase, 0.11 eV per atom below the TiNiSi and 0.14 below the ZrNiAl/Fe2P structure, and lies on the convex hull; same lattice and gap as here (5.49 A, 0.37 eV).
  But the bulk compound was made in the Fe2P structure, so the cubic form is a prediction. The authors suggest trying to make it. VCoGe: same situation (0.09 eV per atom below, bulk found in Pnma). VCoSi, VFeP and TiNiSi are NOT stable as cubic crystals (0.04, 0.10, 0.08 eV per atom above).
  CoP3 exists and fits, but its gap is disputed: metallic or 0.07 eV in calculations, semiconducting resistivity in sintered samples (arXiv:cond-mat/9903177 and references); not pursued unless a hybrid run opens it.
  **VFeAs on Si(001), line-up (`dft/vfeas.py`, 40 atoms, relaxed, PBE; contact plane half Fe, half Si): valence top -0.35 eV, conduction bottom -0.04 eV against silicon's valence top.** The bands lie about 0.35 eV too low: silicon's valence electrons could drop straight into the film.
  Strained gap 0.31 eV (free 0.36), film region flat within 75 meV. A reversed layer (P in the silicon, Al in the film) worth 0.32 eV, about a fifth to a quarter of a layer, would put it at -0.03 / 0.28 eV. PBE may be off by a few tenths of an eV here (HSE06 queued).
  Temperature limits then: contact 37 to 43 K (worst defects 26 K), film 29 to 32 K (1 um, 1 ns): colder than CuFeS2 or GeSn. **A larger gap at the same lattice may come from mixing with VCoGe** (18 electrons, +0.8 %, 0.68 eV): queued (`--stage mix`), also absorption (`--stage optics`).
  Own energy check: cubic VFeAs 0.10 eV per atom below Pnma (published 0.11); the Fe2P structure is still to be run.
  **Follow-ups (2026-12-30, same script): VFeAs drops behind GeSn and CuFe(S,Se)2.**
  - Gap, HSE06: 1.73 eV against 0.33 eV in PBE (VCoGe 1.53 against 0.69), valence top another 0.38 eV lower against silicon (VCoGe 0.23). HSE06 is not reliable for iron d bands: for the sister compound FeVSb it widens them, while photoemission finds them narrower than PBE ([arXiv:2009.11489](https://arxiv.org/abs/2009.11489)). FeVSb: PBE 0.36 eV, the measured Seebeck coefficient fits about 0.7 eV ([arXiv:2008.11693](https://arxiv.org/abs/2008.11693)). For VFeAs, with the same PBE gap, 0.3 to 0.7 eV is plausible; nothing measured was found.
  - Mixing with VCoGe does not open the gap: 1:1, ordered in planes, +0.8 % against silicon, gap 0.21 eV, smaller than in both parents. (A random mixture was not calculated.)
  - Absorption: direct transitions start at 1.0 eV (PBE), 2.5e4 /cm there and 7.7e5 /cm at 1.5 eV. Below 1.0 eV only phonon-assisted absorption is left (not calculated; the values the program gives there are line broadening). For absorbed dark matter this is hardly better than silicon; a gain would have to come from scattering.
  Our own check: small half-Heuslers of this kind usually crystallise in the TiNiSi or ZrNiAl structure. `dft/hh_stability.py` (running next) compares the energies. Anti-site disorder closes gaps in this family; not looked at.
  The gap itself is not taken from this calculation: PBE's lattice is 1.9 % too large, which closes it (HSE06 0.12 eV for germanium, 0 with tin). 0.50 eV is an estimate for low temperature from the measured direct gaps with a bowing of about 2.1 eV.

## 4. Next steps (in order)

**0. (2026-12-27, running: `dft/cufes2.py`, queue 96; bulk done: gap 0.54 eV with U(Fe 3d) = 2 eV, measured 0.5-0.6 eV) Chalcopyrite CuFeS2, a narrow-gap absorber that almost fits silicon.** Its gap is 0.5-0.6 eV and its lattice constant
about 5.29 A is only 2.6 % smaller than silicon's (InAs: 11.6 % larger), so far fewer mismatch defects, the open problem of the InAs recipe. It was in none of our screens.
Copper sulfides of the same structure (CuInS2-based) grow in registry on GaP/Si(001), the contact we already use. Unknown: where its valence top lies. It must be at or below silicon's, and
Ec(CuFeS2) - Ev(Si) must reach the dark-current limit. Plan: antiferromagnetic PBE+U (a published PBE+U gap is 0.53 eV) of the bulk, then a CuFeS2/GaP(110) superlattice (no charged planes), then the
known GaP/Si(100) step. Iron and copper are lifetime killers in silicon, so a GaP barrier against diffusion is needed in any case.
**First line-up (2026-12-27, 60 Ry, `results/dft_cufes2.json` key `ecut60`; the 90 Ry check is running): Ev(CuFeS2) - Ev(GaP) = +0.07 eV stretched to the silicon spacing, +0.02 eV at its own lattice constant**
(cation and anion potentials differ by 0.06 eV). **90 Ry, 3x3x1 k points: -0.03 eV stretched, -0.08 eV at the own lattice constant** (SCF stopped at 4.6e-5 Ry, where it stalled: at most ~0.06 eV in the potential step). Take **0.0 +- 0.1 eV**, before the +-0.3 eV of PBE+U.
The table uses the 60 Ry values; with 90 Ry every line-up is 0.10 eV lower. With GaP/Si (non-polar -0.31, gallium contact -0.62, phosphorus contact 0.00 eV):
| contact between GaP and Si(100) | Ev(CuFeS2) - Ev(Si) | Ec(CuFeS2) - Ev(Si) | |
|---|---|---|---|
| gallium | -0.55 to -0.60 | -0.06 to -0.01 | fails: no gap left |
| non-polar average | -0.24 to -0.29 | 0.25 to 0.30 | works, about as InAs (0.31) |
| phosphorus | +0.02 to +0.07 | 0.56 to 0.61 | holes stay in CuFeS2 (small step up) |
| between non-polar and phosphorus, -0.07 to -0.10 | -0.08 to 0 | 0.46 to 0.54 | best: 80 to 95 K for the step alone |
Because the two valence bands are level, **GaP does not block the holes and can be thick**, which is what keeping Cu and Fe out of the silicon needs (under InAs it had to be ~0.6 nm).
**HSE06 check (2026-12-27, stage hyb, own lattice, 60 Ry, 2x2x2): Ev(CuFeS2) - Ev(Si) moves by -0.24 eV against the PBE+U table (HSE06 on both sides).** The HSE06 gap is 1.42 eV (measured 0.5-0.6), so HSE06 is not right
for every band; mixing in only as much exchange as gives the PBE+U gap would move it by +0.24 eV instead. The top of the valence band is Cu 3d + S 3p and the empty band Fe 3d + S 3p (arXiv:2208.08242), and HSE06 usually
does the Cu-S part well, so the lower value is taken as the more likely one (judgement, no measured offset found). With Ev(CuFeS2) - Ev(GaP) = 0.0 (+-0.1) and the measured-like gap 0.55 eV:
| contact between GaP and Si(100) | Ev(CuFeS2) - Ev(Si), HSE06 | Ec - Ev(Si) | the other estimate (+0.24) |
|---|---|---|---|
| gallium | -0.86 | -0.31, fails | -0.38 / 0.17, needs < 30 K |
| non-polar average | -0.55 | 0.0, fails | -0.07 / 0.48, best case |
| phosphorus | **-0.24** | **0.31, as InAs** | +0.24, holes stay in CuFeS2 |
So a working contact exists for either estimate, but which one depends on a number that has to be measured (photoemission on a CuFeS2 film). **GaP|CuFeS2 (001) contact, half sulfur, half phosphorus (2026-12-27, stage c001, 32 atoms, 60 Ry, relaxed): Ev(CuFeS2) - Ev(GaP) = +0.19 eV, 0.17 eV above the neutral (110) face at the same cut-off.** Both contacts come out equal, the potential in GaP is flat
to 0.02 eV, metal and anion sites agree to 2 meV, and the stack keeps a gap of 0.49 eV (0.54 in the stretched film), so the ideal contact adds no deep trap in PBE+U. The mirror contact (a metal-rich plane, Ga3Cu1) should give about -0.17 eV (not calculated).
With the (110) value 0.0 +- 0.1 and gap 0.55 eV the two contacts together give (Ev / Ec against Ev(Si), eV; T: step alone / worst-case defects):
| GaP on Si(100) | S/P contact, HSE06 (likely) | S/P contact, other estimate |
|---|---|---|
| phosphorus | **-0.07 / 0.48, 85 K / 45 K** | +0.41, holes stay in CuFeS2 |
| neutral | -0.38 / 0.17, needs < 30 K | +0.10 / 0.65, holes must climb 0.1 eV |
| gallium | fails | **-0.21 / 0.34, 61 K / 32 K** |
So each estimate has a working pair, and the likely one improves from 0.31 to 0.48 eV. Uncertainty of each number about +-0.15 eV without the valence-top question. **At 90 Ry: +0.194 eV (60 Ry: +0.191), gap 0.50 eV.** This stack has a gap and does not depend on the cut-off; the (110) stack has none in PBE and moved by
0.10 eV, so the S/P value is the more reliable of the two. Used directly (+0.19 instead of 0.0 + 0.17) it gives, for the phosphorus contact and HSE06, Ev -0.05 and Ec 0.50 eV (89 K / 46 K). 
**Complete stack CuFeS2 | S/P | GaP (2 planes, ~0.8 nm) | P/Si | Si in one cell (2026-12-28, stage full, 48 atoms, 60 Ry, relaxed): Ev(CuFeS2) - Ev(Si) = +0.23 eV in PBE+U; the two contacts added up give +0.19 eV.** So adding up is good to
0.04 eV, also with only 0.8 nm of GaP. With the HSE06 shift (-0.24): Ev -0.01, Ec 0.54 eV. The stack gap is 0.16 eV, below the ~0.40 eV expected between CuFeS2 and silicon: two pairs of empty levels lie 0.16 and 0.26 eV above the filled edge.
**State map (stage states) and CORRECTION.** The empty levels are ordinary silicon conduction states (95 % in Si, +0.62/+0.72 eV against Ev(Si), bulk edge +0.65): harmless. The filled edge is not: it lies 0.46 eV above Ev(Si), 0.21 eV above Ev(CuFeS2),
with 33 % on the four contact planes (their share of the planes: 17 %). The S/P contact alone lifts the edge by only 0.065 eV, so it comes from the phosphorus contact on silicon, which has a filled level of its own at **+0.31 eV** (GaP_V, 2026-12-23,
results/interface_states.json). The tables above ignored it. That level can hold holes and is a stepping stone for dark current: with Ec 0.50-0.54 eV the limit is **about 55-60 K** (level at 0.30; 49-54 K at 0.25, 68 K at 0.35), not 85-96 K. InAs with its own contact level: 39 K.
General rule: a dipole that lifts the film at an abrupt contact also makes a pocket for holes there. Ways out: (1) neutral GaP/Si(100) contact (two transition planes, no dipole) and the lift from a thin GaP spacer with a donor sheet at the silicon side and an acceptor sheet at the
CuFeS2 side (~0.3 V over 1 nm = 2e13 per cm2, 3 % of a plane; shallow dopants, the pocket sits where the film's valence band is higher anyway); (2) boron or aluminium instead of gallium next to the P/Si plane.
**Way (1) estimated (`scripts/doped_spacer.py`, `results/doped_spacer.md`; HSE06 offsets, drop 0.31 eV: Ev(film) -0.05, Ec 0.50, no pocket above Ev(Si)):** holes pass 1 nm in 5 ps and 3 nm in 0.4 ns, so the GaP is no obstacle. **But dopants at random places make
the step vary by 0.24 eV (1 nm), 0.16 eV (2 nm), 0.12 eV (3 nm), 1 sigma**, and dark current goes through the low spots. So a doped spacer alone does not reach the 0.5 eV step everywhere; an ordered contact is needed. Way (2), aluminium, is queued (`GaP_AlP_V`).
**Neutral GaP/Si(001) contact with two transition planes (2026-12-28, `dft/gap_si_neutral.py`, V variant Si3P1 | Ga3Si1, 80 atoms, relaxed): Ev(GaP) - Ev(Si) = -0.29 eV, as at the (110) face (-0.31), and no field in the film.** But the filled level does not vanish: **+0.17 eV above
Ev(Si)** (two levels 3 meV apart, one per contact; 40 % on the contact planes, which are 20 % of the cell), against +0.31 eV for the phosphorus contact and +0.09 eV for the gallium contact. All three have Ga-Si bonds, which hold less than two electrons; that is where a hole sits.
A trap of 0.17 eV lets a hole go again (1e-13 s exp(E/kT)): 20 s at 60 K, 0.2 s at 70 K; from 0.31 eV it takes longer than any exposure below ~90 K.
III variant (Si3Ga1 | P3Si1): the same within the error, Ev(GaP) - Ev(Si) = -0.30 eV, filled level +0.16 eV (1 s at 60 K). So the order of the two mixed planes does not matter.
**Aluminium instead of gallium at the phosphorus contact (`GaP_AlP_V`, 40 atoms, relaxed, 2026-12-28): no gain.** The filled level goes from +0.31 to +0.22 eV above Ev(Si), but the film goes down with it: Ev(GaP) - Ev(Si) = -0.10 instead of 0.00 eV. Level minus Ev(GaP) is
+0.32 eV in both. A trap at the silicon is therefore the price of a lift at the silicon, whatever the group-III atom.
**New plan: gallium contact on silicon (level only +0.09 eV, a hole leaves within microseconds at 60 K) and the whole lift at the CuFeS2 side** (`cufes2.py --stage lift`, queued): contact plane all phosphorus, last gallium plane half silicon (donor). Needed: Ev(CuFeS2) - Ev(GaP) = +0.81 eV in PBE+U
(-0.05 against Ev(Si), +0.24 for HSE06, +0.62 for the gallium contact), against +0.19 with the S/P plane; 1 e per a^2 moved by a/4 gives roughly 0.5 to 0.7 eV more. Then Ec would be 0.50 eV and the limit 75 K (`contact_capture.t_max(0.09, 0.50)`) instead of ~60 K.
To be checked in the run: does the phosphorus plane at the CuFeS2 now hold the trap? It would be next to the film, and its level counts against Ev(CuFeS2).
**Result (2026-12-28, 40 atoms, 60 Ry, relaxed in 12 steps; `lift` in `dft_cufes2.json`): the shift can be made at the CuFeS2 side.** Ev(CuFeS2) - Ev(GaP) = **+0.61 eV** (+0.60 for its own lattice; metal and anion sites agree to 0.01 eV) against +0.21 with the S/P plane: +0.40 eV more. GaP is field-free.
Stack gap 0.24 eV. The top filled state lies +0.14 eV above Ev(CuFeS2) (32 % on the contact phosphorus, 46 % in the CuFeS2). That pocket sits next to the film, so it holds holes only if it lies above Ev(Si).
On the gallium contact (-0.62):

| position of CuFeS2 itself | Ev(CuFeS2) | Ec | pocket at the CuFeS2 | matching contact at the silicon |
|---|---|---|---|---|
| PBE+U as calculated | -0.02 | 0.53 | +0.12 | gallium |
| HSE06 (-0.24) | -0.26 | 0.29 | -0.12 | too low by 0.2 eV; neutral contact (-0.30) gives +0.06 |
| exchange tuned to the gap (+0.24) | +0.22 | 0.77 | +0.36 | too high; S/P plane on the gallium contact gives -0.17 |

So the contacts now cover the whole uncertainty of CuFeS2 (silicon side -0.62, -0.30, -0.10, 0.00; film side +0.2, +0.6; the silicon share in the last gallium plane is a fine adjustment), and **the position of CuFeS2 itself (+-0.24 eV) is what decides**: a measurement, or a check of HSE06 on a chalcopyrite with a measured offset.
**CORRECTION of the 75 K above: it used the level of the gallium contact in the thin cell (+0.09 eV).** In thick silicon it is +0.115 eV, with the HSE06 and single-contact shifts used for InAs (+0.05) about +0.165 eV: **60-67 K for Ec 0.50-0.53 eV, no warmer than the phosphorus contact.** The gain is the trap: 0.17 eV lets a hole go
within about 10 s at 60 K, 0.31 eV never does.
**Test on CuGaS2, the sister without iron (`dft/cugas2.py`, 2026-12-28).** Ev(CuGaS2) - Ev(GaP): PBE **+0.19**, HSE06 **-0.16** eV; measured -0.63 eV (photoemission on GaAs(001), 1.1 eV below GaAs, JJAP 40, L428; only the abstract read). A second measured route, ZnSe/CuInS2 0.4 +-0.1 eV with ZnSe 0.96 eV below GaAs,
puts a copper sulfide near -0.1 eV, close to HSE06. The two measurements disagree by about 0.5 eV; a polar (001) contact alone can shift a step by 0.3 eV (see the gallium and phosphorus contacts). HSE06 also leaves the gap of CuGaS2 too small (1.88 against about 2.45 eV);
with 1.5 times its exchange the gap fits and the step is -0.54 eV.
What follows for CuFeS2: **PBE puts the copper-sulfur valence top too high in every case, so the first and the third row of the table above are out.** The position is the HSE06 one (-0.24 eV) or lower, down to -0.52 eV with 1.5 times the exchange. With the shift at the CuFeS2 side (+0.60):

| contact at the silicon | its trap | Ev(CuFeS2) with HSE06 / 1.5 x exchange | Ec (gap 0.55) |
|---|---|---|---|
| gallium | +0.09 (0.17 in thick silicon) | -0.26 / -0.54 | 0.29 / 0.01 |
| neutral | +0.16 | +0.06 / -0.22 | 0.61 / 0.33 |
| aluminium-phosphorus | +0.22 | +0.26 / -0.02 | 0.81 / 0.53 |

**The neutral contact is the best middle choice.** Next: CuInS2 on ZnSe, measured directly (+0.4 +-0.1 eV), same steps (`--pair CuInS2`, queued). It says nothing about the iron states either.
**Test on CuInS2 / ZnSe (2026-12-28, `dft_cuins2.json`): Ev(CuInS2) - Ev(ZnSe) = +0.53 (PBE), +0.66 (HSE06), measured +0.4 +-0.1 eV: HSE06 puts the sulfide 0.26 eV too high.** For CuGaS2 it was 0.47 eV too high against the direct value and right against the ZnSe route. (PBE has almost no gap here, 0.01 eV.)
**Best estimate for CuFeS2: 0.24 + 0.26 = 0.5 eV below the PBE+U position, +-0.2 eV** (as with 1.5 times the exchange, -0.52). Both tests are without iron, and more calculations will not narrow this much: a photoemission measurement of Ev(CuFeS2), on a natural crystal and on a thin film on GaP, would.
With -0.5 eV and the +0.60 eV at the CuFeS2 side: neutral contact Ev -0.20, Ec 0.35 eV (0.15 eV more shift wanted; silicon partly one plane deeper gives it); aluminium-phosphorus contact 0.00 / 0.55 eV (trap 0.22 eV).

**Dark current from inside the film (`scripts/film_budget.py`, `results/film_budget.md`; gap 0.55 eV, defects in the middle of the gap, hole mobility 5 cm2/Vs assumed for a poor film).** Depleted film: 48-54 K for lifetimes of 0.1 to 10 ns. n-type film (1e18 per cm3, as natural CuFeS2 is n-type): 56-61 K, almost independent of its
thickness, because the field empties less than one atomic plane. **So the film allows about 50 to 60 K whatever the contact does, and a contact good for ~60 K is good enough.** The limit that remains is collection: in a poor film holes diffuse only 0.05 to 0.15 um in 1 to 10 ns, so 5-15 % of the holes of a 1 um film arrive, 23-64 % of a 0.2 um film.
**In a good crystal holes get much further (2026-12-28, `cufes2.py --stage mass`, `scripts/hole_range.py`, `results/hole_range.md`).** Hole mass 0.78, electron mass 1.40 (PBE+U); valence top at (1/2, 1/2, 0), conduction bottom at (0, 0, 1) in 2pi/a, 2pi/c, so the gap is indirect.
Sound waves and 1e18 donors per cm3 leave a mobility of ~1000 cm2/Vs at 50 K (660-1310 for other elastic and dielectric constants), a range of 0.65 um in 1 ns and 2 um in 10 ns: **60 to 93 % of the holes of a flat 1 um film arrive.** This is an upper value: grain boundaries, copper-iron disorder and self-trapping
at the iron are not in it. So crystal quality decides, and the two numbers to measure on a real film are the hole lifetime and the hole mobility at ~50 K.
**Working point: expose at ~50 K, read warm.** At 50 K a hole stays in the 0.165 eV level of the neutral contact for about an hour; at 70 K it leaves in 0.1 s. Warming for the readout gives the caught holes back.
**Way out if the film is poor: the film on the walls of trenches (`film_budget.py`, second table; lifetime 1 ns, 50 K).** A flat film of any thickness gives at most one diffusion length, 0.05 um of collected film. The same film, 0.05 um thin, on both walls of
trenches 50 um deep every 2 um: 74 % collected, 1.8 um per chip area (x37), and 50 times the contact area costs about 4 K (62 to 58 K; the film's own limit drops by about 2 K as well). Open: the film must be drained sideways into silicon that is depleted between the trenches, and walls along {110} have other
contacts than (100) (walls along {100}, trenches turned by 45 degrees, keep the (100) contact). Mobility and lifetime are assumed.
**What a CuFeS2 film would see (2026-12-29, `cufes2.py --stage optics`, `scripts/cufes2_reach.py`, `results/cufes2_reach.md`): too little if it is flat.** Calculated dielectric constant ~25, absorption 4e3 per cm at 0.6 eV, 1e4 at 0.8 eV, 1.5e5 at 1.0 eV (PBE+U, single particles, 6x6x6 k points: a factor ~2 uncertain near the edge).
It screens a dark photon strongly (loss function e2 / |eps|^2) and absorbs weakly between 0.55 and 0.9 eV. Gain over today's limits in kappa, every hole collected:

| film on Si(100) | gain at 0.6 / 0.8 / 1.0 eV | expose at |
|---|---|---|
| CuFeS2, flat, 1 um | x0.4 / x0.4 / x0.8 | ~50 K |
| CuFeS2, 0.2 um on trench walls (50 um deep, every 2 um), good crystal | x1.2 / x1.3 / x2.5 | ~50 K |
| InAs, flat, 5 um | x3.0 / x2.3 / x1.8 (best x3.2 at 0.5 eV) | 39 K |
| InAs, 0.2 um on the same trench walls | x4.2 / x3.3 / x2.6 (best x4.5 at 0.5 eV) | 37 K |

Scattering on electrons says the same: at 0.3 MeV 1 um of CuFeS2 needs a cross section ~100 times larger than 5 um of InAs (light mediator; loss function at zero wave vector). **So CuFeS2 has the easier contact and lattice, InAs the better signal: for the same amount of film x3.4 in kappa at 0.6 eV, x2.6 at 0.8 eV and equal at 1.0 eV. The trench walls help both.** The open question for InAs stays the 11.6 % mismatch.
**Next knob: selenium for part of the sulfur (`dft/cufesse.py`, queued 2026-12-28).** CuFeS2 is 2.6 % smaller than silicon and its valence top sits ~0.2 eV too deep on the neutral contact; selenium should help both. Measured cells: CuFeS2 a 5.292 A, CuFeSe2 5.525 A, one single phase up to 20 % selenium
(pressed powder, https://pmc.ncbi.nlm.nih.gov/articles/PMC11944033/; n-type there), so 20 % brings the mismatch from 2.6 to 1.7 %. The gap falls as well (0.53 -> 0.16 eV cited for the two ends), which costs step height: that balance is what the run decides.
**Lattice and gap (2026-12-29, PBE+U, `results/dft_cufesse.json`): half selenium fits silicon, and the gap hardly falls.**

| selenium | lattice constant (A) | mismatch to silicon | gap (eV) |
|---|---|---|---|
| 0 | 5.292 (measured, sets the scale) | -2.6 % | 0.55 |
| 25 % | 5.363 | -1.3 % | 0.48 |
| 50 % | 5.438 | +0.1 % (-0.4 % if the two measured ends are interpolated) | 0.50 |

One ordered arrangement each, so +-0.05 eV on the gaps. The cited 0.16 eV of CuFeSe2 belongs to another crystal structure (eskebornite). Catch: pressed powder splits into two phases at 40-60 % selenium; a film held by a silicon lattice that fits may not, to be shown.
**Band position (2026-12-29, stack of 4 + 4 metal planes, PBE+U): half selenium raises the valence top by +0.08 eV** (read at Cu +0.09, Fe +0.08, S +0.08; the same on the silicon spacing and on the own lattices). The conduction bottom rises by 0.03 eV. With the best estimate for CuFeS2 (0.5 +-0.2 eV below PBE+U) and the lift at the film side (+0.60 eV):

| contact at the silicon | Ev / Ec, CuFeS2 (eV) | Ev / Ec, half selenium (eV) |
|---|---|---|
| neutral | -0.20 / 0.35 | **-0.12 / 0.38** |
| aluminium-phosphorus | 0.00 / 0.55 | +0.08 / 0.58 (holes stay in a 0.08 eV pocket) |

Target: Ev between -0.05 and 0, Ec about 0.5. The neutral contact needs ~0.1 eV more shift, half of what plain CuFeS2 needs; the uncertainty of the starting value (+-0.2 eV) is larger than that. So the fit to the lattice is the main gain of selenium, the band position a small one.
**Absorption of the half-selenium mix (2026-12-29, `cufesse.py --stage optics`, `results/cufes2_reach.md`): about as plain CuFeS2, starting at 0.50 eV; dielectric constant 25, 4e3 per cm at 0.6 eV, 4e4 at 0.8 eV (plain: 1e4), 1.5e5 at 1.0 eV.** New in `cufes2_reach.py`: the field inside a layer with silicon on both sides, solved exactly.
A layer below ~40 nm feels the weaker screening of the silicon around it and absorbs 4 to 7 times more per volume than a thick film; at 0.05 um it is still 2 to 4 times. Gain over today's limits in kappa:

| film | gain at 0.6 / 0.8 / 1.0 eV |
|---|---|
| half selenium, flat 1 um, good crystal, 1 ns | x0.4 / x0.6 / x0.7 |
| half selenium, flat 5 um, good crystal, 10 ns | x0.6 / x1.0 / x1.3 |
| half selenium, 0.2 um on trench walls (50 um deep, every 2 um), good crystal | x1.4 / x2.5 / x3.3 |
| half selenium, 0.05 um on the same walls, poor film (74 % collected) | x1.1 / x1.7 / x1.9 |
| InAs, 0.2 um on the same walls, if its defect charge were removed | x4.2 / x3.3 / x2.6 |

**So trench walls are what makes this family worth building; flat films are not enough.** Not included: waves going back and forth between neighbouring films.
**Getting the holes out from between the trenches (2026-12-29, `scripts/trench_drain.py`): plain silicon ribs lose every hole, ribs with a little boron lose almost none.** The film conducts, so no field enters the ribs; a hole wanders ~8000 times against the walls before it leaves.
Each touch has a ~12 % chance (upper value) to be caught by the contact level, next to the film's electrons, and is then lost. Only trenches as shallow as they are wide would work. **Remedy: 5e14 boron per cm3 in the silicon that is trenched (ordinary epitaxial silicon, ~27 ohm cm).**
The film's electrons fill the boron atoms, and their charge makes the middle of the rib 0.22 eV better for holes than the walls. Holes then leave a 50 um deep rib in ~20 us at 50 K without touching a wall.

| boron (per cm3), ribs 1.5 um wide | middle against wall | hill where the rib meets the wafer (boron ends at the trench floor / 0.5 um deeper) |
|---|---|---|
| 2e14 | -0.09 eV | none / none |
| **5e14** | **-0.22 eV** | 57 meV / **none** |
| 8e14 | -0.35 eV | 129 meV / 3 meV |

Rules: the boron must reach ~0.5 um below the trench floor; the well must stay clearly below the step Ec(film) - Ev(Si) (0.4 to 0.5 eV), else free holes fill the ribs. Still lost: ~12 % at the one crossing from film to silicon.
Not checked: whether etching 50 um trenches and growing on their walls is compatible with the finished CCD on the other side, and charge at the bare trench corners.
Caveats: (1) PBE+U puts the valence top to +-0.3 eV, larger than the window; U itself matters little (U = 2 to 4 eV moves it by +0.18 against the metal and -0.06 eV against the sulfur potential);
(2) the thin stack has no gap in PBE (interface states overlap by 0.30 eV), so some charge moves across and shifts the line-up; (3) films of 4 planes each, only two middle planes used.
Sources: gap and PBE+U https://arxiv.org/abs/2208.08242 and https://arxiv.org/abs/1511.04753 (search extracts); epitaxy on GaP/Si(001) https://hal-ens.archives-ouvertes.fr/CESES/hal-04186997v1.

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
- ZnO (wurtzite) showed up in one electron stack next to zincblende layers. That mix is allowed by the in-plane match but is
  unlikely to grow well. **Growth-compatibility filter added (2026-12-14):** `stack.search` now pairs non-vdW crystalline
  layers only through facets with the same in-plane symmetry (square-square, hexagonal-hexagonal; `lattice.match(same_symmetry=True)`).
  A hexagonal net on a square one nucleates in rotational domains (GaN(0001) on Si(001): two domains at 90 degrees). vdW films
  are exempt. In the SrSn2As2 search, the (001) electron stacks lose GaN/Si(001) and GaN/GaAs(001) and now pass through a vdW
  layer (SrSn2As2 / ZnO / GaN / MoS2 or WSe2 / Si, max step 0.25 eV, unchanged). The (001) hole stacks and all (111) stacks are
  unchanged. `scripts/optimize_stacks.py` was rerun with the filter (`results/opt_SrSn2As2.*`, 2026-12-14). The best
  (001) electron stack is now SrSn2As2 / ZnO / GaN / WSe2 (or MoS2) / Si at CCE 0.60 with 0.2 eV interface dipoles (was 0.63 via
  GaN / Si(001)); without dipoles all (001) electron stacks still give CCE ~0. The (001) hole stacks still collect nothing
  (interface losses 0.99). The (111) bests are unchanged (e 0.68, h 0.68). The (001) hole layers changed from WSe2 / Ge to
  WSe2 / SiGe through data updates since 2026-12-10, not through the filter. Chemistry at each interface (oxide on arsenide,
  reactions with Si) and growth temperatures are still unchecked.
