# Making long DFT calculations shorter

Ways to spend less time on the same answer, each measured on this machine (4 cores, 15 GB) with the script named next to it.
The numbers are in `results/*.json`; DFT Studio shows them on its **Speed** page.

| What | Gain | Same answer? | Script |
|---|---|---|---|
| Use screw axes and glide planes in GPAW | quartz 1.8 times faster; 229 of 806 library crystals need fewer k-points, up to 3.1 times | yes, and the forces get better; **not** with hybrids | `shifted_symmetry.py` |
| Real wave functions when Γ is the only k-point (Quantum ESPRESSO) | Si64: 1.8 times faster, half the memory | yes | single run, see below |
| Start a relaxation from a guess for the stiffness of every bond | nine DFT cases: 1.0 to 4.3 times faster, 2.6 in the middle | yes, within 2 meV | `relaxation.py` |
| Processes, not threads | one process with 4 threads is 2.6 times slower than 4 processes | yes | `qe_scf_bench.py` |
| Local Thomas–Fermi mixing (SrSn₂As₂) | 10 % | yes | `qe_scf_bench.py` |
| Other solvers than Davidson | none: 1.2 to 2.4 times slower | yes | `qe_scf_bench.py` |
| Looser k-points for forces of semiconductors | spacing 1.4 times wider, about 2.7 times fewer points | within 0.1 %; **not** in metals | `force_grid.py` |
| Single precision for the early solver steps | 1.3 times on a small test problem | yes, 10⁻¹¹ eV | `mixed_precision.py` |

## 1. Symmetries with a shift

Many crystals repeat only after a turn combined with a shift along the axis. GPAW ignores these symmetries unless it is told
`symmetry={'symmorphic': False}`. This costs k-points. It also costs accuracy, which was the surprise: the real-space grid GPAW then
chooses does not fit the crystal, and the forces are wrong by an amount that stops relaxations from converging.

| Crystal | k-points | Time (s) | Error of the forces (meV/Å) |
|---|---|---|---|
| Quartz | 24 → 13 | 56 → 31 | 82 → 14 |
| Wurtzite ZnO | 24 → 21 | 10.6 → 11.4 | 54 → 7 |
| Rutile TiO₂ | 28 → 24 | 40 → 31 | not measured |
| Mg (hcp) | 95 → 95 | 22.7 → 25.7 | not measured |

With the same grid, both ways give the same energy (2·10⁻⁷ eV with PBE; also checked with LDA, r2SCAN, TB09, GLLB-SC, vdW-DF2, +U,
magnetic and with spin-orbit coupling).

**With hybrids the result is wrong, without a warning.** Selenium with HSE06 gives −18.97 eV instead of −24.43 eV. In GPAW 26.11
`new/pw/hybrids.py` turns the orbitals but does not apply the shift. DFT Studio therefore never uses these symmetries there.

The cell must be written with enough digits: with 8 decimals GPAW finds 2 of the 6 symmetries of quartz, with 12 all of them.

## 2. Which Quantum ESPRESSO settings matter?

`qe_scf_bench.py` runs the same self-consistent calculation with one setting changed at a time. All finished runs agree within 10⁻⁹ Ry
per atom, so only the time differs. SrSn₂As₂ with spin-orbit coupling, the better of two
runs (\*: only one run):

| Setting | Time (s) | Steps |
|---|---|---|
| 4 processes, no pools (baseline) | 82 | 13 |
| 2 pools / 4 pools | 94 / 84 | 13 |
| 2 processes with 2 threads | 119 | 13 |
| 4 pools, local Thomas–Fermi mixing | **75** | 11 |
| 4 pools, mixing 0.3 instead of 0.7 | 91 | 14 |
| 4 pools, larger Davidson subspace | 86 \* | 13 |
| 4 pools, RMM-DIIS | 102 \* | 14 |
| 4 pools, density from a coarse k-grid first | 109 \* | 12 |
| 4 pools, conjugate gradients | 153 | 15 |
| 4 pools, ParO | 197 \* | 13 |
| 1 process with 4 threads | stopped at 200 | – |

Repeats of the same run differ by up to 8 % (with threads 23 %), so differences below 10 % mean nothing. On four cores of one machine
pools do not help: the cores share the memory bandwidth whichever way the work is split.

For 64 silicon atoms at Γ the baseline takes 96 s; 2 × 2 threads 157 s; one process with 4 threads 249 s. Real wave functions
(`K_POINTS gamma`) took 54 s and 446 instead of 841 MB. That last one is a single run that is not in `results/`.

## 3. Relaxations

Every step of a relaxation is a full calculation, so fewer steps is time saved one to one. Force calls until the largest force is below
0.02 eV/Å:

| Case | BFGS (ASE default) | With line search | From stiff bonds | FIRE | Preconditioned L-BFGS |
|---|---|---|---|---|---|
| Cu, 31 to 499 atoms, classical | 13 to 16 | 6 to 7 | **4** | 33 to 36 | 9 |
| Si, 7 to 511 atoms, classical | 13 to 22 | 11 to 12 | **5** | 38 to 49 | 11 to 13 |
| Si vacancy, 31 atoms, DFT | 60 (703 s) | 31 (373 s) | **23** (270 s) | – | – |
| Strained GaAs with its cell, DFT | 19 (156 s) | 18 (112 s) | **5** (47 s) | – | – |
| Strained quartz with its cell, DFT | 28 (679 s) | 52 (1194 s) | **6** (160 s) | – | – |
| Quartz, DFT | 25 (136 s) | 27 (178 s) | **8** (50 s) | – | – |
| MoS₂ layer without one S atom, DFT | 13 (472 s) | 13 (495 s) | **6** (218 s) | – | – |
| Ethanol, DFT | 23 (142 s) | 30 (179 s) | **6** (33 s) | – | – |
| Benzene, DFT | 15 (138 s) | 25 (209 s) | **8** (61 s) | – | – |
| Graphene, DFT | 10 (71 s) | 15 (112 s) | **8** (53 s) | – | – |
| Rutile, DFT | 29 (384 s) | **24** (351 s) | 27 (367 s) | – | – |

BFGS starts with the same stiffness in every direction and learns the true one step by step. "From stiff bonds" starts from Pauling's rule: a
bond is as stiff as the electrons its two atoms can give it. The first step is then nearly right. Rutile gains nothing: it is close to an
instability, where one direction is much softer than any rule for bonds says. The line search helps where many atoms move together and costs
time where light atoms sit on stiff bonds.

The classical cases average three random displacements. A preconditioner made for large metals is no better here, and it failed to finish
the Si vacancy with DFT. DFT Studio starts from stiff bonds in all GPAW relaxations.

## 4. How dense a grid do forces need?

`force_grid.py` moves one atom by 0.02 Å. In Si and GaAs a k-point spacing of 0.28 per Å keeps all forces within 0.1 % of the converged
restoring force. In Al the same spacing leaves more than 10 %, and even 0.16 per Å still 3 %. Vibrations and defects in semiconductors
can therefore use a grid 1.4 times wider than energies need; metals cannot.

## 5. Mixed precision

`mixed_precision.py` solves the inner problem of a plane-wave code (lowest bands of kinetic energy plus local potential) with a block
Davidson solver, starting in single and finishing in double precision. For 8 atoms this is 1.28 times faster with the same eigenvalues
to 10⁻¹¹ eV; single precision alone stops at 3·10⁻⁵ eV. The gain should grow with the size, because large arrays no longer fit the
cache, but **sizes above 8 atoms have not been measured**. None of the three programs offers this today.

## 6. Where the time goes

`calibrate.py` fits the time of one self-consistency step to three terms, from the logs of finished runs:

    t = a · bands · N · log₂N  +  b · bands² · N  +  c      (N plane waves, per k-point)

| Program | a (ns) | b (ns) | c (ms) | Runs | 8 of 10 runs take |
|---|---|---|---|---|---|
| GPAW | 121 | 8 | 9 | 596 | 0.6 to 2.2 times the estimate |
| Quantum ESPRESSO | 92 | 11 | 7 | 44 | 0.6 to 3.1 times |

Per step, r2SCAN costs 2.5 times and HSE06 about 470 times as much as PBE. Spin-orbit coupling makes a step of Quantum ESPRESSO 8 times as long. The constants are in `dft_studio/data/cost.json` and give the
time estimates in DFT Studio. Many of these runs shared the machine with others, which is why the spread is wide.

## 7. Mixing for TB09

TB09 is a potential without an energy, and its strength follows the average of |∇n|/n over the whole cell. With GPAW's own mixing the
density then often never settles: silicon failed at 6 of 14 combinations of cutoff, k-points and empty bands. The numbers are the steps
until the density changes by less than 10⁻⁵, for primitive cells:

| Crystal | GPAW's mixing | Pulay, 0.25, 3 steps of memory |
|---|---|---|
| Si, 300 / 450 / 500 eV | fails at some of them | 24 / 22 / 25 |
| InP, PbTe, SrSn₂As₂ | 35, 29, 31 | 20, 28, 32 |
| MoS₂, ZnO | 49, 58 | 44, 26 |
| NaCl, LiF | 34, 40 | 51, 86 |
| NiO with moments | 60 | fails |
| Graphite | fails | fails |

Where both settle the gaps agree to 0.001 eV. DFT Studio uses the second one, except with two spins.

Empty space is a different trouble, and mixing does not cure it. A single layer of MoS₂ settles in cells 8 to 13 Å high, with the same gap of
1.80 eV in all of them, and not in cells of 15 and 23 Å. A layer of BN did not settle at any of the four heights tried, 4 to 20 Å. Studio therefore recommends other
functionals there.

## What was not measured

- `composite.py` (adding up cheap calculations instead of one expensive one) is written but **has not been run**.
- GPUs, more than four cores and more than one node. On a cluster the parallel settings behave differently: there k-point pools are the
  first thing to use, because groups of k-points hardly talk to each other. The solver ranking can change with the number of bands per core.
