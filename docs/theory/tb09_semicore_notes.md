# TB09 and semicore d states (plan E6), 2026-10-20

**Finding.** GPAW's TB09 always loads LDA setups (`gpaw/xc/tb09.py`, `get_setup_name() == 'LDA'`). In the stock `gpaw_data`
LDA setups the Ga/Ge/As/Se 3d and Te 4d shells are frozen in the core (In, Sb, Sn, Pb, Bi already have 4d/5d in the valence).
All TB09 results before 2026-10-20, including SrSn2As2 (As 3d frozen), used these stock setups. We generated LDA setups with the
semicore d in the valence (`~/opt/gpaw-setups-lda-sc`, `scripts/setup_env.sh`) and reran the calibration set
(`dft/benchmark/gap_benchmark.py <mat> tb09`, data `data/benchmarks/tb09_E/`). The self-consistent c is now recorded (`tb09_c`).

**Result (meV, SOC-corrected with the same QE Delta_SOC as before; experimental RT lattices, 8^3, 600 eV):**

| material | expt | TB09, stock setups (d frozen) | TB09, semicore d in valence | c (semicore) |
|---|---|---|---|---|
| Si | 1170 | 1236 (+6%) | 1236 (+6%) | 1.137 |
| Ge | 744 | 731 (-2%) | 762 (+2%) | 1.216 |
| GaAs | 1519 | 1572 (+3%) | 1622 (+7%) | 1.233 |
| GaSb | 812 | 787 (-3%) | 827 (+2%) | 1.209 |
| InAs | 417 | 588 (+41%) | 610 (+46%) | 1.230 |
| InSb | 235 | 292 (+24%) | 292 (+24%) | 1.208 |
| PbTe | 190 | 292 (+53%) | 171 (-10%) | 1.206 |
| SnTe (TI) | 180 | 68 (-62%) | 241 (+34%) | 1.183 |
| Bi2Se3 (TI) | 300 | 39 (-87%) | failed (SCF runaway, twice) | |

Controls: Si and InSb have no frozen shells and are unchanged (to 0.1 meV). Mean absolute relative error: sp3 (Si, Ge, GaAs, GaSb)
3.5% -> 4.2%; InAs/InSb 33% -> 35%; tellurides 58% -> 22%; all eight 24% -> 17%.

c values: ELK all-electron (Bartok & Yates 2019, GGA lattices) Si 1.13, Ge 1.21, GaAs/InAs 1.23, GaSb/InSb 1.20; ours with
semicore setups: 1.137, 1.216, 1.233/1.230, 1.209/1.208. They agree to <= 0.01.

**Is the change TB09-specific?** Plain LDA with the same two setup sets (SOC included): GaAs 242 (stock) -> 189 meV (semicore);
SnTe band gap 228 -> 273 meV. So the setups also move LDA, but by much less for SnTe (+45 vs +173 meV in TB09). A frozen core cannot
respond to the TB09 potential, which differs strongly from LDA near the nuclei; all-electron codes relax every shell, so the
semicore setups should be closer to the all-electron TB09. Caveat: for GaAs the semicore value (1622) is further from our estimate
of the WIEN2k TB09 value (about 1.52-1.54 eV with SOC, from secondary sources) than the stock value; the lattice constants and the
SOC adjustment of the published number are uncertain at the 0.05 eV level.

**Consequences.**
1. The calibration statement "TB09 strongly underestimates inverted gaps (SnTe, Bi2Se3)" was partly an artifact of the frozen
   Te 4d: with semicore Te, SnTe is overestimated (+34%). The Bi2Se3 rerun (Se 3d in valence) decides the second case.
2. SrSn2As2 TB09 used a frozen As 3d. Rerun with semicore As queued (`tb09_soc.py tb09 _sc`). If the TB09 ordering stays trivial,
   the r2SCAN/HSE06 vs TB09 split stands; if it flips, all three beyond-PBE methods agree on "inverted".
3. Default for TB09 from now on: semicore setups (closer to all-electron, c matches ELK).

**Bi2Se3 (2026-10-20).** TB09 with the semicore Se setup ran away twice (default and gentle mixing; total energies of -1e6..-1e8 eV).
Diagnosis with plain LDA: stock setups converge in 12 iterations; with the semicore Se setup LDA was still not converged after 37
iterations (energy moving by ~10 eV per step). So the generated Se setup (gpaw-setup defaults, rc(d)=1.6 bohr for a 3d state at
-53 eV) is the problem, not TB09. The As setup, generated the same way, behaves: LDA GaAs converges normally (189 meV, close to the
all-electron LDA+SOC value of about 0.2 eV), and GaAs/InAs/SrSn2As2 TB09 converge. Bi2Se3 is left out of the semicore set; fixing it
would need a hand-tuned Se setup and would still carry the large Bi SOC correction (-160 meV).

**SrSn2As2 with semicore As 3d (2026-10-20).** TB09+SOC, experimental structure, 8^3, same script (`tb09_soc.py tb09 _sc`):
gap at Gamma **12.6 meV** (was 26.1 with frozen As 3d), As-p weight VB/CB 0.60/0.02, Sn-s 0.36/0.19 (unchanged) -> still
**trivial**. c = 1.191. Data: `dft/SrSn2As2/runs/tb09_sc/`.
So the semicore treatment halves the TB09 gap but does not change the ordering. Status of the band ordering:
r2SCAN+SOC inverted (Gamma gap 47 meV), HSE06+SOC inverted (11 meV), TB09+SOC trivial (13 meV). HSE06 and TB09 put SrSn2As2 within
about 12 meV of the inversion transition, on opposite sides: the material is at the critical point to within the accuracy of DFT.
