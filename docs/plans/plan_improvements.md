# Improvement plan (2026-10-18)

Goal: make every computed band structure, gap, loss function and DM rate agree with published data / experiment to a stated
tolerance on known materials (Si, Ge, GaAs + the narrow-gap calibration set), carry the fixes to SrSn2As2, and settle the
SrSn2As2 band ordering with a method that is right on the known materials.

Resources: 4 cores, 15 GB RAM, container restarts possible (all long jobs resumable, results synced to git every 30 min).
Order = value per CPU-hour; heavy-memory jobs (HSE, GW) only after the ZPR frees memory.

## A. Known materials (validation)

| # | Item | Why | Cost | Status |
|---|------|-----|------|--------|
| A1 | Scissor-shifted PBE/r2SCAN curves on every V_bands plot | shows the error is a near-rigid CB shift (shapes right) | plotting | todo |
| A2 | HSE06+SOC Si (q-grid 4^3 convergence), GaAs, Ge (QE) | hybrid accuracy on known gaps; checks QE-EXX settings before SrSn2As2 | 4 cores, after ZPR | queued |
| A3 | G0W0@PBE Si (GPAW) | reference-quality gap | 3 cores, after ZPR | queued |
| A4 | QE self-consistent SOC band paths for PbTe, SnTe, Bi2Se3, InSb, GaSb | replaces GPAW nscSOC curves that are wrong near the gap for Pb/Bi | 1 core, now | todo |
| A5 | Si ELF near-gap sensitivity (broadening 0.05/0.2 eV, 12^3 grid) -> near-gap rule; then Ge (DarkELF recipe) | our ELF matches DarkELF <=10% above 5 eV but near-threshold rates are 1.3-7x high | 1 core | running |
| A6 | Rates from OUR Si/Ge ELF vs DarkELF, tolerance table | end-to-end DFT->rate validation | analysis | after A5 |
| A7 | Gap table vs experiment with zero-point renormalisation (literature ZPR) | measured gaps include ZPR (-30..-60 meV), static DFT does not | analysis | todo |

## B. SrSn2As2

| # | Item | Why | Cost | Status |
|---|------|-----|------|--------|
| B1 | Matched-settings recomputation of each published band structure: Inzani (PBE+SOC at their relaxed structure), Gibson (TB09, done), JHU (r2SCAN no SOC at their structure: need their CIF) | turns visual differences into same-settings agreement; isolates structure vs functional effects | 1 core x ~1 h each | Inzani todo; JHU needs structure |
| B2 | Direct-DFT full-path bands (r2SCAN+SOC, PBE+SOC, expt structure) as the main curves instead of the Wannier model | the Wannier model has 14-23 meV rms near Gamma and fails near the pocket | 1 core x ~1-2 h | todo |
| B3 | HSE06+SOC at Gamma, ring, L (QE) | decisive for trivial vs inverted (semilocal and TB09 disagree; both have known biases) | 4 cores, after ZPR, after A2 settings check | queued |
| B4 | ZPR (special displacement, fixed force constants) | +/-15 meV budget item; can flip a 25-45 meV gap | running | running |
| B5 | Z2 from parity eigenvalues at the 8 TRIM (Fu-Kane; inversion-symmetric) for each functional | rigorous topology instead of orbital-character heuristics | QE/GPAW wavefunctions, small | later |
| B6 | Apply the near-gap ELF rule from A5 to the SrSn2As2 full ELF / reach | the same broadening/sampling issue affects narrow-gap materials most | analysis | after A5 |

## C. Write-ups (after each block)
T6 (validation), T3 (SrSn2As2 bands, matched comparisons, HSE, ZPR, topology), T5 (reach with corrected near-gap ELF), logbook,
HANDOFF. Review agent pass on numbers before each push of LaTeX.

## Open requests to the user / JHU
- JHU's exact structure (lattice + internal z) and settings for their r2SCAN plot (needed for B1).

## D. NEXT FOCUS after HSE06+SOC (user, 2026-10-19): the dielectric function / loss function

| # | Item | Why | Status |
|---|------|-----|--------|
| D1 | Clean Si (and Ge) loss-function reruns with the TB09 sanity check; broadening eta -> 0 extrapolation; fix or replace the tetrahedron path (GPAW refused the scissor) | near-threshold rates were 1.3-7x off DarkELF and driven by Lorentzian tails | queued |
| D2 | eps_inf / optical eps(omega) of Si, Ge, GaAs vs experiment (ellipsometry, refractive index), with and without local fields | absolute screening check, independent of DarkELF | todo |
| D3 | SrSn2As2 background kappa: k-convergence (12^3), tetrahedron on an IBZ-vertex grid, functional dependence (r2SCAN vs TB09 vs HSE) | kappa enters the reach as kappa^1.2-1.7 | todo |
| D4 | SrSn2As2 full DFT ELF with the near-gap rule from D1 (B6), denser k near Gamma, SOC effect (BSE+ test extended), anisotropy (directional ELF) | the >=1 MeV reach may be optimistic | todo |
| D5 | Joining k.p and DFT ELF: check continuity at omega_c, sum rules (f-sum, Kramers-Kronig) on the combined function | removes the omega_c dependence of the heavy-mediator reach | todo |
| D6 | Free carriers in the dielectric function (Mermin/Lindhard with DFT bands) for realistic hole densities | defects make real crystals metallic | partly done (T5) |

## E. TB09 VALIDATION ON KNOWN SEMICONDUCTORS (user, 2026-10-19): runs AFTER HSE06+SOC, BEFORE plan D (dielectric)

Question: does TB09 (= mBJ) give accurate gaps for ALL validation materials, so it can replace the scissor for DM rates?
Starting point (GPAW TB09 grid gaps, SOC-corrected, vs expt): Si +66 meV (+6%), Ge -13 (-2%), GaAs +53 (+3%), GaSb -25 (-3%),
InSb +57 (+24%), InAs +171 (+41%), PbTe +102 (+53%), SnTe -112 (-62%), Bi2Se3 -261 (-87%).
-> good for sp3 semiconductors with gaps >~0.7 eV; poor for narrow-gap III-V and the Pb/Sn/Bi chalcogenides (topological/near-inverted).

| # | Item | Why | Cost | Status |
|---|------|-----|------|--------|
| E1 | DONE (docs/theory/tb09_code_check_notes.md): our TB09 = published mBJ within ~0.05 eV for Si(+0.08, grid), Ge, GaAs, GaSb, InAs, InSb, SnTe -> the InAs/InSb overestimate and SnTe underestimate are the FUNCTIONAL's; PbTe/Bi2Se3 no verified reference (suspect our Pb/Bi SOC). Cross-code check: our TB09 gaps vs published WIEN2k mBJ (Tran-Blaha 2009; Koller 2011/2012; Kim 2010 for III-V with SOC; mBJ for Bi2Se3/PbTe/SnTe), incl. published c values | separates code/PAW-setup error from functional error (as done for r2SCAN) | literature, no CPU | running (agent) |
| E2 | Self-consistent c per material (from GPAW logs) vs published c; gap vs c scan (c = c_sc +-0.05) for InAs, InSb, PbTe, SnTe, Bi2Se3 | the InAs/InSb overestimate and chalcogenide failures may be c-driven | 1 core, minutes per point | todo |
| E3 | k-grid / CBM-location convergence of the TB09 gaps (Si Delta-min at 0.85 X is off the grid; denser + shifted grids) | grid gaps are upper bounds for off-grid band edges | small | todo |
| E4 | TB09 band paths for all 9 materials: (a) cheap diagnostic: in-memory fixed_density keeping the SCF tau/c; verify on grid points; (b) else shifted-grid SCFs through path points. Add TB09 curves to the V_bands plots vs published bands; valley order (Ge L/Gamma/X), VB widths, effective masses | TB09 is known to distort VB widths and masses; masses enter the DM rate | 1-4 cores, ~h | todo |
| E5 | (priority: PbTe/Bi2Se3 have no verified mBJ+SOC reference; SnTe matches published 0.13 eV at a=6.29 A, very lattice-sensitive) SOC treatment under TB09 for Pb/Sn/Bi compounds: our nscSOC + QE correction vs published mBJ+SOC; self-consistent SOC test for SnTe/Bi2Se3 | decide whether the chalcogenide failures are SOC-treatment or functional | small-medium | todo |
| E6 | FOUND 2026-10-19: GPAW TB09 always loads LDA setups (gpaw/xc/tb09.py get_setup_name='LDA'); our runs used stock gpaw_data LDA setups with Ga 3d / Ge 3d / Te 4d FROZEN (the 3d-semicore setups were PBE and never used by TB09); the QE SOC correction was derived with PBE setups. Fix: generate LDA setups with semicore d in valence (gpaw-setup -f LDA -c ...), rerun Ga/Ge/In compounds; log c (calc.hamiltonian.xc.c) in every TB09 run. Setups (Ga/In 3d, Pb/Bi 5d semicore) and lattice-constant (T) sensitivity of TB09 gaps | TB09 is more sensitive to volume than PBE | small | todo |
| E7 | Summary: MAE/MARE per class (PBE / r2SCAN / TB09 / HSE / GW), verdict when TB09 can replace the scissor; update T6 assessment + logbook; consequences for the SrSn2As2 TB09-trivial verdict (Sn/As s-p gap, closest analogues InSb/InAs) | | analysis | todo |

## Status 2026-10-20
- B3 done: GPAW HSE06+SOC SrSn2As2 (k4, 400 eV): inverted, 11.4 meV at Gamma. A3 done: Si G0W0@PBE 1227 meV (static-lattice target ~1230).
- E6 done (TB09 semicore setups; SrSn2As2 TB09 semicore As: trivial 12.6 meV).
- A2: QE HSE06 nq=2 is unconverged (Si 1570, Ge 1053, GaAs 1560 meV; Si nq=4 OOM-killed). Replaced by GPAW HSE06 with the SrSn2As2
  settings (k4 = q4, 400 eV; dft/benchmark/gpaw_hse_gap.py) for Si, GaAs, Ge: validates the SrSn2As2 hybrid setting directly. Running.
