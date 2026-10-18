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
