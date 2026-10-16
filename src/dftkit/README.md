# dftkit — fast, calibrated DFT band gaps & DM-relevant properties (architecture skeleton)

Goal: candidate structure in → gap (direct/indirect, k-location, error bar), band-edge params (v, masses,
inversion), ε∞, ELF → DM figure of merit out, in hours, resumable, calibrated on experiment.

```
structure.py   intake: CIF/ASE → standardized primitive cell (spglib), k-path (seekpath), Zintl/oxidation +
               radioactivity sanity checks
settings.py    method presets on the accuracy–cost ladder (PBE, PBE+SOC, r2SCAN, mBJ, HSE-ACE, DDH, G0W0)
               + auto-convergence policy (ecut from pseudo hints, k-spacing densified for small gaps)
backends/qe.py Quantum ESPRESSO input writers / runners / parsers (wraps dft/SrSn2As2/qeio.py logic)
workflow.py    resumable DAG of Steps (relax → scf → nscf → wannier → analysis); each Step hashed + cached
cache.py       run database (JSON/SQLite): input hash → status, outputs, parsed results
wannier.py     Wannier90 driver + interpolation (bands, velocities, optical matrix elements anywhere in BZ)
gaps.py        whole-BZ gap finder (Wannier grid + local refine), direct/indirect, k-location, inversion check
kp.py          k·p / BHZ fitting (moved from dmtargets.qe_tools) and k·p-based ELF
benchmark.py   calibration set (exp. gaps), per-method systematic error → corrected gap ± σ
report.py      notebook + LaTeX table/figure export
```
Status: skeleton (interfaces + docstrings). Implement in milestone order M2→M5 (see latex/sections/09_dft_roadmap.tex).
