# HANDOFF — project state for resuming work (keep this file current)

_Last updated: 2026-10-16 22:25 UTC (narrative; live block auto-updates). Branch: `claude/confident-volta-2bnwqq`._

<!-- AUTO-STATUS:BEGIN -->
### Live status (2026-10-17 13:40 UTC, session 2)
**BEST ESTIMATE (experimental lattice + experimental z from COD 1008468):**
- r²SCAN+SOC (GPAW): E_g,ind = 39 meV (VB ring k≈0.03 Å⁻¹, CB Γ), direct 45 meV, Γ gap 46, still inverted (M = 0.023 eV),
  A_∥ = 0.90 eV·Å → v_∥ ≈ 4.6e-4 c, pocket +79 meV (irrelevant). ≈ JHU r²SCAN 20–30 meV.
- PBE+SOC (QE): E_g,ind 13 meV (pocket), direct 83, Γ 147.
- Earlier numbers (55 meV r²SCAN, −10 meV PBE) used PBE-relaxed z(As) — superseded. Strain: pocket ~45 meV per 1%.
- RUNNING: κ at the experimental structure (GPAW r²SCAN RPA, 4 MPI): K = 8 then 12 (`gpaw/eps_expt_k*.log`).
  Earlier κ (relaxed z): 8³ κ_bg,x 18.7 / z 11.6 (LF), x not converged.
- κ_bg (8³, expt structure, LF): x 19.6, z 11.5 (`runs/kappa/kappa_r2scan_expt_k8.json`); 12³ RUNNING (relaunched 15:11 UTC after a silent death at start; `setsid` now; `gpaw/eps_expt_k12.log`, ~5 h → ~20:00 UTC).
- v_z from r²SCAN kz line: A_z 1.03 eV·Å → v_z ≈ 5.2e-4 c ≈ v_∥ → nearly ISOTROPIC 3D Dirac (not quasi-2D).
- k.p (BHZ) reach `s8_srsn2as2_kp_reach.py`: CONVERGED (NK 50/80/110 identical to 2 digits): light 1.2e-41/5.4e-42/1.7e-40 (30k/100k/1M), heavy@1MeV 8.3e-36, kappa_abs 2.3e-16 — 2–5× better than massive Dirac.
- DM reach (`src/analysis/s7_srsn2as2_dft_reach.py` → `data/calculations/srsn2as2_dft_reach.json`): light 5.3e-41/1.2e-41/3.1e-40 cm²
  (30 keV/100 keV/1 MeV), heavy@1MeV 3.8e-35, κ_abs ~4e-16. 5–25× weaker than old layered model, 4–30× better than ZrTe5.
- **T5 findings (2026-10-17):** k·p reach light 1.16e-41/5.43e-42/1.69e-40 (30k/100k/1M), heavy@1MeV 8.37e-36 (LOWER BOUND, ω_c-limited),
  κ_abs 2.36e-16; uncertainty ×0.13–15 at 30 keV (gap-dominated). CORRECTION: s8's "k·p beats Dirac at 1 MeV" was a Dirac-cutoff artefact
  (Dirac Im stops at 0.187 eV < ω_c and its Re double-counts κ_bg); like-for-like, curvature helps near threshold (4.7× at 30 keV) and hurts at
  high mass. Free carriers (full reach): ≤3% change for p ≤ 1e17 cm⁻³ → target p ≲ 1e17; at 1e21 light 1.5–8× and absorption ~14× weaker.
  Reach ∝ κ^p with p ≈ 1.2–2 (not κ²). Quick estimate with DFT optical ELF above ω_c: heavy@1MeV improves 1e2–1e4× → full DFT ELF(q,ω) is task #11.
- **Methodology review (2026-10-17, after T1–T4):** implementation is validated; problems are priorities/modelling:
  (1) real crystals are p-type metals (1e21) → intrinsic signal only for p ≲ 1e18 → defect (V_Sn) calc belongs early in the pipeline;
  (2) numerics converged to ~1 meV but systematics ±30 meV → need CALIBRATION on measured-gap sister compounds (SrCd2Sb2 0.63,
      SrCd2As2 ~0.2, BaCd2As2 ~0.4 eV; roadmap M2, skipped) + compute ZPR (ZG.x);
  (3) structure: use expt structure + uncertainty; never relax z with a functional at a lattice it doesn't favour;
  (4) reach: ELF set to 0 above ω_c=0.3 eV and k·p only for small q → reach for m ≳ 300 keV (esp. heavy mediator) is a LOWER BOUND;
      need full DFT ELF(q,ω) (GPAW finite-q RPA; EXCEED-DM cross-check) joined at ω_c;
  (5) get raw data/settings from JHU instead of digitizing; resolve Inzani v_z definition.
  Proposed order (awaiting user OK): full-range DFT ELF → V_Sn defects/carrier density → functional calibration → ZPR → Wannier/κ polish.
- **T3 findings (2026-10-17):** JHU "r²SCAN 20–30 meV" band plot (ccd_discovery_summary) has NO SOC (unsplit Γ doublets; matches
  our no-SOC r²SCAN; its 21 meV = k-path spacing at a band crossing). E_g = 39 ± 30 meV (functional ±20, z ±14, ZPR ±15);
  v_∥ = (4.7 ± 0.3)e-4 c (fit-window and x/y dependent). Wannier 6³ fails symmetry/accuracy checks → only for locating edges.
  Our PBE equilibrium lattice = +1.50% (E–V fit), confirming the Inzani-lattice explanation.
- **T2 findings (2026-10-17):** (a) with SrSn2As2 parameters A²≈2MB → ring tiny (k0=0.003 Å⁻¹); the inversion acts via a VB
  "Mexican hat" (D+B > A²/2M), VBM at 0.028 Å⁻¹, indirect 41.9 meV (DFT 39); spectral weight near the gap 2× Dirac, JDOS 3–5×.
  (b) **Free carriers: p = 1e21 cm⁻³ (m*=0.2) → screened ω_p ≈ 0.59 eV; Mermin term suppresses the gap-region ELF ~30×; intrinsic
  response survives only for p ≲ 1e18 cm⁻³.** → hole density is a hard materials requirement (defect control of V_Sn).
  (c) exciton binding ~2–3 meV (m*≈0.2). Library: fixed kk_real_from_imag rounding bug (+test); OPEN: _dirac_I Im part 1.4% error
  just above threshold (use closed form); dirac_eps cuts Im for q>2Λ but dirac_eps_aniso/absorption do not (make consistent).
- OPEN (from T1 validation): reach scripts s4/s6/s7/s8 end the ω grid at 1.2·E_c past the model ELF's hard cutoff → first-order
  integration error up to +5.9% (heavy, 1 MeV), +1.6% (light). Fix: end ω grid exactly at E_c (or WC). Apply when reach is next rerun.
- NEXT: (1) BHZ/k·p ELF including the inverted ring (should raise the reach); (2) κ 12³ → update s7; (3) notebooks 07–09;
  (4) LaTeX §07 rewrite with final numbers; (5) docs/theory updates.

## 0. RESUME HERE (session ended 2026-10-17 ~00:15 UTC; the compute container is gone)
1. `bash scripts/setup_env.sh $HOME/opt`  (~30–40 min: apt deps, QE 7.3.1 + QE-libxc builds). `export QE_BIN=$HOME/opt/qe/bin`.
2. `bash dft/SrSn2As2/resume.sh` → redoes scf_soc (wavefunctions were not saved) then bands_soc, then sensitivity.py, then no-SOC stages, in `$HOME/work/SrSn2As2`.
   Already DONE and in `dft/SrSn2As2/runs/`: scf_soc.out, fine_soc.out (v_F fit). bands_soc was ~25% done → lost.
   Apply speed tweaks first if desired (nbnd 76, ecut 70 for bands — see roadmap §Speed-up).
3. Meanwhile: M2 benchmarks (r2SCAN/mBJ with `$HOME/opt/qe_xc/bin`), Wannier (M3: `dft/SrSn2As2/run_wannier_chain.sh` / `wannier_run.py N [stages]`), and flesh out `src/dftkit/` (skeleton exists). setup_env.sh now builds Wannier90 too.
4. Copy finished outputs to `dft/SrSn2As2/runs/`, run `python src/analysis/srsn2as2_bands.py`, update LaTeX §07 + logbook, push often.
5. **Wannier module ready (M3 head start):** `src/dftkit/wannier.py` = QE→Wannier90 input writers (`win_file`, `pw2wannier90_input`, `srsn2as2_setup(atoms, efermi=10.3225)` → Sn s,p + As p spinors, num_wann=28, frozen window E_F±1 eV) + pure-Python `WannierTB` (reads seed_hr.dat; `find_gap` = whole-BZ VBM/CBM/direct-gap search, `velocity` in eV·Å). Tests: `pytest src/tests` (10 pass). Next: build Wannier90 3.x from GitHub (add to setup_env.sh), nscf 6×6×6 full BZ (nosym/noinv, nbnd≈90) → `wannier90.x -pp` → `pw2wannier90.x` → `wannier90.x` → `WannierTB.find_gap(nocc=68)` settles the ~30 meV L-valley indirect-gap question without the slow band path.
6. The old `scripts/auto_status.sh` RUN_DIR default points to the dead scratchpad → run it with `RUN_DIR=$HOME/work/SrSn2As2`.

## 1. Who / what
- **User:** Dylan Rosenmerkel (JHU, CCD Discovery project: Skipper CCDs + new low-gap materials).
- **Role requested of Claude:** a dark-matter physicist with materials-science skills. The job is to find
  materials that are especially sensitive to sub-GeV/MeV DM, document everything, and run calculations.
- **User preferences (important):**
  - Explain everything **from basic to advanced**.
  - **Push periodically**.
  - Keep exploratory calculations in a scratchpad until they are concrete.
  - **Jupyter notebooks for all calculations** (`notebooks/`).
  - **LaTeX for Overleaf** (`latex/`), with a **running logbook** (`latex/sections/00_logbook.tex`,
    newest entry first) of everything we discover together.
  - Markdown docs in `docs/theory/` exist too. LaTeX is now the primary write-up.

## 2. What is done (all pushed)
- Literature read: every PDF in `docs/`, plus the two group decks in `docs/Group Meetings/`.
  - Notes: `docs/theory/00_literature_notes.md`
  - Slide review: `docs/theory/04_group_slides_review.md`
- Docs: `docs/theory/01_light_dm_models.md`, `02_material_criteria.md`, `03_calculations.md`.
- Library `src/dmtargets/`:
  - halo, kinematics, dielectric models (Lindhard/Mermin, 3D gapped Dirac iso/aniso,
    **layered 2D-massive-Dirac stack** with analytic KK);
  - rates (ELF → scattering/absorption reach), thermal, hydrogenic, radioactivity;
  - `qe_tools.py`: QE parsers and `fit_dirac`.
  - Tests: `python -m pytest src/tests` (7 pass).
- Results: `data/calculations/*.json`; figures in `docs/theory/figures/` and `latex/figures/`.
- Notebooks 01–05 (model calculations), generated by `notebooks/make_model_notebooks.py` and executed.
- LaTeX: `latex/main.tex` + `sections/` (00 logbook, 01 basics, 02 models, 03 detection physics,
  04 criteria, 05 model calcs, 06 DFT methods, 08 group review, A code). `sections/07_srsn2as2.tex` exists (structure/convergence/relax filled; placeholders %SRSN2AS2-BANDS/VF/KAPPA/REACH% to fill; add a table with \label{tab:srsn2as2}). LaTeX compiles (17 pp, `cd latex && latexmk -pdf main.tex`); `latex/main.pdf` is committed.

## 3. Key findings so far (model level)
- Thermal floor: E_g/k_BT_op ≳ 125 for < 1 thermal carrier / kg-yr.
- Kinematic gate: Dirac/Kane band velocity must be below v_DM,max = 2.6e-3 c. Optimum is v_F ≈ (1–5)e-4 c.
  InSb and HgCdTe are kinematically forbidden for scattering.
- Reach ∝ κ^~1.7 (κ = background dielectric constant). κ is the biggest lever, which is **why we are
  computing κ and v_F for SrSn2As2 with DFT now**.
- Layered SrSn2As2 model (κ = 25 *assumed*): about 2e-42 cm² at 30–100 keV (light mediator), ~100× better
  than ZrTe5.
- Radioactivity flags:
  | Source | Activity |
  |---|---|
  | Cd compounds (113Cd) | ~1 Bq/kg |
  | Eu5In2Sb6 (115In) | 33 Bq/kg |
  | KNa2Bi, CsK2Sb (40K) | kBq/kg |
  | Sm compounds (147Sm) | ~4e4 Bq/kg |
- Group slides: only closed-shell M (Zn, Cd, Hg, Sn) give gaps. Eu/Sm/Yb need DFT+U. Cd/Zn compounds
  were computed in the wrong prototype (R-3m vs P-3m1). SrHg2As2 has a Dirac-like crossing.
  SrSn2Sb2 gap ~0.1 eV in the slides vs "20–30 meV" in the CCD summary — unresolved.

## 4. In progress: DFT for SrSn2As2 (task: compute κ and v_F)
- **Environment (ephemeral! re-create with `bash scripts/setup_env.sh`):**
  - QE 7.3.1 built from source. In the old session it was at
    `/tmp/claude-0/.../scratchpad/dl/qe/bin`.
  - Do **not** use apt `quantum-espresso` 6.7: it crashes ("buffer overflow") reading UPF v2.
- Pseudopotentials: PseudoDojo v0.4 PBE **FR** ONCV (`dft/SrSn2As2/pseudo/`, from
  github.com/PseudoDojo/ONCVPSP-PBE-FR-PDv0.4).
  - pseudo-dojo.org, COD, Materials Project, OQMD and AFLOW are **blocked** by the network policy.
  - GitHub is OK.
- Structure:
  - Lattice: a = 4.204 Å, c = 26.728 Å (COD 1008468 / Eisenmann & Klein 1991, found via web search),
    R-3m, 5-atom rhombohedral cell.
  - Start positions: z(Sn) = 0.2102 (NaSn2As2 value), z(As) = 0.409 (chosen to give Sr–As = 3.16 Å,
    as quoted in the May slides).
  - The internal z values are being relaxed with PBE (no SOC) at the fixed experimental lattice.
- Convergence (no SOC, k 6³): 70→90→110 Ry gives forces converged to < 1e-4 Ry/bohr. **Production
  ecut = 80 Ry, k = 8×8×8.**
  Files: `dft/SrSn2As2/convergence/`.
- Code (`dft/SrSn2As2/`):
  - `qeio.py` (input writer);
  - `kpaths.py` (seekpath hR1 path Γ–T–H2|H0–L–Γ–S0|S2–F–Γ, same as the group slides, plus fine
    Cartesian x/y/z lines through Γ);
  - `pipeline.py` (stages: relax → scf_soc → bands_soc → fine_soc → scf_nosoc → bands_nosoc;
    writes `relaxed.json`);
  - `dielectric.py K stage…` (scf_fixed → ph_eps [ph.x epsil, ion-clamped ε∞ + Z*]; nscf_full →
    ipa_eps [epsilon.x]).
- **Relax DONE (stopped manually at |F|=0.0014 Ry/bohr):** z(Sn)=0.20861, z(As)=0.40651 → Sr–As 3.12 Å, Sn–As 2.79 Å, Sn–Sn 3.30 Å. Files: `dft/SrSn2As2/relax/` (relaxed.json must be copied next to pipeline.py before re-running later stages).
- **Now running:** `python pipeline.py scf_soc fine_soc bands_soc scf_nosoc bands_nosoc` (started 21:55 UTC).
- **Older status:**
  - `pipeline.py` was running in the old scratchpad, on relax ionic step 1 (|F| = 0.052 Ry/bohr).
  - **No results copied into the repo yet.** If the old scratchpad is gone, re-run from
    `dft/SrSn2As2`: `export QE_BIN=...; python pipeline.py` (needs `pseudo/` with the
    *original* UPFs — present).
  - Wall time: about 9 s per SCF iteration without SOC. With SOC expect about 30–40 min per SCF,
    and about 1 h for bands.

- Notebook 06 (structure/convergence/relax) done; generator `notebooks/make_dft_notebooks.py` (add 07-09 there).
- scf_soc DONE (E=-807.91525 Ry, EF=10.3225 eV): on the 8^3 grid VBM at Γ, direct gap at Γ 192 meV, CBM elsewhere (k index 24) → apparent indirect gap 122 meV (coarse grid; confirm with bands/fine lines). fine_soc running (23:00: k-point 22/37 per pool → done ~23:35 UTC; bands_soc ~1.5-2 h after). Analysis script ready: `src/analysis/srsn2as2_bands.py` (reads dft/SrSn2As2/runs, writes data/calculations/srsn2as2_dirac.json + latex/figures/srsn2as2_*.png).

- **fine_soc DONE → v_F RESULT (PBE+SOC, BHZ fit |k|≤0.08 Å⁻¹, `data/calculations/srsn2as2_dirac.json`, fig `latex/figures/srsn2as2_fine_lines.png`):**
  in-plane **inverted (camel-back) band edge**: M≈0.094 eV (gap at Γ 189 meV), ring of min direct gap ≈100–107 meV at |k|≈0.055 Å⁻¹;
  A_x=0.79, A_y=0.91 eV·Å → **v_∥≈(4.0–4.6)e-4 c**; along z: A_z≈1.2 eV·Å (v≈6e-4 c) but CB nearly flat (m*≈2.6 m_e) — z velocity parameter
  is NOT small (contrasts with Inzani's no-SOC v_z=2e-6c) → treat as anisotropic 3D inverted Dirac; check with Γ–T segment of bands_soc.
  Caveat: scf_soc 8^3 grid has a CB state at k-index 24 (zone boundary) at 10.3735 eV < ring CBM 10.431 → global indirect gap may be only ~30 meV (VBM 10.343 on ring). Confirm with bands_soc.
- Comparison with docs/: Inzani PBE+SOC 57 meV indirect (TI), HSE+SOC 70 meV direct (trivial), r2SCAN (CCD summary) 20–30 meV, May slides ≲50 meV — consistent with our inverted edge. Inzani's quoted v_F=3.1e-4 c conflicts with their own 3.7–4.3 eV·Å (=1.9–2.2e-3 c); our fit: A=0.8–0.9 eV·Å (4–4.6e-4 c) sets ring gap; radial velocity 2Bk0≈2.8 eV·Å (1.4e-3 c). Model-level reach used 3.1e-4 c → must redo with k·p ELF.
- **Gap reconciliation (user asked):** main difference = gap definition. 8^3 SCF shows CB valley at/near L (10.374 eV) ~60 meV below ring CBM; VBM on in-plane ring (10.343) → **global indirect ≈30 meV** (matches r2SCAN 20–30, Inzani PBE+SOC 57 indirect); direct ring ≈100 meV; Γ 189 meV. Sensitivity tests queued (`sensitivity.py`: k6 baseline, lattice +1.5%, −1%, unrelaxed z) via `queue_after_bands.sh` (pauses pipeline after bands_soc, runs tests, then no-SOC stages). r2SCAN: building QE+libxc at `dl/qe_xc` (nice, make_xc.log) → run r2SCAN+SOC like-for-like (input_dft='r2scan' needs libxc: 'XC-000I-000I-000I-000I-497L-498L'? check QE docs: input_dft='r2scan' works with libxc build).
- Next idea: build an ELF directly from the fitted k·p (BHZ) model (ring band edge → 1D-like JDOS onset, good for absorption).

## 4b. PRIORITY AFTER CURRENT SCAN — become fast & accurate at DFT/band gaps (user's stated goal)
**Literature (2026-10-17):** 25 PDFs added in `docs/Literature/{SrSn2As2 family, DFT Methods, DM Rate Calculations}/`
(arXiv IDs API-verified), notes in `docs/theory/00_literature_notes.md` §F, bib entries in `latex/references.bib`. Key facts:
no measured SrSn2As2 bulk gap; grown ASn2Pn2 crystals are p-type METALS (Sn vacancies, ~1e21 holes); mBJ/HSE give trivial,
PBE/LDA inverted; ZPR in TIs 10–20 meV (either sign); EXCEED-DM + Chen 2022 SOC protocol = full-wavefunction cross-check.
JHU r²SCAN 20–30 meV: no public source found. Paywalled items (Rong 2017 Sci. Rep., Shinozaki 2021 ChemRxiv, …) listed by DOI.
**User goal (restated 2026-10-17):** efficient, fast AND accurate DFT on materials, including new/unmeasured ones, with a pipeline
directly to DM sensitivity for different DM models (scattering light/heavy mediators, absorption, ...). Every new method should
be judged on accuracy-per-CPU-hour and be automatable.
**Pipeline as validated on SrSn2As2 (2026-10-17) — the template for `src/dftkit`:**
 1. Structure: EXPERIMENTAL lattice + internal coordinates (COD; PBE relaxation of z(As) alone moved the gap by tens of meV).
 2. QE PBE+SOC SCF (cheap) → Wannier (32 WFs) → whole-BZ band-edge candidates → direct-DFT spot check + pattern search
    (`edge_descent.py`) — finds off-symmetry pockets that band paths miss.
 3. Better functional at the few key k only: GPAW r²SCAN SCF + non-self-consistent SOC (`gpaw_soc.py`; validated 5–7 meV vs QE scSOC).
 4. k·p (3D BHZ) fit to the key-k lines (`qe_tools.fit_bhz`) → `dmtargets/kp_response.py`: exact low-energy ELF(q,ω) on a dense k-grid
    (ring included; validated vs analytic Dirac to <0.5%).
 5. Background κ: GPAW RPA with local fields, ω > ω_c = 0.3 eV via Kramers–Kronig (`gpaw_eps.py`; tetrahedron mode under test).
 6. ELF → rates (`dmtargets/rates.py`) for each DM model → reach (`src/analysis/s8_srsn2as2_kp_reach.py`).
 Open accuracy items, cheapest first: tetrahedron κ; low-T lattice (strain slope known); e-ph zero-point renormalisation
 (special displacement method); HSE06+SOC with ACE + coarse nqx at key k; better Wannier (Sr d / SCDM) to reuse for κ, ELF, strain.
Full plan: `latex/sections/09_dft_roadmap.tex` (Section "Roadmap"). Order of work once the sensitivity scan + r2SCAN+SOC (M1) finish:
- **M1** finish SrSn2As2 sensitivity + r2SCAN+SOC; write reconciliation table (tab:sens).
- **M2** validate libxc QE (`dl/qe_xc`): r2SCAN and mBJ/TB09; run benchmark set (Si, Ge, GaAs, CdTe, InSb, InAs, PbTe, PbS, black P, SnTe, HgTe, Bi2Se3, Cd3As2, ZrTe5, Mg3Sb2, SrCd2Sb2, BaCd2As2, Eu5In2Sb6) with PBE/mBJ/r2SCAN → `data/benchmarks/gaps.json` + calibration plot. Structures: no DB access (COD/MP blocked) → use well-known experimental lattices (ASE `bulk` for zincblende/rocksalt; literature values for others, cite).
- **M3** build Wannier90 from GitHub; auto-Wannierize + whole-BZ gap finder; redo SrSn2As2 from Wannier (replaces slow band paths).
- **M4** HSE06+SOC via ACE (reduced nqx) + Wannier on benchmark subset and SrSn2As2/SrSn2Sb2.
- **M5** package as `src/dftkit` (SKELETON CREATED 2026-10-17: settings/cache/workflow/benchmark/gaps/kp/structure + README architecture) (structure intake → convergence → workflow DAG → gap/topology → DM FoM), resumable + cached.
- **M6** optional G0W0, e-ph zero-point renormalization.
Speed-up brainstorm (user asked): `latex/sections/09_dft_roadmap.tex` §Speed-up brainstorm. Profiling: 79% of time in vloc_psi FFTs (Davidson). Quick wins: nbnd≈76, ecut 70 for nscf, restarts, non-SC SOC screening, MKL + -march=native (AVX-512 Xeon, no GPU); big wins: Wannier interpolation, ACE hybrids, ML pre-relax (MACE/MatterSim), GPU/HPC. User's links: nature.com, arxiv.org, quantum.microsoft.com, drum.lib.umd.edu, pubs.acs.org are NOT reachable (DNS) → ask user for PDFs.
Principles: calibrate once on experiment; cheapest-sufficient method via decision tree; automate everything; report gap type + k-location + error bar.

## 5. Next steps (in order)
1. When relax finishes: record z(Sn), z(As) and bond lengths. Check Sr–As ≈ 3.16 Å and Sn–As ≈ 2.7–2.8 Å.
2. From scf_soc/bands_soc/fine_soc:
   - gap (direct/indirect) and its k location;
   - `qe_tools.fit_dirac` along x, y, z to get Δ, v_∥, v_z (in units of c) and m*.
   Compare no-SOC and SOC (is the gap SOC-induced?). Compare with Inzani (PBE+SOC small indirect gap;
   v_∥ ≈ 3.1e-4 c, v_z ≈ 2e-6 c).
   If the minimum gap is off Γ, recentre `fine_lines` there.
3. Dielectric:
   - If PBE+SOC is gapped on the grid: `python dielectric.py 8 scf_fixed ph_eps` → total ε∞ tensor
     (+Z*). Then try K = 10 or 12 for convergence.
   - Background **κ = ε∞(DFPT) − δε_Dirac**, with δε_Dirac from `dielectric.layered_dirac_eps` at
     ω → 0 using the DFT Δ and v.
   - Cross-check: `nscf_full` + `ipa_eps`, then κ_bg(ω_c) = 1 + (2/π)∫_{ω_c}^∞ ε₂/ω dω, plateau vs ω_c.
   - If PBE+SOC is metallic: skip ph.x and use only the IPA route; say so.
4. Rerun the reach with DFT κ and v (layered model) → notebook 09 and LaTeX.
5. Notebooks 06 (structure/convergence), 07 (bands, v_F), 08 (κ), 09 (DM reach from DFT). Each has a
   `RUN_QE` flag that defaults to parsing stored outputs.
6. Write `latex/sections/07_srsn2as2.tex`; add a logbook entry (replace the `%LOGBOOK-SRSN2AS2-RESULTS%`
   placeholder in `00_logbook.tex`); compile-check with latexmk; push.
7. Later options:
   - HSE06+SOC gap (expensive);
   - SrSn2Sb2, SrSn2P2, and A-site alloys;
   - Mg3(Sb,Bi)2;
   - daily modulation with the anisotropic layered ELF.

## 6. Conventions
- Commit messages end with the Co-Authored-By / Claude-Session lines given by the harness.
- Never include model identifiers in commits.
- Do not create PRs unless asked.
- Plot palette (validated): `#2a78d6 #eb6834 #1baf7a #eda100 #e87ba4 #008300 #6250d6 #e34948`, plus line
  styles as secondary encoding.
