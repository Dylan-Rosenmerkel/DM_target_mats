# HANDOFF — project state for resuming work (keep this file current)

_Last updated: 2026-11-25 ~14:30 UTC. Branch: `claude/confident-volta-2bnwqq`. Everything listed as DONE is pushed._

## 0. RESUME HERE

**2026-12-05 11:22 UTC: q0016 (low symmetry) was OOM-killed 2x at RSS 13.9 GB: GPAW's inverse holds chi0 three times (stored chi0, get_chi0_wGG copy, separate vchi_wGG output). New gpaw_elf._diag_epsinv does the same algebra in place, one frequency at a time, keeping only the diagonals (~one chi0 + GS). Verified against GPAW's get_inverse_dielectric_function on Si: RPA and ALDA, q = Gamma and two finite q, max difference 1e-14. Chain relaunched fresh (retry counter reset) 11:22 UTC; 16 q-passes kept.**

- 2026-12-30 06:56 UTC: **VFeAs on Si(001), PBE: -0.35 / -0.04 eV: about 0.35 eV too low; a reversed Al-P layer of ~0.22 would give -0.03 / 0.28 eV (operation ~30 to 40 K).** Queued next: `vfeas.py --stage hyb`, `mix` (VFeAs + VCoGe 1:1, larger gap at the same lattice?), `optics`; then `surface_float.py`, stability of the rest.
- 2026-12-30 04:55 UTC: **Own check done: cubic VFeAs lies 0.102 eV per atom below the Pnma (TiNiSi) structure (published 0.111); that structure is not magnetic.** Running: `vfeas.py` (line-up on Si(001)); then `surface_float.py`, the Fe2P structure of VFeAs, ScCoS, NbFeP.
- 2026-12-30 02:24 UTC: **`dft/vfeas.py` written and queued (40-atom stack Si | half Fe, half Si | VFeAs; runs as soon as the VFeAs Pnma run ends).** Own check so far: cubic VFeAs ~0.10 eV per atom below Pnma (published 0.11). `hh_stability.py` cut to VFeAs, ScCoS, NbFeP (rest published) and moved after `surface_float.py`.
- 2026-12-30 01:46 UTC: **Published DFT (arXiv:1610.02444) puts cubic VFeAs on the convex hull, 0.14 eV per atom below the Fe2P structure in which the bulk was actually made; VCoSi and VFeP are not stable as cubic crystals.** Next to write: `vfeas.py`, line-up of VFeAs on Si(001). Neutral contact by electron count: contact plane half Fe, half Si (or V 0.4 As). Then absorption (direct only from ~1 eV).
- 2026-12-30 01:21 UTC: **Lattice screen written up (README, 16 of 17; CoP3 running): VFeAs +0.6 % / 0.36 eV best; pyrites real gaps too large.** Next in the queue: `hh_stability.py`, then `surface_float.py`, then Tl Al B.
- 2026-12-30 00:26 UTC: **VFeAs (half-Heusler) fits silicon to +0.6 %, PBE gap 0.36 eV (indirect; first direct transition 0.98 eV at X).** Queued before the surface runs: `dft/hh_stability.py`, energy of 8 half-Heuslers against the TiNiSi and ZrNiAl structures, with controls TiNiSi and NbFeSb. The lattice screen is at the pyrites.
- 2026-12-29 23:47 UTC: **Queued `dft/surface_float.py`: do P and Al float to the dimerised Ge surface during growth (8 slabs)?** Lattice screen half done: VCoSi (-0.9 %, PBE gap 0.58 eV) and VFeP (-2.4 %, 0.32 eV) stand out, both as half-Heuslers; next check their energy against the TiNiSi structure that such compounds usually take.
- 2026-12-29 23:21 UTC: **Al-P coverage settled: relaxed Ge, finest grid: checkerboard 1/2 -0.03 eV, rows 1/2 -0.11, rows 2/3 -0.37 (rows 1.45 eV per layer, checkerboard 1.29). GeSn at -0.03 / 0.47 eV wants 0.56 of a layer in rows, 0.62 as a checkerboard; grid error ~0.02 eV.** Running: `si_lattice_screen.py` (17 crystals), then Tl Al B.
- 2026-12-29 22:46 UTC: **Half a layer as a checkerboard, relaxed with the 3x3x1 grid: potential step -0.064 eV (2x2x1: -0.032), so germanium at about -0.05 eV (final number after `strain_refs.py`/`ge_line_up.py`, key Ge_AlP1_pn_fine).** Rows about -0.13. Running: third grid (4 stacks), then the line-up, then the lattice screen.
- 2026-12-29 20:29 UTC: **Half-layer values depend on the k grid: rows -0.268 -> -0.212 (2x5), checkerboard -0.180 -> -0.153 eV (3x3), unrelaxed. Corrected relaxed Ge on rows about -0.13 eV (not -0.19); GeSn wants ~0.54 of a layer in rows.** Third grid (4 stacks) queued in `coverage_check.py`; `--fine` checkerboard relaxation running.
- 2026-12-29 20:26 UTC: **New screen queued, `dft/si_lattice_screen.py` (17 crystals: pyrites FeS2/CoPS/CoAsS, skutterudite CoP3 turned by 45 deg, 13 half-Heuslers): lattice and PBE gap.** Reason: an Al-P layer inside the silicon corrects any band position (0.013 eV per 1 % of a layer), so only lattice fit, gap (0.3 to 0.6 eV), doping type and absorption still select. Runs after the `--fine` repeat.
- 2026-12-29 20:24 UTC: **`misplaced.py` done: P one plane out +0.53 eV, Al one plane deeper +0.62 eV, swapped -0.04 eV per pair (no preference, step reversed): the order must come from the growth sequence and be kept below ~350 C.** Running: 2 more coverage-check stacks, then `--fine` repeat, then Tl Al B.
- 2026-12-29 19:11 UTC: **Half an Al-P layer in rows: relaxed Ge at -0.19 eV (checkerboard, old coarse grid: -0.02).** The old value is in doubt; repeat with a finer grid queued (`qe_dipole001.py --fine`, key Ge_AlP1_pn_fine), after `misplaced.py` (running) and two more coverage-check stacks. GeSn wants 0.5 to 0.6 of a layer until this is settled.
- 2026-12-29 18:47 UTC: **`gesn_film.py`: GeSn 0.2 um on trench walls reaches x3.2 / x2.2 / x1.6 at 0.6 / 0.8 / 1.0 eV (1 ns), flat 1 um x0.7 / x0.5 / x0.4; film limit 47 to 57 K; needs n-type ~1e17.** Inputs assumed (gap, masses, absorption strength). Open: hole loss at misfit dislocations of GeSn/Si.
- 2026-12-29 17:22 UTC: **Ge on 2/3 of an Al-P layer: -0.39 eV relaxed (half: -0.02), highest contact state +0.04 eV, +0.08 with thicker Si (no deep trap). GeSn (12.5 %) wants ~0.6 of a layer (0.58 to 0.64) for -0.03 / 0.47 eV.** Rows give 7-9 % more shift than a checkerboard. Running: half a layer in rows, `misplaced.py`, Tl Al B.
- 2026-12-29 14:22 UTC: **Coverage check done: the Al-P shift is proportional to the coverage in Si and Ge (one third 0.49 / 0.47 eV, half 0.69 / 0.66 eV): the line-up can be tuned, 0.013 eV per 1 % of a layer.** The 3x1 cell needs k 2x4x1 shifted (1x3x1 was off by 0.05 eV or more). Restarted: Ge on 2/3 of a layer, then its states (trap?), then `misplaced.py` (do Al and P stay in their planes?), then Tl Al B.
- 2026-12-29 12:15 UTC: **GeSn done: 12.5 % Sn raises Ev(Ge) by +0.165 eV -> +0.14 eV on the half Al-P layer (too high by ~0.17).** Running: Ge on 2/3 of an Al-P layer (`qe_dipole001.py --per3 --cov 2`, log queue91_AlP23.log): is the shift proportional to the coverage? Expected about -0.84 eV in total, GeSn then at -0.07 / 0.43 eV. Then Tl Al B. Hybrid steps with > 1 k-point group run out of memory (NK=1 now set in gesn.py).
- 2026-12-29 09:46 UTC: **Trenches: plain ribs lose every hole (~8000 wall touches, 12 % caught each, next to the film's electrons); 5e14 boron/cm3 in the ribs, reaching 0.5 um below the floor, keeps holes in the middle (0.22 eV) and drains 50 um in ~20 us at 50 K** (`trench_drain.py`, README after the reach table). Running: gesn, then Tl Al B.
- 2026-12-29 09:14 UTC: **CuFe(S,Se)2 `optics` done: the half-selenium mix (fits silicon, gap 0.50 eV) reaches x1.4 / x2.5 / x3.3 over today's limits at 0.6 / 0.8 / 1.0 eV as 0.2 um on trench walls, x0.4-0.7 as a flat 1 um film.** `cufes2_reach.py` now solves the field in a thin layer exactly (thin layers absorb 4-7x more per volume). Running: gesn, then Tl Al B. Next: hole drift through the silicon between trenches (2D), GeSn on Al-P.
- 2026-12-29 08:39 UTC: **CuFe(S,Se)2 `stack` done: 50 % Se raises the valence top by +0.08 eV (three sites agree to 0.01), Ec by 0.03.** Neutral contact then -0.12 / 0.38 eV, ~0.1 eV more shift wanted (CuFeS2 itself +-0.2 eV). Running: `optics` at 50 % Se, then gesn, Tl Al B.
- 2026-12-29 05:36 UTC: **CuFe(S,Se)2 `lat` done: 50 % Se fits silicon (+0.1 %; 25 % Se -1.3 %), gap 0.50 eV (0.55 without Se, 0.48 at 25 %).** Now `stack` (band position, ~4 h), then `optics` (absorption at 50 % Se), gesn, Tl Al B.
- 2026-12-29 02:47 UTC: `dft/gesn.py` written (Ge7Sn: valence top against Ge from a 32-atom superlattice, HSE06 gap and shift), queued in 91 after CuFe(S,Se)2 `lat`, `stack` and before Tl Al B.
- 2026-12-29 02:25 UTC: **InAs on GaP/Si: misfit defects carry ~1e13 donors per cm2 (measured on InAs/GaP, abstracts only); untreated they block the hole contact (hill 0.63 eV), 95-97 % must be compensated (`scripts/misfit_charge.py`).** Less mismatch is therefore worth more than thought: CuFeS2 ~5e11, with 20 % Se ~2e11. NEW CANDIDATE: GeSn (10-12 % Sn) on Al-P half layers; next DFT job = valence top of GeSn against Ge (write `dft/gesn.py`, queue in 91 before Tl Al B).
- 2026-12-29 00:08 UTC: **CuFeS2 absorption done: a flat 1 um film stays below today's dark-photon limits (x0.4-0.8 in kappa); on trench walls x1.2-2.5; InAs 5 um x3.2, InAs on trench walls x4.5 at 37 K (`scripts/cufes2_reach.py`).** Reason: dielectric constant ~25 and weak absorption at 0.55-0.9 eV. Queue 91: CuFe(S,Se)2 `lat` running, then `stack`, Tl Al B. Next candidates: InAs on {100} trench walls (mismatch defects, drift of holes in the silicon walls).
- 2026-12-28 23:44 UTC: new `dft/cufesse.py` (CuFe(S,Se)2 at 0, 25, 50 % Se: lattice, gap, valence top against CuFeS2 on the silicon spacing), queued in 91 after `optics` and before Tl Al B (~6 h). Literature: single phase up to 20 % Se, n-type (Materials 18, 1366).
- 2026-12-28 23:33 UTC: **CuFeS2 hole mass 0.78 (PBE+U): in a good crystal ~1000 cm2/Vs at 50 K, range 0.65 um in 1 ns, 60-93 % of the holes of a flat 1 um film collected (upper value; 5 cm2/Vs stays the poor-film case, for which the trench walls are the way out).** `scripts/hole_range.py`. SiGe well S16: 0.32 eV, no gain, series complete. Queue 91: CuFeS2 `optics` running, then Tl Al B.
- 2026-12-28 22:26 UTC: queue 91 now S16 (running) -> CuFeS2 `mass` -> CuFeS2 `optics` (epsilon.x; both tried on a tiny grid) -> Tl Al B. New idea in README: thin CuFeS2 on trench walls turned by 45 degrees ({100} walls, same contact): 74 % of the holes collected, 1.8 um of film per chip area instead of at most 0.05 um for a flat film (assumed 5 cm2/Vs, 1 ns).
- 2026-12-28 21:43 UTC: new `cufes2.py --stage mass` (band edges in the zone, hole and electron masses, PBE+U) in queue 91 after the SiGe well S16 (running) and before Tl Al B: input for the hole collection in `scripts/film_budget.py`, which assumes 5 cm2/Vs.
- 2026-12-28 20:46 UTC: **queue 96 finished. CuInS2/ZnSe test: +0.53 (PBE), +0.66 (HSE06), measured +0.4 +-0.1 eV: HSE06 is 0.26 eV too high, so CuFeS2 sits about 0.5 +-0.2 eV below its PBE+U position.** A photoemission measurement would settle it; more DFT will not. New `scripts/film_budget.py`: the film itself limits to 48-54 K (depleted) or 55-60 K (n-type), so a ~60 K contact is enough; working point expose at ~50 K, read warm. Open: hole collection (diffusion 0.05-0.15 um). Queue 91 running (SiGe well S16, then Tl Al B at 90 Ry).
- 2026-12-28 17:58 UTC: **CuGaS2 test done: Ev(CuGaS2) - Ev(GaP) = +0.19 (PBE), -0.16 (HSE06), measured -0.63 eV (GaAs route) or about -0.1 (ZnSe route).** PBE is out, so CuFeS2 sits at the HSE06 position (-0.24 eV) or lower (to -0.52): the gallium contact is then too low, the neutral contact with the lift at the CuFeS2 side is the best middle choice (Ev +0.06 to -0.22). Next in queue 96: charged Be (running), then CuInS2 on ZnSe (`cugas2.py --pair CuInS2`, measured +0.4 +-0.1 eV), then queue 91. Mg is out as a dopant (6 % on silicon sites).
- 2026-12-28 16:24 UTC: **measured reference found: Ev(GaAs) - Ev(CuGaS2) about 1.1 eV (UPS, JJAP 40, L428), i.e. Ev(CuGaS2) - Ev(GaP) = -0.63 eV.** New `dft/cugas2.py` (queue 96, after Mg, before Be): the same steps as for CuFeS2, PBE and HSE06; if HSE06 meets -0.63 use the HSE06 position of CuFeS2 (-0.24 eV), if PBE does, the PBE+U one. Other measured values: ZnSe/CuInS2 0.4 +-0.1, ZnSe/CuInSe2 0.70 +-0.15, ZnSe/CuGaSe2 0.6 +-0.1 eV.
- 2026-12-28 16:22 UTC: **`cufes2.py --stage lift` done: Ev(CuFeS2) - Ev(GaP) = +0.61 eV (S/P plane +0.21): the shift can be made at the CuFeS2 side**, top filled state only +0.14 eV above Ev(CuFeS2). With the gallium contact: Ev -0.02, Ec 0.53 eV (PBE+U); -0.26/0.29 with HSE06, +0.22/0.77 with tuned exchange. The position of CuFeS2 itself (+-0.24 eV) now decides. CORRECTION: gallium level in thick silicon ~0.165 eV, so 60-67 K, not 75 K. NEXT: check HSE06 on a chalcopyrite with a measured offset (e.g. CuInSe2 or CuGaSe2 on ZnSe; find the measured value first). Queue 96: charged Mg running, then Be, then queue 91.
- 2026-12-28 11:22 UTC: neutral GaP/Si(001) contact, III variant: Ev(GaP) - Ev(Si) = -0.30 eV, filled level +0.16 eV: same as the V variant (-0.29, +0.17). `cufes2.py --stage lift` running since 11:22 UTC.
- 2026-12-28 07:11 UTC: **aluminium at the phosphorus contact does not help** (level +0.22 instead of +0.31 eV, film lower by the same 0.09 eV). New plan: gallium contact on silicon (level +0.09 eV) and the whole lift at the CuFeS2 side by a half plane of silicon in the last gallium plane: `cufes2.py --stage lift` (40 atoms), in queue 96 after neutral III; needed lift +0.81 eV (PBE+U), then the limit is ~75 K. Then charged Mg Be, queue 91.
- 2026-12-28 06:35 UTC: **neutral GaP/Si(001) contact (V variant): Ev(GaP) - Ev(Si) = -0.29 eV as expected, but a filled level stays at +0.17 eV** (phosphorus contact +0.31, gallium +0.09): Ga-Si bonds bind holes. Queue 96 restarted: aluminium contact GaP_AlP_V running, then neutral III, charged Mg Be, then queue 91.
- 2026-12-28 02:45 UTC: doped GaP spacer estimated (`scripts/doped_spacer.py`): holes pass easily (3 nm: 0.4 ns), but random dopants make the step vary by 0.12-0.24 eV (1 sigma): not enough alone. New in queue 96 after neutral V: aluminium instead of gallium at the phosphorus contact (`qe_mixed001.py --X GaP --side V --wet AlP` + interface_states). The running shell still has the old order: when 'neutral contact V done' appears, restart queue 96 once.
- 2026-12-28 02:24 UTC: queue 96 now runs `dft/gap_si_neutral.py` (80 atoms, GaP/Si(001) with two transition planes: V = Si3P1 | Ga3Si1, III = Si3Ga1 | P3Si1; result `dft_gap_si_neutral.json`, dEv and states at Gamma), then charged Mg Be, then queue 91. Expect dEv about -0.31 eV; the question is whether a filled level stays above Ev(Si). Still to do: 1D model of the doped GaP spacer.
- 2026-12-28 02:06 UTC: **CORRECTION: the phosphorus contact on Si(100) has a filled level at +0.31 eV (known since 2026-12-23, GaP_V) that the CuFeS2 tables ignored; it traps holes and is a stepping stone: 55-60 K, not 85-96 K.** State map of the full stack: empty levels = silicon conduction states (harmless); filled edge +0.46 eV above Ev(Si), on the contacts. Next: (a) neutral GaP/Si(001) contact with two transition planes (1/4 and 3/4 mixed, 2x2 plane, 80 atoms, non-magnetic; expect -0.31 eV and no level), (b) 1D model of a delta-doped GaP spacer (donor sheet at Si, acceptor sheet at CuFeS2, ~2e13 per cm2) that gives the +0.3 eV without a hole pocket.
- 2026-12-28 02:01 UTC: **complete stack CuFeS2|GaP(0.8 nm)|Si: Ev(CuFeS2) - Ev(Si) = +0.23 eV (PBE+U), contacts added up +0.19: transitivity holds to 0.04 eV.** With HSE06 -0.01 / Ec 0.54 eV. Open: empty levels 0.16 and 0.26 eV above the filled edge, below the silicon conduction edge; state map running (stage states).
- 2026-12-27 21:16 UTC: S/P contact at 90 Ry: +0.194 eV (60 Ry +0.191), converged and gapped: Ec - Ev(Si) = 0.50 eV with the phosphorus contact and HSE06. Complete stack (`full`, 48 atoms, 60 Ry) started 21:15 UTC.
- 2026-12-27 20:37 UTC: **CuFeS2/GaP(001) with an S/P contact plane: Ev(CuFeS2) - Ev(GaP) = +0.19 eV, 0.17 above the (110) face; stack gap 0.49 eV, no deep traps.** With the phosphorus contact on Si(100) and the HSE06 value: Ev -0.07, Ec 0.48 eV against Ev(Si) (85 K step alone, 45 K worst-case defects; before 0.31 eV). Queue 96 now: `c001_90` (90 Ry repeat), `full` (48 atoms, CuFeS2|GaP|Si in one cell, tests that the contacts add up; ~10 h), then charged Hg Mg Be, then queue 91.
- 2026-12-27 15:43 UTC: queue 96 now runs `cufes2.py --stage c001` first (then charged Hg Mg Be): CuFeS2/GaP through (001) with both contact planes half S, half P (Ga below, metal above), 32 atoms, 60 Ry. Expected to raise Ev(CuFeS2) by ~0.3-0.5 eV against the (110) face (as the half anion planes of ZnSe/GaAs do); result key `c001.shift_110`. The mirror case (Ga3Cu1 metal plane) needs 64 atoms: estimate it as minus the shift. Charged Cd done: >= 99 % on silicon sites.
- 2026-12-27 14:48 UTC: **HSE06 check of CuFeS2: Ev against Si 0.24 eV lower than PBE+U (likely) or 0.24 eV higher (exchange tuned to the gap); HSE06 gap 1.42 eV.** With the lower value only the phosphorus contact works (Ec - Ev(Si) = 0.31 eV, as InAs), the neutral one fails. No measured offset found: photoemission needed. Next: the GaP|CuFeS2 (001) contact, see the entry above.
- 2026-12-27 13:51 UTC: CuFeS2/GaP at 90 Ry: Ev(CuFeS2) - Ev(GaP) = -0.03 (stretched) / -0.08 eV (own lattice), 0.10 below the 60 Ry value; SCF stalled at 4.6e-5 Ry (stopped with <prefix>.EXIT, which keeps the density). Use 0.0 +- 0.1 eV. HSE06 check of Ev(CuFeS2) running (stage hyb).
- 2026-12-27 11:49 UTC: **First CuFeS2 line-up (60 Ry): Ev(CuFeS2) is level with GaP (+0.02 to +0.07 eV)**, so Ev -0.24...-0.29 and Ec +0.25...+0.30 eV against Ev(Si) for a non-polar GaP/Si contact (like InAs), up to Ec ~0.5 eV with a phosphorus-rich contact; a thick GaP diffusion barrier does not block the holes. PBE+U +-0.3 eV. sl_ref (90 Ry) restarted from the relaxed density (from atoms it drifted to a wrong state). Next: hybrid-functional check of Ev(CuFeS2), then the phosphorus-rich GaP/Si(100) contact.
- 2026-12-27 07:39 UTC: CuFeS2 stretched to the Si spacing: (110) planes 6.2 % closer (squeeze 0.938 of the Si spacing, edge of the scanned range), gap 0.44 eV (0.54 unstrained); GaP reference done. The 32-atom CuFeS2/GaP(110) stack is relaxing (queue 96, stage sl; 60 Ry, 2x2x1; final run 90 Ry, 3x3x1).
- 2026-12-27 06:08 UTC: **Charged Cu check passes** (98 % between the silicon atoms as a donor, as known). **CuFeS2 bulk: gap 0.54 / 0.72 / 0.74 eV for U(Fe 3d) = 2 / 3 / 4 eV** (90 Ry, 4x4x4, antiferromagnetic, measured cell); U = 2 eV is used, measured 0.5-0.6 eV. Strained bulk running, then the 32-atom CuFeS2/GaP(110) stack.
- 2026-12-27 05:12 UTC: **Reach with the realistic Zn concentration: indium stays the first choice.** Kappa at 0.5 eV with a known background: In 1.5e-12 (23 K), Tl 3.5e-12 (37 K), Zn 6.5e-12 (49 K, 3e16 cm-3; ~3e-12 with 1.5e17), best existing limit 2.9e-12. Zinc buys temperature, not sensitivity; its optical cross section is assumed. Lost reference data: `bash scripts/get_ref_data.sh` (seconds).
- 2026-12-27 05:09 UTC: **Zinc is the deep dopant to pursue:** 98 % on silicon sites with the 2+ state included, 3e16 cm-3 at 1350 K and 1 atm of Zn vapour (1.5e17 in a sealed tube at 4.4 atm), factor ~10. Cd (8e13) and Hg (7e12) are out in practice: they boil far below the doping temperature. A wrong reference potential in the first charged run (0.39 eV) was found and fixed before use. The public data reach.py needs were lost with the old container and are cloned again (sparse) in ~/work/ref: github.com/cajohare/AxionLimits as axionlimits (limit_data/DarkPhoton), github.com/tongylin/DarkELF (data/Si); reach.py is being rerun with N(Zn) = 3e16.
- 2026-12-27 04:22 UTC: **Queue 95 (solubility) finished: magnesium is out** (2.4 atoms between the silicon atoms for each acceptor, and only 1e15 cm-3); Cd, Hg, In, Au sit on silicon sites (>99.99 %), Be, Zn ~95 %, Ag ~89 %, Cu mostly between (as known, passes the check). Running: charged Zn (decides about Zn), then Cu, CuFeS2, Cd Hg Mg Be, queue 91. The container restarted at 03:40 UTC; ~/work and ~/opt survived.
- 2026-12-27 00:32 UTC: **Zinc between the silicon atoms: 5 % if neutral (In 6e-10, Cd 4e-5), only 0.41 eV above the acceptor site, so its charged state decides.** `solubility.py --charged X` written and tested; queue 96 now runs Zn and Cu (test) first, then CuFeS2, then Cd Hg Mg Be.
- 2026-12-26 23:13 UTC: **Solubility (substitutional, 1550 K, factor ~10): Zn 1.6e17, Hg 5e15 (upper limit), Cd 2e15, Mg 1e15 against In 2.7e17 cm-3: Zn (0.319 eV) is now the best compromise.** Interstitials running (In Cd Zn Cu Au Hg Ag Be Mg, ~40-60 min each). New queue 96 (after 95, before 91): CuFeS2/GaP line-up, `research/interfaces/dft/cufes2.py` (coarse test: antiferromagnetic, gap 0.63 eV with U = 3 eV).
- 2026-12-26 21:07 UTC: Mg 0.430 eV (corrected ~0.48) done; new dopants finished. **Candidates near 0.46 eV: Mg, Cd, Hg.** Solubility (queue 95) moved forward and starts now; the 90 Ry repeats of Tl Al B moved to the end of queue 91 (every element shifts by -35 to -41 meV, so low value). **Next interface step (to be scripted as queue 96, after 91): CuFeS2 on GaP/Si(100)** (gap 0.5 eV, only 2.6 % mismatch, never screened): AFM PBE+U bulk, then CuFeS2/GaP(110) superlattice; plan in research/interfaces/README.md section 4, item 0.
- 2026-12-26 19:12 UTC: Be 0.148 eV (measured 0.191, too shallow for us). Line through the five tests: Cd 0.50, Hg 0.52 eV. Mg running, then Tl Al B, then queue 95 (solubility).
- 2026-12-26 17:18 UTC: **Hg 0.464 eV done: second candidate next to Cd (corrected ~0.50-0.52 eV).** Be running, then Mg Tl Al B, then queue 95 (solubility decides between Cd and Hg).
- 2026-12-26 15:06 UTC: Ag 0.546 eV (DLTS Ec - 0.54/0.55, about 0.62 eV: 0.08 too low). Cd estimate 0.48-0.50 eV unchanged. Hg running, then Be Mg Tl Al B, then queue 95 (solubility).
- 2026-12-26 13:14 UTC: Au 0.560 eV (measured 0.62, 0.06 too low). All three blind tests come out low: Zn -0.031, Cu -0.031, Au -0.060; Cd most likely 0.48-0.50 eV. Ag running, then Hg Be Mg Tl Al B, then queue 95 (solubility).
- 2026-12-26 11:27 UTC: **Cu 0.399 eV (measured 0.430): second blind test passed, 0.031 eV too low, exactly like Zn. Best estimate for Cd therefore ~0.48 eV.** Au running (~2 h), then Ag Hg Be Mg Tl Al B, then queue 95 (solubility).
- 2026-12-26 09:35 UTC: In at 90 Ry done (-37 meV, same as the others). Final at 90 Ry: Zn 0.288 / 0.301, **Cd 0.445 / 0.458 eV** (In / Ga marker). Cu running, then Au Ag Hg Be Mg Tl Al B.
- 2026-12-26 08:42 UTC: **90 Ry check passed: the cutoff error cancels (Ga -38, Zn -38, Cd -35 meV). Zn 0.30 eV (measured 0.319), Cd 0.46 eV from the Ga marker (0.29 / 0.44 from In at 60 Ry).** Levels at 60 Ry stand. In is being relaxed again for its 90 Ry value, then Cu Au Ag Hg Be Mg Tl Al B. Open: measured Cd level (review: 0.55 eV, original not read) and the solubility (queue 95).
- 2026-12-26 08:11 UTC: first 90 Ry pass stopped after the neutral SCF of Ga, Zn, Cd (parsing bug in `recut`, fixed and tested; those SCFs are kept). Forces at 90 Ry in the 60 Ry geometries are only ~0.01 eV/A, so the geometries hold. Queue 90 restarted, Ga first.
- 2026-12-26 07:47 UTC: Cd done: 0.444 eV (60 Ry), but **60 Ry is too low for Zn/Cd d electrons: ALL dopant levels are provisional until the 90 Ry energies are in** (`acceptor_levels.py --recut 90`; queue 90 restarted with it: Ga Zn Cd first, then In, which needs its relaxation again because the files were lost, then Cu Au Ag Hg Be Mg Tl Al B). Copper stopped after 13 min and restarts later at the new setting. New queue 95 (after 90): solubility from formation energies. Queue 91 now follows 95; its FeSi2 part is dropped (lost files, gap too large, stack I fails), only the S16 well runs. Next interface step still to be chosen before queue 91 ends.
- 2026-12-26 06:32 UTC: Ga 0.060 (measured 0.072) and **Zn 0.290 eV (measured 0.319, blind test) done**; Cd running, then Cu Au Be Hg Mg Ag (~80 min each). Container restarted 06:31 UTC, disk kept, Cd restarted. OPEN FOR THE USER: approve the new environment setup script (`bash scripts/install.sh python dft`, tested, 12 min); the card was closed unanswered by the restart. The approval card blocks the session, so ask only when the user is there. NOTE for queue 91: its FeSi2 files were lost with ~/work, so only the S16 well will run; plan new work before queue 90 ends.
- 2026-12-26 04:25 UTC: **CONTAINER REPLACED (00:22 UTC, ~/work and ~/opt lost; calculations stood still until 04:26 UTC; both watchers had expired by 23:25 UTC on 2026-12-25 and were not restarted, so nothing kept the old container alive).** Lost: the Ga dopant run (not committed) and all relaxed stacks in ~/work; results in git are complete up to Al. The startup hook then relaunched every OLD queue because their finished lines were only in ~/work: PCC queues ran and deleted 80 tracked files (restored from git). Fixed: `scripts/queue/finished.txt` (tracked) + a check for the programs in `resume_all.sh`, test `src/tests/test_queue_lists.py`. Reinstalling with `scripts/install.sh python dft`; queue 90 restarts by itself (Ga first).
- 2026-12-25 19:59 UTC: queue 90: In done in 42 min (reference; optical minus thermal 0.019 eV), Tl running, then B Al Ga (calibration), Zn Cu Au (tests). New bound: worst-case interface defects leave the InAs contact at 29 K for the dark goal (`t_defects`), so mismatch defects cost temperature, not the idea; open: their charge and hole loss.
- 2026-12-25 19:15 UTC: thick film on ONE gallium plane done: level +0.23 eV PBE, ~+0.28 corrected, only 0.03 eV below Ec(InAs). Spacer (two planes, +0.20 eV, 39 K) stays the recipe. **Queue 94 finished; queue 90 (deep acceptors, In first: check the calibration against 0.156 eV) takes over, then 91.**
- 2026-12-25 16:17 UTC: **thick film on the GaP spacer (InP_GaP_III_onGaP2_afterInAs_nb17) done: level +0.15 eV PBE, ~+0.20 eV corrected, 0.11 eV below Ec(InAs): spacer recipe confirmed, 39 K (30-49 K for +-0.05 eV).** Running: same film on one gallium plane (InP_GaP_III_onGaP_afterInAs_nb17, ~2.7 h), then 90, 91.
- 2026-12-25 13:38 UTC: InP_GaP_III_onGaP_afterInAs done: level +0.24 eV thin PBE (without the As plane +0.15). Full gallium plane under real InAs: +0.20 to +0.29 eV, too close to Ec (+0.31); **recipe is now the GaP spacer (2 Ga planes), <= +0.28 eV (0.23 PBE + 0.03 HSE06 + 0.02 single contact).** Relaxed Ge line-up (geline): +0.61 none, +0.07 Ga-As, -0.02 Al-P. Queue 94 reopened 13:37 UTC with two 56-atom thick films (`--nb 17`): ..onGaP2_afterInAs_nb17, ..onGaP_afterInAs_nb17 (~2 h each); then 90 (deep acceptors), 91.
- 2026-12-25 12:39 UTC: InAs_GaP_III_onGaP2 (GaP spacer, 2 Ga planes) done: +0.23 eV PBE (~+0.26 HSE06), below Ec(InAs) +0.31. **CORRECTION of the two entries below: the squeezed InAs film has its own valence top at +0.41 eV above Ev(Si) (relaxed: -0.10), which mixes into the 'level'. All three InAs runs are upper limits; the half/full gallium recipe is NOT ruled out.** Squeezed InP (top -0.18 eV) is the better stand-in: full gallium plane ~+0.20 eV (39 K, 0.10 eV margin), half ~+0.26 eV (51 K, 0.05 eV margin). Queue 94 now: InP_GaP_III_onGaP_afterInAs (one As plane after the Ga plane), then geline, then 90, 91.
- 2026-12-25 11:05 UTC: InAs_GaP_III_onGaP (full Ga plane, PBE) done: level +0.31 eV (~+0.34 with HSE06 shift), still above Ec(InAs) = +0.31. Now running: InAs_GaP_III_onGaP2 (GaP spacer, 2 Ga planes).
- 2026-12-25 10:10 UTC: **InAs_GaP_III_onGaP_half (real InAs, HSE06) done: level +0.37 eV (PBE +0.34), above Ec(InAs) = +0.31: contact would charge. Half / three-quarter gallium recipe withdrawn.** InAs lifts the level by 0.12 eV against InP (0.04 assumed). HSE06 shift is +0.03 eV in both stacks, so further runs use PBE (`contact_hse.py --pbe-only`, ~50 min instead of 4 h). Queue 94 restarted 10:09 UTC with: InAs_GaP_III_onGaP (full Ga plane), InAs_GaP_III_onGaP2 (spacer of 2 Ga planes, 48 atoms, `--ns 2 --nb 13`), InAs_BP_III_onGaP2 (same on boron contact), geline.
- 2026-12-25 07:29 UTC: InP_GaP_III_onAlP done: InAs -0.195 eV, level +0.08 eV, barrier 0.22 eV: no improvement, as predicted (effects of contact atom and first plane add up). Aluminium ruled out for InAs everywhere. Next in 94: the two real InAs film runs with HSE06. Cleared tmp_relax of finished runs (states done; regenerable).
- 2026-12-25 06:50 UTC: HSE06 check done (contact_hse.py, 110 min): level of the half-gallium contact +0.255 against +0.222 eV in PBE (same mesh), so +0.03 (+-0.05) eV. Safer recipe: about 3/4 gallium in the first plane (keeps the level below Ec(InAs) with margin). Queued in 94: real InAs film with HSE06, half and full gallium plane (hse_films/InAs_GaP_III_onGaP_half, hse_films/InAs_GaP_III_onGaP; ~4 h each), then geline, then queue 90.
- 2026-12-25 04:39 UTC: InP_AlP_III done: InAs -0.245 eV, level +0.19 eV (barrier 0.17 eV): aluminium contacts ruled out for InAs, half gallium/half indium stays the recipe. New `dft/contact_hse.py`: HSE06 check of the contact level (queue 94: thin half-gallium stack first, thick one after InP_GaP_III_onAlP), results/contact_hse.json.
- 2026-12-25 03:24 UTC: InP_AlP_III_onAlP done: contact level +0.04 eV (good) but line-up 0.22 eV lower, InAs -0.33 eV, barrier 0.09 eV: not usable for InAs. Contact atom sets the line-up (B -0.01, Ga -0.10, Al -0.33). Next in queue 94: InP_AlP_III, then InP_GaP_III_onAlP (Ga contact, Al only in the first film plane), geline; Ge_AlP2_pn dropped (overshoots).
- 2026-12-25 02:39 UTC: strain correction done. Correction to the line below: Ga-As half layer shifts squeezed Ge by -0.50 eV (Ev(Ge) +0.087), not -0.56; Al-P -0.63. InP contacts with gallium planes: strain and atom routes agree within 0.02 eV.
- 2026-12-25 02:23 UTC: Ge_GaAs1_pn done: Ga-As half layer under squeezed Ge ends 0.07 eV higher than Al-P (shift about -0.56 against -0.63 eV; strain correction still to run with strain_refs.py). InP_AlP_III_onAlP running. Two keep-alive watchers now run one hour out of step (resume_all has a lock, so this is safe): restart each when it expires.
- 2026-12-25 01:26 UTC: InP_GaP_III_onGaP_half done: half a gallium plane gives the contact level +0.20 (single contact +0.22 eV), InAs line-up unchanged (-0.10): 43 K, neutral. Level linear in the gallium share (+0.28/+0.22/+0.17). Si_GaAs1_pn: -0.62 eV (Al-P -0.65), so the shift does not depend on the pair. Queued: InP_AlP_III_onAlP and InP_AlP_III (lower level, safer side). Container was down 00:26-01:23 UTC: watcher expiry and check-in fell on the same minute; keep a second background task running whose end does not coincide with the watcher's. Queue 91 now also waits for disk space.
- 2026-12-24 21:59 UTC: InP_GaP_III_onGaP: one gallium plane before the indium lowers the contact level from +0.26 to +0.15 eV, InAs line-up unchanged (-0.106). Level tunable by the first metal plane; +0.15 is the worst place for dark current (30 K), best +0.20..+0.27 (39-53 K, still below Ec(InAs) 0.30). Queued: half a gallium plane (`--start GaP --half`) and single-contact levels, after Si_GaAs1_pn.
- 2026-12-24 21:01 UTC: relaxed Ge calculated: +0.61 eV without a layer (usual value +0.50), -0.02 eV with half an Al-P layer: borderline, not the -0.13 eV estimated from the usual value; ~60 % of a layer needed (linear). Running: InP_GaP_III_onGaP (one gallium plane before the indium) -> Si_GaAs1, Ge_GaAs1, Ge_AlP2 -> queue 90.
- 2026-12-24 20:48 UTC: InP_GaAs_III (gallium contact with As instead of P): InAs line-up -0.115 eV (same), filled level +0.39 eV, ABOVE Ec(InAs) = +0.30: the contact would empty into the film and charge. New rule: contact level < Ec(film). With P it is +0.26..+0.28 (InP film), about +0.30 expected under InAs: borderline. So: start with phosphorus, and test one gallium plane before the indium (`qe_mixed001.py --start GaP`, InP_GaP_III_onGaP, queued after the germanium line-up).
- 2026-12-24 20:29 UTC: Ge strain corrected: +0.583 eV without a layer, -0.043 eV with half an Al-P layer, shift -0.626 eV (Si|Si -0.648): the shift does not depend on the film. For a RELAXED Ge film the half layer should do (about -0.13 eV from +0.50); queued to check: volume shift Ge, HSE shift Ge, `dft/ge_line_up.py`. Told the user at 20:27 that Ge needs a stronger layer; that was for the squeezed film and is withdrawn.
- 2026-12-24 20:27 UTC: single gallium contact under InP: level at +0.28 eV (thin silicon +0.26), limit 55 K, conclusion unchanged. Ge baseline +0.625 eV, so half an Al-P layer moves Ge by -0.59 eV before the strain correction (Si|Si -0.65); `strain_refs.py` is computing the correction. Container reset again: InP_GaAs_III started 18:21, relaxation restarted 20:22 (time of the reset not logged, between 18:39 and 20:22; the 18:22 check-in was delivered only at 20:22). Queue 94: InP_GaAs_III -> germanium layers.
- 2026-12-24 17:14 UTC: InP_GaP_III done. InAs on the gallium contact = -0.112 / -0.104 / -0.103 eV from GaP / GaAs / InP: Ec(InAs) - Ev(Si) = 0.31 eV. Filled level at +0.26 eV under the indium film; that costs 3-8 % of the holes (one-phonon) but NOT temperature: limit 51 K (worst case 30 K if the level were at 0.15 eV). GaP start layer dropped. Best contact for InAs so far. Queue 94: Ge baseline (running) -> InP_GaP_III thick silicon -> InP_GaAs_III -> germanium layers.
- 2026-12-24 16:03 UTC: LOOP RESOLVED to ~0.1 eV: the atom potential shifts with volume, 0.2-1.8 eV per unit strain by material (`site_deform.py`, all 10 runs in); correction built into `boron_films.py`. Steps now within 0.1 eV of the literature (except GaP -> InP). Buried boron: GaSb -0.04..+0.04, InSb -0.04..+0.14 eV; GaInAsSb needs y = 0.12-0.29 arsenic for Ev = -0.10. InAs on the gallium contact -0.10/-0.11 eV. Running: InP_GaP_III (is there a deep hole trap under an indium film?) -> strain corrections -> germanium.
- 2026-12-24 14:18 UTC: DISK FULL at 14:14 (pw.x wrote 2 GB of wavefunctions at the end of the InSb run); every later step of queue 94 failed in seconds and queue 90 started early. Fixed: `qe_offset.run_pw` sets disk_io=nowf, queues 94 and 90 wait while less than 700 MB is free, queue 94 reopened from volume shift InSb. Volume shift of the atom potential so far (eV per unit volume strain): AlSb +0.61 (own lattice), +0.22 (on silicon); GaAs +1.63, +1.82. Not equal, so squeezed films need the correction.
- 2026-12-24 12:36 UTC: GaAs -> GaSb +0.330 eV PBE, +0.524 full (literature 0.77). The four films WITHOUT silicon close: GaSb -> InSb +0.022 eV by AlSb, -0.040 eV by GaAs and InAs. The leg that does not fit is AlSb on buried boron against GaAs on buried boron (+0.433; +0.08 to +0.14 by the films). GaSb on buried boron: -0.30 from GaAs, -0.01 from AlSb. `site_deform.py` runs (queue 94) decide.
- 2026-12-24 12:24 UTC: LOOP CHECK FAILED. GaAs -> InAs = -0.031 eV PBE (+0.053 full, literature 0.21). On buried boron InSb is -0.35 eV by GaAs -> InAs -> InSb and +0.01 eV by AlSb -> InSb: 0.355 eV apart, so the GaInSb line-up (0.00 eV) and the arsenic content are OPEN. Suspects: the atom potential moves with volume, differently per material (AlSb on silicon is squeezed 14 % in volume); the closed gap of the AlSb stack; charge flowing between the gapless arsenide and antimonide films. Queue 94: GaAs|GaSb (third way) -> `site_deform.py` (that volume shift, 10 short runs) -> InP_GaP_III -> strain corrections -> germanium.
- 2026-12-24 09:21 UTC: InAs -> InSb +0.261 eV PBE, +0.430 with spin-orbit and HSE (literature 0.59). `boron_films.py` now chains the calculated steps (routes, loop check, `quaternary` for GaInAsSb). The keep-alive watcher expired about 06:52 UTC and was not restarted until 09:20; the container was reset in between (relaunches at 08:07 and 09:20, exact down times not logged), so GaAs|InAs, first started 06:31, began again at 09:20, then GaAs|GaSb -> InP_GaP_III -> strain corrections -> germanium. No down time (user, 2026-12-24): the check-in now runs every 2 h and also checks the watcher (`ps ... | grep "[q]ueue 91 finished"`, never `grep -v grep`); restart the watcher in the same turn its expiry notice arrives. `film_offset.py` resumes from the last relaxation step after a reset.
- 2026-12-24 05:28 UTC: InP_BP_III done: Ev -0.50 eV; burying the boron adds -0.51 eV (third film, same as GaP, GaAs). NEW: a filled level at +0.19 eV under the indium film (hole trap), none with buried boron. The 37-54 K for InAs on the boron checkerboard are withdrawn. Queue 94 now: film steps InAs|InSb, GaAs|InAs, GaAs|GaSb -> InP_GaP_III (gallium contact under an indium film, decides about InAs) -> strain corrections -> germanium.
- 2026-12-24 04:07 UTC: AlSb -> GaSb +0.383, AlSb -> InSb +0.405 eV calculated (literature 0.38 / 0.41; `film_offset.py`): Ga(x)In(1-x)Sb on buried boron at 0.00 eV for every x (GaSb -0.012, InSb +0.010), at the edge, so it needs arsenic. Running in queue 94: InP_BP_III -> film steps InAs|InSb, GaAs|InAs, GaAs|GaSb (arsenic content; check of the AlSb stack from GaAs) -> strain corrections -> germanium. `film_offset.height` now scans E(c) for the mean lattice.
- 2026-12-24 00:42 UTC: film steps WITHOUT silicon equal those on buried boron (GaP->GaAs +0.338 / +0.348, GaP->InP +0.010 / +0.051 eV): the contact shift is film-independent. GaInSb estimate from the four films -0.10..+0.15, from AlSb 0.00 +- 0.1 eV. Running: AlSb|InSb, AlSb|GaSb (replace the literature ladder) -> InP_BP_III -> strain corrections -> germanium.
- 2026-12-23 23:56 UTC: InP_BP_III_sub done: -1.02 eV (PBE), 0.27 eV lower than the literature ladder in PBE; with the real HSE shifts (vs Si: InP -0.015, GaAs -0.209, AlSb -0.159, InAs -0.141, InSb -0.111) InP -> GaAs is +0.18 against +0.14, so mostly a PBE error. Table: `scripts/boron_films.py`. Running in queue 94: film steps without silicon (`dft/film_offset.py`: GaP|InP, GaP|GaAs, AlSb|InSb, AlSb|GaSb) -> HSE GaP -> InP_BP_III -> strain corrections -> germanium.
- 2026-12-23 22:43 UTC: AlSb_BP_III_sub done: -0.45 eV (relaxed film, no SOC). The buried-boron shift is film-independent (GaAs->AlSb +0.27 vs literature +0.28). CORRECTION: Ev(GaInSb) - Ev(Si) = 0.00 +- 0.1 (from GaP/GaAs/AlSb, all consistent), at the edge, not -0.02..-0.20. Remedy: 20 % As (GaInAsSb) lowers Ev by ~0.13 at gap ~0.48 -> 41-57 K. Queue 94: InP_BP_III_sub -> HSE shifts AlSb, GaAs, InAs, InSb (borrowed InAs value so far) -> InP_BP_III -> strain corrections -> germanium.
- 2026-12-23 21:46 UTC: AlSb stack starts inverted (-0.06 eV; squeeze artefact), GaSb bulk squeezed has no PBE gap -> antimonide not tested yet. But: one plane deeper adds -0.52 (GaP) / -0.50 eV (GaAs) = silicon-side part, film-independent -> Ev(GaInSb) - Ev(Si) estimate -0.20..-0.02 (+-0.1). GaP_InAs_V dropped (wrong direction; second try stopped before a result). Queue 94: dipole001 Ge -> AlSb_BP_III_sub --smear -> InP_BP_III_sub, InP_BP_III -> strain corrections -> rest of germanium.
- 2026-12-23 20:53 UTC: thick silicon: buried boron's empty level stays ABOVE Ev(Si) (+0.06/+0.12 eV, thin +0.02/+0.08), no filled level -> contact is usable; under GaInSb expect +0.09..0.11 -> ~45 K for x=0.5 at Ev=-0.08. Running: AlSb_BP_III_sub (does the ~-0.7 eV shift hold for an antimonide?). Watcher restarted 20:52 UTC.
- 2026-12-23 20:40 UTC: dense order energies done: one plane deeper costs Ga +0.66, Al +0.97 eV per atom; boron gains 0.24 (GaP) / 0.26 eV (GaAs). Running: thick GaAs_BP_III_sub -> AlSb_BP_III_sub -> GaSb bulk gap -> GaP_InAs_V -> germanium.
- 2026-12-23 20:10 UTC: GaAs_BP_III_sub done: shift -0.64 (strained film) / -0.72 eV (relaxed), contact term -0.78..-0.80; no filled level, empty level +0.02/+0.08 (barely follows the film). Dense Ga result +0.66 eV per atom confirms the relax mesh. NEW IDEA: Ga(x)In(1-x)Sb on buried boron (valence band fixed, gap tunable; needs ~-0.7 eV): x=0.5 has InAs' gap 0.42 eV, limit ~50 K (37-64 K) if Ev lands at -0.08 (0..-0.15). Not shown yet: estimate for Ev is -0.16..+0.15 eV. Queue 94: order2 energies -> thick GaAs_BP_III_sub -> AlSb_BP_III_sub -> GaSb bulk gap -> GaP_InAs_V -> germanium. After AlSb: run strain_refs.py, core_route.py; Ev(GaInSb) = Ev(AlSb) + 0.38..0.41 eV.
- 2026-12-23 18:53 UTC: buried minus direct contact, per atom (relax mesh): B -0.27, Ga +0.66, Al +0.97 eV -> Ga and Al STAY next to P, only boron goes deeper. Relaxed buried Ga/Al have a gap again (0.21/0.17 eV, shift -1.10/-1.14 eV, empty level +0.16/+0.10). Gallium contact for InAs is structurally sound; its hole trap (+0.12) is the remaining problem. Running: GaAs_BP_III_sub -> order2 dense energies -> GaP_InAs_V -> germanium. Watcher restarted 18:52 UTC.
- 2026-12-23 17:12 UTC: Al-P half layers have no contact level in Si or Ge (state maps). GaP_GaP_III_sub (buried Ga) has no PBE gap; new --smear option relaxes such cases for total energies (line-ups then include transferred charge). Queue 94: GaP_AlP_III_sub gap check (orphan) -> GaP_GaP_III_sub --smear -> GaP_AlP_III_sub --smear -> GaAs_BP_III_sub -> order2 energies -> GaP_InAs_V -> germanium.
- 2026-12-23 16:58 UTC: dense energies per cell (2 B): checkerboard 0, rows +0.21 (+-0.12), BURIED -0.47 eV -> boron prefers to go one plane deeper (0.24 eV per atom), where the contact fails; boron needs very cold growth, gallium is the safer InAs contact if it stays in place. Queue 94 now: Al-P state maps -> GaP_GaP_III_sub, GaP_AlP_III_sub (do Ga/Al stay?), GaAs_BP_III_sub (level trend; idea: buried boron for InSb, needs ~-0.7 eV) -> order2 energies (queue94_order2.log) -> GaP_InAs_V -> germanium.
- 2026-12-23 16:53 UTC: GaP_BP_III_sub done (boron one plane deeper): Ev -1.06 eV, contact term -0.75 (three times the direct contact), empty level at -0.01 eV, i.e. at silicon's valence band: unusable, boron must touch phosphorus. Dense energies of the three boron arrangements running (results/order_energy.json, last one GaP_BP_III_sub).
- 2026-12-23 15:56 UTC: boron in rows relaxed: NO filled level (top -0.16), empty levels +0.16/+0.27 (thin), Ev -0.66/-0.68, i.e. contact term -0.35...-0.37 (checkerboard -0.25): InAs estimate 19-40 K for rows, 37-54 K for the checkerboard. CORRECTION: 'rows strongly preferred' was a k-mesh artefact (the 2x2 and 2x3 relax meshes differ by 0.08 eV/atom in bulk = 3.1 eV per cell); corrected, the checkerboard is ~0.9 eV lower. New dft/order_energy.py (dense SCF per structure, results/order_energy.json) runs after GaP_BP_III_sub (running since 15:45); log queue94_order.log. Never compare total energies between the a x a and 2x1 cells at the relax meshes.
- 2026-12-23 15:09 UTC: boron in rows (GaP_BP_III_2x1): start structure has a gap of 0.028 eV and is already 0.062 Ry (0.85 eV per cell, two contacts) LOWER in energy than the relaxed checkerboard (GaP_BP_III, whose cell is 1.5 % too short: worth ~0.1-0.2 eV), so rows are strongly preferred and decide whether boron works. Relaxing now with --min-gap 0.01 (new option); GaP_BP_III_sub was stopped after 1 min and follows. [WRONG on the energy, see the entry above: k-mesh error.]
- 2026-12-23 15:04 UTC: GaP_AlP_III done: Ev -0.757 / -0.753 eV (two routes), level +0.05/+0.06 thin cell. Contact terms on GaP: B -0.25, Ga -0.31, Al -0.45 eV. Aluminium shifts InAs too far (E_int 0.02-0.14 eV); boron stays the choice. GaP_BP_III_2x1 running since 14:54, then GaP_BP_III_sub.
- 2026-12-23 14:28 UTC: squeezed InAs has NO PBE gap in bulk (inverted; qe_contact001.bulk now stops in that case), InAs_BP_III dropped. New --rows (2x1 order of the mixed plane, C.use_2x1(): 7.73 x 3.87 A cell, same atoms). Queue 94: GaP_AlP_III (running) -> GaP_BP_III_2x1 -> GaP_BP_III_sub -> GaP_V / Al-P maps -> GaP_InAs_V -> germanium. Compare total energies of GaP_BP_III, _2x1, _sub (last '!' in relax.out).
- 2026-12-23 14:05 UTC: GaAs_BP_III done: boron contact works under GaAs (thick Si: top filled +0.03 = merged band edges, empty level +0.29/+0.31), Ev -0.22 relaxed film; InAs estimate for boron 37-54 K. Queue 94 now: GaP_AlP_III (running) -> InAs_BP_III (InAs itself, squeezed 11.6 %, exit 3 if no PBE gap) -> GaP_BP_III_sub (new --sub: boron one plane deeper; compare total energies with GaP_BP_III, same atoms) -> GaP_V / Al-P maps -> GaP_InAs_V -> germanium. Bulk InAs reference: contact001/InAs. Disk 2.0 GB free: delete mixed001/*/tmp_first of finished runs.
- 2026-12-23 12:38 UTC: thick silicon confirms the boron contact: top filled state -0.06 eV (ordinary silicon state), empty level +0.20/+0.23 eV. Boron under InAs: 37-45 K (gallium 29-39). GaAs_BP_III relaxing since 12:35, then its states and thick map, then GaP_AlP_III and the rest.
- 2026-12-23 12:26 UTC: BORON CONTACT (GaP_BP_III) has NO filled level above Ev(Si) (top filled -0.11 eV), an EMPTY one at +0.17/+0.21; Ev shift -0.54/-0.57. NEW dark path: a contact level is a stepping stone, rate set by max(E_t, E_int - E_t) (contact_capture.py dark_steps/t_max): gallium contact under InAs 29-39 K (was 29-44), boron 33 K if its level stays at 0.17, 37-54 K if it lies above Ec(InAs). Queue 94 re-ordered: thick GaP_BP_III (running) -> GaAs_BP_III + states + thick -> GaP_AlP_III (stopped early, restarts) -> GaP_V / Al-P state maps -> GaP_InAs_V -> germanium runs.
- 2026-12-23 12:09 UTC: thick silicon, GaAs_GaP_III: contact level +0.152/+0.156 eV (GaP film +0.115). Under InAs expect ~0.15-0.2 against the limit 0.16-0.24: thin margin, a shallower contact is needed. GaP_BP_III relaxing since 11:43 (rigid gap only 0.042 eV, so its level may be deep; the relaxed map decides).
- 2026-12-23 11:35 UTC: GaP_GaAs_III done (Ga in the mixed plane, As next to it): Ev -0.65 eV, contact level +0.17/+0.18 eV thin cell. Order Ga-P 0.09 < Ga-As 0.18 < In-As 0.36: phosphorus first, light group-III atom. NEW in queue 94 after thick GaAs_GaP_III (running): GaP_BP_III (boron half layer, orders 2x1 at 0.5 ML on Si(100)) and GaP_AlP_III + their states. The queue shell now also waits for an orphan interface_states.py.
- 2026-12-23 10:42 UTC: GaAs_GaP_III done (GaAs film on one Ga-P start layer): Ev -0.211 eV strained film, -0.27/-0.28 relaxed film (core_route.py / strain route), i.e. contact shift -0.33...-0.36 against (110) (+0.06...+0.085); level +0.13/+0.14 eV in the thin cell. InAs estimate widened: shift -0.24...-0.33, E_int 0.16-0.24 eV, T max 29-44 K; contact level must be < 0.16-0.24. New dft/core_route.py (second route to mixed001 line-ups; bulk and stack at the SAME cutoff, 60 vs 80 Ry differ by 0.45 eV for GaAs). Queue 94: GaP_GaAs_III running, then its states, then thick GaAs_GaP_III (new), then the rest as before. After every mixed001 run: strain_refs.py --np 2 (~4 min next to the queue), core_route.py --np 2, qe_mixed001.py --summary.
- 2026-12-23 09:04 UTC: thick silicon, GaP_InAs_III: bound level +0.38 eV, localized at one contact, above Ec(InAs) = 0.22-0.24 -> the In-As contact is out as computed (squeezed 10 %); the gallium contact (0.08-0.12) stays in. Favoured now: one Ga-P start layer, then InAs. Queue 94: GaAs_GaP_III running (orphan, writes results/mixed001.json itself) + states, then NEW GaP_GaAs_III (Ga in the mixed plane, As next to it: which atom makes the level deep?) + states, then other maps, GaP_InAs_V, dipole001 jobs. Logbook updated.
- 2026-12-23 08:52 UTC: (1) GaP|Si(110) DONE: dEv -0.306 eV natural / -0.325 strained = midpoint of the two Si(100) contacts (-0.308): contact term +-0.31 confirmed (results/dft_offsets.json). (2) Thick silicon, GaP_III (17 planes): bound level +0.115 eV, NOT ~0.01 as the one-band model of the previous entry said; one contact 0.08-0.12 eV, estimate under InAs 0.12-0.17 (< Ec 0.22-0.24, but caught holes stay minutes to months at 40 K; cost 2-12 % of the signal). Line-up step converged to 5 meV with silicon thickness. GaP_InAs_III thick running, then GaAs_GaP_III. TODO after it: logbook entry (corrected 0.63 eV, In-As -0.68, (110) check, bound states, capture, Ge -0.65), PR.
- 2026-12-23 08:14 UTC: CORRECTION to the bound-level depths: the +0.09 / +0.37 eV pair is the in-phase combination of BOTH contacts through 1.2 nm of silicon (state maps), so one contact in thick silicon is shallower: model 0.00-0.02 (Ga) / 0.17-0.27 (In), with an InAs film 0.04-0.09 / 0.25-0.37 eV. New option interface_states.py --thick 8 (28 planes, relaxed contacts, one SCF). IDEA: one Ga-P start layer under InAs keeps the shift and the shallow level. Queue 94 order now: GaP|Si(110) final SCF (--max-steps 7, resumed after 6 steps, soft shear mode) -> thick GaP_III, GaP_InAs_III -> GaAs_GaP_III (GaAs film on one Ga-P layer) + states -> other state maps -> GaP_InAs_V second try -> dipole001 Ge, Si_GaAs1, Ge_GaAs1, Ge_AlP2. The (110) run is an orphan: read ~/work/interfaces/SiGaP110/offset.json (no 'done' line in queue94.log).
- 2026-12-23 06:53 UTC: CAPTURE ESTIMATE done (scripts/contact_capture.py, 3 tests): a hole crossing a III-V|Si contact is caught by the bound level with ~2-12 % probability (one-phonon golden rule, DK 6.6-13e8 eV/cm; insensitive to level depth, width, field). Costs signal, does not rule the contact out. The stricter condition: the filled contact level must lie below Ec(InAs) = Ev(Si)+0.22-0.24 eV, or electrons spill into InAs and charge the contact; Ga contact +0.09 passes, In-As contact +0.37 (squeezed 10 % on GaP) fails as computed -> next: level for a relaxed InAs film (state maps queued). GaP|Si(110) still relaxing (first scf took 43 min). Keep-alive watcher restarted 06:51 UTC.
- 2026-12-23 05:41 UTC: NEW CONCERN, bound states at the contact. Highest filled level at Gamma against bulk Ev(Si): GaP_III +0.09, GaP_V +0.31, GaP_InAs_III +0.37 (rigid +0.47), GaP_InAs_V rigid +0.77 (this closed its gap, 4 meV, first try skipped). Above Ev(Si) = can trap holes. New dft/interface_states.py shows where a state sits along z (results/interface_states.json; GaP_III: 64 % in Si, 26 % on the contact planes, 10 % film). The In-As layer here is squeezed 10 % to silicon's lattice, which pushes hole levels up; a relaxed InAs film would have less of this. Queue 94 order now: GaP|Si(110) (running, ~/work/interfaces/SiGaP110), GaP_InAs_V again (shorter start bonds), states of GaP_V / GaP_InAs_III / GaP_InAs_V / Ge_AlP1 / Si_AlP1, then Ge, Si_GaAs1, Ge_GaAs1, Ge_AlP2.
- 2026-12-23 05:24 UTC: Ge_AlP1_pn corrected for leftover strain (film +0.5 % along z): mean Ev(Ge)-Ev(Si) +0.033 -> -0.043 eV. Older Si|Ge stack without the layer: mean +0.60 (top 0.854 minus splitting 0.25). So the layer shifts Ge by about -0.65 eV, the same as in pure Si (-0.648). Supersedes the -0.57..-0.62 below; the same-settings baseline `Ge` in queue 94 will confirm.
- 2026-12-23 05:22 UTC: GaP_InAs_III done: -0.578 eV as run, but the cell was started too tall (Si +1.5 %, film +2.4 % along z after relaxation). NEW dft/strain_refs.py recomputes both bulk references at the relaxed spacing: corrected **-0.68 eV** (plain gallium contact: -0.62, correction there only -0.006; GaP_V +0.007). So In/As at the contact keep the shift, slightly larger. Run strain_refs.py after every mixed001/dipole001 run (bulk SCFs cached in ~/work/interfaces/strain_refs). GaP_InAs_V running.
- 2026-12-23 04:51 UTC: Ge|Si(001) with half an Al-P layer DONE (relaxed, gap 0.33 eV): potential step -0.03 eV against +0.585 without the layer (older Si|Ge run, queue 65 settings), band shift about -0.57 to -0.62 eV; strained Ge drops from about +0.94 to +0.37 eV (with spin-orbit), a relaxed Ge film (+0.50) would land near -0.1. Same-settings baseline `Ge` (no layer) still to run. Now running: GaP_InAs_III (gap 0.118 eV before relaxation, valid).
- 2026-12-23 03:23 UTC: BOTH GaP|Si(001) neutral contacts done (results/mixed001.json): group-III -0.616, group-V -0.005 eV relaxed, difference 0.61 eV (point charges 0.73), midpoint -0.31. Transfer to InAs via 1/(eps a) (`qe_mixed001.py --summary`): shift -0.23..-0.26, Ev(InAs) -0.19..-0.16, Ec(InAs)-Ev(Si) 0.23..0.25 eV, ok to 41-46 K; InAs0.8Sb0.2 fits too, InAs0.7Sb0.3 just misses. Queue 94 re-ordered: Ge_AlP1_pn (running), then NEW GaP_InAs_III / GaP_InAs_V (`--wet InAs`: In and As as contact atoms, GaP film) and GaP|Si(110) reference (~/work/interfaces/SiGaP110), then the remaining Ge / Ga-As dipole runs.
- 2026-12-23 00:56 UTC: Si|Al-P half coverage RELAXED: step -0.648 eV (rigid -0.684), gap 0.040 eV, 8 SCFs in 27 min (old setup ~28 min EACH). results/dipole001.json. Queue 94 now on GaP_III (bulk GaP scan first, then the 40-atom contact), then GaP_V, then Ge.
- 2026-12-23 00:23 UTC: k-point check passed: two shifted points against 4x4x1 on Si|Al-P rigid: step -0.675 / -0.684 eV, largest force error 8e-4 of 1.8e-2 Ry/bohr, 10 instead of 38 min. The 3x3x1 check run did not converge in 48 iterations and was stopped; not needed, because qe_dipole001.slab() (also used by qe_mixed001) now takes the density from the two-point runs, starts the relaxation from the first density, reads the potential from the relaxed density and gets the gap from a 3x3x1 nscf. Si_AlP1_pn resumed at 00:21 from step 3.
- 2026-12-22 23:35 UTC: NEW IDEA + SPEED-UP. (1) Neutral III-V|Si(001) contacts have ONE half-mixed plane (Si+III then V, or Si+V then III); point charges put them -0.3 / +0.3 eV from the (110) line-up, so an indium contact alone could bring InAs below Si (needs -0.10). Driver research/interfaces/dft/qe_mixed001.py (tests/test_mixed001.py), GaP test case, in queue 94 after Si_AlP1_pn. (2) Relaxations now on two shifted k-points (2x2x1 shifted, -nk 2), SCF on 3x3x1, slabs 9/7 planes; the 4x4x1 relax of Si_AlP1 was stopped after 3 steps (copy relax_444.out) and resumes from there. Check run kc2/kc3 in ~/work/interfaces/dipole001/Si_AlP1_pn compares forces and step with 4x4x1.
- 2026-12-22 22:2x UTC: first dipole number, Al-P half coverage inside Si, rigid lattice: step -0.684 eV (estimate -0.689), PBE stack gap only 0.046 eV; relaxing (one SCF ~40 min). If the gap closes during relax, shorten the slabs (na/nb).
- 2026-12-23 09:2x UTC: SrSn2As2 GW VERDICT REVISED (`exploration/physics/README.md` section 5, `gw_zero_momentum.py`; own analysis, UNREVIEWED). The drift of the G0W0 shift d with the grid (GPAW FF -0.120/-0.172/-0.209, Yambo -0.073/-0.100/-0.123) comes from the bands 23/24 swapping character 0.045 1/A from Gamma, inside the cell of the Q = 0 point on every grid. The missing part of the integral was computed from DFT overlaps at 987 momenta. Test without free input: bare exchange, which moved by 1.3 eV (GPAW, 3^3 to 8^3) and 0.9 eV (Yambo, 4^3 to 8^3), stays within 0.07 and 0.02 eV after the correction. Corrected d: GPAW FF -0.096/-0.091/-0.102, with the cutoff step -0.145 +- 0.03 eV; Yambo -0.138/-0.154/-0.168, about -0.20 with more bands and full frequency. Critical value -0.165. So the 1/K fits to -0.29...-0.32 eV (entries of 2026-11-30 and 2026-12-01 below, logbook, full_report_z2, dft_summary) should no longer be used, and "leans normal" becomes UNDECIDED: one-shot GW sits on the transition, and the PBE starting point alone shifts d by 0.03 eV between the two orders. Next step that could decide: self-consistent GW started from each order, or ARPES; NOT denser one-shot grids. The older texts were left as they are. DFT Studio now warns in GW runs with a DFT gap below 0.3 eV. Work files of the study: $DMT_WORK/gw_zero_momentum (not in git; `gw_zero_momentum_runs.py` makes them again, about 1.5 core hours for the overlaps, 2 h on 4 cores for GW at 6^3/50 eV).
- 2026-12-27 20:55 UTC: DFT STUDIO DELIVERED TO THE USER: the four installers (`app/build.py`, version aef769941914 = commit 7d2d2f0b) and a new one-file demo (`preview.cjs --file`).
  The Linux installer was tried on an empty account without network: nine calculations in three programs finished. Mac and Windows files were never started on real machines and are not signed.
  Everything is on the branch `claude/stoic-maxwell-xwaaqj`; on 2026-12-28 `main` was merged into it and, as the user wished, a pull request to `main` opened. 2,685 tests pass.
- 2026-12-27 20:50 UTC: DFT STUDIO: RELAXATIONS WITH THE BUILT-IN ENGINE 1.1 TO 1.5 TIMES FASTER (own analysis, UNREVIEWED; logbook entry of the same day).
  While atoms are on their way to rest, a cycle converges only as far as the next step needs it (`Calculation.enough`, `Engine.towards`, `Downhill.run`), in full once they have arrived.
  Ten cases: same number of steps, places within 0.002 A, energies within 0.12 meV per cell. Time estimates of relaxations fitted to the steps of 60 finished runs (they assumed 3 times too many).
- 2026-12-27 20:00 UTC: DFT STUDIO: A SMALLER CRYSTAL BEHIND EVERY SURFACE (own analysis, UNREVIEWED; two logbook entries of the same day).
  The crystal that a slab, a junction or a crystal shape is compared with is computed in the cell that takes the least time (`structures.stacks`, `grids.behind_surface`), in all programs:
  silicon (210) 4.5 times, (211) 3.1 times faster at the same energy. (111), (100) and (110) of most simple crystals keep their cell. k-points per length never fewer than before.
  THE COMPUTED SHAPE OF SILICON IS NOT THE REAL ONE (faces rebuild in wider patterns; 89 % (210) from smallest cells). The page warns for crystals with four neighbours per atom;
  the gallery shows table salt (`example-NaCl-shape`) instead.
- 2026-12-27 18:30 UTC: DFT STUDIO, BUILT-IN ENGINE: A SEARCH THAT NEVER ENDED, AND GIVING UP EARLIER (own analysis, UNREVIEWED; logbook entry of the same day).
  Slabs with equal sides had a dipole of 1e-7 instead of none; at standard and tight accuracy adsorption runs could stop with "the search for N states ... did not come to an end".
  Fixed in `planewave/layer.py`. No finished result was wrong. A cycle that gets nowhere is given up after 17 to 36 steps instead of 60 (`scf.stale`), the last way never.
  Four new pictures in the gallery (graphene under a microscope, silicon's shape, iron's bands, hydrogen on graphene) with new examples `example-graphene-stm`, `example-Si-shape`,
  `example-Fe-bands`, `example-graphene-H`. NEXT: new demo recording, quantum-dot leftovers, solver ideas, new installers.
- 2026-12-27 17:00 UTC: DFT STUDIO, BUILT-IN ENGINE: CRYSTAL SHAPES, ATOMS ON SURFACES, MICROSCOPE PICTURES (own analysis, UNREVIEWED; logbook entry of the same day).
  Goals `facets`, `adsorb` and `stm` now run with the built-in engine too, with all its functionals and (except magnets) with spin-orbit coupling. Silicon faces within 1 % of GPAW.
  FAULT FOUND IN pw.x: the free hydrogen atom (one electron, moment exactly 1) comes out 0.06 to 0.07 eV too low with PBE and PBEsol, because the gradient correction of the
  correlation is left out where rounding makes the polarisation larger than one. Studio writes a moment of 0.99999 now. EARLIER ADSORPTION ENERGIES OF SINGLE H ATOMS FROM
  QUANTUM ESPRESSO ARE 0.06 TO 0.07 eV TOO WEAK; those against half a molecule, and all from GPAW, are not affected. H on graphene: -0.722 eV with the engine and with pw.x.
  SECOND FAULT FIXED: moments that vanish at the start of a relaxation stayed away (GPAW and the engine; pw.x checks by itself). REPEAT GPAW RELAXATIONS OF MAGNETS THAT ENDED
  WITHOUT ANY MOMENT. GPAW's volume curves of magnets with a van der Waals term failed; they run now. The data sheet of a material no longer mixes runs with and
  without magnetism. Tests now look for exchanged words that are missing in a script of the engine (`tests/test_inputs.py`).
  THIRD FAULT FIXED (engine): magnets with nearly empty places or one empty direction of the spin failed with the vdW-DF family (libvdwxc sets no limit to the slope of a direction,
  Quantum ESPRESSO does) and with TPSS/revTPSS (libxc returns derivatives up to 1e30 below 1e-8 electrons per bohr^3). See `planewave/library.py`: `Distant.limited`, `Polarised`.
  FASTER: where a crystal turns out to have no gap, the cycle with a smearing goes on from the state already found (3 to 6 of 11 to 19 steps saved). NEVER do that for hybrids:
  InSb with HSE06 stays 0.107 eV above its ground state.
- 2026-12-27 16:00 UTC: DFT STUDIO, BUILT-IN ENGINE: MAGNETS (own analysis, UNREVIEWED; logbook entry of the same day). Spin polarisation in the
  built-in engine for the ground state, bands, density of states and everything that moves atoms, with all its functionals, U, exact exchange and a fixed number of unpaired
  electrons: within 0.04 meV per atom of pw.x for Fe, Ni, Cr, MnO, NiO, O2. Not for optics, transport, topology, Berry curvature, nor with spin-orbit coupling.
  FAULT FIXED FOR EVERY PROGRAM: magnetic atoms in oxides, halides, chalcogenides and pnictides started with the small moments of the metals (Ni 0.8), which can end in a state
  with a small moment or none. They now start with high spin (`methods.starting_moments`), and the page says when moments have vanished. EARLIER MAGNETIC RUNS OF SUCH
  COMPOUNDS THAT ENDED WITH A SMALL MOMENT OR NONE SHOULD BE REPEATED. New installers (code of 0651bff1, without magnets) were sent to the user at 15:23 UTC. The check of
  platinum's spin Hall conductivity by postw90 did not finish (container restarted after two hours). NEXT with this engine: stm/adsorb/facets; a new demo.
- 2026-12-27 14:05 UTC: DFT STUDIO, BUILT-IN ENGINE: BERRY CURVATURE, SPIN TEXTURE, SPIN HALL (own analysis, UNREVIEWED; logbook entry of the same day).
  The goal `berry` now runs with the built-in engine by default, with all its functionals (37 trials on AlP): `planewave/patches.py` keeps small
  matrices around the momenta of a coarse mesh (`patches.npz`), `berry.py` turns them into the page. Platinum: spin Hall conductivity 2285 +- 4 (hbar/e) S/cm in 2 minutes; MoS2 curvature at K 16.76 A^2, exact to 0.5 %. TWO FAULTS OF OLDER RUNS WITH ANY PROGRAM, FIXED:
  every spin Hall conductivity had the WRONG SIGN, and light that turns was wrong where two filled states share an energy. Studio works older runs out again
  when they are opened (`berry.outdated`). In the gap of an insulator the spin Hall conductivity from Wannier functions is mostly truncation error.
  The app installers sent before 27 December 15:23 UTC still have these faults and that of the hybrids.
- 2026-12-27 11:55 UTC: DFT STUDIO, BUILT-IN ENGINE: TOPOLOGICAL CLASS, AND EXACT EXCHANGE REPAIRED (own analysis, UNREVIEWED; two logbook entries of
  the same day). (1) The goal `topology` now also runs with the built-in engine, with all its functionals: `planewave/topology.py` (parities, states at any
  momentum), `winding.py` (follows the Wannier centres; shared with `engines/gpaw_topology.py`), `images.py` (states turned by symmetries). Grey tin, Bi2Se3
  and stanene: same class as GPAW by both routes. FAULT FOUND AND FIXED: the class from the Wannier centres could be wrong without a warning when the bands
  are inverted in a small part of the zone; topology runs of crystals WITHOUT a centre of inversion made before 27 December should be repeated if the gap is
  small. (2) Hybrids with the built-in engine were wrong by about 2 eV per atom in cells of several primitive ones (`6fec237a`), and could fill parts of a
  level in crystals with a small gap; the loop over the exchange now mixes earlier rounds (`rounds.py`), so exact exchange settles for interfaces too.
  THE APP INSTALLERS SENT TO THE USER STILL HAVE THE HYBRID FAULT: rebuild. (3) U with spin-orbit coupling stopped with an error in every goal; fixed.
  NEXT with this engine: Berry curvature and spin Hall conductivity (prototype with small models of the bands around each momentum agrees with direct sums),
  magnets, then stm/adsorb/facets.
- 2026-12-27 09:15 UTC: DFT STUDIO, BUILT-IN ENGINE: CONDUCTIVITY AND SEEBECK (own analysis, UNREVIEWED; logbook entry of the same day with the
  comparison table). The goal `transport` now also runs with the built-in engine, with spin-orbit coupling, meta-GGAs, U and hybrids.
  `studio/planewave/flow.py` holds the mesh and the counting, shared by both programs; `studio/planewave/nearby.py` finds the bands around a momentum from the
  reduced basis; `Calculation.transport`. `engines/gpaw_transport.py` was rewritten to use flow.py and gives the same results as before. Agreement with
  GPAW: masses, gaps and Seebeck coefficients of Si and GaAs (+SOC) and the plasma energy of Al within about 1 %, of Cu 1.1 %. Also: hybrids for defects no longer
  use 10^3 momenta for the reference crystals (`grids.element_grid`), and bands with PBE0, B3LYP or Hartree-Fock lost ripples of up to 13 meV
  (`exchange.pole`; older runs of these functionals with the built-in engine have them, HSE06 never had). The motion of 54 Si atoms agrees
  with GPAW (logbook).
- 2026-12-27 08:00 UTC: DFT STUDIO, BUILT-IN ENGINE: SURFACES, INTERFACES, DEFECTS, MOLECULES (own analysis, UNREVIEWED; logbook entry of the same day
  with the comparison table). The goals slab, interface and defect now also run with the built-in engine, with spin-orbit coupling and hybrids. New:
  `studio/planewave/layer.py` (dipole layer for slabs with two different faces), `builtin_moves.CELLS`, `atoms.Engine` answers for levels and potential
  as GPAW does, so the scripts are the same. The mixing is chosen by how much of the cell is empty (`scf.filled`, `FULL_METAL`, `METAL_AND_SPACE`).
  Eleven functionals failed for ammonia because their formulas have false deep wells in almost empty space; `planewave/library.py` (`sensible`,
  `fading`) cures ten of them. M06-L has no bottom around empty space (`checks.py`, `support.py` refuse it there). AlAs/GaAs takes ten times as long
  as with GPAW, because Ga and As keep their 3d electrons here: the guide sends such junctions to GPAW. Memory: the first cycle of a metal is freed
  before the second (`calculation._solve`); the estimate counts the reference crystals. Searches for states stalled where the two halves of a crystal
  were mirror images only to 1e-5 bohr (copper hop); `crystal.evened` and `crystal.exact` cure it. Path search of molecules: forces that only turn
  the molecule are left out (`learned_search.without_turn`), a chain that folds back starts again (`Search._lead`). Silicon heat conduction with the engine: 127.4 W/(m K) on
  36^3 at 300 K, still growing with the grid. PbS dots (0.74 and 1.17 nm, bare): gaps 2.20 and 1.27 eV with spin-orbit coupling; the box model for
  wider dots does not hold for them and is refused. Next: transport, Berry curvature and magnets with the engine; new installers and a new demo.
- 2026-12-27 03:00 UTC: DFT STUDIO, CODE IN SMALLER PIECES (user: "Things need to be different coded better as well"). Step 1: `advisor.py` and
  `analysis.py` (the functions `advise`, `sections`, `trust`, `validate` had 354 to 553 lines) became `kinds, grids, accuracy, suggest, checks` and
  `items, result_sections, result_tables, result_trust`, with one short function per decision; `response.py` was cut in the same way. Map of the code:
  `exploration/dft_studio/docs/architecture.md`. A change of the code that must not change an answer is checked with `tests/outputs.py` (17,670 answers:
  suggestions, warnings, input files, times, every finished run). Step 2: the GPAW scripts
  are put together by one class (`engines/gpaw_script.py`), shared text stands in `gpaw_pieces.py`, the simple questions in `gpaw_goals.py`; the import
  lines follow from the names that a script uses (`engines/import_lines.py`), and a script with an unknown name is refused. Compared: 9,056 scripts, old
  against new; 24 real calculations. Step 3:
  `workflow.py` (1,740 lines) keeps what turns a request into a run; the rest became `builders, recipes, estimates, estimates_builtin, run_pages,
  run_list, headlines`. Compared: 17,849 answers and 2,826 estimates, old against new. Step 4: `engines/qe.py` became `qe_input.py`
  (class `Deck`), `qe_output.py`, `qe_goals.py` (writer and reader of each question side by side) and `upf.py`; constants in `studio/units.py`. Compared: files and
  results of 5,236 cases, old against new; 6 real QE runs. Step 5: the page's JavaScript is 81 ES modules that import what they
  use (before: 49 scripts sharing 656 global names, 42 of them needing each other in a circle); `core.js` is gone, `tests/test_modules.py` keeps it so. Compared: 398
  recorded page views, 2,189 presses, all browser tests. Step 6: the longest JavaScript functions in
  pieces (596 -> 187 lines), limits in `exploration/eslint.config.mjs`; compared: 482 page views. Step 7: the same for Python (`server.py` and `readers.py`
  in modules, `scf.ground_state` = class `Cycle`), limits in `exploration/pyproject.toml` (25 branches, 80 statements, 5 levels, 8 arguments without a
  name). Compared: 1,900 requests to the old and the new server, 17,849 stored answers, 721 VASP files, 485 evaluations of finished runs, 17 ground states to the last bit, STM runs
  with both programs. Faults found on the way and repaired: `docs/audit.md`, last lines. NEXT: silicon runs with the built-in engine (heat conduction,
  motion), then new installers and a new demo (both still contain the code before all this).
- 2026-12-26 24:00 UTC: DFT STUDIO, NEW NAVIGATION (user: "not very user friendly to actually do calculations and navigate", also "without having AI
  assistance"). A new calculation goes in three steps, each a page of its own (`calc.js`: `stepper`, `materialStep`, `questionStep`, `CalcPage`); all
  runs are one table (`runlist.js`); an open run has a list of contents and shows one part at a time (`runs.js`: `RunPage.contents`); special pages
  stand on *Tools* (`tools.js`); *Help on this page* or the key ? explains every page (`help.js`); materials are found by common names (`names.js`);
  a failed run offers buttons that repeat it with the remedy (`track.py`: `remedies`, `careful` = smaller steps of the cycle in GPAW, QE, ABINIT).
  `tests/newcomer.cjs` walks the whole way in a wide and a narrow window. Fixed on the way: GPAW ground states on several cores could fail after the
  cycle, in the step for bonds and charges (`gpaw_charges.with_bumps`). NEXT (user: "things need to be coded better"): split the longest functions
  (`advisor.advise` 553 lines, `analysis.sections` 472, `analysis.trust` 447, `advisor.validate` 354 …) and give the scripts of the page imports instead of 655
  shared names, with outputs compared before and after; then a new demo, new installers.
- 2026-12-26 22:40 UTC: DFT STUDIO, BUILT-IN ENGINE: ATOMS THAT MOVE (own analysis, UNREVIEWED; logbook entry of the same day). Barriers, motion,
  thermal expansion and heat conduction now also run with the built-in engine: `studio/planewave/atoms.py` (a calculator of ASE),
  `studio/engines/builtin_moves.py` (the scripts; they share their parts with `gpaw_barrier.py`, `gpaw_heat.py`, `gpaw_conduct.py`). Aluminium against
  GPAW: barrier 0.573/0.583 eV, a(300 K) 4.054/4.050 A, expansion 21.8/21.5 ppm/K, B 74.7/75.2 GPa. Smearing: Quantum ESPRESSO and the built-in engine
  use cold smearing, which needs 2.565 times GPAW's number for the same smoothing; Studio suggests 0.27 eV there. Cutoffs with PseudoDojo files follow
  the table `data/cutoffs.json` (`advisor.SOFT`: 550 eV for Si instead of 1090), except for optics, dfpt, tc and for SCAN-like functionals
  (`advisor.rough`), which have not been tried or need more. Cycle repaired for cells of 100 atoms and more (`scf.CROWD`, `PATIENCE`), empty levels of
  metals are found with less care (`need` in `scf.lowest`). Known weakness: Cu with 8 atoms at ONE momentum does not converge (60 steps; fine with 2x2x2).
  Al elastic constants still jump by tens of GPa between 12^3 and 20^3 momenta.
- 2026-12-26 18:50 UTC: DFT STUDIO, BUILT-IN ENGINE: LARGE CELLS AND MOLECULES (own analysis, UNREVIEWED; logbook entry of the same day). In the repo:
  `studio/planewave/team.py` (threads that divide the work on one momentum), `studio/planewave/projectors.py` (projectors kept in both precisions, in
  single, or made when needed; limit `scf.ROOM`), LDA/PBE family with written-out real derivatives (8 times faster), transforms of real functions, forces
  of the local part once per element. Level with pw.x on one core and up to 1.4 times slower on four (Si64, MgO54, benzene, Si128). Time and memory
  estimates refitted from 21 runs. Small crystals: `studio/planewave/helpers.py` divides the momenta among processes (`scf.Points` is the
  same in one process); 2.5 to 3.4 times faster on four cores, and 1.1 to 2.4 times faster than pw.x for six small crystals with the same energies.
  Next: new app files, then motion, barriers and heat with the engine (ASE calculator); the reduced basis (bands, spectra) still uses threads.
- 2026-12-26 17:20 UTC: DFT STUDIO, BUILT-IN ENGINE: FASTER WHEN ATOMS MOVE (own analysis, UNREVIEWED; logbook entry of the same day). In the repo:
  real states at momenta with 2k whole (`scf.Twins`, half the time there); `studio/planewave/history.py` predicts density and states of the next
  arrangement from the last eight and hands on what the mixing has learned; forces from projectors already in memory; the gap is searched again only
  where the atoms can have closed it. Motion at 600 K, equal accuracy, one core: Si8 3.22 -> 1.30 s per step, MgO8 4.43 -> 1.52 s. `workflow.memory()`
  now counts the larger cell of vibrations, heat and motion (an MgO 4x4x4 vibration run had been announced with 0.35 GB and ran out of 16 GB).
  Next: projectors made when needed (memory of large cells), then the engine as an ASE calculator for motion, barriers and heat, a small basis inside
  the self-consistent cycle, polynomial-filtered solvers, second-order convergence. Each is kept only if it is faster at equal accuracy.
- 2026-12-26 15:30 UTC: DFT STUDIO: LOSS FUNCTION AT EVERY MOMENTUM FROM THE BUILT-IN ENGINE (option "Loss function at every momentum" of the goal
  `optics`; own analysis, UNREVIEWED; logbook entry of the same day). Files: `studio/planewave/momenta.py` (states anywhere in the zone by symmetry,
  amplitudes as one matrix product, screening within the 70-140 strongest patterns of the static response), `dielectric.py` (`ends`, `filled_in`,
  `kernel`), tests `tests/test_momenta.py`. The Rate Lab, the plasmon section and the daily modulation read the table (`loss_q.npz`,
  `docs/results_format.md`). Against GPAW, same momenta, int W/w dw: silicon 0.1 % in the RPA and 3 % in the ALDA up to 4 per A, ZnS (3d) 1.6 %, Al 1 %
  up to 3.5 per A; above 4 per A pseudo-waves give 3, 11, 30 % too much (4-5, 5-6, 6-7 per A). Errors found on the way: spread of transitions lost
  f-sum strength (Al plasmon 14.4 instead of 15.9 eV; also slightly in the pushed light spectra), empty bands counted from the bottom of the filled
  ones (light spectra too weak above ~50 eV), own calculations took the wrong kernel on runs with excitons. All corrected, see `docs/audit.md`.
  IN WORK (scratch, `~/studio/soc/asec` and `~/studio/soc/pred`): real-number states at momenta with 2k whole (halves the time without inversion
  centre), the next density and states predicted from earlier geometries, then the engine as an ASE calculator for motion, barriers, heat.
- 2026-12-26 11:15 UTC: DFT STUDIO: QUANTUM DOTS AND FILMS OF DOTS (goal `dots`, GPAW only; own analysis, UNREVIEWED; logbook entry of the same day).
  Files: `studio/dots.py` (shape, surface, film), `engines/gpaw_dots.py` (the job: crystal, relaxation, levels, light, film bands, steps at finite
  momentum), `dot_levels.py` (what the levels say; model for wider dots), `dot_response.py` (loss function for the Rate Lab), `engines/thin.py`.
  Tests: `test_dots.py`, `test_dot_levels.py`, `test_dot_response.py`, `test_thin.py`. Results: model for wider dots predicts Si59/Si87 within 0.08 eV from
  Si29; Si10H16 in the Rate Lab gives bulk silicon's rate per kg at 10 MeV within 6 % and a seventh of it at 2 MeV. Tried: PBE, LDA, PBEsol, PBE+D3,
  PBE+U, r2SCAN, SCAN, TPSS, HSE06, PBE0, vdW-DF-cx (`data/goal_tests.json`). NOT done: the attraction of electron and hole, charging energy, dots above about 160 atoms, a test
  of the model on PbS, PbS dots in the Rate Lab (the sub-eV case that matters for dark matter), an example run in the library.
  Found on the way: (1) GPAW's `dipole_matrix_elements_from_calc` changes by up to a factor of 3.7 when a molecule crosses the border of the cell and needs
  > 10 GB for 163 atoms; Studio has its own routine (`AMPLITUDES`). (2) Meta-GGAs did not settle in GPAW around empty space; `engines/thin.py` cures TPSS,
  r2SCAN, SCAN, mBEEF and closed-shell M06-L; M06-L with two spin directions has no lower bound there and is refused. A limit on d(e)/d(tau) makes it settle
  but the forces wrong by 0.2 eV/A, so do not add one. (3) GPAW put empty levels around
  molecules, layers and pores too low with exchange that has no limit: 1.0 to 1.1 eV with vdW-DF2 and vdW-DF-cx, 0.1 eV with BLYP's; cured in the same file
  with the rule of pw.x, checked against Quantum ESPRESSO and the built-in engine. Older GPAW gaps of such systems with these functionals: repeat them.
  (4) `structures.bonded()` no longer counts contacts between metal ions as bonds: 19 of 354 suggested
  surface faces changed (Li2O, Na2O, K2O now (111)), which closes the OPEN note below. (5) The page of a new calculation has a line "Options" for every
  question; before they were hidden three clicks deep.
- 2026-12-25 21:50 UTC: DFT STUDIO, built-in engine: OPTICAL PROPERTIES (own analysis, UNREVIEWED). New `studio/planewave/dielectric.py` and
  `Calculation.optics`: eps(w) in the random-phase approximation with local fields for every functional of the engine, with or without spin-orbit
  coupling, insulators and metals. Matrix elements come from dH/dk in the reduced basis; checked against overlaps of neighbouring momenta (1e-6 bohr),
  against bands.x (837 squared elements in AlAs, 3e-7) and against ph.x (Si, AlP, h-BN, SiC within 0.02 to 0.3 %; AlAs 1.1 %, cause not known, it lies in
  ph.x's iterative step). Each transition is spread over the energies in its mesh cell: spectra of silicon on 29^3 momenta are right to 1 % (loss) and
  3 % (absorption). GPAW OPTICS RUNS NOW TAKE LOCAL FIELDS UP TO 100 eV instead of 50: older runs have eps_inf 2 to 3 % too large (Si, AlP). Studio's own
  grid for the ground state no longer grows with the goal (`advisor.own_grids`). Search for the band edges 2 to 4 times faster. Tests:
  `tests/test_dielectric.py`. Logbook entry of today. NEXT for the engine: loss at finite momentum, then dynamics/barriers/slabs, transport, Berry
  curvature, magnets (spin polarisation).
  Also: atoms of PbS, LiH, TlBr, PbF2, Al, Pb and 12 other library crystals had no bonds in the pictures and in the count of broken bonds
  (`structures.long_bonds`). OPEN: `structures.cuts` counts contacts between metal ions as bonds, so the surface builder starts with (110) for Li2O, Na2O and
  K2O and (011) for Mg3Sb2 where (111) and (001) break fewer; taking `bonded()` there mends these but spoils Cr2AlC, so compare both over the whole library before changing it.
  QUANTUM DOTS begun: `studio/dots.py` cuts a dot out of any crystal, closes its surface (hydrogen, or halogens and hydrogen with the electrons balanced) and
  sets it into a square or hexagonal film; tests in `tests/test_dots.py`. NEXT there: page, goal (levels, gap against size, coupling in films), model for large dots.
- 2026-12-25 19:45 UTC: DFT STUDIO, built-in engine: HUBBARD U, a FINER GRID FOR SCAN, and all 40 hybrid trials (own analysis, UNREVIEWED). New
  `studio/planewave/hubbard.py` (orthogonal atomic orbitals, simplified form of Dudarev) and `polynomials.py`. Against pw.x 7.6 (ortho-atomic, same files, 3d
  shell): GaAs, Cu, TiO2 (U 4 eV) and ZnO (U 8 eV) agree within 0.0002 meV per atom, bands 0.06 meV, stress 0.001 GPa, forces 3e-5 eV/A; TiO2 with
  spin-orbit coupling the same. The orbitals of free atoms are no smooth functions of k in the reduced basis: plane waves with small G are summed exactly
  (class Anywhere). qe.py and builtin.py take the shell from one place (`qe.hubbard`), which refuses a pseudopotential without it (La 4f in PseudoDojo).
  SCAN: the grid of the density is too coarse for it (1.8 meV per atom in h-BN, jumping when atoms move). All 247 meta-GGA parts of libxc were tried;
  the 35 that need it are summed on twice the points per direction (`library.ROUGH`). Layer distance with SCAN+rVV10: h-BN 6.59 -> 6.53 A (published 6.48),
  graphite 6.640 -> 6.635 (6.54): so the grid explains the difference in h-BN only partly and in graphite hardly; the rest is OPEN. TPSS and M06-L did not
  converge where the kinetic energy vanishes by symmetry (derivatives of 1e17): such points now count as an even density. Also fixed: the page of a
  vibration run whose modes are all unstable crashed inside phonopy. Trials: 40 hybrid runs and 16 with U recorded, no failure.
  NEXT: optics and loss function from the reduced basis (prototype in the scratch folder: silicon eps without/with local fields 24.20/22.01, ph.x
  24.21/22.03 on the same 4x4x4 momenta), then slabs/barriers/motion, then spin polarisation.
- 2026-12-25 18:55 UTC: DFT STUDIO, built-in engine: rVV10 AND ITS RELATIVES (rVV10, PBE+rVV10L, SCAN+rVV10, r2SCAN+rVV10; own analysis, UNREVIEWED). New
  `studio/planewave/distant.py`: the kernel in closed form, no table. Against pw.x 7.6 (rVV10): Si -0.25, GaAs -0.17 meV per atom, bands 0.2 meV, forces 1e-4
  eV/A; the difference comes from pw.x's 20 values of q and the end of its table at 100 bohr (same choices: 0.02 meV). h-BN relaxed, a/c in A: rVV10
  2.5219/6.596 (pw.x 2.5217/6.591), PBE+rVV10L 2.5106/6.844 (published c 6.85); graphite PBE+rVV10L 2.4654/6.931 (published c 6.90), SCAN+rVV10 2.4479/6.640,
  r2SCAN+rVV10 2.4562/6.639; h-BN r2SCAN+rVV10 2.5014/6.497. pw.x and GPAW cannot check the last three directly. All 8 goals of the engine were run with all
  four on silicon. OPEN: SCAN+rVV10 gives c 0.1 A larger than published (graphite 6.54, h-BN 6.48 against our 6.590). The energy of SCAN against the distance
  of the layers is noisy by some meV on our grid of points, that of r2SCAN is smooth; a finer grid for SCAN is being tested.
  FOUND: pw.x 7.6 stops with spin-orbit coupling and any functional of the vdW-DF or rVV10 kind; Studio now says so before the run. The catalogue has 44
  functionals. NEXT: Hubbard U (written in a working copy, agrees with pw.x to 0.0001 meV per atom in GaAs, TiO2, Cu, also with spin-orbit coupling), then spin.
- 2026-12-25 18:20 UTC: DFT STUDIO, built-in engine: HYBRIDS ARE FASTER (bands of silicon with PBE0, one core: 222 s, now 71 s). `planewave/exchange.py` does every pair of momenta once by symmetry
  (`Exchange.everywhere`; the count agrees with the lemma of Burnside, `tools.ibz_pairs`) and only half of the grid for crystals with an inversion centre.
  `planewave/products.py` (new) interpolates products of states from a few points, `planewave/anywhere.py` (new) uses them for the bands at any momentum.
  Each run measures the error on the filled states of the grid (0.1 to 0.4 meV) and repeats the step more finely above 1 meV. The averaged Coulomb interaction now
  has the symmetry of the grid (was off by up to 0.08 meV). The search for the gap stops as soon as it is certain that there is one. Time estimates refitted,
  with the electron counts of PseudoDojo for all programs but GPAW (`data/valence_pseudo.json`). TRIED AND DROPPED: outer steps on a coarser grid of momenta
  (as many full steps as before, slower). NEXT: rVV10 (written, agrees with pw.x to 0.25 meV per atom), Hubbard U, spin; then more calculations.
- 2026-12-25 17:30 UTC: DFT STUDIO, built-in engine: HYBRID FUNCTIONALS (HSE06, HSE03, PBE0, B3LYP, Hartree-Fock and most hybrids of libxc; own
  analysis, UNREVIEWED). New `studio/planewave/exchange.py`, tests `tests/test_exchange.py`. Same pseudopotentials, same grid, against pw.x: energies
  0.001 meV (Si PBE0, HF, B3LYP), bands 0.1 meV (Si) to 0.7 meV (MgO B3LYP), 2.7 meV (MgO HF). HSE06 of pw.x differs from libxc's by its definition and
  by grid points it leaves out (one point at Ga = 336 meV in GaAs); `b3lyp` of pw.x is B3LYP5, Studio writes `b3lyp-v1r`. Gaps against GPAW (one-shot)
  at 4x4x4: Si 1.325/1.312, C 5.700/5.751, MgO 6.488/6.551, GaAs 1.173/1.354 eV; the GaAs difference is probably the PBE-made pseudopotential, NOT
  proven. The sum over momenta must run over the full grid (half the grid: Si gap +0.12 to +0.3 eV). Bands between grid momenta agree with the direct
  solution to 0.3 meV (filled) and 1.3 meV (empty) in Si PBE0; GaAs d levels 0.5 meV at 40 Ha, but 100-400 meV at 20 Ha, with PBE too: the reduced
  basis needs a converged cutoff. NEXT: symmetry of pairs of momenta (3x faster, written, being tested), density fitting for `between`, refit of
  `workflow.builtin_time`, then the 58 libxc hybrids not tried yet (`data/make_libxc_tests.py`), rVV10, Hubbard U, optics.
- 2026-12-25 14:25 UTC: DFT STUDIO, built-in engine: CELL RELAXATION, ELASTIC CONSTANTS, VIBRATIONS, AND A MORE RELIABLE CYCLE (own analysis,
  UNREVIEWED). New `studio/planewave/stress.py` (stress for every functional of the engine, checked against its own energies and pw.x) and
  `studio/engines/supercells.py` (displacements through phonopy, shared with Quantum ESPRESSO). Numbers against pw.x are in the README and the guide
  article "The built-in engine". Self-consistent cycle: rutile TiO2 did not settle in 60 steps, now 10; displaced Si16 more than 22 steps, now 8.
  Cause: a level missing from the search, after which the mixing trusted steps that no longer applied. Remedies in `scf.py`: spare states and a little
  noise in the start, a restart of the mixing when a level moves further than the potential changed (Weyl), first step 0.3, CARE 0.02.
  Open: Hubbard U, hybrids, rVV10, magnetism; optics and loss function from the reduced basis; `workflow.builtin_time` needs a quiet machine.
- 2026-12-25 13:20 UTC: DFT STUDIO, built-in engine: SPIN-ORBIT COUPLING AND 26 FUNCTIONALS (own analysis, UNREVIEWED). New in
  `exploration/dft_studio/studio/planewave/`: `library.py` (libxc, libvdwxc through ctypes), `dispersion.py` (D3), `lapack.py` (LAPACK that gives Python's
  lock back). CHECKED against pw.x 7.6 with the same files: spin-orbit coupling in 6 crystals within 0.002 meV/atom; functionals of silicon within 0.02
  to 0.5 meV/atom (BEEF-vdW 3 meV, cause unknown); against GPAW: README of dft_studio, "What was tested". TB09 was tried and LEFT OUT (gaps 0.3 to 1.9 eV
  too large: its potential needs the density at the nuclei). FOUND: pw.x 7.6 gives WRONG ENERGIES FOR TPSS WITH SYMMETRY (100 to 177 meV/atom), so
  Studio now writes nosym for every meta-GGA; pw.x adds a three-body term to D3 by default, Studio switches it off so that all programs mean the same.
  Also new since the last entry: Export and folder buttons for every run, time estimates refitted to measured runs, faster server.
  IN PROGRESS: stress of the engine (`planewave/stress.py`), then cell relaxation, elastic constants, phonons; then optics from the reduced basis.
  STILL TO DO: rVV10, vdW-DF3, D2, +U, hybrids and magnetism in the engine; rebuild of the four app files from the last commit.
- 2026-12-25 04:55 UTC: DFT STUDIO, THE APP IS ONE SMALL FILE PER SYSTEM (own analysis, UNREVIEWED). `exploration/dft_studio/app/`: `build.py` (mac --chip arm|intel, windows, linux; `--abinit`), `lean.py` (takes from the conda-forge packages what Studio uses), `linux.sh`, `windows/setup.nsi`. Sizes 148 (Mac, Apple chip), 160 (Mac, Intel), 185 (Windows, normal installer), 165 MB (Linux). Everything is inside, nothing is downloaded at the first start. `app/README.md` says how to install, and under "What has been tried, and what not" what was checked: NEVER started on a real Mac or Windows computer; not signed (needs a paid developer account: decision of the user). The files are not in git (made with build.py, about 4 minutes each). Tried with the finished files: first start, update over an older version (runs and programs stay), the edition with ABINIT (206 MB) with a run on two processes.
  PHYSICS FIXED on the way: optics, TDDFT and plasmons with TB09 (the recommended functional for optics) had failed since 23 Dec; TB09 has its own mixing now, because GPAW's often never settles (`exploration/speed/README.md` section 7, logbook 2026-12-25); TB09 is no longer recommended for single layers and metals; heat conduction no longer explodes when a vibration finds no partner on a coarse mesh. `tests/test_support.py::test_all_that_is_recommended_was_tried` keeps every recommendation tried by a real run (`tests/run_functionals.py` records them).
  NEXT: preview artifact with the new design; leftovers of the audit; then new features (polarisation, Raman, core levels, twisted layers).
- 2026-12-25 03:28 UTC: DFT STUDIO, NEW DESIGN BUILT IN (the user chose "what you think is good": A as the frame, B for materials, C for methods). Light menu, a list next to the page (`static/js/frame.js`, windows from 1240 px; narrower: the list is a page of its own), tabs on a run (Results, Checks, Settings and files; addresses `run/ID/checks`, `/settings`), a data sheet for every material with one line per property and method against the measured value (`studio/datasheet.py`, `static/js/datasheet.js`, GET `datasheet?material=ID`), runs compared by ticking them in the list. No pink: messages are grey with a coloured edge, areas under warm curves are grey (user's wish). Tests: `tests/frame.cjs`, `tests/test_datasheet.py`; all suites and `tests/press.cjs` on every page pass.
- 2026-12-25 02:20 UTC: DFT STUDIO, AUDIT, part 5 (own analysis, UNREVIEWED): the slow tests with real DFT runs. FOUND: every phonon run with Quantum ESPRESSO by displaced atoms since commit bdcd7c00 (23 Dec) ended well and lost its results (a local variable hid an imported module in `qe._collect`); fixed, and `tests/test_runner.py::test_an_imported_name_has_one_meaning` refuses such names in all of `studio/` and `app/`. Results that cannot be read are now shown on the page and in the list, the files are kept, and "Read again" (`runner.read_again`, action `read`) repeats the reading. Supercells of one atom are refused for vibrations. Type checker pyright: one more real error ("gap and vibration"). Sound of silicon with a 5x5x5 grid: 5690 m/s (guide, logbook). Full press test done (3,661 presses, 104 pages): requests at the same moment shared one phonopy object (`analysis.vibrations` now lets one in at a time). STILL TO DO: the test files have not been read line by line; no real Mac or Windows computer tried.
  DESIGN WORKSHOP: the first prototypes were rejected by the user (too playful). Three sober ones are on a private canvas, "DFT Studio design directions" (https://claude.ai/artifact/S3PkYhyHEgQL3axdqNxa3g): A Columns, B Data sheet, C Compare. Chosen and built in, see above.
- 2026-12-25 01:35 UTC: DFT STUDIO, AUDIT (own analysis, UNREVIEWED), part 4: every program file read line by line for errors (Python, JavaScript, `app/`, `data/*.py`), each error corrected, most with a test. Record of what was read, how it was checked and what was wrong: `exploration/dft_studio/docs/audit.md`. STILL TO DO: read the tests themselves (only scanned for weak checks), rerun `test_real_runs`, `test_migdal`, `test_speed`, `src/tests`, `research/interfaces/tests`, `exploration/physics`; full press test (`tests/press.cjs`). Real silicon conducts heat with 137 +- 6 W/(m K) at 300 K (about 150 measured): `examples/example-Si-conduct`, logbook entry of 2026-12-24. NEXT: design workshop: a few distinct app designs as clickable pages with real results; the user picks or mixes BEFORE the app changes. After that new features (polarisation, Raman, core levels, twisted layers).
- 2026-12-24 20:00 UTC: DFT STUDIO, thirteenth round (own analysis, UNREVIEWED). **HEAT CONDUCTION** (goal `conduct`; `studio/conduct.py`, `engines/gpaw_conduct.py`, `engines/heat_flow.py`, `static/js/conduct.js`, `tests/test_conduct.py`, guide "Heat conduction"; needs `phono3py`): three-atom forces from 8 or more shaken crystals (symfc), exact solution on coarse meshes, simple solution on finer ones times their ratio, longest waves from the trend with 1/N. Checked with Tersoff silicon in place of DFT (model, NOT real silicon). A REAL silicon run (`~/studio/bwork/jobs/1224-172903-Si-conduct`) was cut off by a restart and is running again; compare with about 150 W/(m K), then make `example-Si-conduct`. **SUPERCELLS** of skewed cells were too small in 46 of 381 crystals (length of the edges was used instead of the distance to the nearest copy; SrSn2As2 4.2 A instead of 9 A): `structures.repeats`, `structures.apart`. **AUDIT STARTED** at the user's request (every file line by line; record in `exploration/dft_studio/docs/audit.md`); after it a DESIGN WORKSHOP (several directions as clickable pages for the user to choose from); no new features before both are done. Open: does a strained compact Quantum ESPRESSO cell converge at the full cutoff (`el1.py compact strain0m 1180`)? If yes add `elastic` to `qe_cell.GOALS`.
- 2026-12-24 17:10 UTC: DFT STUDIO, twelfth round (own analysis, UNREVIEWED): GRIDS AND CELLS. (1) `advisor.kgrid` gives the k-point grid the symmetry of the crystal wherever that costs no more momenta; 29 body-centred crystals of the library had a grid that broke it (beta-Sn: 9x9x7 31 s, 9.3 meV/atom off; 9x9x9 15 s, 4.8 meV/atom off). "Finer/coarser" on the calculation page put k-points across the vacuum of single layers; fixed. (2) `engines/qe_cell.py`: Quantum ESPRESSO now computes 77 crystals with long skewed primitive cells (tetradymites, SrSn2As2 family, 122 and Ruddlesden-Popper compounds) in short vectors of the same lattice; results are turned back in `qe._xml`, `qe.relaxation`, `qe.keep_density` (`meta.turn` = the integer matrix). Same results, 3 to 4 times faster (two processes, cutoff only 300 eV: a comparison of two ways, not of numbers with experiment): SrSn2As2 cell relaxation 42 s instead of 162 s (13 steps on the same path, final vectors to 2e-5 A), equation of state 39 instead of 132 s, Bi2Te3 bands with spin-orbit 123 instead of 433 s (102 bands at 40 momenta to 0.4 meV), ground state on three processes 16 instead of 48 s (energy to 1 ueV, density to 2e-5 of its largest value). Goals scf, relax, bands, dos, converge, eos; elastic constants keep the old cell for now (at a cutoff far too low, one strained relaxation of SrSn2As2 stopped in the compact cell with `checkallsym`, not in the old one; being checked at the proper cutoff); NOT yet DFPT, Wannier, coupling (other programs read the cell). GPAW gains nothing (it wants a real-space grid that every rotation maps onto itself). (3) `structures.nearly` + edit `symmetrise` + a button: crystals that miss a higher symmetry by less than 0.05 A. The library's `prj-SrSn2As2` was the raw COD file (R3m); it is now the averaged R-3m structure that `dft/SrSn2As2` has always used (z 0.20845 / 0.4076). (4) The sheet page evaluated every example (4.6 s -> 0.2 s).
- 2026-12-24 16:30 UTC: DFT STUDIO, eleventh round (own analysis, UNREVIEWED). **HEAT AND EXPANSION** (goal `heat`; `studio/heat.py`, `engines/gpaw_heat.py`, `static/js/heat.js`, `tests/test_heat.py`, guide "Heat and expansion", example `example-Al-heat`): crystal at seven sizes, vibrations at three, for metals the heat of the electrons from the density of states at each size, lowest free energy at every temperature -> lattice constants, expansion per axis, stiffness, heat capacity, entropy, free energy, Grueneisen parameters. Agrees with phonopy's own QHA on an EMT copper. Al (PBEsol, 27 atoms, 5 min on three cores): a(300 K) 4.050 A; free energy against measured tables (G(T)-H(298 K)) within 0.7 meV/atom from 300 to 600 K, 1.9 at 900 K; without the electrons 1.0, 2.7 and 6.0 at 300, 600 and 900 K. **CAN IT BE MADE?** (page `#/synthesis?run=ID` for finished `stability` runs; `studio/synthesis.py`, `static/js/synthesis.js`, `data/thermo.json` from `data/make_thermo.py` (measured free energies of elements and gases, needs pymatgen), `tests/test_synthesis.py`, guide "Can it be made?"): verdict with the open questions, map over temperature and gas pressure, reactions and what a powder passes through, chemical-potential window, nucleation, substrates. Heat of solids from a phonon run or from the descriptor of Bartel et al. 2018. SrSn2As2 (PBE+D3): Sr + 2 SnAs lie 503 meV/atom higher; no compound of only Sr+Sn or Sr+As was compared, so add those before relying on it. **BUG FIXED** in `stability.py`: the PBE correction for O2 raised the reference but not the molecule itself, so the distance to the hull never changed and the warning that the verdict turns could not appear. Force constants are now written for the atoms of the small cell only (92 kB instead of 4.1 MB for 128 atoms, same frequencies); `example-Si-phonons` is now a 4x4x4 cell (TA at X 4.0 THz, sound 4814/8341 m/s; the 16-atom one gave 3104 m/s). Examples `example-Al-heat`, `example-BaSnO3-stability` (oxygen map). NEXT: heat conduction (#43 second part; parts set aside, phono3py collisions too slow so far).
- 2026-12-24 15:50 UTC: DFT STUDIO, tenth round (own analysis, UNREVIEWED): NEUTRONS (page `#/neutrons?run=ID`; `studio/neutrons.py`, `static/js/neutrons.js`, `data/neutrons.json` from `data/make_neutrons.py`, `tests/test_neutrons.py`, guide "Neutron scattering"). From runs of phonons, DFPT, motion, magnetic order: single crystal along a path, powder, diffraction (nuclear + magnetic, and which peaks tell the computed orders apart), instrument settings, isotopes, measured data on top; the powder pattern on a material's page can use neutrons. Checked: sum rules, detailed balance, textbook ferro- and antiferromagnet, phonopy. MnF2 against Okazaki 1964: strong coupling 1/3 too large, weak coupling along c with the wrong sign (PBE+U). Not included: lifetimes, momentum resolution, elastic line. IN PROGRESS: silicon phonons in a 4x4x4 cell to replace `example-Si-phonons` (16 atoms, sound too slow) and an example of `crystal_at_temperature`. NEXT: heat (#43), synthesis (#49).
- 2026-12-24 15:20 UTC: DFT STUDIO, ninth round (own analysis, UNREVIEWED): OWN CALCULATIONS (page `#/own/calculation`, start page `#/own/start/ID?base=RUN`). A person's Python file can now start from a FINISHED RUN (`def run(earlier, options, progress)`; bands, density of states, dielectric function, density, phonons, Hamiltonian, motion), do new DFT (`atoms, attach, ...`), or both, call ANY OTHER PROGRAM (`own_tools.program`), and return numbers, curves, maps, volumes, structures, films, tables, notes. `studio/own_tools.py` = what the file imports and the check of what it returns; `studio/own_calculations.py` = files, start, results; `static/js/calculations.js` = pages; gallery `studio/calculations/*.py` (nine) + `pictures.json` made by `data/make_calculations.py`; `tests/test_own_tools.py`; guide "Add your own"; examples `example-BN-sliding`. To add a ready calculation: put a file into the gallery, run `data/make_calculations.py`. Checked against: phonopy (swing of the atoms), exact isotope factor sqrt(m/m'), 11 electrons of Cu, TPP range of electrons, h f/4 in the bonds at one swing of absolute zero. Results: h-BN sliding (PBE+D3, both contacts): N over N 10.9, B over B 0.7 meV/A^2 above the usual stacking.
- 2026-12-24 14:40 UTC: DFT STUDIO, eighth round (own analysis, UNREVIEWED): OWN HAMILTONIANS (goal `hamiltonian`; page `#/own/hamiltonian`; `studio/hamiltonian.py` = what a person's file imports, `studio/own_hamiltonians.py` = files, live look, run, results; `static/js/hamiltonians.js`; gallery `studio/hamiltonians/*.py` + `gallery.json` made by `data/make_hamiltonians.py`; `tests/test_hamiltonian.py`; guide article "Own Hamiltonians"). From nothing, or changing the Wannier model of a finished `wannier`/`edges`/`berry`/`hamiltonian` run. Finding: Z2/Chern numbers from a fixed momentum grid are wrong near a phase border (up to 70 meV of gap for Kane-Mele); `Hamiltonian._turning` now places momenta where the states turn. NEXT, in the order promised to the user (2026-12-24 13:03): own calculations that build on finished runs and call own programs (#47), neutron scattering (#48), heat: free energy, expansion, conduction (#43), synthesis from first principles (#49).
- 2026-12-24 12:56 UTC: DFT STUDIO, seventh round (own analysis, UNREVIEWED). Done and pushed: atoms and molecules on surfaces, surface energy, STM, crystal shape; **new question `berry`** (curvature of the bands, spin splitting and Rashba strength, light that turns, spin Hall conductivity; `studio/curvature.py`, `studio/berry.py`, `static/js/berry.js`). **Three findings to remember.** (1) *Wannier models of `edges` and `berry` could break the symmetry of the crystal*, for three separate reasons, each found by measuring bands at momenta that must agree. (a) wannier90's search for the subspace (`dis_num_iter`): MoS2, 529 meV; with it curvature at K was +11.8/-10.8 A^2 instead of two values of one sign. (b) `use_ws_distance` measures from the middle of each orbital; p orbitals of a layer lie beside their atom, so of two equally near copies only one counted: GaN 68, graphene 70, Te 11 meV even for pure projections. (c) Too few empty bands: graphene needs 32, had 24, one antibonding orbital could not be made at some momenta. Now: distances from atom to atom (written by `symmetry.py`, which also reproduces wannier90's own table when given the middles), four steps of localisation, bands up to 60/d^2 eV (d: shortest bond), states of one energy stay together, and `symmetry.py` tests all symmetries and repeats with (4, 0), then (0, 0) steps. Result on six materials, meV off symmetry / rms error of the filled bands: MoS2 0.01/11 (was 1203/102), GaN 1.9/8, GaAs 0.005/38, Si 0.001/75, Te 3.5/31, graphene 0.6/13 (4^3 to 6x6 grids; the error falls fast with the grid). MoS2 gives 9.90 and 8.21 A^2 at K (published k.p fit 9.88 and 8.26, arXiv 1112.3144). The shipped Bi2Se3 example was fine (0.014 meV); the graphene example is being replaced. (2) *Thin slabs*: the potential was averaged over the whole stacking period, which reached into the vacuum; now over the spacing of the planes (Si6H ionisation potential 4.78, not 2.56 eV; AlAs/GaAs offset 0.4657, not 0.4632 eV). (3) Relaxation study: starting from how stiff the bonds are needs 1.0-4.3 times less time than BFGS, 2.6 in the middle of nine cases (`exploration/speed/README.md`). (4) The uncertainty of spin Hall conductivities was exactly zero on grids with an odd number of even sides (time reversal maps one half of the grid onto the other); fixed. USER REQUEST 2026-12-24: researchers must be able to add their own Hamiltonians, simulation parts and analyses for novel materials; neutron scattering; synthesis from first principles, also for completely new materials. Order: own Hamiltonians (task 46), own calculations on finished runs and with own programs (47), neutron scattering (48), heat (43), synthesis (49).

- 2026-12-24 06:4x UTC: DFT STUDIO, sixth round, IN PROGRESS (branch `claude/stoic-maxwell-xwaaqj`; everything own analysis, UNREVIEWED). NEW QUESTIONS: `adsorb` (where an atom or molecule lands on a surface or layer, how strongly it sticks, when it leaves: `studio/adsorption.py`, `engines/gpaw_adsorb.py`, `qe_adsorb.py`, `static/js/adsorb.js`; H on graphene 3x3, PBE: -0.825 eV on top of C, literature -0.82), `stm` (`stm.py`, `engines/tunnel.py`, `qe_waves.py`, `qe_stm.py`, `gpaw_stm.py`; GPAW and QE currents of graphene agree within 5 % from 1 to 7 A; GaAs(110) shows As below and Ga above the gap), `facets` (surface energies of all low-index faces and the crystal shape, `facets.py`; Al PBE, not relaxed: (111) 0.82, (100) 0.93 J/m2). The slab goal now gives the surface energy, handles slabs with two different sides (dipole layer, one work function per side), and the surface builder starts with the face that breaks the fewest bonds (`workflow.first_face`). BONDS AND CHARGES for every ground state (`charges.py`, `engines/gpaw_charges.py`: Bader, Hirshfeld, localisation, all-electron corrected). 3D pictures of bands, pockets, stiffness (`valleys.py`, `stiffness.py`, `bodies.js`). FASTER RELAXATIONS: start from bond stiffnesses and look along each direction (`planewave/bonds.py`, `engines/downhill.py`; 2-5x fewer force calculations, no gain near an instability). FIXED: GPAW's shipped files freeze Ga 3d, Li 1s, Be 1s (lattices up to 1.6 % too large; own files now, GaN a 3.192 A against 3.186 in QE); spglib raises instead of returning None once phonopy is imported (`studio/symmetries.py` is the only door to spglib); Studio crashed now and then on closing (6 of 56); QE time estimates were 6-10x too long; QE densities of states miscounted electrons in narrow levels (`states.py`). NEXT: Berry curvature, anomalous Hall effect and spin of the bands from Wannier models (`studio/curvature.py`, tested against Haldane's model), then heat (Grueneisen, expansion), polarisation, pictures that explain. Survey of what else is missing: COHP, XPS/XANES, piezoelectricity, heat conduction, twisted layers, second harmonic, Raman, unfolding, NMR, DMI, solvation, polarons.
- 2026-12-23 21:4x UTC: ATOMS IN MOTION CHECKED, PHONON DEFAULT FIXED (own analysis, UNREVIEWED). Si 300 K, PBEsol, 54 atoms, 4 ps: DFT asked for 22 of 2250 steps, learned forces off by 2.3 % on fresh arrangements, B = 0.41 A^2 (classical, short run). The comparison with phonons showed that the default 2x2x2 supercell of the goal `phonons` (and momentum grid of `dfpt`) was too small at every accuracy: transverse sound of Si 2800 instead of 5840 m/s, B factor 0.82 instead of 0.46 A^2 (frequencies at the zone edge were fine). `advisor.repeats` now suggests 7.5 / 10 / 13 A (Si: 2, 3, 4 repeats). New: every motion run ends with phonons from its learned forces (`phonons_from: learned`, labelled as an estimate, never offered to the Rate Lab): Si 5330 / 8530 m/s, 61.8 meV, Cv 19.9 J/(K mol), B 0.56 A^2; every phonon run gives B factors with zero-point motion (`analysis.swing`). Also fixed: squeeze slider named a gap that closes and opens again wrongly; a dark-matter formula that vanishes at q = alpha m_e is refused.
- 2026-12-23 21:3x UTC: DFT STUDIO AS AN APP (`exploration/dft_studio/app/`, `studio/app.py`, `tests/test_app.py`; read `app/README.md` first). `python app/build.py mac|windows|linux [--full]` makes zip files in `dist/app/` from exact package lists (`app/locks/`, conda-forge + PyPI, sha256). Small edition 30-60 MB fetches the programs at the first start while the window is open; full edition works without network. Mac: pywebview window; Windows: private WSL system `DFTStudio` + Edge window; Linux: browser. TRIED HERE: Linux small and full (network off), interruption, update, runs with GPAW/QE/ABINIT, window on a virtual screen, `start.ps1` in PowerShell 7 against a stand-in for wsl.exe that really runs the Linux system. NOT TRIED: a real Mac, a real Windows computer (GitHub's Mac/Windows runners would cost the user's minutes: ask first; signing needs a paid Apple account). Also portable now: core count and run detection without /proc (Mac).
- 2026-12-23 21:3x UTC: RIBBONS in DFT Studio (goal `ribbon`, `studio/ribbons.py`, `engines/gpaw_ribbon.py`, `static/js/ribbons.js`, `tests/test_ribbons.py`; own analysis, UNREVIEWED): Interfaces > A ribbon cuts a strip of any single layer (zigzag, armchair, other indices), hydrogen on cut bonds, relaxes, compares edge moments opposite/parallel/none, gives the energy of an edge per length, gap, bands coloured by edge share. First check running: 8-row zigzag graphene with LDA against Son, Cohen, Louie and others (opposite 2.0 meV per edge atom below parallel, 20 meV below no moments, 0.43 mu_B).
- 2026-12-23 20:3x UTC: EDGES AND SURFACES in DFT Studio (goal `edges`, `studio/edges.py`, `static/js/edges.js`, `tests/test_edges.py`, `tests/test_wannier.py`; own analysis, UNREVIEWED). A Wannier model of the inside is cut along any plane (iterative Green's function, Lopez Sancho 1985): states of the rim, their reach, bands of a ribbon or slab, ballistic conductance, protection by counting crossings. Checked against graphene (flat zigzag band, conductance steps), Kane-Mele and a chain solved by hand. FIXED ON THE WAY, wrong since the Wannier goal exists: (a) every single layer gave wrong orbitals (layer at half the cell height + one k-point = phase pi, ambiguous for wannier90; atoms now move next to the origin, `around_origin`); (b) models with empty bands in cells with vacuum mixed free waves of the vacuum into the antibonding orbitals; now they start from full free-atom orbitals and states that hold < 2 % of them are left out (`SETTLE` in `engines/wannier.py`, idea of Qiao, Pizzi, Marzari 2023); error of the bands between grid points BN layer 170 -> 4 meV (GPAW), 2.5 meV (QE), graphene 130 -> 16, Si near the gap 95 -> 21; (c) GPAW folds atoms into the cell, so orbitals could start one cell away (Si on 4x4x4 failed). Band paths of single layers stay in their plane now, for every program. A test makes sure that no name is declared twice in the page's scripts. OPEN: Bi2Se3 with spin-orbit coupling (QE, running), real ribbons with hydrogen, relaxation and edge magnetism, SrSn2As2 surface, examples.
- 2026-12-23 19:2x UTC: PLASMONS in DFT Studio (goal `plasmon`, `studio/plasmons.py`, `engines/gpaw_plasmon.py`, `static/js/plasmons.js`, `tests/test_plasmons.py`; own analysis, UNREVIEWED). Loss function along straight lines of momentum; a peak counts as a plasmon only where Re eps passes through zero (Kramers-Kronig from the loss); dispersion, break-up momentum, surface, sphere, single layer (truncated Coulomb), doped semiconductors, reach of halo dark matter. Checks: Drude, Lindhard electron gas (dispersion and break-up), Al PBE 16^3: 15.0 eV at rest (measured 15), A = 0.40-0.45, breaks up at 2.7-3.1 keV, surface 10.1 eV (measured 10.3); Si 14^3: 16.8-17.0 eV (measured 16.7); BN layer polarisability 1.02 A. FOUND ON THE WAY: loss functions of METALS never ran (GPAW wants `rate`; now eta); at exactly q = 0 a metal needs smearing 0.2 eV (Na 6.9 eV with 0.1 eV and 8^3, 5.9 with 0.2 and 12^3), advisor does that now; `dielectric constant` is no longer quoted for metals. RESULT: halo dark matter (v < 0.0026 c) cannot excite the plasmon of ordinary solids at rest (needs > 6 keV, plasmon ends at 2-3 keV), but it can excite the meV plasmon of doped semiconductors (Si 1e18: 21 meV). NEXT: edges (`studio/edges.py`, `tests/test_edges.py`: rim spectrum by decimation, ribbons, conductance, protected edge states from a Wannier model; not yet on a page), then the Mac app.
- 2026-12-23 14:5x UTC: DFT STUDIO, fifth round, IN PROGRESS (branch `claude/stoic-maxwell-xwaaqj`). DONE: "Add your own" (`studio/own*.py`, `interactions.py`, `formula.py`, `static/js/own.js`, `tests/test_own.py`): functionals (share of exact exchange, weighted libxc parts, or exchange typed as F(s)), dark-matter interactions typed as V(q) with a unit check, calculations as one Python file; a typed PBE equals libxc PBE to 1e-12, typed interactions equal the built-in models to 1e-10. Functional coverage (`support.py`, `engines/gpaw_fixed.py`): bands/DOS/GW with hybrids, TB09, EXX in GPAW; DFPT with vdW-DF functionals and D3 in QE; what cannot work is refused with a reason. Runs on a cluster over ssh (`cluster.py`; Studio never sees a password). Transport from bands (`transport.py`, `engines/gpaw_transport.py`): checked for Si, GaAs, Al; Bi2Te3 runs (20 min on 4 cores). Estimates of time recalibrated. IN PROGRESS: runs of every functional with every goal (`tests/run_functionals.py`, results in `data/goal_tests.json`), transport of ZnO, SrSn2As2, Cu, Ni. LATER THE SAME DAY: reaction barriers (`barrier.py`, `engines/gpaw_barrier.py`; Al vacancy 0.58 eV on 5^3 k-points, 0.67 on 3^3, measured 0.61 +- 0.03; NH3 0.227 eV, reference 0.220; ASE's own search leaves the climbing picture out of the largest force, ours does not); own plane-wave engine (`planewave/`, `engines/builtin.py`, `squeeze.py`: equal to pw.x to 0.001 meV per cell, bands from a reduced basis, whole-zone gap, squeeze slider); hybrids in Quantum ESPRESSO sampled the exchange on one momentum only (Si HSE06 gap 2.81 instead of 1.34-1.44 eV), fixed; matdyn.x divides 0/0 at zero momentum, own integral, examples unchanged within 0.001 of lambda; metals' k-points were judged like insulators, fixed; quick cutoff raised to 450/550/600 eV for N, O, F. EXCITONS (`excitons.py`, BSE part of `engines/gpaw_excited.py`): list of pairs with energy, binding, brightness, size; LiF 2.39/2.22/2.26 eV on 4^3/6^3/8^3 points at a 50 eV cutoff of the attraction, 0.2 less at 200 eV (published 1.5 to 2); one solution serves all light directions (identical to separate ones); estimates from masses for crystals and layers (four MoS2-like layers within 6 meV of diffusion Monte Carlo). ATOMS IN MOTION, goal `dynamics` (`dynamics.py`, `engines/gpaw_dynamics.py`) with forces learned during the run (`engines/learned.py`, a sparse Gaussian process, numpy only) and checked by DFT at the end; tested against EMT: 17 to 21 calls for 1250 to 1750 steps, error 1 to 2 % of the forces. STILL OPEN: the first motion runs with DFT (Si 300 K running), Li in Si barrier, SrSn2As2 transport, rest of the functional matrix (`~/studio/m9.sh`, not in git), examples and pages.cjs entries for the new goals, read-through of the code (done: cluster, transport, gpaw_transport, gpaw_full, gpaw_fixed, gpaw_own). THEN: a first app for the Mac (user's end goal: a download for Mac and Windows with all programs inside).
- 2026-12-23 12:4x UTC: MIGDAL EFFECT, new goal in DFT Studio and a study (`exploration/physics/README.md` section 6, `migdal_coherence.py`; own analysis, UNREVIEWED). The published formula (Knapen et al. 2021) adds the waves of the ion's field one by one. With the whole field the chance is 0.23-0.40 of it in Si, 0.50-0.68 in diamond, 0.55-0.70 in Ge, 0.52-0.90 in GaAs (4-25 eV). GPAW and an independent plane-wave program agree for Si and diamond (ratio within 10 %, absolute within 21 %); Ge and GaAs only GPAW. CONSEQUENCE: the Migdal limits of `research/ldm_models` (Higgs portal, Si) are too strong by about 5-7 (they also use Z_ion(k) up to 14); not changed, needs a second pair of eyes. In Studio: goal `migdal` (engines/gpaw_migdal.py, migdal.py), its runs feed the Rate Lab (model "Scalar coupled to nucleons (Migdal effect)"). ALSO: k-point grids have their own line on the page of a new calculation; the X-ray form factor of tin was wrong by one digit (2.118 for 2.778, powder patterns of Sn compounds changed by at most 1 %), all 94 elements are now checked against computed atoms (`data/check_scattering_factors.py`); the Rate Lab had been squeezed to a third of its width by a style name used twice.
- 2026-12-23 09:4x UTC: DFT STUDIO, end of the fourth round. Fixed: GW runs named the bands before the correction in the legend but never drew them (tests/pages.cjs now fails on a curve without a point); the equation of state quoted the primitive vector (GaAs 4.02 A) instead of the lattice constant (5.69 A) and joined the points instead of drawing the fit; orbital colours depended on the order of files; tests/home.cjs was out of date for one commit. Tc carries an uncertainty (width of the Fermi surface and momentum grid). Runs that others look at: the private preview page holds 68 recorded pages, reports included; `preview.cjs` makes it again. NOT DONE: `speed/composite.py` and the remaining benchmarks; Tc of SnAs; transport, reaction barriers, molecular dynamics, cluster submission, Migdal effect.
- 2026-12-23 06:3x UTC: DFT STUDIO, fourth round (branch `claude/stoic-maxwell-xwaaqj`). WARNING FIRST: do not upgrade the project's GPAW 26.7.0 to 26.11 without changing our code: in 26.11 `soc_eigenstates(eigenvalues=...)` returns wrong energies (a unit error, factor 740), which would hit `src/dmchain/stages.py`, `dft/SrSn2As2/gw_run.py` and `hse_gpaw.py`. NEW GOALS in Studio, each with validation numbers in `exploration/dft_studio/README.md`: G0W0 gaps; Z2 invariants (SrSn2As2-type questions); electron-phonon coupling, Eliashberg function and Tc (QE), with a correction for the finite Fermi-surface width; magnetic order (exchange, ordering temperature, spin waves, easy axis); stability (elements and competing compounds in one run, convex hull); 3D Fermi surfaces with plasma frequency; with/without/both for SOC. NEW FEATURES: structure from a formula alone, printable report with methods text and references, quick find, stars and notes, opening of finished runs from elsewhere. LIBRARY: 860 entries, all distinct (a test compares every pair); wrong prototypes repaired or removed. RESULTS: SrSn2As2 (PBE+D3) is stable by 0.50 eV/atom against Sr + 2 SnAs, the only competitors on the shelf; Sr arsenides are missing there. Superconductors at quick settings: Al 1.2 +- 0.5 K (measured 1.2), Pb 7.1 +- 1 K with SOC and 4.3 +- 0.8 K without (measured 7.2), MgB2 19 +- 8 K (39; the isotropic average is known to fail there). Resonant antishielding (Kempa and Naughton): the published formula breaks causality in our reading; a passive neighbour weakens the attraction (`physics/README.md` section 4, own derivation, UNREVIEWED). ERRORS FOUND AND FIXED in Studio: Quick runs with QE/ABINIT used 50 Ry for every element, far too little for Cu, Fe, N, O (now `data/cutoffs.json`); cell relaxations in GPAW miss a basis-set stress that is a tensor (hexagonal BN c 6.89 -> 6.66 A). GPAW facts for other work: the default has no empty bands for some metals (fcc Sr), which gives wrong densities of states and Fermi levels: pass nbands; elastic constants with N/O/F need about 700 eV. Not in Studio: transport, reaction barriers, molecular dynamics, direct cluster submission, Migdal effect.
- 2026-12-23 01:1x UTC: DFT STUDIO, third round. Pages start short: one answer and one next step, everything else in click-open sections (`more()` in core.js); tests/pages.cjs opens every section on every page and fails if a page shows more than 1500 characters at first sight. New: one calculation for many materials (`workflow.screen`, button Add materials) and overlay of finished runs (`compare.js`). libxc: 385 of 711 parts ran on Si in GPAW (`data/libxc_tests.json`). Not in Studio: GW (the project has dft/SrSn2As2/gw_run.py), molecular dynamics, reaction barriers, transport and electron-phonon coupling, phase stability, topological invariants, submitting to a cluster by itself.
- 2026-12-23 00:2x UTC: DFT STUDIO, second round (same branch). New design: first page = choose a material, then a question; a new calculation is one screen with a reason next to every choice; trust checks carry a button that repeats the run with the remedy. Bugs fixed in Studio itself: densities of states lost electrons (Si 5.94 instead of 8: energies shifted by the Fermi level, grid not); QE/ABINIT/DFPT runs started from the page got GPAW's 500 eV cutoff instead of 1088 eV (runs with an explicit cutoff, including all numbers quoted in `physics/`, are not affected); choosing a functional from libxc never worked. GPAW findings that matter outside Studio too (`speed/README.md`): it ignores screw axes and glide planes unless `symmetry={'symmorphic': False}` (quartz 1.8x faster, force error 82 -> 14 meV/A), but with HYBRIDS that option gives wrong energies without a warning (Se/HSE06: 5.5 eV); hexagonal cells written with 8 decimals lose symmetries, 12 are enough. Open: `speed/composite.py` not run, mixed precision only for 8 atoms, private preview page not published.
- 2026-12-22 23:xx UTC: NEW FOLDER `exploration/` (branch `claude/stoic-maxwell-xwaaqj`; start with `exploration/README.md`). It reads the rest of the repo; the only code change outside it is in queue scripts 49/57/64, which used to lift pauses set by the user in scripts/queue/paused.txt and no longer do. (1) `dft_studio/`: a local web page for DFT with GPAW, QE and ABINIT (VASP: writes inputs and reads vasprun.xml; never run here). `cd exploration/dft_studio && python -m studio`. 454 materials (MOFs, zeolites, organic crystals, molecules) + 436 structure types, 41 functionals plus free combinations from libxc, 15 goals (bands to phonons, DFPT, TDDFT, Wannier, slabs, interfaces, dopants), Rate Lab from a Lagrangian to rates, 15 finished example runs, tests `python -m pytest dft_studio/tests`. "Open results" on the Runs page (or `python -m studio open FILES`) shows finished QE, VASP, GPAW and other outputs with the same checks; bundles run on a cluster come back through results.tgz. The 14 online databases could only be tested against a local mock server: this machine cannot reach them. (2) `physics/`: sum-rule limit on any target (ours reach <= 0.9 %, SrSn2As2 the most; a carrier plasmon 1.4 %, but no gap); GPAW SOC fixed with ZORA + >= 100 empty bands (mean GPAW-QE 71 -> 16 meV); one 0.88 eV square well fitted to Ge1/Ge2/Ge4/S8 gives 0.551 eV for Ge8, DFT 0.544 (blind, but the DFT value already existed on another branch when the prediction was made). S16 predicted 0.32-0.36 eV: rerun physics/thin_wells.py when it is computed. (3) `speed/`: measured ways to shorten runs. Noticed, not changed: `near_gap_plan_2026-12-02.md` line 21 gives 2101.08263 (Hochberg et al.) for Knapen-Kozaczuk-Lin, which is 2101.08275.
- 2026-12-22 21:3x UTC: QUEUE 93 STOPPED, QUEUE 94 STARTED (order now 94 -> 90 -> 91). A full As sheet moves CdS up by ~2.8 eV: stack without PBE gap, fixed occupations invalid. Led to a new direction: atomic dipole layers (acceptor + donor atoms on neighbouring planes, research/interfaces/dft/qe_dipole001.py, tests/test_dipole001.py) to bring the valence band of rejected absorbers level with silicon's. Runs: Si|Al-P|Si (dipole itself), Ge with Al-P / Ga-As, half and full coverage; exit code 3 = no PBE gap (skipped). Payoff table results/dipole_targets.md: InAs needs only -0.1 eV -> x3.2 (5 um) at ~45 K. Next: InAs|Si(001) with neutral mixed contact planes (c(2x2)), then CdS/CdSe at zero dipole.
- 2026-12-22 20:1x UTC: SIGE WELL Ge8 DONE (queue 92 finished): 0.54 eV, 92 K, but only x0.1-0.5 of the limits when doped; every well with >= 0.3 eV stays below the limits. S16 stopped after its first SCF and moved to the end of queue 91 (cannot change the verdict). Queue 93 (CdS/CdSe contacts, As/Ga interlayer) is now RUNNING, then 90, then 91.
- 2026-12-22 18:1x UTC: QUEUE 93 ADDED (order now 92 -> 93 -> 90 -> 91): explicit CdS and CdSe contacts on Si(001) with As or Ga interlayers (research/interfaces/dft/qe_contact001.py, tests/test_contact001.py). Neutral 1x1, 24 atoms, As-Cd / Ga-S(Se). Tests whether the vacuum-level E_int (0.76 / 0.42 eV) survives a contact and how far the interlayer tunes it. Check stack_gap > 0 (PBE natural gap of CdS|Si is broken; confinement should open it) and flat_X, flat_Si; results/contact001.json, `--summary`. Ge8 SCF needed 60+ iterations (still running). Watcher now bzgzn6tno.
- 2026-12-22 16:1x UTC: TRACK LIGHT IN THE COLD TARGET (deep_acceptors/track_light.py, scripts/track_mask.py ~1.2 min, results/track_mask.md, tests: 20 pass in the lane). MC of electron tracks + sub-gap Cherenkov light + transfer-matrix faces. At 140 dru flat to 1 MeV: clear faces 1.8e-4 (B) / 8e-4 (Ga) holes/pix/day; poly gates + 1 um n+ 6.8e-5 / 3.0e-4; poly gates + thick doped back (20 um 3e18, 200 um 1e19) 4.7e-5 / 1.4e-4 -> goal 1.39e-5 met below 41 / 14 dru. Masks gain only 1.3-1.8x because trapped light travels many mm (corrects the earlier 'masks around tracks' fix). Rate 6.5x lower if events stop at 0.4 MeV: the background SPECTRUM is the main unknown. Supersedes the order-of-magnitude 15/4 dru in dark_budget.md. Watcher be6sh0cg2 expired, restarted as bzge4dnkm.
- 2026-12-22 14:04 UTC: THIN Ge WELLS, SIGNAL COMPUTED DIRECTLY (interfaces/qwell.py, scripts/well_stack.py, results/well_stack.md, tests/test_qwell.py). Two-layer Ge, 5e12 holes/cm2 per well: 14 K, x1.6-2.3 (50 wells), x1.6-3.3 (200); recapture 1-6 % per well from optical phonons (was assumed 2-10 %). SiGe wells ~ Si:In in reach but colder; well below Si:Ga (x17, 8.5 K). `effective_qe.py` now has a main() so it can be imported. Rerun well_stack.py when Ge8/S16 finish. Ge8 still relaxing. Watcher restarted 13:59 UTC.
- 2026-12-22 12:01 UTC: QUEUE 92: Ge2 and Ge1 done. Isolated-well barriers (periodic-copy correction added to `sige_well.py --summary`, checked numerically): Ge1 0.03, Ge2 0.12 (20 K), Ge4 0.30 (51 K), S8 0.20 eV (34 K). Ge2 is the most useful: below the island-growth thickness. Ge8 running, then S16. To do: effect of the well doping on the barrier. Watcher restarted 11:59 UTC.
- 2026-12-22 10:00 UTC: QUEUE 92 first wells: Ge4 phi 0.306 eV (52 K), S8 (8 ML Si0.5Ge0.5) 0.203 eV (34 K), both with an open stack gap and flat spacer (`dft/sige_well.py --summary`). Ge2 running, then Ge1, Ge8, S16 (~2 h each). Watcher restarted 09:59 UTC.
- 2026-12-22 08:03 UTC: BACK CONTACT OF THE COLD TARGET (deep_acceptors/contact.py, scripts/back_contact.py, results/back_contact.md; 17 tests pass). An n+ or metal contact directly on the doped target leaks ~1 hole/pix/day (Si:B 1e16) or 0.07 (Si:Ga 2e16) from the edge of its frozen depletion sheet (tunnelling, independent of T), 1e5x the goal; over-bias alone does not cure it (2 kV/cm for 1 h: 2e-4 / 1e-2). A ~5 um p spacer at <= 1e15 under the contact gives < 1e-15. Recipe in the README changed accordingly. Queue 92: Ge4 relaxed, SCF nearly converged; watcher restarted 08:00 UTC.
- 2026-12-22 06:00 UTC: QUEUE 89 FINISHED. CdS on Si(100): slab Ev_vac -5.975 eV, HSE shift -0.636 (gap 2.30, experiment 2.42), Ev(CdS)-Ev(Si) = -1.66 eV, E_int = 0.76 eV: passes the window rule at 135 K (P 0.56, threshold uncertainty 0.25 eV). CdS(1-x)Se(x) rows re-interpolated between the two DFT ends (0.42-0.76 eV). Vacuum-level alignment, no explicit interface. Queue 92 (SiGe wells) is running.
- 2026-12-22 04:38 UTC: DARK COUNTS OF THE COLD TARGET + INTERFACE METHODS. (1) `research/deep_acceptors/dark_model.py`, `scripts/dark_budget.py`: heat, weakly bound holes, field and clocks are all below the 1.4e-5 holes/pix/day goal for Si:B 1e16 at 5 K and Si:Ga 2e16 at 8.5 K; the largest source is sub-gap Cherenkov light (1.3e-4 / 4.7e-4 at 140 dru, needs <~15 / ~4 dru), and warm light must be blocked (walls <10 / 16 K). Model only; contact injection not modelled. (2) CORRECTION: thin metal films were undervalued by 200-2000x (bulk screening used for a film thinner than its skin depth); PtSi is ~20-200x below Si:In, not >4000x. (3) `research/interfaces/scripts/effective_qe.py` ranks interface methods: 50 boron-doped SiGe layers on Si(100) give x1.8-3.2 over limits at 0.14 eV (13 K; recapture 10-2 % ASSUMED). (4) Queue order is now 89 -> 92 (SiGe wells in Si(001), `dft/sige_well.py`) -> 90 -> 91.
- 2026-12-22 04:15 UTC: DEEP ACCEPTORS, SECOND STEP: "expose cold, read warm" (`research/deep_acceptors/device.py`, `scripts/cold_warm.py`, results/cold_warm.md). A 30 um, 1e13 cm-3 n epi layer between a standard p-channel CCD and a p-type doped target is a switchable barrier: open while cold (B 6 K, Ga 10 K, In 23 K; ~73 V), closed (0.6-0.8 eV) while the CCD is warmed to 100-135 K and read normally. Closed while cold = target OFF, an in-situ background measurement. This removes the 70 K freeze-out obstacle and the need for a 0.46 eV acceptor, and makes SHALLOW dopants usable: projected dark-photon gain Si:B x24-49 at 0.045 eV, Si:Ga x12-26 at 0.072 eV (x3-7 and x1.7-3.6 even if every event counts), Si:In only x1.6-3.2. DECISIVE UNKNOWN: non-thermal dark current of the frozen target; JWST/MIRI Si:As shows 0.07 e/s/pixel, so doping is diluted to ~1e16 (an ordinary 1-3 ohm cm FZ p-type wafer) with a two-point scaling; needs < ~1e-4 holes/pixel/day. Phonon/nuclear-recoil channel of Si:B computed: ~1e-5 holes per phonon, weak (results/phonon_channel.md). CdSe (110)+HSE done: E_int 0.42 eV (passes 77 K, not 100 K). Container restarted 03:57 UTC: queue 89 resumed (CdS slab from its last geometry, then CdS HSE), then 90, 91. Next: 6-band k.p for B/Ga/In absorption and overlap radius; 2D pixel model; novelty search.
- 2026-12-22 04:10 UTC: USER asked for big advances and bold new directions. NEW LANE `research/deep_acceptors/` (README.md there): deep neutral acceptors (In 0.156, Tl 0.246 eV, ...) spread through the whole Si(100) wafer as a sub-gap target for the p-channel Skipper; the freed hole is already in Si's valence band, so no interface at all. Model validated against measured In/Tl cross sections. Si:In, one CCD-year: dark-photon reach below all existing limits 0.16-0.71 eV (up to x6.8) IF the background (SENSEI 1.39e-5 e/pix/day) is known to 1 %; not if all events count as signal. Costs: 23 K for In (CCDs freeze out ~70 K; that needs an acceptor at ~0.46 eV), donor compensation <~1e13. Prior art: Du et al. 2212.04504 (shallow n-type Si:P, 5 K). Common figure of merit: a doped wafer beats one type-II interface ~1000-2000x, so thin-film lanes lose on volume. QUEUES: 89 now ends after CdSe/CdS slab+HSE; 90 = PBE acceptor-level screen of 13 impurities (dft/acceptor_levels.py, results/dft_levels.*); 91 = FeSi2 stack II + absorption (low priority). Watch queue9*.log too. Next: read the queue 90 table, then H-passivated double acceptors, In/Tl form factor from DFT.
- 2026-12-21 22:30 UTC: CdSe (110) slab DONE (3 central planes frozen, BFGS converged in 5 steps, F 0.0065): Ev_vac = -5.654 eV (PBE SR, no SOC); Ev(CdSe)-Ev(Si001) = -1.108 eV, +0.14 SOC (Delta_so/3) = -0.97 eV; with Eg_exp 1.74 (WZ): E_int ~0.77 eV before HSE (screen: 0.22 eV from chi 4.95). The all-free relax gave -5.39 (auto window) / -5.55 at step 18: the strained interior moved Ev_vac by ~0.26 eV, so frozen-centre slabs are needed whenever PBE a differs from the cell's. Stage 2 (CdSe HSE) FAILED at once: hybrid_edge_shift.py --sr kept the FR name Se-d_r; fixed (any FR '_r' name with an SR file maps to <El>.upf), queue 89 shell restarted (idempotent; CdS slab kept running) so CdSe HSE reruns after it.
- 2026-12-21 18:20 UTC: CdSe slab STOPPED at step 18 (force 0.015, crawling) and RESTARTED with the 3 central (110) planes frozen at bulk positions (qe_slab_ip.py --freeze-center 3; outer planes keep the step-18 relaxed geometry). Reason: with all ions free the interior expanded 2.149 -> 2.208 A along z (in-plane cell = experimental a, PBE a ~2% larger), so the slab interior was no longer the cubic bulk reference. Step-18 snapshot (slab_snapshot.py, new auto window = actual plane spacing): Ev_vac -5.39 eV (flatness 0.06) vs -5.55 with the bulk window (0.28): ~0.15 eV artifact. CdS runs frozen from the start (run_queue89.sh). Rough PBE+SOC Ev(CdSe)-Ev(Si001) ~ -0.7 eV -> E_int ~1.0 eV before HSE; the screen's 0.22 eV is not supported.
- 2026-12-21 16:20 UTC: CdSe slab step 14, total force 0.013 Ry/bohr (converging). Snapshots Ev_vac -5.669 (s7), -5.756 (s10), -5.590 (s14) eV, with macro flatness growing 0.015 -> 0.09 -> 0.15 eV: the interior (110) planes expand along z by 0.7-2% (2.149 -> 2.16-2.19 A; PBE a(CdSe) ~2% above the experimental 6.077 A that fixes the in-plane cell), so the 2.149 A macro window ripples. When the relax ends, redo the lineup with the actual interior spacing (and note the ~0.03 eV tetragonal-strain effect on the bulk reference). Uncertainty ~0.1 eV does not change the verdict (E_int ~0.6-0.8 vs 0.22 eV). Anion-out buckling of the outer Se 0.71 A (II-VI (110) experiment ~0.7 A).
- 2026-12-21 12:20 UTC: CdSe (110) slab relax (queue 89 stage 1, --sr) crawls: 7 ionic steps in 4.7 h, total force 0.054 -> 0.046 Ry/bohr. Snapshot (slab_snapshot.py, now works without a FR bulk) at step 7: Ev_vac(CdSe, PBE SR, no SOC) = -5.669 eV (macro flatness 0.015 eV). Rough PBE offset with SOC (+0.14): Ev(CdSe)-Ev(Si001) ~ -0.98 eV, so E_int ~ 0.7 eV before HSE, well above the screen's 0.22 eV (chi 4.95 from experiment); HSE stage decides. Cap file $DMT_WORK/interfaces/ip/CdSe/slab.maxsteps = 16 (applies on restart); next check-in: snapshot again, cap if Ev_vac moved < 0.03 eV.
- 2026-12-21 08:30 UTC: FeSi2/Si stack I (explicit 96-atom beta-FeSi2(100)/Si(001), PBE, relaxed 24 steps) DONE: Ev(FeSi2)-Ev(Si) = +0.125 strained (Fe-site ref +0.096, Si-site +0.154), natural +0.155 eV: FeSi2 VBM ABOVE Si's, holes trapped (HSE bulk shifts change it by only +0.02). Contradicts the BPE/slab estimates (-0.30..-0.39, which omit the interface dipole / have 0.3 eV rms). Model II (queue 89 stage 3) decides whether it is interface-structure dependent. abs I failed in epsilon.x ('non uniform kpt grid': nscf k/-k reduced) -> noinv fix; abs now runs only for a model with dEv_natural < 0. SL wfc deleted (disk 3.4 GB free). Queue 89 shell replaced (running CdSe slab kept).
- 2026-12-21 04:15 UTC: User: "Please answer all questions yourself" (decide, do not ask; still report). Decided the order: stack I (running, step 17, F 0.012) -> queue 88 SL absorption I (direct test of the interface transition) -> NEW queue 89: CdSe and CdS type-II checks (zincblende (110) slab Ev vs vacuum, SR, + HSE06 edge shift k6 q3; qe_slab_ip.py now builds any ZB (110) slab) -> FeSi2 stack II -> abs II. Queue 87 now does only model I (old shell replaced, its running python kept; the new shell waits for it). Watcher follows queue 89. When CdSe/CdS land: E_int = Ev_vac(X) + dEv_HSE(X) + Dso/3 (CdSe ~0.14, CdS ~0.02) + Eg_exp - [Ev_vac(Si_001) + dEv_HSE(Si)]; update type2_screen chi.
- 2026-12-20 21:40 UTC: Queue 86 done: strained FeSi2 on Si(001) (eps_par -1.4/-1.9%, eps_perp +1.3%) relaxed in 10 steps; PBE gap 0.586 eV (eq 0.593), Ev-Vbar 9.811 (eq 9.554). Stack I OOM-killed at pw.x -nk 4 (17 GB estimated on 15 GB): added --nk to qe_fesi2_si.py, queues 87/88 now use --nk 2 (10.2 GB est., 7.4 GB RSS); queue 87 relaunched 21:30 UTC.
- 2026-12-20 19:20 UTC: User: FeSi2's gap is too large; many thin layers in Si?; screen 100s of materials. (1) Type-II / interface-transition idea: threshold = Ec(X) - Ev(Si) (or phi_Bp for a metal), not Eg(X); dark current still needs it >= phi_min(T). New scripts/type2_screen.py + data/type2_materials.json (108 new rows + 23 silicides/metals, 250 screened with seed/wide/alloys) -> results/type2_screen.{json,md}. Lowest working thresholds (P >= 0.5, not p-type): 20 K IrSi 0.16, 40 K CdSe 0.22 / PtSi 0.22, 77 K NiSi2 0.42 (CdS0.5Se0.5, NiSi, CoSi2, FeSi2 ~0.45-0.5), 100 K TaSi2 0.53, 135 K SnS2 0.77 eV. (2) Queue 88 (after 87): qe_fesi2_si.py --stage abs = superlattice eps2 (epsilon.x) + layer DOS (projwfc.x) of the FeSi2/Si stacks vs bulk FeSi2: does the interface transition absorb below FeSi2's gap? resume_all list now ends 87 88. Next DFT tier: explicit/vacuum alignment for the top semiconductors (CdSe, CdS(1-x)Se(x), Fe2O3, InSe, SnO2, WO3).
- 2026-12-20 17:45 UTC: Container restart at ~17:35 UTC lost the strained FeSi2 relax at step 4 (relax_fixed restarted from scratch and overwrote the .out). relax_fixed is now resumable (keeps <tag>.out.prev<k>, restarts from its last positions), since a 10-step relax (~7.5 h) outlasts the ~5 h container lifetime. fe_str_rlx restarted 17:40 UTC.
- 2026-12-20 16:10 UTC: Queue 86: FeSi2 eq reference done (fixed cell 7.846 x 7.888 x 9.932 A, relax converged in 10 steps, PBE gap 0.593 eV at k 4x4x3; Ev - Vsite_Si 53.886 vs 53.558 in bulk Si). Strained relax fe_str_rlx running; then queue 87 (stacks I, II).
- 2026-12-20 11:25 UTC: Queue 86 fix. The FeSi2 vc-relax at 60 Ry was unphysical: pseudo-dojo Fe needs ~90 Ry and its Pulay stress (-606 kbar at the experimental cell) shrank the cell 4 % below experiment in 5 steps (kept as fesi2_si/fe_eq_vcrelax60_discarded.out). qe_fesi2_si.py now uses fixed cells and relaxes positions only (k 3x3x2): eq = COD cell x a_Si(PBE)/a_Si(exp) (keeps the experimental misfit -1.4/-2.0 %), strained = in-plane L, a = a_eq(1 - 0.8 eps). The natural offset is insensitive to this (strain enters only via Delta in the same cells). Queue 86 restarted 11:22 UTC (Si ref kept). Note: killing a queue's bash leaves the mpirun/pw.x grandchildren running; kill those too.
- 2026-12-20 07:40 UTC: Queues 84/85 done. FeSi2 HSE dEv -0.360 (Si -0.382): Ev(FeSi2)-Ev(Si) = -0.30 eV (BPE+HSE); literature cross-check: Al-allak & Clark, PRB 64, 033311 (2001), ab initio beta-FeSi2(100)/Si(001) VBO 0.39 eV with Si higher. Ec(FeSi2)-Ev(Si) = 0.85-(0.30..0.39) = 0.46-0.55 eV -> OK at 77 K, marginal at 100 K. MoTe2(0001) slab Ev_vac -4.622 vs Si(001)-H -4.562 (SR): Ev(MoTe2)-Ev(Si) -0.06 (PBE), -0.30 with the HSE shift; Ec-Ev(Si) 0.58-0.82 eV. Queue 86 (running): qe_fesi2_si.py --stage bulk (Si ref, FeSi2 eq vc-relax, FeSi2 strained to L=sqrt2 a_Si vc-relax z), 60 Ry, work ~/work/interfaces/fesi2_si. Queue 87 (waits for 86): explicit relaxed stacks, model I (full Si8 interface, Fe 8-fold, 96 atoms) then II (half, Fe 6-fold, 88 atoms), resumable relax (disk_io nowf), site-potential lineup, results/dft_fesi2_si.json. resume_all list ends '86 87'; watcher waits for 'queue 87 finished'.
- 2026-12-20 04:20 UTC: Queue 84 HSE shifts (SR, vs Si dEv -0.382). Ev(X)-Ev(Si) BPE+HSE: Mg2Si -0.00 (HSE gap 0.64, exp 0.77), MoTe2 -0.50, CrSi2 +0.09 (traps holes), FeS2 -1.49 (broken gap; fails). HSE06 overshoots the d-electron gaps (CrSi2 1.37 vs exp 0.35, FeS2 1.94 vs 0.95, MoTe2 1.62 on the k4 grid vs 0.88), so its Ev corrections there are upper bounds. FeSi2 HSE (k2 q2) running. Queue 85 created (waits for 84): MoTe2(0001) 4-layer slab IP vs Si(001)-H, because a vdW junction follows the vacuum rule, not BPE. resume_all list now ends '84 85'; watcher waits for 'queue 85 finished'.
- 2026-12-20 02:10 UTC: Queue 84 stage 1 (BPE) done. FeSi2 nscf filled the disk writing 3.4 GB of wavefunctions (punch failed AFTER the xml was complete, so the eigenvalues were kept and parsed); bpe_align.py nscf now uses disk_io='nowf'. Ev(X)-Ev(Si), PBE BPE, main (spread): FeSi2 -0.32 (-0.18..-0.34), MoTe2 -0.26 (-0.15..-0.44), Mg2Si -0.09 (-0.09..+0.65), CrSi2 +0.14 (-0.08..+0.37), FeS2 -0.75 (-0.75..-0.87). With exp gaps: FeSi2 Ec-Ev(Si) ~0.53, MoTe2 ~0.64 -> inside the 77-100 K window; FeS2 0.20 (<=40 K only); CrSi2 traps holes. Stage 2 (HSE shifts) running.
- 2026-12-20 00:20 UTC: User (2026-12-19): "keep calculations running, no downtime". Queue 84 started (BPE + HSE alignment of beta-FeSi2, Mg2Si, CrSi2, FeS2, MoTe2; COD CIFs in research/interfaces/data/cod). 4-h check-in re-enabled with a "queue the next step if idle" rule. 80 K Ge stack designed (scripts/ge80_stack.py): 10 um grade (10 %/um) + n-doped 5 um Ge, CCE 0.85-0.92 at 1-2 kV/cm back field, dark +9e-6 e/pix/day, T_max 83 K; depleted Ge fails; a 675 um CCD back field (~0.5 kV/cm) is too weak.
- 2026-12-18 17:50 UTC: Queue 83 done. Al2O3 kappa_h 11.1/nm (Franz mass 2.4), T(0.5 nm) 1.5e-5: most opaque hole barrier of the set, interlayer must be ~1 ML. pwcond abort was a QE 7.3.1 heap overflow in compbs_2 (vecaux); patched (scripts/patches/qe731_pwcond_compbs2.patch, applied by setup_env.sh). No queues active now; still awaiting user decision on the 80 K Ge stack design.
- 2026-12-18 17:15 UTC: Queue 73 done. Ge(001)-H Ev_vac -3.833 eV; Ge-Si offset 0.713 (001) vs 0.577 (111) eV -> IP-route orientation error ~0.14 eV, no verdict changes (README sec. before 4). Queue 83 Al2O3 pwcond failed again on 1 rank (heap corruption in compbs_2, first energy, nocros=36): diagnosing.
- 2026-12-17 17:45 UTC: User chose ("sure go ahead") -> Ge-layer absorption window done (scripts/ge_absorption_window.py). 5 um Ge opens 0.734-1.11 eV dark-photon absorption; background-free kappa ~1e-13 (10x below stellar), but with 1e-4 e/pix/day 1e background only ~1.6-2e-12 (= stellar) if background known, 3e-11 SENSEI-style. Gap-filler, not a big gain. ALP hopeless vs RG. Data clones in ~/work/ref/{axionlimits,refractiveindex.info-database} (sparse). Next option: 80 K device design (only if they want a demonstrator). Queue 73 relax still running (step 4+), 83 waits.
- 2026-12-17 14:10 UTC: User: colder operation possible. Depleted grade OK below 82-89 K (tau 10 ns-1 us). New scripts/ge_layer_gain.py (DarkELF Si/Ge tables downloaded to ~/work/ref/DarkELF/data): Ge layer moves the mass edge 0.35->0.22 MeV (1e) and 1.6->1.1 MeV (2e) only; adds 1-2% elsewhere. Real new window: dark-photon/ALP absorption 0.74-1.16 eV (not yet computed). Asked user which direction.
- 2026-12-17 12:45 UTC: User: CCD runs at ~135 K. New scripts/dark_grade.py: a depleted SiGe grade (needed to collect holes) generates 45-4.5e4 e/pix/day at 135 K (budget 1e-3); works only <~90-103 K. Earlier 'Ge at 135 K' route (diffusion-only T_max) is WRONG; corrected in research/interfaces/README.md. At 135 K no narrow-gap absorber works for a p-channel Skipper; asked the user whether colder operation is possible.
- 2026-12-17 12:15 UTC: Queue 71 done. BST alloy IPs + BST0.75 G0W0 (dEv -0.727, matches interpolation). BST Ev 0.22-0.30 eV below Si, CB still below Si VB (broken gap) -> BST lane closed. Queue 73 (Ge(001)-H slab) running, then 83 (Al2O3 CBS retry).
- 2026-12-17 05:15 UTC: Queue 80 done (SiO2 kappa_h 6.8/nm, T(0.5 nm) ~1e-3; SrTiO3 2.7/nm, T 0.07; MgO, hBN masses). Al2O3 pwcond double-free -> new queue 83 retries on 1 rank after 73; HfO2 not computable (f projectors). Watcher now waits on queue 83 (bn2e1p1nz). Queue 71 (BST slab IPs) running.
- 2026-12-17 04:15 UTC: Queue 82 done. BPE rms 0.30 eV (Si pairs are the outliers, -0.56/-0.38). SrCd2Sb2 Ev ~0.3-0.7 eV ABOVE Si (chain-anchored BPE + HSE -0.15 + SOC) -> holes trapped, fails. PtS2 Ev ~0.85 eV below Si, CB below Si VB (broken gap) -> fails. vdW lane closed. Queue 80 (tunnel CBS) now running, then 71, 73.
- 2026-12-17 03:10 UTC: DISK FULL at ~02:45 UTC (SrCd2Sb2 bulk wfc 3.1 GB + BPE nscf wfc). Queues 82, 80, 71, 73 all fell through with FAILED and 'finished'. Freed space by deleting regenerable wfc*.dat in interfaces/SrCd2Sb2 and interfaces/bpe (4.4 GB free), bpe_align.py now deletes wfc after each nscf, re-armed 82/80/71/73 by appending a 're-armed' line to their logs. Watcher restarted. Lesson: delete wavefunctions of finished runs; the per-session disk allowance is ~4-5 GB free.
- 2026-12-17 02:30 UTC: Queue 79 done: ZnTe|CdTe dEv(CdTe-ZnTe) -0.099 natural. Chain to Si (PBE no SOC): CdTe -0.14, HgTe +0.17; with SOC both above Si -> HgCdTe fails, chain lane closed. Queue 82 stage 1 (branch-point alignment) started 02:25 UTC. Watcher restarted (bl7js5i2h).
- 2026-12-17 01:05 UTC: User asked about vdW status. Literature cut (bulk absorbers): PtSe2/PdSe2 metallic in bulk, BP/Te shallow VB + p-type; PtS2 kept. Added queue 82 stage 3 (qe_slab_ip.py --mat PtS2 --sr --vdw --relax-bulk --nql 6, key PtS2_6QL in dft_ip.json; new options --sr/--vdw/--relax-bulk, VDW dict) and 3b (HSE --sr PtS2). README "van der Waals lane, status". Compare PtS2 Ev_vac with Si_001 (-4.546, FR+SOC) and apply HSE dEv difference.
- 2026-12-17 00:30 UTC: SrCd2Sb2 bulk PBE done (a 4.710, c 7.725 A; gap 0.06 indirect, VBM Gamma, CBM on Gamma-A; results/srcd2sb2_bulk.json). New queue 82 (after 81 stub, before 80; 71 now waits on 80): stage 1 dft/bpe_align.py = branch-point alignment of Si, Ge, AlAs, GaAs, InAs, ZnTe, CdTe, HgTe, SrCd2Sb2 validated vs dft_offsets.json (results/bpe_align.json); stage 2 HSE --sr shifts of Si and SrCd2Sb2 (results/dft_hse_edges_sr.json). No vacuum slab for SrCd2Sb2 (Zintl termination dipole, README 3f). Do NOT run side jobs beside a 4-rank queue run (slowed ZnTe|CdTe ~10x). Next: when 82 stage 1 lands, report SrCd2Sb2 Ev-Ev(Si) +- rms (+SOC range 0.1-0.25, +HSE when stage 2 lands); then write the Si(001)|InAs polar builder and vdW screen as more queue-82 stages.
- 2026-12-16 22:00 UTC: User asked to look at SrCd2Sb2 (CaAl2Si2-type Zintl; HSE+SOC gap 0.34 eV indirect, optical 0.63). Bulk PBE vc-relax + bands running outside the queue (1 core, research/interfaces/dft/srcd2sb2_bulk.py -> $DMT_WORK/interfaces/SrCd2Sb2/bulk.json, log ~/work/srcd2sb2_bulk.log). Next: slab IP/EA (half-Sr nonpolar terminations) + HSE, then queue 82 (direct Si(100)|InAs both terminations, vdW screen).
- 2026-12-16 21:50 UTC: User changed direction (README 3g): no more bridge links, queue 81 CANCELLED (stub), 71 parked behind a new queue 82 (TO WRITE: direct Si(100)|InAs both terminations + vdW narrow-gap screen on Si(100)-H). New models: results/inas_warm.md (direct contact needs dEv < ~+0.02), results/group4_grade.md (graded GeSn/Ge/SiGe on Si(100) collects 0.87-0.98).
- 2026-12-16 04:10 UTC: Queue 79 CdTe|HgTe done: dEv(HgTe-CdTe) +0.315 eV (PBE, no SOC; -nk 1). ZnTe|CdTe leg running (nk 1, cap 8); then queue 81 HSE SR.
- 2026-12-15 19:12 UTC: Queue 79 CdTe|HgTe superlattice OOM-killed at 18:40 (pw.x -nk 2 estimate 15.0 GB = the limit; 576 electrons). II-VI legs now run -nk 1 (11.7 GB); queue 79 restarted on CdTe|HgTe, then ZnTe|CdTe. Figure figures/bridge_chain (why/how of the bridge chain, PRs 382-383).
- 2026-12-15 17:1x UTC: Queue 79 leg 2 InAs|ZnTe: dEv(ZnTe-InAs) -0.170 (smeared SCF after a fixed-occupation stall; relax capped at 4 steps, F 0.020). Ev(ZnTe)-Ev(Si) -0.04 PBE / ~+0.25 +SOC, HSE pending (queue 81): ZnTe fails or borderline, and is p-type; kept as the bridge to CdTe/HgTe. CdTe|HgTe leg now running.
- 2026-12-15 04:12 UTC: Queue 79 leg 1 AlAs|GaAs: dEv +0.447 -> Ev(GaAs)-Ev(Si) +0.085 PBE / +0.18 +SOC / ~+0.03 if HSE like InAs. InGaAs VB at or just above Si's (EA rule said 0.1-0.3 below): borderline hole step, not a safe pick. Added queue 81 (HSE06 SR-pseudo edge shifts Si, GaAs, InAs, CdTe, ZnTe, HgTe; hybrid_edge_shift.py --sr; qe_slab_ip ZB bulks). Order now 79 -> 81 -> 80 -> 71 -> 73. When 79+81 finish: write a combiner (like si_inas_offset.py) and redo band_alloy panel (a),(b) with DFT points.
- 2026-12-15 00:08 UTC: Queue 78 done (Sr-free As-terminated SrSn2As2 slab): Ev_vac -5.006 vs -2.313 half-Sr; 2.7 eV termination spread, vacuum route only brackets it. SrSn2As2 dropped (Eg 0.04 < phi_min). Queue 79 ((110) II-VI/III-V bridges) now running. Figures band_window/band_alloy in research/interfaces/figures (PR 377).
- 2026-12-14 23:33 UTC: Queue 80 = tunnel-barrier complex band structures (dft/qe_cbs.py, pwcond ikind=0): SiO2, Al2O3, HfO2, SrTiO3, MgO, h-BN -> results/tunnel_cbs.json. Order 78 -> 79 -> 80 -> 71 -> 73. Explainer artifact for 'why Si's VB top must sit in the absorber gap even with a field': https://claude.ai/artifact/JvnmQe28Eivr9iWEaxofgB
- 2026-12-14 23:21 UTC: User: only Si(100); wide screen asap; Sn2As2-terminated slab. Done (PR 374): Si(001)-H reference in backside_candidates (hole drops +0.09); queue 68 PAUSED (Si(111) interfaces), 73 trimmed to Ge(001)-H; queue 78 = Sr-free SrSn2As2 slab (running); wide_screen.py (88 absorbers, shortlist 19: In-rich InGaAs, HgCdTe x 0.6-0.7 lead); queue 79 = (110) bridges AlAs|GaAs, InAs|ZnTe, CdTe|HgTe, ZnTe|CdTe -> InGaAs, HgCdTe vs Si. Order 78 -> 79 -> 71 -> 73. Next: combine the bridges (like si_inas_offset.py) with SOC (Delta0/3) once 79 lands; then HSE for the finalists.
- 2026-12-14 23:05 UTC: Queue 74 finished 22:17: SrSn2As2 (half-Sr faces) Ev_vac -2.313 eV, work function 2.48 eV: set by the Sr surface dipole, not usable as an interface offset (README §3f). SrSn2As2 needs an explicit interface (or a Sn2As2-terminated slab as a bound); not queued yet. Queue 68 (vdW interfaces) is next.
- 2026-12-14 22:08 UTC: Queue 72 finished 20:46: InAs_ideal Ev_vac -4.458 vs -4.816 accepted (relaxation shift 0.36 eV; README §3f). Screen unchanged (uses the explicit interface). Queue 74 (SrSn2As2 slab SCF, nk 1) running since 20:47. Keep-alive watcher restarted 22:08 (2 h).
- 2026-12-14 20:08 UTC: Container resets at 16:07 and 20:07 killed InAs_ideal (queue 72) twice within minutes. Without a running background command the container is reclaimed soon after the session goes idle, so the keep-alive watcher (resume_all every 60 s, run_in_background, 2 h max) is REQUIRED for any DFT progress; restart it on each expiry (one short wake per 2 h).
- 2026-12-14 14:01 UTC: USER: "Limit usage from now on". Check-in routine now every 4 h (was hourly) and told to stay brief; keep replies short and tool calls few. Pending: cap the Si(001)-H relax once the next snapshot agrees with SCF 7 (-4.569 eV) to ~5 meV (procedure in the 13:57 entry).
- 2026-12-14 13:57 UTC: USER: "do not work on the pcc stuff anymore, just the DFT and materials interface stuff for now". PCC is ON HOLD: queue 77 (Auger) paused in scripts/queue/paused.txt (stage a135_3e19_eg109 was running; done: nd135, a135_3e19_static); BGN run 4 stopped before writing (results/bgn_rpa.json is still the old committed file; the code now uses the four-direction l<=8 screening average, commit da291281; rerun order in research/pcc_firstprinciples/HANDOFF_PCC.md). run_queue72.sh np_now now gives 4 cores when 77 is finished OR paused (takes effect at queue 72's next launch). Interfaces since 13:45: optional slab step cap (<wd>/slab.maxsteps, qe_slab_ip.py), growth-compatibility filter in stack.search (non-vdW pairs need the same in-plane facet symmetry), optimize_stacks rerun in progress. Si(001)-H relax: cap it once two consecutive snapshots in $DMT_WORK/interfaces/si001_snapshots.log agree to ~5 meV (write slab.maxsteps = steps so far + 1 incl. the 2 in slab.out.prev, kill queue 72's bash tree, run resume_all).
- 2026-12-14 13:45 UTC: INTERFACES RESUMED (user: "resume working on materials interface stuff"). Queue 75 write-up was already in (README 3f, logbook). backside_candidates.py now lets an explicit interface offset override the vacuum route: InAs from the AlAs bridge (+SOC +HSE) -> hole drop -0.08 eV (was +0.34 via vacuum+HSE): fail at 10 and 40 K; the 0.42 eV route difference = interface dipole vs free-surface dipoles (warning for Sb2Te3 +0.07; queue 68 computes the vdW dipoles). New dft/slab_snapshot.py (consistent Ev_vac from a running slab relax; Angstrom positions handled): Si(001)-H SCF 7 Ev_vac -4.569 eV (Si(111)-H -4.634), flat 0.04 eV; background loop snapshots every new SCF into $DMT_WORK/interfaces/si001_snapshots.log (and runs resume_all); cap the relax once stable to ~5 meV. Queue 72 (Si(001)-H relax, step 7, max force 0.007 vs 0.003 Ry/bohr, ~40 min/step) then InAs ideal; then 74 -> 68 -> 71 -> 73.
- 2026-12-14 13:40 UTC: PCC STATUS PUSH (details: research/pcc_firstprinciples/HANDOFF_PCC.md). BGN (Task 14, bgn/): finite-T RPA narrowing now with two DFT corrections of opposite sign: GPAW RPA-LFC valence eps_M(q) (eps_si_gpaw.py; k 12/16/24 converged to 0.3 %, Lebedev-26 angular average; 11.29/10.19/8.83 at 0.1/0.2/0.3 1/A vs Resta 11.51/10.99/10.23) and QE Bloch form factors (bloch_overlap.py; F_c = 1/(1+0.136 ql^2+5.09 qt^2), F_v = 1/(1+6.73 q^2-9.06 q^4)); they nearly cancel (135 K: 36.5 vs 36.4 meV effective-mass at 2.9e18; ~117 vs 113 at 1e20). run_bgn.py restructured (default dEg = full; dEg_ema/dEg_dft_eps/dEg_resta/dEg_2nd/dEg_e_nl) and was RUNNING at push: committed results/bgn_rpa.json is the OLD format, so rerun bgn/run_bgn.py, then pytest bgn/test_bgn_rpa.py (dft test rewritten, not rerun), auger/predict_cce.py, why_pcc.py, then README section 4 + logbook. MOBILITY (Task 13): user's first-principles phonon-limited hole mobility in (transport/phonon_gwsqp360k20.json: zero-field 3010/1420 at 135/185 K; 0.15 kV/cm bracket 2581/1220; power law T^-2.38 beyond, 448 at 300 K, flagged extrapolated); minority mobility +10 % at 1e15, +1-6 % in the n+ layer; variants fp_015kVcm, fp_placeholder in predict_cce. User's MC hot-hole fix pending (updates ~10:20 am and 3-4 pm their time): update the json and rerun. AUGER: queue 77 nd135 and a135_3e19_static done (3.97e-32 static bound), a135_3e19_eg109 running. Watcher bg2dg0ws7 expires ~14:21 UTC.
- 2026-12-14 11:42 UTC: MOBILITY UPGRADE (transport/hole_mobility.py): neutral donors now as a hole on hydrogen (sigma_d0: static + polarization partial waves, cutoff fixed by the exact positron-H scattering length -2.10 a0, reproduced -2.104; static-only +0.58) -> 4-11 % of Erginsoy (HH), ~1 % (LH); Erginsoy/none kept as brackets (r['mu_neutral']). Plasmon emission/absorption (plasmon pole, q < ks, momentum-balance rate, closed-form angular integral, positive on 144 cases): +9-16 % on e-h at 300 K, nil at 135 K above 3e19. 300 K now 2.4-2.7x Arora (measured ~2x: 20-35 % high; Erginsoy 2.2-2.5x). 135 K: ~300-330 cm2/Vs at 5e18-4e19. predict_cce: fp+Fossum 1.59/2.56/3.91 rms 0.33; fp+no SRH 1.56/2.48/3.78 rms 0.39; fp_erginsoy+Fossum 1.67/2.74/3.87 rms 0.22; fp_anchor300 (x min(1, 2 Arora/fp at 300 K)) 1.65/2.61/3.77 rms 0.31. The 50 % point stays ~0.5 um short in all fp variants. why_pcc rerun (README numbers regenerated from the json files).
- 2026-12-14 11:25 UTC: WHY THERE IS A PCC (user question; research/pcc_firstprinciples/why_pcc.py, README 'Why there is a PCC at all', figures/why_pcc.png): undepletable n+ tail from the poly's P; Auger kills holes there (tau 0.08 ns at the interface, 8 ns at 1 um, 240 ns at 1.65 um; L 0.13/1.2/3.5 um); hole potential: doping gradient +184 meV away from the back, BGN -142 meV toward it, net +42 meV (3.6 kT). Fate at the Fe-55 50 % depth: collected 0.70, Auger 0.22, SRH 0.06, poly 0.02 (fates() solves the cce operator once per sink; sums to 1). 50 % point move when removed: BGN off -1.14, Auger+SRH off -1.00, Auger off -0.55, fields off +0.43, Arora mobility +0.11, SRH off -0.07, contact 0.00 um.
- 2026-12-14 11:20 UTC: MINORITY-HOLE MOBILITY (Task 13; research/pcc_firstprinciples/transport/hole_mobility.py, README section 3): 6-band k.p with our DFT Luttinger params + DFT SO 47.8 meV; finite-T Lindhard screening; repulsive donors (Born x partial-wave ratio, hole overlap factors); e-h collisions with full two-body kinematics + Pauli blocking (rate_eh_E; tests: Maxwell molecules exact, heavy-hole limit = slow-hole friction; the slow-hole formula overestimated e-h by up to 5x); neutral donors Erginsoy (least fp; variant mu_no_neutral). PHONON PART IS A PLACEHOLDER (470 (T/300)^-2.2) until the user sends their first-principles phonon-limited mu_L(T) ({"T_K":[...],"mu_cm2_Vs":[...]} -> python transport/hole_mobility.py --phonon f.json, then rerun auger/predict_cce.py). 300 K: 2.3-2.5x Arora majority at 1e18-1e20 (measured ~2x, del Alamo & Swanson; downloads from mtlsites.mit.edu and ntrs.nasa.gov were refused by the action classifier, need the user's OK). 135 K: 200-260 cm2/Vs at 5e18-1e20 (Arora majority 86-105). predict_cce.py now swaps mobility (arora/fp/fp_noneutral) x SRH (fossum/off) at run time: fp+Fossum 1.66/2.72/3.86 um rms 0.24; fp+no SRH (most fp) 1.62/2.65/3.76 rms 0.30; Arora+Fossum 1.98/2.83/4.08 rms 0.23. The 50 % point is short in every variant (model shape). Also: auger/check_valley.py: Wannier CB vs DFT 3.0 meV rms over the valley (the ml 1.06 vs 0.94 is a local ripple); correction moves the DOS mass -3 % at both T (cancels in the ratio). 135 K 1e19 Auger done: 4.38e-32 (E_F-CBM +5.4 meV). Queue 77 now on nd135, then a135_3e19_static, a135_3e19_eg109.
- 2026-12-14 10:45 UTC: TASK 11 PRELIMINARY (research/pcc_firstprinciples/auger/predict_cce.py, README 'No-fit prediction'): C(135 K, n) = 2.8e-31 x [2 C_dir(135,n) + C_pa(135)] / [2 C_dir(300) + C_pa(300)] with Bushick-Kioupakis Eq. S10 phonon-assisted T model (2.33 -> 1.25e-31) = 1.83-1.89e-31 (dynamic: no free-carrier screening) or 1.9-2.4e-31 (their static n model). H4, SIMS + tail e-fold 0.47 um from the SIMS's own last 0.8 um, ohmic S, NOTHING fitted: 1.98/2.83/4.08 um outer, rms 0.23 um (fit C_eff: 0.21; C 2.8e-31: 0.26). Biggest no-fit uncertainty: tail e-fold (0.57 um -> rms 0.37). Direct 135 K: 3e19 4.31e-32, 1e20 4.49e-32 (our counting); 1e19 running, then nd135, static, eg109; rerun predict_cce.py when they land (1e19 and 1e18 currently held at the 3e19 value).
- 2026-12-14 09:45 UTC: AUGER VALIDATED. val300 (300 K, 1e18, wan16sp3): C_direct 4.5e-32 +- 0.1e-32 (3/6/12 meV deltas within 3 %; xx 2.8, xy 1.75, x-x 0.004 e-32). Bushick-Kioupakis 0.86e-31 uses R = 2(2pi/hbar) sum P |M|^2 with |M|^2 already spin-summed (Kioupakis PRB 92 035207 Eq. 1; arXiv 2207.08028 Eq. S1): x2 -> 9.0e-32, 5 % from theirs => code reproduces their calculation. My counting (derived 3 ways, README 'Validation at 300 K') has no extra 2, so their published Si values may be 2x the physical ones (physical total ~1.6e-31 vs measured 2.8e-31). Task 11 uses ratios C(135 K, n)/C(300 K) in their convention (our direct x2 + their phonon-assisted), scaled to the measured 2.8e-31, so the 2 cancels. Queue 77: a135_3e19 nearly done, then 1e20, 1e19, nd135, static, eg109 (~2.5 h each). QUEUE 75 FINISHED 09:02: Si validation natural -0.006 / core -0.003, AlAs +0.019 / +0.020 (exact 0). InAs verdict written up (research/interfaces/README 3f, logbook): dEv(InAs-Si) +0.07/+0.08 eV -> hole step uphill, fail at 10/40 K; +-0.1 eV spans zero, experiments just pass; no robust hole path. Lane A continues 76 (no-op) -> 72 -> 74 -> 73.
- 2026-12-14 08:35 UTC: QUEUE 75 AlAs|InAs leg DONE (cap 10, smeared): dEv(InAs-AlAs) natural +0.488, core +0.529, strained +0.353 (flat 0.003/0.011, overlap -0.04). Combined (research/interfaces/results/si_inas_offset.md): Si|InAs via the AlAs bridge, after SOC +0.103 and HSE -0.157: dEv(InAs-Si) +0.072 (natural) / +0.084 (core) -> InAs VB ABOVE Si VB, holes do not drop into Si: reverse-bias verdict FAIL at 10 and 40 K on the DFT route (injection Ec(InAs)-Ev(Si) 0.49-0.50 eV would pass); the two experimental estimates (-0.13, -0.02) would pass only marginally. Si and AlAs validations running; write-up (README 3f, logbook) when queue 75 finishes. QUEUE 77: val300 nscf died twice on 'error writing ./tmp/si.wfc1' at 08:09 (disk briefly full during queue 75's SL cleanup); qe_nscf now retries once; queue restarted 08:21, val300 resumed at xy 450/1500 (xx 140, x-x 0.20 eV A^6 at sigma 6 meV), a135_3e19 at xx 750.
- 2026-12-14 07:30 UTC: queue 77's first three cases FAILED in 5 min each (IndexError): direct_eeh.py asked for 8 final-state conduction bands but the 8-function sp3 model has 4 -> now capped at the model (nfinal_used in the json; validate_bands.py already showed those 4 hold every DFT state in the final-state window). direct_eeh.py also checkpoints after every 150-element batch ($DMT_WORK/pcc_fp/auger/run_<tag>/ckpt_<class>.json; seeded draws, so a rerun resumes exactly; tested: stop + resume gives identical C). ~4.5 min per batch -> ~2.5 h per case, 7 cases. Queue 77 restarted 07:27 UTC from val300.
- 2026-12-14 07:00 UTC: BAND MODEL PASSED. 8 sp3 WFs on 16^3 (wan16sp3, Omega 22.2 A^2): holes rms/max 0.23/0.76 meV, electrons 2.2/4.5, final states 8.5/13.5, no VB above the VBM; CBM 0.852 X (DFT 0.843), gap 0.5632 eV (DFT 0.5604). research/pcc_firstprinciples/results/bands_validation_wan16sp3.json; bands_validated.ok -> $DMT_WORK/pcc_fp/auger/wan16sp3, so queue 77 is ungated (val300 first; it must land near Bushick-Kioupakis 0.86e-31 before the 135 K cases are trusted). QUEUE 75: AlAs|InAs relax cap 12 -> 10 (smeared SCF ~8 min/iteration; restarted from step 9, one more SCF), then the si_inas_offset combination and the Si/AlAs validations.
- 2026-12-14 06:30 UTC: (container restarted ~06:19; queues relaunched, keep-alive watcher restarted.) QUEUE 77 GATED: the 18 s/p/d 12^3 Wannier model (direct_eeh band energies) is exact on its grid but OFF the grid near Gamma its top VB rises up to +0.44 eV above the VBM (holes rms 136 meV) -> holes would sit in a spurious bump; val300 stopped, no result from it. New research/pcc_firstprinciples/auger/validate_bands.py (QE nscf at random k in the hole box, valley box, and final states k4 = k1+k2-k3 at 0.95-1.40 eV above CBM; pass: holes/electrons <= 4 rms / 10 max meV, final <= 10/25, no VB above VBM) writes $DMT_WORK/pcc_fp/auger/bands_validated.ok, which run_queue77.sh now waits for (and passes --hr/--wsvec from). 8 sp3 WFs 12^3 (wan12sp3, froz VBM+2.3): holes 1.2/3.6, electrons 2.2/4.5, final 15/37 meV -> fails final only; 16^3 sp3 (wan16sp3) building since 06:23, then validate_bands.py --model $DMT_WORK/pcc_fp/auger/wan16sp3. QUEUE 75: AlAs|InAs SL fixed-occupation SCF stalled (1.5e-4 Ry, 36 it.) -> qe_offset.relax_capped now falls back to cold smearing (marker sl.smeared, set by hand 04:11); the smeared run lost its progress in the restart and is running again from step 9.
- 2026-12-14 04:07 UTC: USER: "The poly is about a micron and I believe it's from the outer layer of the CCDs ... the polysilicon is acting as an ohmic contact for a frontside applied substrate voltage". DONE: Fe-55 depths count from the OUTER surface; poly/Si interface D_STACK_UM = 1.45 um from the digitized ToF-SIMS (src/analysis/sims_back_digitize.py -> data/pcc/sims_back_P_digitized.json); FE55_SI_UM = 0.25/1.65/2.55 um in z'. Ohmic poly = thermionic hole velocity S = cce_models.s_ohmic(T) (2.2e6 cm/s at 135 K) in production. H4 recalibrated on the measured SIMS + tail (pcc_h4_calibrate.py): lam2 0.49 um, C_eff 8.9e-32, 1.81/2.78/4.11 um outer (rms 0.20); C 2.8e-31: 2.10/2.92/4.20 (0.28); 185 K 1.69/2.54/3.77; eta(interface) 1.7e-3; 210Pb points 1-5 e: 6.7/kg-yr (0.06 at S 1e4 ... 13 at infinity; Fe-55 depths S-independent). pcc_cce_models.py now H0-H4 on that profile with C 2.8e-31, no fit (rms H0 0.61, H1 0.54, H2 1.18, H3 0.77, H4 0.28). p_diffusion_profile.py rerun: Fair-Tsai 850 C ~8 h, rms 0.26, e-folds 0.46/0.50 = SIMS slope. All Gumbel/T_DEAD scripts moved to the outer origin (gumbel_profile(*FE55_SI_UM), T_DEAD 3.3 -> D_STACK_UM). STALE until rerun (with Task 11): track MCs/scans/templates, 210Bi MC, fe55_smearing, fe55_deposit_smearing, si_pcc_profile + pcc_surface_floor templates, fig_explainer, best_estimate/LEE budgets. cce_ppc.json (Perez Cobo) still shifted by 3.3 um (their CCDs): open. Figure research/pcc_firstprinciples/figures/backside_P_profile.png. Task 12 DONE.
- 2026-12-14 03:34 UTC: USER CORRECTION: "that plateau is the polysilicon, anything after it is the silicon and the phos that diffuses into the silicon". The ~3e20 SIMS plateau = inner ISDP poly (source + contact, enters as S); the Si holds only the diffusion tail from ~3e20 at the interface (0.43-0.52 um/e-fold to 3e19). Done: cce_models.doping has no plateau in the Si (z_p fixed 0, n_plat -> n_s; earlier fits had z_p < 2e-5 so H2/H4 unchanged: H4 1.93/2.80/4.08 rms 0.2255, H2 rms 0.0712); calibrations fit (lam1, lam2) only; test added. Findings (research/pcc_firstprinciples/README.md): (1) activation irrelevant: all P above 1e20 inactive moves 10/50/90 % by 0.000, above 5e19 by 0.007 um -> queue 76 (P-vacancy DFT) CANCELLED (now a no-op after 75; 72 follows, on 3 cores -nk 1 while 77 runs); (2) the depth is set by Auger at n = 1e19-1e20 (C x0.1 in [3e19,1e20): 10 % point -0.45 um; >= 1e20: 0) -> queue 77 retargeted: val300, then 135 K at 3e19/1e20/1e19 (screen none; gaps 1.068/1.032/1.090 from many-body BGN), nd135, a static bound and a BGN variant; the 3e20 cases dropped; (3) TENSION: with lam1 held at the SIMS value, H4 cannot fit the Fe-55 points from the poly/Si interface (rms >= 0.59, smaller C worse; the old 'prefers x10-30 smaller C' needed the free lam1 = 1.0 um); with a free depth offset d of the Fe-55 origin, rms ~0.24 at C 1e-30-2.8e-31 with d = 0.74-1.2 um (~ the 0.9 um coating stack). ASKED THE USER: zero of the 1.7/3.1/4.0 um depths, and the inner poly thickness. Production H4 (lam1 1.0, contradicts SIMS) kept until that answer. Figure research/pcc_firstprinciples/figures/backside_P_profile.png.
- 2026-12-14 03:20 UTC: [SUPERSEDED: the plateau is the poly, see the 03:34 entry; figure and script removed] user asked which plateau I mean; schematic research/pcc_firstprinciples/figures/plateau_schematic.png (fig_plateau.py): A = the ~3e20 P plateau in crystalline Si just below the poly (what the activation + Auger work targets; width not in the notes, drawn 0.6 um); B = the deep end of the SIMS near 3e19 (the other possible reading, which would mean computing P diffusion instead). Awaiting the user's confirmation; work continues on A.
- 2026-12-14 03:11 UTC: PCC first principles under way. Queue 76 (P-vacancy defect DFT: 25 relaxations of 64-site cells, 3 cores; research/pcc_firstprinciples/dft) starts after queue 75; queue 77 (direct eeh Auger from DFT wavefunctions, 1 core; research/pcc_firstprinciples/auger) is building 18-function Wannier bands on 12^3 (the 8^3 set is off by up to 50 meV between grid points), then 8 cases of ~1 h. Smoke test C_dir(300 K, 1e18) ~ 4-5e-32 (published 0.86e-31; a factor-2 convention is possible, see the README Counting section). Dynamic screening (scratchpad pcc_fp/dyn_screen.py): at the Auger energy transfer (~1 eV) the 3e20 electron gas (plasma 0.37 eV) does not screen (|W|^2 x1.0-1.8 for q <= 0.2/A, static TF would give x0.003-0.4), so the static-screening drop of the phonon-assisted part at high n (x0.1 at 3e20 in Bushick-Kioupakis) does not apply: expect C(135 K, 3e20) ~ 1.6-2.2e-31, i.e. Auger alone cannot give the x30 lower effective C that the H4 Fe-55 fit prefers. CORRECTION of my working notes: 4.65e21 exp(-0.39/kT) is the Fair-Tsai kink concentration, not the P electrical solubility (solar-cell literature: ~3-4e20 active at diffusion temperatures); the Solmi/Nobili originals are on pmc.ncbi.nlm.nih.gov and d-nb.info (added to the environment allowlist; the download itself still needs the user to approve it). Tasks #9, #10 in progress.
- 2026-12-14 02:25 UTC: [MISREAD, corrected 03:34: the plateau is the poly] user: the 3e20 SIMS plateau is in the crystalline Si after the poly; "calculate these from first principles and make no mistakes" (P activation + Auger at 135 K). Queue 75 AlAs|InAs capped at 12 ionic steps (resumed at step 10 of 12; core-route lineup stable to 0.01 eV since step 4) to free the machine; new queue 76 (PCC first principles) goes after 75 and before 72. Tasks #9 (activation DFT), #10 (direct Auger code), #11 (CCE prediction without fitting).
- 2026-12-14 02:10 UTC: PCC from first principles (user question, "in silicon"). Sensitivity: the 50% collection depth is set by the hole lifetime in the n+ layer (x10 -> -1.2 um), then mobility and BGN (~0.25 um); S, donor level, Mott density, 120-150 K do not matter. BUG FIXED in cce_models.cce: H4 (and H2fd/H3fd) fed the Auger term the Boltzmann ionized() density, which saturates near Nc (x9 too low in the 3e20 plateau, Auger x80 too weak); now free_electrons_fd(); C_auger= number or callable. H4 recalibrated (new committed generator src/analysis/pcc_h4_calibrate.py): rms 0.23 um (was 0.02), onset eta(0.5um) 1.4e-2 -> 6e-5, 210Pb points 1-5 e 72 -> 875 /kg-yr. P-diffusion refit: Fair-Tsai 1050 C 36 min, rms 0.20. Fe-55 shape prefers effective C ~1e-32 (rms 0.015, 121 /kg-yr): candidates = degenerate-screened Auger at 135 K, or inactive P at 3e20. Downstream H4 products (pcc_*_h4*, fe55_smearing, lee budget, the 73 and 133 /kg-yr numbers) are STALE until C / P activation is settled. Plan in docs/theory/first_principles_directions_2026-11-26.md (last section).
- 2026-12-13 19:20 UTC: InAs eq reference (AlAs|InAs leg) converged via the smearing fallback (13 it; fixed occupations stalled at 6e-9): [Ev-Vsite]_eq 80.243, same as the stalled run, so Delta_InAs(Si|InAs mean) = -0.342 confirmed; Si|InAs mean-lattice overlap 0.44 (IP) / 0.18-0.29 eV (expt), opens only for natural > +0.16: type-III diagnosis stands. AlAs|InAs leg: a_par 5.958, Delta_AlAs -0.321, Delta_InAs -0.186, strained InAs gap 0.04; SL relax starting.
- 2026-12-13 17:25 UTC: Si|AlAs(110) leg DONE (20 steps, cap; residual total force 0.0056): dEv(AlAs-Si) natural -0.362, core -0.391, strained -0.476 eV; flat 0.014/0.011; insulating (overlap -0.45; strained gaps Si 0.45, AlAs 1.18). Tail moved the natural route +0.08 from step 14 (snapshot -0.442), core only -0.005: +-0.05 eV relaxation uncertainty. AlAs|InAs leg started 17:25 (cap 20 steps, -nk 2).
- 2026-12-13 16:30 UTC: qe_offset: SL relax capped at 20 ionic steps (--max-steps, counted across restarts; resumes from the last printed positions; at nstep BFGS does not move the ions so density/positions stay consistent; other unconverged endings get a final SCF). Si|AlAs restarted at step 17 (soft-mode tail, max force 2.5e-3, lineup within 0.01 eV): 3 more steps, then AlAs|InAs. Consistent snapshots: step 12 -0.454, step 14 -0.442 (natural dEv(AlAs-Si)).
- 2026-12-13 14:55 UTC: CORRECTION: the +2.33 eV Si|InAs "snapshot" lineup is withdrawn. Mid-relax, pw.x writes the next BFGS positions into the xml before the density, so the snapshot paired ions and electrons from different steps (~2 eV dipole for a 0.01 A InAs slab shift). The type-III conclusion stands on the edge estimate (overlap for any natural offset < ~+0.16 eV); Delta_InAs gets rechecked with the converged InAs eq ref from the AlAs|InAs leg. dft/sl_snapshot.py (fixed, positions reset to the density step): Si|AlAs step 12 natural dEv(AlAs-Si) -0.454, core -0.389, flat 0.012/0.007 eV (earlier -0.21/-0.26 snapshots inconsistent too).
- 2026-12-13 09:30 UTC: Si|InAs(110) direct superlattice STOPPED at relax step 12: at the mean lattice (+6.6 / -5.8 % strain, PBE gaps 0.19 / 0.04 eV) the stack is broken-gap (InAs CB ~0.45 eV under the Si VB), so the fixed-occupation lineup is meaningless (snapshot: natural +2.33 eV; SL HOMO 7.09 between the predicted Si CBM 6.42 and InAs VBM 8.36). The bulk InAs eq SCF had also stopped unconverged (PBE gap 0.0). Queue 75 rewritten: Si|AlAs then AlAs|InAs (110, mean, relax 1e-3; AlAs|InAs at -nk 2), dEv(InAs-Si) = sum, si_inas_offset.py combines; then Si and AlAs validations. qe_offset.py: local-TF mixing, smearing fallback for gapless refs, Ec/gap in refs, band_overlap/broken_gap flag, --nk/--fthr. Expect ~2 x 4-5 h.
- 2026-12-13 04:25 UTC: queue 70 finished. Si G0W0 convergence: dEv -0.669 (k6/150 bands/8 Ry, production), -0.731 (k6/300/12 Ry), -0.743 (k8/300/12 Ry): ~0.07 eV uncertainty on the GW offsets, no verdict changes. Lane B idle so the Si|InAs(110) relax (queue 75, SL SCF started ~04:05) gets all 4 cores. Si|InAs strain corrections: Si -0.545, InAs -0.342 eV.
- 2026-12-13 02:20 UTC: lane A reordered: 75 (Si|InAs(110), started 02:20) -> 72 (Si(001)-H relax resumes from last positions; was at force 0.099 after 2 steps in 3 h) -> 74 -> 68 -> 71 -> 73.
- 2026-12-13 02:05 UTC: Si|InAs(110) superlattice activated as queue 75 (after 72, before 74 -> 68): 4+4 cells, mean in-plane lattice, site-potential strain correction. Validated at 25 Ry on Si | 3%-stretched Si: natural -0.004, core route -0.003 (exact 0); site potential now in Fourier space (grid-point average scattered +-0.3 eV). Full-cutoff Si and InAs validations follow in queue 75. Final offset = PBE lineup + dSOC + HSE (-0.157).
- 2026-12-13 00:55 UTC: SnTe G0W0 done (queue 70): by-index dEv -0.506 dEc -0.742 -> QP gap -0.18 (GW swaps the L states; SR, no SOC), not a clean edge shift; irrelevant to the screen (SnTe VB 0.5 eV above Si, p-type). Queue 70 now on the Si GW convergence runs.
- 2026-12-13 00:20 UTC: HSE q-grid check (k6/q3 vs q6): dEv(InAs)-dEv(Si) = -0.141 / -0.157 -> converged to ~0.02 eV. Queue 70 now on SnTe GW. Si|InAs(110) superlattice code merged (PR 334); smoke test running, then queue 75 is activated (after 72, before 74).
- 2026-12-12 23:50 UTC: Ge HSE06 done: dEv -0.494 (gap 0.029 -> 0.660): Ge VB 0.40 above Si (PBE 0.58), still hole-trapping; screen rerun (Ge source DFT+HSE). Queue 70 continues with the k6/q3 checks.
- 2026-12-12 23:45 UTC: HSE06 done for Si (dEv -0.319) and InAs (dEv -0.476, gap 0.34): InAs hole drop +0.34, Ec(InAs)-Ev(Si) +0.08 -> pass 10 K (margin 0.03), fail 40 K. Experiment (Bjork APL 2010: VBO 130 meV; Brenneis ACS Nano 2015: ~0.02 eV) says InAs VB is only 0.02-0.13 below Si -> barrier 0.29-0.40, pass at both T; our IP route (Si(111)-H vs clean InAs(110), no interface dipole) likely ~0.2 eV pessimistic. Interface traps at the 11.6%-mismatched junction are the likely real problem for InAs. Next: Si|InAs(110) superlattice (qe_offset.py (110) mode). SrSn2As2 slab OOM-killed -> queue 74 (-nk 1, --mem-gb 9, no relax); freed 4.9 GB pwcond scratch (SiGe001 wfc).
- 2026-12-12 22:50 UTC: Sb2Te3 G0W0 done (queue 69): dEv -0.703 dEc -0.494, gap 0.039 -> 0.248. GW hole drop +0.07, Ec 0.14 above Ev(Si); still fails (p-type). All three tetradymite GW shifts now computed (BST interpolation uses Bi2Te3/Sb2Te3). Queue 70 HSE (Si, InAs, Ge) started 22:49.
- 2026-12-12 22:20 UTC: InAs(110) done (queue 67, accepted geometry): Ev_vac -4.816 (PBE+SOC), 0.18 eV below Si -> hole drop +0.18. backside_candidates now uses low-T gaps (EG_LOWT; InAs 0.417): inj +0.24 -> InAs passes 10 K and marginally 40 K (0.21). HSE (queue 70) expected to move InAs ~0.1 eV down rel. Si -> fail 40 K, pass 10 K. My earlier model-solid caution (InAs above Si) was wrong. Queue 67 now on SrSn2As2.
- 2026-12-12 21:40 UTC: HSE InAs convergence done (scratch): ecutfock 120 ok; ecut 60 converged to 0.01 eV (gap 0.750/0.757 at 60/80, dEv -0.680/-0.678, k4/q2); smearing (InAs, Ge) needed at 80 Ry, no effect at 60. Runners now fail on non-converged SCF (PRs 326-328). Production HSE (queue 70, k6/q6, 60/120) starts after the Sb2Te3 GW.
- 2026-12-12 21:20 UTC: User: "Also work in other geometries". qe_slab_ip --surface 001 (Si/Ge(001)-H 2x1 monohydride, dimer001_slab) and --label (variant keys, e.g. InAs_ideal); qe_vdw_interface --shift/--label (registry scan). Queue 72 (67 -> 72 -> 68): Si_001 relax, InAs_ideal SCF. Queue 73 (after 71): Bi2Se3 registry reg0/1/2 at relaxed gap, Ge_001, Sb2Te3 interface (moved from 71). Keep-alive watcher must now wait for "queue 73 finished".
- 2026-12-12 20:50 UTC: User: "Yes don't ask just go ahead with it, and keep thinking about other ways to improve the calculations and the project". Keep-alive watcher restarted (re-arm WITHOUT asking whenever it expires); container had been reclaimed after each check-in 00:49-20:19 UTC (no progress). InAs(110) partial relaxation accepted (queue 67 --no-relax on last positions). New dft/hybrid_edge_shift.py (HSE06 bulk dEv vs PBE; Si test dEv -0.32, gap 1.28 at k6/q6/40 Ry); queued first in queue 70 (Si, InAs, Ge k6/q6 + k6/q3 check); backside_candidates uses GW, else HSE. Yambo resumes from saved screening q-points (Sb2Te3 at q10/13).
- 2026-12-11 22:40 UTC: User OK on reverse-bias screen + (Bi,Sb)2Te3 alloys, plus "add useful things to the queue". Done: backside_candidates.py reverse-bias table (inj = Ec(X)-Ev(Si), native type, 10/40 K); VCA alloys via qe_slab_ip ensure_mat("BST<y>") (virtual_v2.x pseudo in pseudo_fr); --nql option. Queue 71 (after 68; in resume_all): BST 0.75/0.90/0.50/0.25 slabs, Bi2Se3 6QL, BST0.75 GW (after 70), Sb2Te3|Si interface --gap. Watcher now waits for queue 71. Next: when results land rerun backside_candidates, update README 3f/logbook.
- 2026-12-11 21:50 UTC: GW Bi2Te3 done: dEv -0.82, dEc -0.54; corrected hole drop +0.57, Ec 0.42 eV below Si Ev (broken gap). User asked about strong reverse bias: answered (README 3f): broken gap and p-type absorber become hole injectors; window 0 <= hole drop <= Eg - phi_min, n-type absorber; proposes (Bi,Sb)2Te3. Awaiting user OK to add the screen + (Bi,Sb)2Te3 band edges. Sb2Te3 GW running.
- 2026-12-11 17:50 UTC: GW Bi2Se3 done: dEv -0.91, dEc -0.54 (SR gap 0.18 -> 0.54). Larger than Si dEv -0.67, so GW-corrected hole drop Bi2Se3->Si = +1.29 eV (was +1.05 PBE). backside_candidates.py now uses dEv(X)-dEv(Si) when both exist (source DFT+GW). Bi2Te3 GW running; InAs (110) relaxing.
- 2026-12-11 15:55 UTC: queue 67 SnTe done (nonpolar (001)): Ev_vac -4.12, Ec -3.93 eV: VB 0.52 eV above Si (hole barrier), CB 0.41 below Si: straddling lineup, SnTe drops out. SnTe G0W0 added at the head of queue 70. InAs (nonpolar (110), relaxing) running.
- 2026-12-11 14:20 UTC: GW Si done (queue 69): dEv -0.67, dEc -0.10, QP gap 1.28 eV (grid). Ev_vac(Si) -4.63 -> ~-5.30 eV. Queue 70 (Si convergence: 300 bands/12 Ry, then k8; own results files in $DMT_WORK/interfaces/gw_conv) waits for 69. Bi2Se3 GW running.
- 2026-12-11 14:10 UTC (user: "start the GW correction for the bulk band edges"): NEW research/interfaces/dft/yambo_edge_shift.py (G0W0@PBE, PPA, BG terminator, RIM, scalar-rel.; QP shift dEv/dEc of the bulk edges -> Ev_vac(GW) = Ev_vac(PBE) + dEv) and queue 69 (Si validation first, then Bi2Se3, Bi2Te3, Sb2Te3; 2 ranks next to queue 67). Ge/InAs/SnTe refused: PBE gap closed/inverted, need an HSE start. Results -> research/interfaces/results/dft_gw_edges.json.
- 2026-12-11 13:20 UTC: queue 67 Bi2Te3 done: Ev_vac -5.05 eV, Ec -4.90 (exp gap); hole drop vs Si +0.42, Bi2Te3 Ec 0.27 eV below Si Ev (broken gap). CAVEAT recorded in README 3f: PBE puts the Si VBM ~0.4-0.5 eV too high (GW), chalcogenides less, so PBE hole drops are probably 0.2-0.4 eV too large; planned bulk G0W0/HSE correction to [Ev - Vbar] after queue 67. SnTe (nonpolar (001)) running.
- 2026-12-11 12:50 UTC: BUG FIXED in qe_slab_ip.py: primitive-cell Miller indices built a polar InAs(001) slab (not (110)) and would have built polar SnTe(111); now (1,1,2)/(1,1,0) in the primitive basis, with a stoichiometric-plane test. InAs/SnTe slabs rerun (InAs relaxes). Disk filled by InAs wfc (2.5 GB) at 12:34: disk_io now nowf. Queue 67 order now Bi2Te3, SnTe, InAs, SrSn2As2; queue 68 after.
- 2026-12-11 05:40 UTC: queue 67 Sb2Te3 done. Ev_vac = -4.67 eV (PBE+SOC), Ec = -4.46; Si and Sb2Te3 valence bands aligned within 0.03 eV (measured WF suggests true VBM ~0.2-0.3 eV deeper). InAs running.
- 2026-12-11 05:20 UTC: queue 67 Bi2Se3 done. Ev_vac = -5.68 eV (PBE+SOC), Ec = -5.38 (exp gap; EA 5.38 matches measured work function). vs Si: hole drop +1.05 eV, Bi2Se3 Ec 0.75 eV below Si Ev = broken-gap natural alignment (hole-accumulated Si back surface; degenerate n-Bi2Se3 interface). Explicit interface (queue 68) will give the dipole. Sb2Te3 running.
- 2026-12-11 04:50 UTC: queue 67 Ge done. Ev_vac(Ge(111)-H) = -4.058 eV (PBE+SOC); natural Ev(Ge)-Ev(Si) = 0.49 eV SR / 0.58 eV SOC, consistent with the literature ~0.5 eV (the 0.854 eV of queue 65 is Ge strained on Si, a different quantity). Ge ran SCF only (BFGS oscillated). Bi2Se3 running next. backside_candidates rerun (Ge now DFT-based).
- **2026-12-10 21:50 UTC — container keep-alive**: the container is reclaimed whenever no background task runs (it reset at 20:49, 21:19, 21:49 while idle and killed queue 67 each time). Keep the watcher running: `until tail -n1 ~/work/queue68.log | grep -q "queue 68 finished"; do bash scripts/queue/resume_all.sh; sleep 60; done` (run_in_background, 2 h; re-arm). Slab relaxations restart from their last positions (resume_positions).
- **2026-12-10 20:20 UTC — backside absorber on a thinned CCD (user: "add them to the pipeline and pause ZrTe work ... full DFT for them and ... interfacial dft")**: ZrTe5 queue 22 PAUSED (paused.txt; eta2 at 66/150 q, resumes from cache; watcher stopped). Pipeline: scripts/backside_candidates.py (deep-VB absorbers for p-channel: Sb2Te3 +0.42, Bi2Se3 +0.35, InAs/Bi2Te3/SnTe ~0-0.08 eV hole drop, EA rule), lowT.phi_min/fowler_yield (energy-filter mode, PtSi precedent; phi_min 0.72 eV at 135 K, 0.21 at 40 K), IR sub-gap test plan. DFT: PseudoDojo FR pseudos in $DMT_WORK/interfaces/pseudo_fr; queue 67 = qe_slab_ip.py absolute Ev vs vacuum (Si, Ge, Bi2Se3, Sb2Te3, InAs, SnTe, Bi2Te3, SrSn2As2); queue 68 = qe_vdw_interface.py explicit Si(111)-H|Bi2Se3 (1x1) and |Bi2Te3 (sqrt3/2x2, 78 at.), interface dipole D. When done: rerun backside_candidates.py (uses results/dft_ip.json), README 3f, logbook. README §3f.
- **2026-12-10 21:00 UTC — interfaces: hole route, temperature limit, tunnel junctions/oxides (user: "there must be some stack that allows hole transport ... tunneling junction")**: ifx/lowT.py + scripts/hole_route.py -> results/hole_route.{json,md}; README §3e. GeSn family added (a-Sn end member). (1) DECISIVE: dark current (absorber thermal generation x CCE, no interface can remove it) limits SrSn2As2 to T <~ 10.6 K (2 um, 1e-3 e/pix/day); intermediate layers need Eg >= absorber (Ge0.70Sn0.30 excluded; x<=0.25). At 10 K only grading transports. Open: does a Skipper CCD run at ~10 K? (ask CCD group). (2) Doping dipoles cannot remove a 0.6 eV abrupt offset (needs 2e7 V/cm). (3) Hole stack on Si(111): SrSn2As2/Ge0.75Sn0.25/grade/Ge/graded SiGe/Si, zero abrupt barriers; CCE 0.92 (field in absorber) but 0.17 if absorber screened (TDD 1e8 diffusion loss); 0.85 at 0.2 um absorber. No (001) hole route. (4) Bonded bulk-quality absorber through <=0.5 nm oxide: 0.75-0.86; >=1 nm blocks. Interband TJs cannot inject signal holes into the depleted CCD; use as absorber electron contact.
- **2026-12-10 19:30 UTC — interfaces: stack optimiser with charge losses (user: "start the stack optimization")**: ifx/optimize.py + scripts/optimize_stacks.py (MB relaxation -> misfit traps + threading dislocations, WKB spikes, per-interface grades only within alloy families, doping fields, interface dipoles <=0.2 eV; loss breakdown). Rule: first abrupt step out of the absorber <= ~0.08 eV. Si(001): no clean route (e only 0.63 with 2-nm spikes + max dipoles; h 0); Si(111) e: SrSn2As2/In0.6Ga0.4As/GaAs/GaAsP/Si 0.69 with no dipoles. Remaining ~30% = absorber threading dislocations (CCE 0.84 at 1e7 cm^-2). Most needed next: DFT offset SrSn2As2|X. Refined pwcond (queue 66, Gamma-bar): Si gap right, matching ~0.1-0.2 per channel. README §3c/3d.
- **2026-12-10 17:35 UTC — Si/Ge(001) ballistic T(E) DONE (pwcond, queue 65)**: pipeline works end to end in 15 min (3 irreducible k_par, 0.1 eV). T = 0.1-0.4 above E_F+0.1, 0 from E_F to -0.9 eV (Si lead has no states at the sampled k_par), Ge lead conducts almost everywhere (PBE closes the strained-Ge gap). Reading: pwcond gives the per-channel matching factor (0.1-0.4, not 1 as the 1D thermionic model assumes); edges come from DFT offset + measured gaps. README §3c. Refined 8x8 Gamma-centred run = queue 66 (new, in resume_all).
- **2026-12-10 17:20 UTC — Si/Ge pwcond running** (z=0 fix worked, SCF tr done): full 4x4 k_par x 61 E would take ~2 days serial, so qe_transmission.py now uses the 3 irreducible k_par of the square (001) zone (weights 1/4, 1/2, 1/4) and dE = 0.1 eV (31 energies, +-1.5 eV): ~5 h.
- **2026-12-10 14:50 UTC — Si/Ge pwcond transmission**: first try FAILED in pwcond init_cond ("1st Layer of a cell should be aligned with Z=0 plane": pwcond needs an atom exactly on z=0). qe_transmission.py now puts A plane 1 at z=0 and all lead boundaries on atomic planes (each lead = 4 planes = one bulk period); SCF tr rerunning in queue 65 (~1.5 h). Deleted own scratch tmp_tr/tmp_sl (disk was 1.4 GB free, now 7.3).
- **2026-12-10 13:25 UTC — Si/Ge(001) DFT band offset DONE (queue 65)**: dEv(Ge strained on Si - Si) = 0.854 eV PBE no-SOC (~0.93 with SOC estimate) vs literature ~0.74-0.84; dV 0.585 eV, flatness 4 meV; in research/interfaces/results/dft_offsets.json and README §3c. Relax threshold loosened to 5e-4 Ry/bohr after a disk-full crash at 09:07 (Yambo k4/k6/k8 wfc scratch deleted with user OK). pwcond transmission step now running.
- **2026-12-10 01:50 UTC — interfaces: Si(100) (user: "Should be 100 Si. Then we can try to calculate the transport across")**: stack search now fixes Si(001) and (001) cubic growth (--orientation); SrSn2As2(0001) on Si(100) needs a coincidence cell (54 atoms 8.1% / 201 atoms 3.4%); largest step 0.25 eV; graded stacks still 0.94-0.98 at 5 V. pwcond.x built from source; new dft/qe_transmission.py (T(E,k_par), leads cut from the superlattice, prefixt) queued after the Si/Ge offset in queue 65.
- **2026-12-09 23:10 UTC — NEW research/interfaces (user: build a pipeline for Si|X interfaces and buffer stacks SrSn2As2 -> Si, then multi-layer, then charge loss)**: tier-0 database (33 curated + 54 alloy compositions; MP key declined by the user, so seed only), EA-rule alignment, ZSL lattice matching, minimax stack search, 1D drift-diffusion + thermionic CCE model (9 tests pass). Result: SrSn2As2 (chi estimated 4.56 +- 0.54 eV) is type I inside the Si gap: ~0.5 eV climb for e and h, CCE 0 direct; abrupt staircases also 0 at 135 K; compositional grades (InGaAs/GaAs for e, GaInSb/SiGe for h) + >~5 V drive give CCE 0.97-0.99. Queue 65 (NEW): DFT VBO validation Si/Ge (001) with dft/qe_offset.py. NEXT: DFT offset Si(111)|SrSn2As2(0001) (build_interface.py: 77 atoms, 3.75% strain). See research/interfaces/README.md.
- **2026-12-09 — ZrTe5 (queue 22) main response DONE**: all 150 q-points; ~/work/dmchain/ZrTe5/newmat/response.npz (1.8 GB) written 2026-12-08 23:59 UTC. The 2η convergence pass (response_eta2_q) started 01:05 UTC 12-09; at ~40 min/q it needs ~4 days. Open decision for the user: keep or drop the 2η pass.
- **2026-12-06 — NEXT after resets**: follow research/ldm_models/AUDIT_PLAN.md: (0) phonon-aware Migdal (Berghaus et al. 2210.06490) as ldm/migdal_phonon.py, then (1) physics audit P1–P15, (2) code audit C1–C8.
- **2026-12-06 — LDM model research (research/ldm_models)**: Higgs portal (Migdal/nuclear), inelastic DM (exo/endo), SIMP/ELDER band, EDM, B−L/ALP absorption, fermionic absorption; CCDarkSens called unmodified via pass-through rate grids. Report: research/ldm_models/latex/ldm_report.pdf. Projected 1 kg-yr: exo iDM reaches fσe~1e-46–1e-43 at 10 keV; HP Migdal σn 9e-40 @100 MeV (≈2× of DAMIC-M after exposure scaling); 1 kg-yr covers SIMP band 3–40 MeV; fermionic absorption σe≤2e-48 (1–5 keV). Next: phonon-aware Migdal (Berghaus), iDM excited fraction, DAMIC-M data recast.
**2026-12-05 19:21 UTC: malloc_trim was not enough: q0029 was OOM-killed (13.9 GB anon) as the 2nd q of a fresh process (the 1st peaks ~11.7 GB). Now one q per process: spec run.q_per_process: 1 -> env DMT_Q_PER_PROCESS -> elf_at_q exits 75 after that many new q (all saved), dmchain relaunches without counting a retry. elf_at_q also keeps cached q as file paths until the end (15 MB per q no longer piles up beside chi0). Tested on Si (exit 75 twice, then all 3 q loaded). 30 of 300 q-passes cached; relaunched 19:21 UTC.**

**2026-12-05 18:20 UTC: ZrTe5 response OOM-killed again right after q0027 (12 q into one process: resident size creeps up because glibc keeps freed heap). elf_at_q now calls malloc_trim(0) after each q; dmchain no longer counts an OOM kill against the 7 retries when the process ran >30 min (progress was checkpointed). Relaunched 18:20 UTC; 28 of 300 q-passes cached.**

**2026-12-05 12:40 UTC: low-memory diagonal inverse (_diag_epsinv, PR #279) works: q0016 (stabilizer 2, previously OOM at 13.9 GB) and q0017 done, ~37-41 min each; response process peak ~11.7 GB (system 12.3 GB). Two ranks would need ~23 GB, so response stays on 1 rank. 18 of 300 q-passes cached; both passes finish ~Dec 11-12, eta pass alone ~Dec 8. Still waiting on the user: drop the 2 eta pass? allow the libxc --disable-fhc rebuild?**

**2026-12-05 10:30 UTC: ZrTe5 response time per q scales with the k-point groups of its little group: 150 groups ~11 min, 288 ~21 min, 512 ~38 min (1 rank). Of the 150 irreducible q (GPAW: 4 symmorphic ops + time reversal), 4 have stabilizer 8, 38 stabilizer 4, 108 stabilizer 2 -> ~82 h per broadening pass, ~165 h for eta + 2 eta; 16 passes done at 10:20 UTC -> finish ~Dec 12. Asked the user whether to drop the 2 eta pass (~Dec 8-9) or try the ScaLAPACK build.**

**2026-12-05 04:35 UTC: 1-rank response ~21 min per q-pass (300 passes -> ~4.3 days, finish ~Dec 9). It was OOM-killed right after EVERY q (the previous q's `inv`/chi0 still referenced while the next q allocated; peak 14.1 GB); each kill used a dmchain retry (7 max). elf_at_q now deletes the per-q objects and clears DielectricFunction._chi0cache after each q. The running process picks up the fix at its next (last) kill/retry. Speed-up options offered to the user: one broadening pass instead of two (halves), ScaLAPACK build with nblocks (all 4 cores), coarser frequency grid.**

**2026-12-05 03:41 UTC: ZrTe5 response GS CONVERGED (step 1 at cycle ~130, density 3e-4 met from cycle 87, eigenstates last) and SAVED (response_gs.gpw 2.0 GB + .json, reused on restart). Loss function then OOM: chi0_wGG 4.27 GB/rank (899 plane waves at 100 eV, ~330 frequencies) + 2 GB GS copy per rank; 4 and 2 ranks OOM; 1 rank peaks ~9.8 GB. Spec run.stage_cores.response = 1 (not hashed). Relaunched 03:40 UTC on 1 rank; 300 q-passes (150 q x eta, 2 eta), each checkpointed. Memory-saving options for later: ScaLAPACK build (~/opt/gpaw_sl) with nblocks to split chi0 over ranks; fewer frequencies.**

**2026-12-04 23:46 UTC: 82-band TB09 step 1 cycled between 10^-3.0 and 10^-3.85 for 40 cycles; TB09 density target now 3e-4. Queue 22 restarted. OPEN ITEM: rebuild libxc 5.2.3 with --disable-fhc (GPAW warns that without it MGGA SCF may not converge) -- probable root cause of all the TB09 limit cycles; would change TB09/r2SCAN results slightly, so re-validate Si/GaAs gaps after. Fixed-density and reload-with-more-bands routes for extra bands both failed (slow / parameters ignored); ScaLAPACK full diagonalization via ~/opt/gpaw_sl is the other memory-safe route.**

**2026-12-04 21:24 UTC: k-parallel GS was OOM-killed AGAIN in diagonalize_full_hamiltonian (each rank diagonalizes its own k concurrently: dense H+S+vectors ~5 GB/rank). ground_state no longer uses diagonalize_full_hamiltonian: the SCF carries nbands + buffer (ZrTe5: 82) and converges the first nbands (74) iteratively (valence count from a 1-k probe calculator). Si test: gap equal to 5e-5 eV, ELF peak to 4e-6. Queue 22 relaunched 21:24 UTC (k-parallel, ~1.1-1.6 min/cycle; step 1 ~44 cycles + step 2 ~40).**

**2026-12-04 18:24 UTC: ZrTe5 response GS converged (step 1: 44 cycles; step 2 at 0.01 eV fast) but was OOM-killed in diagonalize_full_hamiltonian (each of 4 ranks ran the whole GS redundantly via serial_comm: dense H of ~10^4 plane waves per k x 4). dmchain then retried from scratch. Fix (stages.run_response): GS parallel over k on world -> collective write -> make_mgga_gpw_readable -> every rank re-reads with serial_comm. Tested on Si TB09 with 2 ranks (gap 1.40 eV, ELF fine). Bonus: the SCF is now k-parallel (~4x faster per cycle). Queue 22 relaunched 18:24 UTC.**

**2026-12-04 13:50 UTC: step 1 (validate settings) also stalled: 10^-4.6 at cycle 38, back up to 10^-3.95 at cycle 47 (TB09 limit cycle). TB09 density target now 1e-4 (both steps). Queue 22 restarted 13:50 UTC.**

**2026-12-04 10:20 UTC: step 1 with Pulay beta 0.05 at 0.05 eV was slower than validate (10^-1.4 vs 10^-2.5 at cycle 25). Validate used GPAW's DEFAULT mixer (msr1) at 0.05 eV; TB09 step 1 now copies that exactly. Queue 22 restarted 10:20 UTC (~48 cycles x 4.5 min = ~3.6 h, then step 2 at 0.01 eV).**

**2026-12-04 08:24 UTC: the gentle mixer did not help either (density error stuck at 10^-2.3 for 30 cycles). Cause: 0.01 eV smearing (validate used 0.05) -> occupations flip near E_F and the TB09 c parameter moves the whole potential. ground_state now does TB09 in two steps: converge at 0.05 eV, then continue from that density at 0.01 eV (maxiter 60; falls back to 0.05 eV with a printed warning). Si test: step 2 takes 3 cycles. Queue 22 restarted 08:24 UTC; expect step 1 ~48 cycles x 4.3 min = ~3.5 h.**

**2026-12-04 05:07 UTC: ZrTe5 response ground state (TB09, 8^3, default mixer) stalled: density error 10^-4.45 at cycle 39 then back to 10^-3.9 by cycle 49 (~4 min/cycle). Validate (same grid, mixer beta 0.05) had converged steadily. gpaw_elf.ground_state now uses the gentle mixer from the first attempt for TB09; queue 22 restarted on it at 05:07 UTC (expect ~50 cycles, ~3.5 h; then response_gs.gpw is saved and the response passes start). Tests need `source scripts/env.sh` (PYTHONPATH) first.**

**2026-12-03 13:42 UTC: ZrTe5 (queue 22) validate DONE:** SOC gaps at Gamma (direct) PBE 80 meV, r2SCAN 100 meV, TB09 41 meV (8^3 SCF
grid; edges Te-p 75-77% + Zr-d 13-14%). assess: spec sets the 25 meV gap target explicitly -> no GW. response stage running (14:19 UTC).
Container resets came hourly while no keep-alive watcher ran (03:20-10:19 UTC): always keep one armed while a queue runs.

**2026-12-03 07:53 UTC: QUEUE 64 FINISHED.** Si absorption at 24^3 k and q: EPW/measured median 0.58 (135 K; 0.60 at 16^3) and 0.53
(300 K; 0.54). 1.6-2.4 eV moves 6-10%, the edge (1.25-1.4 eV) +30%; 135/300 K ratio 0.45/0.50/0.57 vs measured 0.41/0.48/0.53. The ~0.55
scale is physics (likely missing electron-hole attraction), not sampling. A1 done to the level we can reach with lindabs. Queue 22 (ZrTe5)
un-paused and relaunched 07:52 UTC. Next DFT items: first-principles near-threshold impact-ionization rate; 16^3 q check of EPW phonon
rates; finite-q DM extension / phonon_assisted chain stage; other materials.

**2026-12-02 18:20 UTC: A1 Si 135 K DONE (queue 62, EPW lindabs, 16^3 k and q, PBE scissored to 1.164 eV):** eps2 follows the measured
(Rajkanan) indirect absorption over 4 decades from the gap to the direct edge; EPW/measured median 0.60, range 0.34-1.13 over Eg+0.05..2.5 eV
(minimum ~0.4 at 1.4 eV, where the 16^3 grid shows sampling wiggles; 1.06 at 1.25 eV, 0.6-0.7 at 1.8-2.45 eV). Fails the strict x1.5 band
at 1.35-1.7 eV, passes x2 almost everywhere (vs RPA-DFT x40-140 too low there). Suspects for the ~0.6: k/q sampling (wiggles), no
electron-hole attraction (excitonic enhancement near indirect edges is not in lindabs), PBE matrix elements. 300 K running (done ~20:45 UTC);
then a 24^3 convergence run. data/benchmarks/si_epw_absorption.json, latex/figures/V_si_epw_absorption.png.

**2026-12-02 15:30 UTC (user: "pause ZrTe5 and start the yield work now"):** queue 22 PAUSED (paused.txt; validate pbe/r2scan
checkpointed, tb09 restarts). QUEUE 63 (run_queue63.sh -> dft/Si_epw/run_si_epw_hot.sh): Si hot-carrier e-ph rates from DFPT+EPW
(reuses queue-62 DFPT; nscf 40 bands; 18 Wannier s,p,d; mode-resolved Im Sigma at 1 K and 163 K on 1500 random k, 16^3 q) -> next:
converter to CascadeELF(phonon_rates=) (dmtargets.eph) and Si test with nothing fitted (eps 3.73, Fano, Lewis p2). Converter DONE
(20:40 UTC: dmtargets.eph.epw_energy_tables + test; branch-mean hw from matdyn in $DMT_WORK/epw/Si_hot/matdyn = 17/20/37/53/59/60 meV;
EPW energies are relative to fermi_energy). 21:13 UTC: epw2 restarted with 8^3 fine q on 4 cores (16^3 on 2 cores was ~80 h); ETA ~02:30 UTC. Queue 62 FINISHED: 300 K EPW/measured median 0.54; 135/300 K ratio EPW 0.48/0.54/0.58 vs measured 0.41/0.48/0.53 at 1.4/1.6/2.0 eV (temperature dependence right, overall scale ~0.55). Next for A1: 24^3 k/q convergence run. CASCADE WITH EPW RATES DONE (00:05 UTC 12-03; eph_si_epw.json): rates 0.52 (e) / 0.48 (h) of the D model; eps 3.54 (meas 3.73), Fano 0.154, p2 2-3x Lewis near threshold -> D was compensating too-strong near-threshold impact ionization; next: first-principles II rate near 2Eg, 16^3 q check. QUEUE 64 (user 22:30/22:45 UTC): waits for queue 63 -> eph_si.py eval_epw -> Si absorption 24^3 k,q at 135 K then 300 K on 4 cores (~12 h each; QCHUNKS=16 q chunks since 01:11 UTC 12-03, because a container reset killed the single run: EPW lindabs has no restart; chunk sum verified = full run to 1e-13) -> un-pauses queue 22 (ZrTe5). When epw2.done: `python src/analysis/eph_si.py eval_epw` -> eph_si_epw.json. Earlier diagnosis
(yield_si_diag.json): the Lewis p2 deficit is fixed by weaker hole ionization -> hole-phonon physics is the suspect.
B1: new opt-in ionization.first_pair {enabled, nk, n_cond} -> per-mediator tables ionization_table_dm_{light,heavy}.csv (QSplit on
the material's full-grid bands), card variants cascade_mc_dm_<med> tagged by mediator, limits use them for that mediator. Smoke PASSED
(specs/Si_firstpair_smoke.yaml, coarse, 200 events): eps 3.82 (JDOS) / 3.84 (light) / 3.81 (heavy) eV; P(n>=2) at 4.5/5.5/6.5 eV =
0.15/0.38/0.73 (JDOS), 0.12/0.28/0.77 (light), 0.17/0.35/0.73 (heavy): the light-mediator first pair delays the 2nd electron by ~0.1 P
at 5.5 eV (noise ~0.03). Production numbers need n_events >= 1000 and nk 16. resume_all: queue-running
check anchored (a shell whose command line mentioned a queue script blocked its launch).

**2026-12-02 ~15:30 UTC (user: "write a full latex example of how things go from DFT to rate calculation and ionization in silicon and another novel material ... pedagogical ... full math ... a lot of good visuals"):** latex/dft_to_rates_walkthrough.tex (15 pp, standalone) + figures latex/figures/W_*.png from src/analysis/fig_walkthrough.py (real pipeline outputs: Si darkelf_recipe package + p100K yield; SrCd2Sb2 tb09_k886_r2z_ecut100 package + its own cascade table; limits from CCDarkSens scans). Numbers in data/benchmarks/walkthrough_numbers.json.

**2026-12-02 14:40 UTC (user: "go ahead with the near gap work in that order"):** e-ph backend switched to QE DFPT + EPW for the
near-gap work: the GPAW finite-displacement LCAO acoustic g violates the sum rule structurally (no clean fix at finite q; the old
~/work/eph/Si data were also lost in a reset), while DFPT g obey it and EPW has phonon-assisted absorption built in (lindabs, Noffsinger
2012). EPW built from the QE 7.3.1 tree (make epw; Wannier90 3.1.0 source copied into external/wannier90; now in scripts/setup_env.sh
dft). QE's ZG special-displacement tools (ZG.x) were built too (route A2). QUEUE 62 (run_queue62.sh -> dft/Si_epw/run_si_epw.sh,
resumable): Si PBE SG15-ONCV, DFPT 4^3 q, Wannier sp3 8^3 k, EPW lindabs at 135/300 K scissored to the measured gap (16^3 fine k/q).
Then: python src/analysis/si_epw_absorption_check.py (vs Rajkanan alpha(E,T); pass x1.5 over Eg..2.5 eV) = validation A1.
B2 (acoustic ASR of the GPAW g) is superseded by using DFPT/EPW couplings for B3 as well (EPW scattering rates).

**2026-12-02 ~14:30 UTC (user: "start on 1 [automated escalation incl. GW] and start thinking about 3 [near-gap first principles, validate, insert into chain]"):**
- NEW dmchain stages `assess` and `gw` (after validate; enabled by the new_material profile). assess = src/dmchain/assess.py (pure rules,
  calibrated on data/benchmarks/bench_*: flags small_gap < 0.3 eV, spread > x3, sign_disagree, gapless, no_trusted_functional, band-edge
  character swap 'ordering'; trusted -> mean(TB09, HSE06) +- max(0.05 eV, 10 %); Si/GaAs/Ge/GaSb pass with expt inside the uncertainty,
  InAs/InSb/PbTe/SnTe/Bi2Se3 all go to GW; ZrTe5 blind -> GW). gw = G0W0@PBE (PPA) at the grid k nearest the validate edges + SOC on the
  corrected bands; gap = validate PBE+SOC edge gap + (GW - PBE). response gap 'auto' uses assess.json. Runner: assess/gw are SOFT
  (downstream reruns only if the gap target changes). validate now stores k_vbm/k_cbm and band-edge characters (dftkit edge_character).
  Tests: src/tests/test_assess.py. Smoke PASSED: specs/Si_gw_smoke.yaml (validate pbe 0.61 -> assess no_trusted_functional -> gw
  3^3/50 eV 1.02 eV (expt 1.17) -> runner marks downstream stale). GW uses stock gpaw_data setups (generated setups lack EXX X_p).
- PLAN for 3: docs/theory/near_gap_plan_2026-12-02.md (literature check: Nielsen-Fischetti 2610.16949 = pair energy only; QCDark2
  2603.12326 phenomenological yield; no published first-principles phonon-assisted DM-electron scattering found yet). Order: B2 acoustic
  sum-rule fix of eph g -> A1 phonon-assisted eps2 for Si at q->0 vs measured absorption -> finite q + ZG-supercell cross-check -> Ge
  -> chain stage `phonon_assisted` (auto on indirect gaps) + ionization.phonons first_principles + first_pair auto.

**2026-12-02 13:45 UTC (user): ZrTe5 response scissor = measured ~25 meV (spec response.gap_target_eV: 0.025; was r2SCAN 100 meV). Validate so far: SOC gap at Gamma PBE 80 meV, r2SCAN 100 meV, TB09 running. User priority: limits for NEW materials must not need experimental input -> keep the DFT-only (blind) gap path and test how much the limits move between blind and measured gaps (ZrTe5 blind rerun at the r2SCAN/TB09 gap is a candidate follow-up).**

**2026-12-02 07:35 UTC: dmchain validate now checkpoints per functional (validate_<xc>_gap.json; reuses a matching validate_<xc>.gpw via stages._reusable_gpw). Without it the stage (PBE SCF+bands ~4 h, r2SCAN ~3 h, TB09) restarted from zero at every ~5 h container reset and could never finish for ZrTe5. Queue 22 restarted on the new code at 07:33 (reused the PBE gpw). PBE and r2SCAN: no gap on the 8^3 SCF grid (semimetal in DFT, as expected for ZrTe5).**

**ZrTe5 (queue 22) 2026-12-02 01:20 UTC: relax DONE 00:22 UTC (r2SCAN-D4, internal positions only ('z' mode, experimental cell a=b=7.504 A primitive / c=13.676 A, gamma 149.2), Cmcm kept, fmax 0.015 eV/A, residual stress -0.92/-0.92/-0.49 GPa; converged at ecut 500 eV, k 11x11x3). Now: validate stage (PBE scf + bands, ~4 min/SCF iter, 2 ranks). Then ELF/rates. Workspace $DMT_WORK/dmchain/ZrTe5/newmat.**

**GPAW F8 DONE 2026-12-01 20:33 UTC (K8 full frequency, 19 h): d = -0.209 eV (PPA -0.194; PPA error -0.050/-0.022/-0.015 at K4/6/8); GW+SOC 39.4 meV NORMAL. FF d: -0.120/-0.172/-0.209; 1/K fit -0.29 (3 pt) / -0.32 (K6-8). Yambo K8 + same PPA shift -> -0.138, still short of critical -0.16: codes still disagree (q->0 of Sigma_c, not frequency). Verdict: leans normal, not settled. Written up (logbook 2026-12-01, full_report_z2, dft_summary). Queue 51 finished. NEXT: ZrTe5 (queue 22) unpaused; then ZrTe5 vs experiment/Hochberg 2018; phonon-assisted near-gap correction for candidates.**

**GPAW F6 DONE 2026-12-01 01:40 UTC (K6 full frequency): d = -0.172 eV (PPA -0.150; PPA error -0.022, was -0.050 at K4); GW+SOC 6.8 meV NORMAL. Logbook entry added. F8 (K8 FF) running (queue 51). Container restarted ~01:45 UTC; ~/work survived.**

**TWO-CODE GW COMPARISON DONE (2026-11-30 ~22:20 UTC), written up (logbook 2026-11-30, full_report_z2, dft_summary; latex/main.tex
compiles again: logbook macros \SSA, \rscan, ... added to preamble.tex as \providecommand). d = dqp(CB)-dqp(VB) at Gamma (eV),
PPA: GPAW -0.070/-0.150/-0.194 (K4/6/8); Yambo nb100 -0.073/-0.100/-0.123 (K8 = 80 Ry EXX/VXC caps + K4-pair per-band correction,
checked on K6 to 0.5 meV). GW+SOC Gamma gap: GPAW 89 inv/14 inv/26 NORMAL; Yambo 45 inv (nb300)/46 inv/29 INVERTED. Critical d
~ -0.16. Decomposition: codes agree at K4 in Sx-Vxc and Sc to <=10 meV; exchange stays within 0.07 eV with K; correlation separates
(K8: GPAW -0.20, Yambo -0.04) -> the q->0 integration of W in Sigma_c. 1/K fits: GPAW -0.31, Yambo -0.17 (= critical). Verdict:
leans normal at G0W0, within ~0.1 eV of the critical point; not settled. RIM-W tried: 2D-only in Yambo 5.2.4. NEXT: queue 51
(GPAW F6/F8 full frequency) unpaused; then ZrTe5 (queue 22).**

**YAMBO K8 SIGMA (2026-11-30 21:20 UTC): all 65 screening q done (ndb.pp in ~/work/yambo/k8/gw_nb100_fft80), but Sigma OOMs at any
rank count: the HF_and_locXC step loads 65 k x 38 bands in a FFT box set by VXCRLvcs (default all 57815 G). yambo_gw.py now has
EXXG / VXCG (EXXRLvcs / VXCRLvcs caps, Ry; copies only ndb.pp/dipoles/RIM from the base job). K4 tests (alone, recomputed):
baseline d(CB-VB) -0.0734; EXXG=80 -0.074 (peak 4.7 GB, no memory gain); EXXG=VXCG=80 -0.061 (peak 2.2 GB, +13 meV shift).
(An earlier 'validation' reused ndb.HF_and_locXC and was invalid; deleted.) QUEUE 61: K6 and K8 with both caps. NEXT: per-band
correction dqp_full - dqp_capped from the K4 pair, check it reproduces uncapped K6 (-0.100) within ~2 meV, apply to K8, then SOC
(gw_run.py YAMBO_JSON on a corrected json, gs_k8_e100.gpw), then the two-code comparison; then unpause 51.
Queue-loop lesson: a queue that fails without 'finished' is relaunched every minute by the watcher -> repeated OOM; queues 60/61
pause themselves on failure.**

**USER 2026-11-30 ~4:15 PM EST: "stop working on PCC stuff here, only focus on the DFT stuff". Queue 56 (1.5 um dead-stack rerun)
PAUSED in paused.txt and its jobs killed; the fresh-install/CCDarkSens smoke test stopped. Do NOT resume PCC/CCDarkSens/background
work in this session (the open PCC items below stay as notes only). DFT focus: QUEUE 59 = Yambo K8 nb100 self-energy on 3 ranks
(4 ranks OOM-killed at the Sigma start even alone; all 65 screening q are in ndb.pp) -> SOC verdict -> two-code GW comparison
write-up; then queue 51 (GPAW F6/F8 full frequency); then ZrTe5 (queue 22).**

**PORTABLE INSTALL (2026-11-30, user: 'install and run this PCC code and all of this repo on another machine, nothing hard coded,
incl. CCDarkSens, note on how to install'): INSTALL.md; scripts/install.sh (components python/ccdarksens/dft/gw/latex),
scripts/env.sh + src/dmtargets/paths.py (DMT_REPO/WORK/OPT, QE_BIN, YAMBO_BIN, CCD, ROOTPY, GPAW_SETUP_PATH, GPAW_SL_SITE,
DMT_MPIRUN, ...; local_env.sh overrides), scripts/check_install.py (doctor), scripts/smoke_test.sh (core/pcc/ccdarksens/dft/gw; the
ccdarksens check must reproduce the committed Si limits to 5 %), pyproject.toml + requirements{,-dft,-tested}.txt. 71 Python files:
os.path.expanduser -> dmt_expand (maps ~/work, ~/opt onto DMT_WORK/DMT_OPT); /home/user and /root defaults removed; mpirun flags
via DMT_MPIRUN; 80 shell scripts source env.sh. pcc_track_mc/pcc_bi210_mc: DMT_PCC_OUT. SMOKE TEST core+pcc PASSED here (44 tests).
INCIDENT: running that smoke test next to Yambo K8 OOM-killed Yambo at q48/65 (17:49 UTC). QUEUE 57 restarted it alone (it resumed
at q48 from the ndb.pp fragments; 51 and 56 paused), then runs smoke core+pcc+ccdarksens and unpauses 56/51. QUEUE 58 (after 57):
fresh clone + install from nothing (empty DMT_OPT/DMT_WORK, new micromamba/ROOT/CCDarkSens) + smoke tests ->
$DMT_WORK/fresh_install_logs/ (PASSED marker); pauses 51 meanwhile. LESSON: nothing > ~0.5 GB next to Yambo K8.**

**DEAD STACK 1.5 um (2026-11-30, user approved): the ToF-SIMS backside profile (docs/ccd_discovery_summary-2/figures/tofsims_back.png) puts the poly/Si interface at ~1.4-1.6 um (two oxides at ~0.18-0.32 and ~0.45-0.65 um, probable nitride ~0.65-0.9, gettering poly 0.9-1.45 at P 3-3.5e20, small interfacial-oxide bump ~1.4-1.6; P tail e-fold ~0.45 um). The 3.3 um used since 11-26 (HANDOFF 'H0-H3' entry) is probably where P falls to ~1e19, i.e. it double counts the doped crystal that the H0-H4 profiles already treat. QUEUE 56 (waits for queue 55) reruns outer-oxide 210Pb tracks + 210Bi + scans at T_DEAD_UM=1.5 for h4 and pdiff -> outputs *_outer_{h4,pdiff}_dead1.5*. Then: new outer rows in best_estimate (1.5 central, 0.9/3.3 bounds), explainer Sec. 4.5 + 'Best estimate', si_detector_model, lee_candidate_budget; Perez Cobo curve shift (fig_explainer sec. 5, z' = depth - 1.5) and the Fe-55 smearing scripts that say 3.3. Caveats to state: SIMS depth axis is Si-calibrated (oxide/nitride +-30 %), interface +-0.1-0.2 um; first ~150 nm has low Cs2Si+ (maybe not poly).**

**GPAW P8 DONE 2026-11-30 08:38 UTC (K8/100 eV PPA, EXX_JSON at K8 from exx_kconv_e300_nb28): dqp24-dqp23 = -0.194 eV, G0W0+SOC gap 25.5 meV NORMAL (PBE+SOC 155.5 inverted; scalar PBE gap 0.113). GPAW 100-eV series K4/K6/K8: -0.070/-0.150/-0.194 (steps -0.080, -0.044: converging; a 1/K fit gives d(inf) ~ -0.31 eV, beyond the ~-0.16 critical value). sigma_c d +0.33 and exx d -0.38 between K6 and K8 (cancel). Yambo nb100 series (queue 55): K4 -0.073 (vs -0.086 at 200, -0.093 at 300 bands); K6 running, K8 next; then F6/F8 GPAW. FINAL WRITE-UP when Yambo K8 lands.**

**2026-11-29 16:30 UTC: FFTGvecs=80 Ry validated at K4 (-0.086 eV, identical to default FFT) but does NOT fix K8 memory (OOM again, 3.55 GB/rank while loading WFs: valence replicated per rank, ~0.7 MB/state). GPAW P8 (K8/100 PPA) started 15:35 (queue 51, ~9 h). NEW QUEUE 55: after P8, pauses 51 and runs a consistent 100-band Yambo series K4, K6, K8 (FFTG=80, 4 ranks), then unpauses 51 (F6, F8). Band effects measured: K4 300->200: +0.007 eV; 200->100 from the K4 pair.**

**Yambo K4 200 bands (14:56 UTC): -0.086 eV vs -0.093 with 300 bands -> band count changes the differential by 0.007 eV. Queue 54 (FFTG=80: K4, K8) running.**

**YAMBO K6 DONE 2026-11-29 14:18 UTC (200 bands, 4 ranks, 5 h): dqp(CB)-dqp(VB) = -0.111 eV (K4/300 bands: -0.093); GPAW at the same grids (100 eV): -0.070 (K4), -0.150 (K6). SOC verdict with Yambo corrections (gw_run.py YAMBO_JSON mode: Yambo dqp on the GPAW scalar bands, same SOC step; runs/yambo/soc_yambo_k*.json): K4 45.1 meV INVERTED, K6 35.3 meV INVERTED. Yambo's k-trend is ~4x smaller than GPAW's (RIM). Next: Yambo K4 200 bands (band check), K4/K8 with FFTG=80 (queue 54), then GPAW P8/F6/F8 (queue 51).**

**2026-11-29 09:45 UTC: Yambo on 4 ranks (GPAW paused): K6 200 bands = 2.4 GB/rank, ~1.5 min for q1. K8 OOM even at 4 ranks (65 k: each rank holds all valence + 1/4 of conduction states, real-space on the full 57815-G FFT box -> ~18 GB). yambo_gw.py: FFTG env (FFTGvecs, Ry), refuses K>=8 without it; results yambo_k{K}_nb{NBND}[_fft{FFTG}].json. NEW QUEUE 54: after queue 52 (K6, K4 at 200 bands default FFT) runs K4 and K8 with FFTG=80 Ry (K4 pair = FFT validation). Queue 53 waits for 52 and 54, then unpauses 51 (GPAW P8, F6, F8).**

**GPAW P6 DONE 2026-11-29 07:51 UTC (K6/100 eV PPA, no extrapolation, EXX_JSON): dqp24-dqp23 = -0.150 eV, G0W0+SOC gap 14.4 meV INVERTED. Stage B (K6/150 eV extrapolated) gave -0.199, 36 meV NORMAL -> the cutoff/extrapolation DOES shift the differential by ~-0.05 eV (sigma_c d: -0.519 at 100 eV vs -0.585 extrapolated); the earlier statement 'cutoff not the cause' was based only on three nearby cutoffs and is too strong; fix it in the logbook/report write-up. Critical differential at K6 ~ -0.16 eV. YAMBO MEMORY: K6 with 300 bands = 8.7 GB per rank (wave functions replicated under G-distribution; 2 ranks OOM). yambo_gw.py now: NBND=200 default, band-distributed roles (X_and_IO c, DIP c, SE b), job/outputs named gw_nb{NBND}, results yambo_k{K}_nb{NBND}.json (K4 300-band result renamed yambo_k4_nb300.json). Queue 52 order 8 6 4; queue 53 waits for all three, then unpauses 51 (P8, F6, F8).**

**2026-11-29 07:25 UTC CORRECTION: the restarts at 05:26/06:19/07:19 were idle reclaims, not OOM: no keep-alive background task was running after the 05:26 restart (the watcher died with it), so the container was reclaimed whenever the session went idle and GPAW P6 kept restarting q 26. ALWAYS keep a keep-alive watcher (run_in_background, 2 h) armed while queues run; re-arm after every restart/expiry. (The 6:19 Yambo K6 signal-9 may still have been memory; queue 53's sequencing is kept as a safety margin.)**

**2026-11-29 06:25 UTC: two container restarts (05:26, 06:19) = OOM when Yambo GW (2 ranks) ran next to GPAW GW (4 ranks); Yambo K6 killed (signal 9). NEW QUEUE 53 (run_queue53.sh, relaunched by resume_all) sequences them: waits for GPAW P6 (27/32 q), pauses 51, unpauses 52 so Yambo K8 then K6 run alone, then unpauses 51 (P8, F6, F8). paused.txt holds 22 (ZrTe5), 52 (until P6 done).**

**YAMBO K4 DONE 2026-11-29 04:59 UTC (serial run): QE scalar PBE Gamma gap 0.099 eV (GPAW 0.107); G0W0 PPA+RIM dqp(CB)-dqp(VB) = -0.093 eV (GPAW K4/100 PPA: -0.070) -> scalar QP gap +0.006 eV. Codes agree to 0.02 eV at K4. Yambo build with parallel HDF5 crashed writing ndb.dipoles (system NetCDF is serial) -> ~/opt/yambo_src/yambo-5.2.4-sio (--enable-hdf5-par-io=no) used from now on. Queue 52 now on K8; K6 dir cleaned (stale 300 K setup) and reruns after K8 (background job). GPAW P6 22/32 q at 04:20.**

**USER 2026-11-29 ~8 PM EST: 'do both of these and compare' = (1) GPAW with ScaLAPACK for K8 GW, (2) QE+Yambo GW. Status 01:25 UTC: (1) ~/opt/gpaw_sl built (BLACS ok; use PYTHONPATH=~/opt/gpaw_sl/site); gw_run.py takes EXX_JSON (exx/vxc at Gamma from exx_kconv*.json; validated: reproduces stage A to 0.1 meV) and NBLOCKS=1 for distributed FF. QUEUE 51: P6 (K6/100 PPA), P8, F6, F8 (FF). (2) Yambo 5.2.4 building (~/opt/yambo_src/yambo-5.2.4; IOTK hand-built from the QE 6.6 archive; Ydriver from git); driver dft/SrSn2As2/yambo_gw.py (QE scalar PBE, 60 Ry, 300 bands + BG terminator, PPA, RIM, 8 Ry response; K env) -> queue 52 once built. setup_env.sh has the recipes. ZrTe5 (queue 22) PAUSED for the duration (paused.txt; resumes from traj).**

**EXX K-CONVERGENCE DONE 2026-11-29 00:29 UTC: d(exx-vxc) band24-23 = +0.801 / +0.329 / -0.052 eV at K4/6/8 (K8 runs alone in ~1 min, needs the whole 16 GB). NOT converged (~0.4 eV per step). GW VERDICT (written up: logbook, full_report_z2, dft_summary): G0W0@PBE does not settle the SrSn2As2 Gamma ordering; every improvement (K4->K6 -0.13 eV, PPA->FF -0.05 eV) moves towards NORMAL; at K6 the bands are crossed; G0W0 beyond K6 does not fit (no ScaLAPACK). Treat as at the critical point; reach quoted for both orderings. GW work stops here unless the user wants more (options: build GPAW with ScaLAPACK for K8 GW, or QE+Yambo). ZrTe5 (queue 22) resumed 00:29 from its traj.**

**2026-11-29 00:35 UTC: EXX K=8 OOM a third time (300 eV/28 bands: 6.2 GB/rank, memory does not shrink with cutoff or bands). K4/K6 at 300 eV: +0.801/+0.329 eV. Queue 22 (ZrTe5) STOPPED + PAUSED so queue 50 runs K8 alone (relax resumes from relax_r2scan-d4_z.traj, step 1). A background job unpauses 22 when queue 50 finishes; IF THE CONTAINER RESET, delete the 22 line in scripts/queue/paused.txt by hand once queue 50 is finished.**

**GW C4 DONE 2026-11-28 23:50 UTC (6:50 PM EST): K4/100 full frequency, G0W0+SOC gap 39.7 meV INVERTED (PPA at same settings: 88.8). Differential dqp24-dqp23 -0.120 (FF) vs -0.070 (PPA): the PPA errs 0.05 eV TOWARDS inversion, so stage B (PPA, -0.199, normal) corrected -> ~-0.25 eV, further normal. Written up (logbook, full_report_z2, dft_summary). Queue 20 finished. QUEUE 50 relaunched 00:25 UTC: EXX K=4,6,8 at 300 eV / 28 bands (exx_kconv_e300_nb28.json), running alongside ZrTe5 (relax: ~50 min per BFGS step, step 1 fmax 0.23 at 00:04 UTC). When K8 lands: if d(exx-vxc) keeps falling (0.80 -> 0.33 -> ?), stage B's normal verdict strengthens; write the GW verdict section.**

**2026-11-28 20:51 UTC container reset (~/work survived). Queue 20 resumed C4 from 4 cached q-points (of 13; ~30 min each on 1 rank -> done ~02:00 UTC); its EXX K=8 step is disabled (queue 50 does it alone, last). Queue 22 no longer waits for queue 20 (C4 + ZrTe5 fit in memory); the ZrTe5 relax restarted from scratch at 20:56.**

**2026-11-28 20:00 UTC: exx_kconv 400 eV/30 bands: K4 +0.795, K6 +0.326 eV (cutoff/bands change it by 0.002) -> exx_kconv_e400_nb30.json; K8 OOM again (6.0 GB/rank, does not shrink with bands/cutoff). NEW QUEUE 50 (resume_all loop now to 50): waits for queues 20 (C4, 1 rank, started 19:34) and 22 (ZrTe5), then runs K8 alone.**

**2026-11-28 19:20 UTC: exx_kconv (500 eV, 40 bands) gave d(exx-vxc) band24-23 = +0.797 (K4), +0.328 eV (K6), reproducing the values inferred from GW A/B (runs/gw/exx_kconv.json); K8 OOM (5.9 GB/rank). C4 OOM on 2 ranks (6.4 GB/rank). Relaunched queue 20: exx_kconv at 400 eV / 30 bands, K=4,6,8 (exx_kconv_e400_nb30.json), then C4 on 1 rank. NB: resume_all's pgrep matches any shell whose command line contains 'run_queueNN.sh' -> run resume_all in a separate command from edits that mention the script.**

**GW STAGE B DONE 2026-11-28 18:23 UTC (1:23 PM EST): G0W0+SOC (K6, 150 eV extrapolated, PPA) Gamma gap 36.0 meV with As-p VB/CB 0.67/0.02 -> NORMAL ordering (PBE+SOC same grid 149.6 meV inverted). The GW correction of scalar band 24 relative to band 23 is -0.20 eV (stage A: -0.07), more than the 0.107 eV scalar gap. NOT k-CONVERGED: d sigma_c -0.89 (A) -> -0.59 (B) eV (identical at all 3 extrapolation cutoffs, so not the extrapolation), d(exx-vxc) +0.80 -> +0.33 eV (inferred from qp, Z, sigma, vxc). Verdict: SrSn2As2 is at the critical point within GW; GW does not confirm the TI. Written up (logbook, full_report_z2, dft_summary). NEXT (queue 20, relaunched 18:30): exx_kconv.py (EXX - vxc differential at Gamma on K=4,6,8,10 -> runs/gw/exx_kconv.json), then C4 (K4/100 full frequency, 2 ranks; 4 ranks OOM: 808 freqs, RSS 3.6 GB/rank) vs A = PPA error. If the exchange piece converges by K8, consider a K8 PPA G0W0 without extrapolation (cutoff does not change the differential). Queue 22 ZrTe5 relaunched 18:25 (unpaused).**

**2026-11-28 18:20 UTC (1:20 PM EST): GW STAGE B computed all 32 q-points (cached) but was OOM-KILLED at 17:48 UTC right after the last one (per-rank RSS grew to ~3.5 GB over the q loop). Relaunched 18:21: it reads all q-points from the cache, so only the final assembly + SOC is left. STAGE C (K6/150 full frequency) CRASHED: nblocksmax needs BLACS for the WgG->wGG redistribution and this GPAW build has none; undistributed it would need ~3 GB/rank for chi0_wGG. Replaced by stage C4 = full frequency at stage-A settings (K4/100, no extrapolation), compared with A (PPA) to measure the plasmon-pole error (gw_run.py: nblocksmax only for PPA). ZrTe5 chain (queue 22) started 17:55 UTC (relax, 2 ranks, ~2.3 GB) but was STOPPED + PAUSED at 18:24 (paused.txt) because the B rerun peaks at ~13.8 GB while loading wavefunctions (total hit 15.9/16 GB). A background job unpauses 22 when queue 20 finishes; IF THE CONTAINER RESET, remove the 22 line from scripts/queue/paused.txt by hand once queue 20 is finished.**

**2026-11-28 02:30 UTC checks:** (i) QUEUE 22 ZrTe5 FAILED at relax: `dftd4` not installed (added to setup_env.sh, pip-installed); queue 22 now waits for queue 20 (GW) to finish so they don't share memory. (ii) QUEUE 25 DONE but the round-7 fit's momentum-conserving variants (B, C) were unphysical (p2 falling with E, eps rms 120 %): BUG in diamond's factor, whose band window (emax = min(5, 4 Eg) = 5 eV) was below its own 5.48 eV gap -> f = 0 above 7.4 eV, and CascadeELF extrapolated the last value (0) to all higher E -> no ionization in C, D driven to the grid floor. Fixed: emax >= 2 Eg (only C changes), factor -> 1 above its grid; ii_C recomputed, fit rerun (old outputs kept as ii_C_emax5_bad.json, yield_fit_v7_badC.json). Second fix: factor grid restricted to tabulated initial states (shell weights underflowed above the table; harmless for the others, max |df| 0.07). ROUND-7 RESULT (yield_fit_v7.json, final): momentum conservation changes almost nothing. Fit to pair energies: random-k rms 3.6 %, Lewis p2 chi2 125; momentum-conserving 3.7 %, chi2 118. Fit incl. Lewis: chi2 13-15 but D 1.2e9 -> eps errors Si +16 %, Ge +12 %, GaAs +9-10 % (rms 10 %). => the Lewis near-threshold deficit is NOT the impact-ionization threshold; the cascade cannot fit both with one D. Remaining suspects (yield_model_next.md): photon-specific first pair / hole branch, surface/recombination losses in the Lewis setup, temperature (163-233 K vs pair energies at ~100-300 K).

**GW STAGE A DONE 2026-11-28 00:49 UTC (7:49 PM EST 11-27): G0W0+SOC (K=4, 100 eV, PPA) Gamma gap 88.8 meV (PBE+SOC 142.6), As-p VB/CB 0.02/0.67 -> STILL INVERTED (strong TI). Written up (logbook, full_report_z2, dft_summary). Stages B/C were OOM-KILLED (signal 9, 01:31 UTC) at the start of G0W0 (711 bands, 32 IBZ k, 4 ranks, while queues 22+25 held ~6 GB of 16 GB). Fix: nblocksmax=True in gw_run.py; run_queue20.sh waits for queue 25 before B/C (queue 22 waits for 20; waiting on 22 too deadlocked after the 11:30 UTC reset, ~1 h lost) (gs_k6_e150.gpw is kept, so B restarts at G0W0). Queue 22 ZrTe5 chain started 00:49; queue 25 at CdTe package.**

**PHYSICS AUDIT 2026-11-27 (user: "full physics audit of all results"): docs/audit_2026-11-27.md.** Two errors found:
(A1) kappa is a sigma^2 factor (fixed, PR #131: CCDs NOT underdepleted, V_fd 40 V; Fe-55 kappa open);
(A2) 210Pb conversion-electron yields were too low (per-decay intensities applied to the 84 % branch; Bi Auger missing): fixed in
pcc_track_mc.py electrons(); queue 45 reruns h4/pdiff in Si (old kept as *_oldce.json) and outer. ALL earlier 210Pb track numbers in the
explainer/report tables carry the old scheme -> update them from queue 45 (and note the size of the change).
QUEUE 46 DONE 17:24 UTC: Pb2+ ring-window barrier 2.06 eV (profile 0.12/0/0.33/1.26/2.06/2.03/1.32/0.88/0.12) -> 210Pb stays in the outer oxide for both charge states. (It checked whether the smaller Pb2+ ion passes the ring window more easily (Pb2+ channel barrier 0.22 eV, quartz_q2 DONE 14:13 UTC: profile 0.22/0.08/0.10/0.21/0/0.21/0.10/0.08/0.22).
USER 2026-11-28 ~7 PM EST: 'keep going on Si, then queue the materials stuff for after' -> QUEUE 49 waits for ~/work/si_work_done, then un-pauses 20 (GW), 22 (ZrTe5), 25 (yield fit). TOUCH ~/work/si_work_done WHEN THE Si LIST IS DONE. LEE discriminators written (docs: rate vs cooldown time, temperature (Arrhenius x1.8-19 per 10 K), exposure vs readout, correlation with big events).
CAPTURE CALIBRATION DESIGN (capture_calibration_design.py): DAMIC-M CCD 13.3 g, 4.2e3 captures/day per n/cm2/s -> 1e3 captures/day need only 0.24 n/cm2/s thermal; recoils 22-290 eVee isolated (>99 %). Fe-55 kappa: initial cloud (0.003 um^2) and thermalization (<0.01 um^2) closed; remaining = detector/analysis (CTI on big clusters, depth model at wide angles).
PHONON-ASSISTED Si ELF (si_phonon_assisted_elf.py): measured indirect absorption -> ELF x40-140 above DFT at 1.3-2 eV, q<1/A; Si limits x5-14 stronger at 0.4 MeV, x2-5 at 0.5, x1.3-1.9 at 0.63, none >1.3 MeV (upper-ish estimate). Ge next (also indirect).
MUON LINE REPULSION (muon_line_repulsion.py, user 'keep running things + new ideas' 2026-11-27 ~5:45 PM EST): lambda=75 e/um gives fit A 177 (kappa 1.35), b 1.338e-3 ~ raw muon 186 -> raw muon excess = self-repulsion; removing it should RAISE b (user's correction lowered it: check); predictions A +0.67 um^2 per e/um, excess falls with depth. Fe-55 kappa still open. QUEUE 48 DONE: Pb spin polarization 0.00 eV (no moment), SOC -0.07 eV on the ring-window barrier -> ~1.89 eV, conclusion unchanged (audit O1 closed).
LEE CANDIDATE BUDGET (lee_candidate_budget.py): Compton x13-67 short + wrong sign; back-surface Pb/Bi 0.5/kg/day (x20 short); near-gap light = singles; thermal n capture on 28Si: right energy (22-290 eVee) but 1.5/kg/day even unshielded (SNOLAB 4.8e-6 n/cm2/s), box-like; CEvNS 1e-3. No known background reaches 10/kg/day. NOTE (user): the Norcini Compton paper is right; we AGREE (ab initio = IA within its 20 % above 23 eV) and only extend below 23 eV.
COMPTON BELOW 23 eV (user: 'continue on background open questions / look into LEE', 2026-11-27 ~4:30 PM EST): src/analysis/compton_si_lowE.py: QCDark2 ab initio / impulse approx = 1.00 (23-50 eV), 0.69 (10-23), 0.49 (5-10), 0.09 (1.2-5 eV) -> RIA/Geant4 Compton too high x1.5-2 in 2-6 e- bins, >=x10 in 1 e-; Compton mismodelling cannot be the LEE (wrong sign, x17 too small). large_q.py: measured Si core levels added (L2,3 99.2, K 1839 eV thresholds; was HF 114/1875; no effect on limits <= 50 eV). QCDark2 clone: ~/work/ext/qcdark2.
BEST ESTIMATE (2026-11-27 ~2:30 PM EST, data/pcc/best_estimate_2026-11-27.json, explainer Sec. 'Best estimate'): outer oxide Pb+Bi 43-299 /kg-yr 1-5 e- (H4 133), pattern limits x6-17 light / x8-20 heavy; in Si x37-62 (Bi dominates). Queue 45/46 DONE. Stale-scan lesson: pcc_track_scans.py skips existing cpp_scan files -> delete them when templates change.
SI GAP AT 135 K (si_gap_135K.py): the production Si card uses 1.11 eV (300 K); E_g(135 K) = 1.159 eV weakens limits x2.8-3.1 at 0.4 MeV, x1.3-1.8 at 0.5-0.8, x1.1-1.3 at 1 MeV, <=4 % above 2 MeV. New card integrations/ccdarksens/materials/Si_dmchain_135K.json (use for DAMIC-M); old card kept for continuity.
AUDIT PART B (materials) done, docs/audit_2026-11-27.md: no physics errors; stale eps(SrCd2Sb2) 2.69->2.79 fixed; large-q spectrum vs QCDark2 (QCDark2 cloned at ~/work/ext/qcdark2): limits <=10 % optimistic above 30 MeV (36 % at 10 MeV heavy ne20), stated as a systematic.
Open: O1/O2 Pb DFT without spin polarization/SOC (+-0.2-0.3 eV, conclusions safe); O3 210Bi spectrum: measured first-forbidden shape factor S(W)=1-0.4363W+0.0523W^2 (arXiv:2005.08481) now default in pcc_bi210_mc.py (BI_SHAPE); QUEUE 47 DONE 20:34 UTC: Bi 1-5 e- changes 0-12 % (outer), -4..-8 % (Si); limits <= 5 % -> best_estimate json/explainer updated;
O4 dead stack transported as Si (mass thickness; need layer thicknesses); O5 Fe-55 kappa unexplained.

**Container lifetime (found 2026-11-26 ~0:20 AM EST): when the session is idle the container is reclaimed (uptime 0 min at each hourly
check-in), so background queues only progress while the session is active. To finish a long run, keep a tracked background wait
(Bash run_in_background with an until-loop on the queue log, timeout up to 2 h) running; that kept runs alive earlier.**

**User preference (2026-11-25): give all time estimates in US Eastern time (EST = UTC-5), not UTC.**

**User preference (2026-11-25): run things in the background whenever possible (builds, smoke tests, scans, test suites: queue scripts
or run_in_background), never as long foreground commands.**

**Spec options (2026-11-25, user: "someone may run this with a light agent"): structure.manual (lattice + sites typed in from a
Materials Project/ICSD/paper page), structure.materials_project {id} (fetched once with $MP_API_KEY, cached CIF), structure.calculate
(relax instead of trusting the input); optional 'transport' stage with each parameter a number or 'calculate' (eps_r, Eg_eV,
m_dos_e/h). Example: specs/examples/structure_and_transport_options.yaml; tests src/tests/test_spec_sources.py.**

**User preference (2026-10-31): on modelling/compute choices, go with my own recommendation without asking (user: "do whatever your
recommendation is from now on"); report what was chosen and why.**

**User preference (2026-10-30): ALWAYS keep the queues going: when a 2 h watcher expires, immediately run scripts/queue/resume_all.sh and
re-arm a new background watcher (run_in_background, 7200000 ms). The container is reclaimed within minutes if nothing runs.**

**User preference (2026-10-26): after every push, open a PR from claude/confident-volta-2bnwqq to main and merge it yourself (merge
commit, as PRs #1-#10).**

### 2026-11-25 (15:15 UTC): PRIORITY = NEAR-THRESHOLD YIELD MODEL (user: "prioritize this, stop other runs and queue this instead")
- GW (queue 20, 9 q-points of stage A cached and mirrored to dft/SrSn2As2/runs/gw/) and the ZrTe5 chain (queue 22) are PAUSED via
  scripts/queue/paused.txt (resume_all.sh skips listed queues). Resume them only when the user says so (remove the lines).
- USER 2026-11-25 ~15:20: "just focus on silicon for now" -> queue 25 (other calibration materials, 5-material fit) PAUSED in
  paused.txt; queue 26 Si-only. RESULTS (yield_variants.json, yield_fit_si.json): vertical first pair (a) is the clear gain (rms p2
  0.166 -> 0.136, Fano 0.151 -> 0.11-0.12 = measured 0.119); Coulomb (c) and loss table (d) small; discrete phonons (e) slightly worse
  for Si. Fitting D alone cannot fix it: best chi2 ~95 (kcC_vert_loss, D 7.8e8): p2 0.28/0.64/0.81 vs 0.21/0.46/0.64 at 5.65/6.9/
  7.76 eV, eps 3.91 vs 3.73 eV. More phonon loss (higher D) would lower p2 but raise eps: ionization must switch on more slowly near
  threshold while staying efficient at high E. Testing a soft (Keldysh) threshold s(E) = min(1, ((E-Eg)/E0)^a): yield_fit_si_soft.py.
  Queue 27 (first-principles e-ph, full-band MC) continues: does the energy dependence of the real phonon rate explain it?
  LITERATURE: Nielsen & Fischetti arXiv:2610.16949 (Oct 2026) already did item g for Si/SiC/AlN/SiO2 (DFPT e-ph, TDDFT loss
  function with plasmons, full-band MC from 100 eV electrons): Si eps 3.10 eV (TDDFT) -> 3.50 eV (GW/BSE loss function, lower below
  ~15 eV); eps set by the phonon/ionization rate crossing (~5.24 eV in Si). Not done there: photon/DM first pair, near-threshold
  photon data, Fano, narrow gap. Notes + actions: docs/theory/lit_nielsen_fischetti_2026.md (add Bauer & Ludeke 1994 BEEM yield to
  the Si benchmark; compare our Si loss function below 15 eV with theirs). Container reset ~15:50-16:10 UTC: the SessionStart hook
  relaunched queue 27 automatically (6/13 displacements kept).
  ELECTRON-INJECTION BENCHMARK (yield_si_beem.py -> yield_si_beem.json; Bauer & Ludeke 1994 BEEM data + Alig 1980 model read from
  Nielsen & Fischetti Fig. 10b vector figure, in si_yield_data.json electron_injection_qy): our cascade (D 7.65e8, no tuning) matches
  the measured pairs-per-injected-electron to rms 0.056 over 2-7 eV (Alig model worse; momentum conservation, Coulomb, loss table
  change nothing here). => the cascade's hot-carrier physics is right for electrons; the photon near-threshold mismatch with Lewis is in
  the photon-specific part (first pair / holes) or between datasets, not in the electron cascade.
  ITEM g, PART 2 (full-band MC, fullband_si.json, D-model phonons, 400 events): p2 0.16/0.39/0.68/0.82 vs Lewis 0.09/0.21/0.46/0.64
  -> NOT better than the energy-only cascade (0.11/0.33/0.71/0.82): decision criterion (ii) FAILS; the full-band MC is not needed for
  the near-threshold yield. Part 1 (first-principles e-ph rates -> eps without a fitted constant, criterion i) failed once at
  gpaw.elph bloch_matrix (requires kpt_comm.size == 1): relaunched 18:51 UTC on ONE rank (13/13 displacements cached).
  QUEUE 28 DIAGNOSTICS (yield_si_diag.json): HOLES: scaling hole ionization 1/0.5/0.25/0.1/0 brings p2 onto Lewis (chi2 84 -> 4)
  but eps 3.91 -> 4.06/4.19/4.34/7.87 eV (measured 3.73): holes alone cannot fix it. TEMPERATURE: each dataset at its T shifts the
  model by only +0.02..+0.06 pairs; model - data = -0.07 (Canfield 300 K), +0.17 (WFC3 224 K), +0.28 (Lewis 163 K): the spread
  between datasets is NOT temperature dependence of the yield.
  JOINT FIT (shared bulk D + per-experiment surface escape of first-pair carriers above the Si/SiO2 barriers 3.15/4.6 eV): best
  D = 7.75e8 (= the existing calibration 7.65e8); chi2 total 308 vs 538 without escape. Lewis chi2 247 -> 54 with p_esc 0.5; WFC3 54 ->
  17 with p_esc 0.9 (grid edge); Canfield 201 unchanged (model 0.13 BELOW it: a loss cannot raise it). Bulk terms at the best D: eps
  3.93 (vs 3.73), Fano 0.119, BEEM rms 0.050. => the cold photon data are consistent with our bulk model plus a surface loss of
  about half the hot first-pair carriers; Canfield (300 K, photodiode) needs a gain, i.e. it is the odd one out (or our model misses
  something that raises the yield at 300 K, which the temperature runs do not show). ALDA package running (q28); e-ph on an odd 7^3
  grid relaunched (q27).
  ALDA (q28, yield_si_diag.json 'alda'): ALDA-kernel loss function lowers eps 3.907 -> 3.822 eV (measured 3.73) but worsens p2
  (chi2 84 -> 115) and electron injection (rms 0.058 -> 0.073). Partial help on eps only.
  OPEN ITEMS 1+2 (user 2026-11-25 ~3:40 PM EST "start with the open items, 1 and 2"):
  (1) Si REFERENCE SWITCHED to the measured yield (lewis2025): fig_sensitivity_all (Si solid = lewis2025, dotted = p100K; grid-top
      1e-26 points dropped), src/analysis/better_than_si.py -> data/benchmarks/better_than_si.json (both references, 0.5-100 MeV).
      SrCd2Sb2 pattern low-DC: 17x better at 1 MeV (p100K: 10.6/12.8), 4.3/6.3x at 2 MeV (p100K 1.7/2.2); all analyses 7.5-17x at
      1 MeV, 4.3-10x at 2 MeV. SrCd2As2 3-6x weaker at 1 MeV, 1.2-1.5x better at 2 MeV. Updated full_report, dft_summary(+slides),
      results_summary/T10 (dated note). CAVEAT: Si p100K ne20 limit at exactly 1 MeV is a kink (1.1e-32 between 3.0e-32 at 0.79 and
      8.2e-35 at 1.26; lewis smooth) -> ne20 1-MeV ratios unreliable; TODO look at that scan. Captions now say: both analyses
      effectively stop at n_e = 5 (max_e_per_pixel = 5, also in the target scans).
  (2) E-PH VALIDATION: the 41x electron excess is the ACOUSTIC branch (sum-rule violation: |g| ~ 400 meV flat in q; GPAW zeroes only
      q = 0). Optical only: x3.5 (e) / x0.89 (h) the fitted D, hw 0.059 eV. Cascade with optical-only FP rates and NO fitted constant
      (eph_si.py eval_modes -> data/benchmarks/eph_si_modes.json): eps 3.88 eV (fitted model same config 3.98; measured 3.73), Fano
      0.154, p2 rms 0.193 (fitted 0.167): supports D's size, does not fix near-threshold p2. QUEUE 29 (run_queue29.sh, in resume_all):
      tzp basis (gpaw-basis, ~/work/gpaw_basis) e-ph run in ~/work/eph/Si_tzp -> eph_si_modes_tzp.json: does the acoustic artefact
      shrink? started 20:42 UTC, ETA ~7:00-7:30 PM EST. If not: implement a sum-rule correction of the acoustic g.
  QUEUE 30 (2026-11-25 ~3:55 PM EST, user: queue as many runs as possible, no usage until 6:50 PM EST): run_queue30.sh ->
      src/analysis/rescan_measured_acceptance.py after the measured-diffusion acceptance tables (si_signal_eff_measured.py, projection
      settings: n_e 1-5 acceptance 0.986/0.397/0.218/0.144/0.106 vs shipped 0.986/0.330/0.155/0.090/0.062): Si lewis2025+measured
      acceptance, all 5 targets rescanned with it (limits_measured_acceptance.json), Si ne20 p100K finer sigma grid (1-MeV kink),
      better_than_si_effmeas.json. Hourly trigger paused until the 6:50 PM EST self-check (send_later), which re-enables it.
  CONTAINER RESET (~2026-11-26 00:00 UTC = 7 PM EST): ~/work lost ccd_build (CCDarkSens + ROOT env), ccd_trial, ALL target chain
      workspaces (~/work/dmchain/<target>: SrCd2Sb2, SrCd2As2, GaAs, SrSn2Sb2, SrSn2As2 -> limits.json gone; fig_sensitivity_all and
      queue 30 part (b) need them: rebuilding = rerunning those DFT chains, many hours each, NOT restarted: ask the user), the dzp e-ph
      result and the tzp displacement cache. Relaunched duplicate queues 21/24/27/28 were stopped and marked finished (results are
      committed). Restarted: q23 (Si package), q29 (tzp e-ph from scratch, ETA ~3.5 h), q30 (now rebuilds CCDarkSens, regenerates the Si
      baselines with a rebuild check, acceptance tables, Si scans; skips missing targets). Hourly check-in re-enabled.
  ROUND 2026-11-26 (user ~7:40 PM EST: "continue the work on diffusion, PCC and low-energy ionization; keep exploring improvements"):
  - DIFFUSION (src/analysis/diffusion_electrostatics.py -> data/benchmarks/diffusion_electrostatics.json): the warm/cold back-width
    ratio 1.250 (Einstein 1.171) is reproduced EXACTLY by a 5.0 % rise of b (effective space charge) at fixed V_b, because 1-bd ~ 0.06
    (near full depletion); muons measured +3-8 %. -> no T-dependent kappa needed; open: why N_eff rises with T (deep-trap occupancy?).
    kappa = 1 implies V_b 32 V (Fe-55 A 185) or 40 V (muons, repulsion-corrected A 162); at V_b = 45.1 V kappa 1.41 (Fe-55) vs 1.12
    (muons): most of the excess is Fe-55-specific or a 5-13 V bias offset; a VSUB scan with VSUB recorded separates them.
  - PCC (dmtargets.pcc_background: gumbel_profile, pcc_ne_spectrum_profile = exact Beta identity for ANY profile; validated against the
    linear ramp): the user's physics model (10/50/90 % at 1.7/3.1/4.0 um) is a Gumbel profile (mu 3.38, beta 0.75 um) with exponential
    onset and eta(0) = 1.1 % at the surface. 210Pb feed per bin per kg-yr k=1,2,5,10,20: 0.9/2.2/6.9/10.5/12.2 vs flat 3.0 (linear).
    KEY: few-e PCC feed is set by the collection ONSET at the back surface (eta ~ (k+1)/n), not by w; eta(0) is the key unknown and
    Fe-55 cannot see it. Scans: queue 31 step 1 (si_pcc_profile.py -> data/pcc/pcc_profile_ratios.json).
  - YIELD: DM events are bulk -> the surface loss that explains the cold photon data does not apply; the Lewis table is a pessimistic
    DM reference. Queue 31 step 2 (si_dm_bulk_table.py): bulk-cascade Si tables (kcC_dm_light/heavy, no surface loss) -> card variants
    bulk_cascade_{light,heavy}, Si scans, data/benchmarks/si_reference_band.json (bulk cascade / p100K / lewis2025). Waits for q23.
  CORRECTIONS + PATCH 0007 (2026-11-26 ~8:00 PM EST):
  - The shipped ne20 table carries (1, n_e) = 1.0 for n_e 6-20 = FULL acceptance there (convention); my earlier claim "max_e_per_pixel
    zeroes n_e >= 6 in both analyses" holds only for the projection (roi 1-5). Regenerated ne20 tables now keep the convention
    (dmtargets/eff_tables.apply_ne20_convention; hooked into si_signal_eff_measured.py and si_pcc_backside_eff.py; raw kept *.raw.csv).
  - CCDarkSens n_e mode: signal eps(n_e) = clamp(sum over accepted single-pixel labels L of Eff(L, n_e)) (split events stay in their true
    bin). Patch 0006 gave templates only Eff(n_e, n_e) -> inconsistent, PCC suppression overstated (the x1.8-1.9 is WRONG). Fixed in
    patch 0007 (template uses the same sum rule) + NEW option response.ne_migration (migration fold M(n|n_e) = Eff(code n, n_e) for
    signal and templates; n_e > 5 identity). integrations/ccdarksens/patches/0007-ne-migration-and-template-sum-rule.patch (52 lines),
    applied by setup_ccdarksens.sh.
  - QUEUE 32 (run_queue32.sh): src/analysis/si_migration.py (validation that default mode reproduces the committed baseline, then
    migration baselines, 210Pb PCC linear + physics profile in both modes -> data/pcc/pcc_consistent_ratios.json), then reruns of
    si_signal_eff_measured, si_pcc_backside_eff (w3.1), si_pcc_profile, rescan_measured_acceptance (affected outputs were deleted).
    WHEN DONE: rewrite pcc_results_table.tex + PCC report back-side section (currently carries a correction note), HANDOFF, review.
  LITERATURE + PCC SURFACE FLOOR (2026-11-26 ~8:30 PM EST; src/analysis/pcc_surface_floor.py -> data/pcc/pcc_surface_floor.json):
  - Rodrigues et al. arXiv:2305.09005 (back-illuminated Skipper-CCD, ITO/ZrO2/SiO2 backside, F/Al K-alpha): eps(z) = 1-(1-eps0)e^(-z/tau),
    eps0 ~ 0.42, tau 0.23-0.45 um. Fernandez-Moroni et al. arXiv:2007.04201 (PRApplied 15, 064026): DAMIC-type 1 um ISDP gettering layer
    -> few-um recombination region (P migrating into bulk; Oscura paper: it evolves with time); thin-ISDP backsides < 1 um.
    XMM EPIC-pn partial-event model also has a nonzero minimum collected fraction.
  - 210Pb feed vs back-surface floor (physics-model shape + floor): counts/kg-yr in n_e 1-5 = 19 (no floor) / 12 (0.3%) / 3.7 (1%) /
    0.09 (3%) / 0 (>=10%); 1-20: 183/147/96/33/0.07. => the few-e PCC background is decided by eps0 in 0-3 %: MEASURE eps0 on a
    DAMIC-M CCD (back-illuminated soft X-ray lines, Rodrigues method). Si scans with floors 1 %, 3 %: queue 32 tail (WITH_FLOORS=1).
  - Yield: Korpusenko et al. Metrologia 60 055010 (2023): PQED recombination losses only 6 -> 2 % at 250-380 nm => near-bulk Si QY;
    host aalto.fi is blocked by the environment network policy (numbers not read). LEE: stress relaxation (phonon calorimeters),
    bulk-substrate phonon bursts (Berkeley 2025), radiation-damage annealing (Nordlund et al. arXiv:2408.07518); idea: nuclear-recoil-
    like local energy release (keV, Lindhard ~10-20 %) lands at ~100 eVee like the DAMIC excess.
  QUEUE 32 RESULTS (consistent sum rule, FINAL; data/pcc/*, cpp_scan_*_pcc_{lin,phys}_sumrule): 210Pb PCC (DAMIC-SNOLAB level, no floor)
    weakens the limits: projection light/heavy x3.9/x4.8 (linear 3.1 um), x3.5/x4.4 (physics profile); ne20 x2.2/x5.4 (lin), x2.5/x6.9
    (phys). The earlier x1.8-1.9 is superseded. Measured diffusion under the SUM rule: limits x1.04-1.11 WEAKER (artefact: the sum rule
    rewards split events; narrower clouds split less) -> judge it in migration mode (queue 33 EFFMEAS).
    Migration mode first pass was WRONG for ne20 (code collision: single-pixel code n >= 10 == multi-pixel codes 11, 21, ...; 2 e- signal
    was migrated into bin 11): fixed in FoldNeMigration (table part only for n <= 5), patch 0007 regenerated (54 lines). Projection
    migration numbers unaffected: baseline x2.3-2.4 weaker than CCDarkSens' default (split signal events leave their bin), PCC x3.1-3.8.
    CCDarkSens' own sum rule has the same collision (eps(2) includes Eff(11,2) of the 2-pixel '11' pattern; > 1, clamped).
  QUEUE 33 (run_queue33.sh): si_migration.py default (ne20 migration redone), WITH_FLOORS=1 (floors 1 %/3 %), EFFMEAS=1 (measured-diffusion
    acceptance, both modes) -> data/pcc/pcc_consistent_ratios{,_floors,_effmeas}.json. WHEN DONE: rewrite latex/pcc_results_table.tex (drop
    the correction note; table: sum rule vs migration, linear vs physics profile vs floors) and the PCC report's back-side section and
    abstract; decide whether migration should become the default for all projections (it changes every Si/target projection by x2-ish).
  RESULTS 2026-11-26 ~9 PM EST (data/pcc/pcc_consistent_ratios{,_floors}.json, si_reference_band.json):
  - Migration fold (collision fixed): baseline vs CCDarkSens default rule: projection x2.4 (light) / x2.3 (heavy) weaker; ne20 x3.6 / x1.6.
    210Pb PCC (no floor) in migration mode: projection x3.2/x3.1 (linear), x3.8/x3.8 (physics profile); ne20 x1.5/x4.2 (lin), x1.6/x5.7 (phys).
  - Surface floor (sum rule / migration): 1 %: projection x1.7-2.1, ne20 x1.5-4.1; 3 %: projection x1.04-1.09, ne20 x1.1-2.0.
  - Bulk-cascade Si reference (q31): median limit vs p100K 0.92-1.28, BUT near the kinematic onset (1.0-1.6 MeV) bulk/p100K up to x5
    (pattern heavy) / x26 (ne20 heavy, 1.26 MeV; Lewis there x7): the bulk cascade itself has p2 ~ 0 at 3-5 eV, so the 'Lewis is the
    pessimistic end' hypothesis does NOT hold near threshold. Si reference band near threshold = [p100K, worst of (lewis2025, bulk)].
  - q33 EFFMEAS stage failed on its own validation (expected difference); fixed (validation skipped with EFFMEAS), relaunched.
  - q29 tzp e-ph: containers now restart every ~10-25 min; each displacement ~15-20 min: 2/6 done (resumable), slow.
  MEASURED DIFFUSION IN MIGRATION MODE (q33 EFFMEAS, data/pcc/pcc_consistent_ratios_effmeas.json): migration baseline / default-rule
    shipped-table baseline: projection 2.02/1.99 (light/heavy) vs 2.38/2.26 with the shipped acceptance -> the user's measured diffusion
    STRENGTHENS the physical (migration) limits by 18 %/14 %; ne20 2.75/1.45 vs 3.62/1.58 -> 32 %/9 %. The sum-rule 'weakening' was an
    artefact. 210Pb PCC with measured acceptance: migration projection x3.2/x3.0 (lin), x3.8/x3.7 (phys).
  QUEUE 34 (run_queue34.sh -> src/analysis/si_followups.py -> data/benchmarks/si_followups.json): (A) Si reference band in migration
    mode (lewis2025, bulk cascade), (B) floors 0.3/0.5/2 % both modes, (C) DAMIC LEE 2023 in migration mode. ~36 scans, ~1 h.
  QUEUE 34 DONE (2026-11-26 ~9:15 PM EST; data/benchmarks/si_followups.json):
  - Si yield band in migration mode (limit / p100K): Lewis max x4.6-4.8 (projection), x7.9-14.8 (ne20); bulk cascade x1.8-3.0 / x7.9-10.6,
    all at 1.26-1.58 MeV (kinematic onset); medians 0.93-1.35.
  - Back-surface floor (migration, projection light/heavy): 0 % x3.2/3.1 (lin), 0.3 % x3.2/3.2, 0.5 % x2.8/2.8, 1 % x2.1/2.1, 2 % x1.35/1.36,
    3 % x1.08/1.09. ne20 heavy is most sensitive (high n_e bins): 0.3 % x5.3, 2 % x2.9, 3 % x2.0.
  - DAMIC LEE (2023) in migration mode: projection x19, ne20 x3.4 (light) / x22 (heavy): as with the sum rule.
  - Figure latex/figures/si_default_vs_today{,_ratio}.png (src/analysis/fig_si_default_vs_today.py): today/default x2.0 (projection),
    x1.45-2.75 (ne20); with 210Pb (no floor) x4.5-7.8 median.
  QUEUE 29 DONE (2026-11-26 1:16 AM EST; data/benchmarks/eph_si_modes_tzp.json): tzp basis vs dzp. ALL branches: electron rate/D-model
    41 -> 96, holes 4.5 -> 6.1, eps(150) 4.30 -> 4.81 eV: the acoustic artefact GROWS with the basis -> not basis incompleteness but a
    sum-rule violation of the finite-displacement LCAO coupling; needs an explicit ASR correction. OPTICAL only: electrons 3.5 -> 4.0,
    holes 0.89 -> 0.88, eps 3.88 -> 4.01 eV, Fano 0.16, p2 rms 0.169: basis-converged to ~13 %, confirms the fitted D (x4 e / x0.9 h).
    (fp_all p2 rms 0.026 vs Lewis is an artefact: eps 4.8 eV.) Next if pursued: ASR-correct the acoustic coupling (e.g. subtract the
    q->0 acoustic matrix element / enforce sum over displacements = -grad V), then the zone-boundary (intervalley) acoustic modes.
  ROUND 2026-11-26 ~9:30 AM EST (user: "why isn't anything running ... continue exploring and improving"):
  - QUEUE 35 (run_queue35.sh -> src/analysis/targets_today_model.py): the 5 targets from their COMMITTED cards/packages/tables
    (data/dmchain/<mat>/<tag>/, paths remapped into ~/work/targets/<mat>/card.json; no DFT rerun needed), default (validation vs committed
    limits.json) vs migration + measured acceptance; Si lewis2025 in the same model; -> data/benchmarks/targets_today_model.json,
    better_than_si_today.json.
  - 210Pb TRACKS (src/analysis/pcc_track_mc.py; queue 36 = 4e5 decays + scans pcc_track_scans.py -> data/pcc/pcc_track_{mc,ratios}.json):
    beta (Q 17 / 63.5 keV) + conversion electrons (30.2 / 42.5 keV), straight CSDA tracks (Kanaya-Okayama R = 0.0318 T^1.67 um), source
    exp(3 um), tracks leaving the back are lost. 2e4-decay test: few-e feed (k 1-5, counts/kg-yr) tracks vs points: linear 119 vs 15,
    physics 402 vs 19, +1 % floor 244 vs 3.7, +3 % floor 129 vs 0.09 -> OUTWARD-going electrons depositing a few hundred eV in the lossy
    layer before escaping dominate; the surface floor protects much less than the point model said. Caveats: straight tracks; 210Pb
    location (Si vs coating stack); X-rays/Auger/210Bi omitted.
  - LEE as localized NR-like releases (src/analysis/lee_nr_interpretation.py -> data/benchmarks/lee_nr_interpretation.json): DAMIC 2023
    needs ~10 /kg/day releases of 0.2-1.1 keV_nr (mean 0.56-0.63), 4-5 keV_nr/kg/day, exponential release scale 0.37-0.40 keV_nr
    (2020: 1.7-2.0 keV/kg/day). Delocalized phonon bursts cannot ionize -> CCD and calorimeter LEEs likely differ; defect annealing would
    need ~100 Frenkel pairs per event (cluster relaxation / micro-fracture).
  - Keep-alive: tracked background waits on queue 35 (container is reclaimed when idle).
  RESULTS (10 AM EST): QUEUE 35: all 20 target 'default' scans reproduce the committed limits (ratio 1.0000). Today model vs Si
    (lewis2025, same model; better_than_si_today.json): SrCd2Sb2 projection 1 MeV 17 -> 7.8 (heavy) / 8.7 (light), 2 MeV 3.9 / 6.0; ne20
    1 MeV 4.8 / 4.9, 2 MeV 7.0 / 9.1 (more electrons per event in SrCd2Sb2 -> more migration). SrSn2Sb2/SrSn2As2 projection ~2x lower
    ratios at the lowest masses (still ~1e5-1e7), ne20 x2-3 higher. GaAs, SrCd2As2 ~unchanged.
    QUEUE 36 (4e5 decays): 210Pb few-e feed with TRACKS (k 1-5, /kg-yr): linear 119, physics 382, +1 % floor 253, +3 % floor 135 (points:
    15 / 19 / 3.7 / 0.09). Limits (today model, median): projection light/heavy x7.9/x6.5 (lin), x15/x11 (phys), x8.9/x7.6 (+3 % floor);
    ne20 x1.8/x6.0, x2.2/x9.0, x1.9/x6.8. -> escaping electrons make 210Pb PCC potentially DOMINANT and the surface floor no longer
    protects; the handles are the 210Pb activity and depth discrimination (sigma_xy). Needs a Geant4 (multiple scattering, backscatter,
    210Pb location vs coating stack, X-rays/Auger) check before it is quoted as final.
  QUEUE 37 (Joy single-scattering MC, dmtargets/electron_mc.py, Si backscatter 0.17 validated; data/pcc/pcc_track_mc_joy.json,
    pcc_track_ratios_joy.json): feed k 1-5 linear 110, physics 315, +1 % 205, +3 % 122 (straight tracks 119/382/253/135): CONFIRMED within
    8-18 %. Limits (today model, median): projection light/heavy x7.6/x6.4 (lin), x13.6/x10.3 (phys), x8.3/x7.1 (+3 %); ne20 x1.8/x6.0,
    x2.2/x8.3, x1.9/x6.4. Per-decay stats (Joy, source exp(3 um)): 28 % of decays have an electron escaping the back, 23 % escape leaving
    < 50 % of the energy, 5 % deposit < 1 keV; median electron range 1.3 um, 91 % of the decay energy on electrons with range > 1 um.
    Remaining: 210Pb activity of DAMIC-M backsides, its location (Si vs ~0.9 um coating stack), Auger/X-rays, stacked-CCD coincidences.
  ITEM g PART 1 (q27, eph_si.json): GPAW LCAO dzp, 3x3x3 supercell, 7^3 k/q, 163 K. First-principles electron (hole) phonon rates
  are 41x (4.5x) the D model, ~1e15-1e16 /s at 1-3 eV vs ~1e14 in published full-band Si -> likely a normalisation/convergence
  problem (k/q-sum normalisation of the gpaw.elph g, small LCAO basis, coarse grid, smearing 0.03 eV). With them: eps 4.30 eV
  (+15%), Fano 0.151, p2 0.09/0.24/0.58/0.80 (closer to Lewis). Criterion (i) FAILS as computed; UNVALIDATED. Next if pursued:
  check |g| normalisation on a known case (Si optical deformation potential ~ 6-10e8 eV/cm from the q=Gamma optical mode), then
  converge basis/grid. Item g overall: full-band MC not needed; first-principles rates need validation before use.
  LEE (backgrounds path 3, patch 0004: LEE folded through the yield in n_e/pattern spaces; src/analysis/si_lee_scans.py): Si limits
  with the DAMIC excess vs without (p100K): light pattern x20 (2023: 10/kg-d, 89 eV) / x16 (2020: 5.1/kg-d, 67 eV); light ne20 x3.7/
  x3.5; heavy pattern x24/x19; heavy ne20 x17/x15 (medians; maxima up to x30). ~1000x the flat radiogenic level below ~300 eV.
  USER PCC/DIFFUSION ANALYSIS, ROUND 2 ADOPTED (2026-11-25 ~5:30 PM EST; docs/theory/user_pcc_diffusion_round2_2026-11-18.md;
  the user's results/*.json and figures PDF are NOT in the repo). Fe-55 strip foils illuminate at wide angle (<cos> 0.67-0.69), not
  normal incidence. Adopted (transport.SI_DAMICM_45V): A = 185 um^2, B = 1.40e-3 /um, z_max 669 um, NO near-back cap, PCC linear
  ramp w = 3.1 +- 0.1 +- 0.1 um (round 1: A 238, B 1.32e-3, w 5.0 -> superseded; round-1 doc kept with a banner). At V_b = 45.1 V
  uniform doping gives N = 1.15e11, V_fd 40 V, lattice A 131 -> measured A is 1.41x thermal (user: kappa 1.4-1.7 or V_b 27 V).
  Physics model: SIMS-anchored P tail needs flattening below 3e19 (eps 10/50/90% at 1.7/3.1/4.0 um -> possible ~1.4 um dead
  region, feed x0.63 for lambda 3 um: open). PCC nearly T-independent (135->185 K far tail +13-17%).
  PCC BACKGROUND (path 1): dmtargets/pcc_background.py (exact Beta-function identity int Bin(k;n,eta) f(eta) d eta =
  E_Beta(k+1,n-k+1)[f]/(n+1); bulk f = w/d; surface exp profile -> 1F1), CCDarkSens patches 0005 (backgrounds.ne_templates) and 0006
  (efficiency_mc.diffusion.z_min_um/z_max_um depth window; ne_templates[].efficiency_csv = the template's own acceptance, pattern AND
  n_e folds, missing entry = 0). Scripts src/analysis/si_pcc_scans.py and si_pcc_backside_eff.py: w from PCC_W_UM (default 3.1);
  w = 5 outputs untagged, others tagged _w3.1 (data/pcc/, data/benchmarks/integration/cpp_scan_*_pcc*_w3.1*.json,
  data/pcc/pcc_backeff_ratios_w3.1.json). Feed per n_e bin per kg-yr at w 3.1: bulk 1/(kg yr keV) 1.0e-4, 0.1 dru 3.8e-3, back-surface
  210Pb (DAMIC 56 nBq/cm2, 3 um) 3.0 (60 in 1-20). Back-side single-pixel acceptance (z in [d-6.1, d], measured A, B) at n_e 2-5:
  0.180/0.038/0.0088/0.0020 vs signal 0.33/0.155/0.090/0.062. 210Pb PCC limit ratios (median): projection x1.91 light / x1.82 heavy;
  ne20 x1.05/x1.06 (signal acceptance would say 3.6/4.1 and 2.0/4.5; round 1 back-side 2.25/2.15, 1.08/1.09). Bulk PCC x1.02-1.08.
  KEY FACT: both analyses ('pattern' = CCDarkSens 1 kg-yr projection, n_e 1-5, DC 4.1e-4 e/pix/yr + 1 dru; 'ne20') run
  observable_bins n_e with single-pixel acceptance Eff(n_e, n_e); the classifier's max_e_per_pixel = 5 makes n_e >= 6 acceptance ZERO,
  so 'ne20' is in effect n_e 1-5 with DC 36.5 e/pix/yr. Also: the shipped signal table uses A 803/b 6.5e-4 (sigma mid 0.94 px vs
  measured 0.72) -> redoing the SIGNAL acceptance with measured diffusion is a pending (likely favourable) change.
  Report latex/pcc_model_report.pdf (full math, round 2).
  PATH 2, FIRST TEST (2026-11-25 ~3:45 PM EST, src/analysis/si_pcc_pattern_mode.py -> data/pcc/pcc_pattern_mode_ratios.json): NEGATIVE.
  observable_bins 'pattern' (roi srdm = [11,21,111,31,22,211], or + single pixels 2-5), w 3.1 back-side table. Baseline limits are
  x1.9-4.5 WORSE than the n_e single-pixel analysis, and 210Pb PCC hurts MORE (x3.7-6.7 vs x1.8-1.9), because back-side clouds feed
  exactly the extended patterns. So the single-pixel selection is the better PCC rejector; a pattern fit alone (fixed template, no
  separate PCC normalization) does not separate depth. NEXT for path 2: a real second dimension (sigma_xy for >~10 e- clusters, or a
  PCC-normalization nuisance with its pattern shape) rather than more pattern bins.
  USER 2026-11-25 ~2:45 PM EST: material background budgets moved to the END of the research list (order now: PCC model, depth-
  aware likelihood, LEE template, non-Poisson/correlated SEE, Compton steps, toy-MC bands, material budgets).
  BACKGROUNDS REVIEW: docs/theory/ccd_backgrounds_review.md (CCDarkSens background modelling, weak points, DAMIC LEE, research
  paths; 113Cd makes SrCd2Sb2 ~0.72 Bq/kg, ~200-600 dru below 100 eV: a material-selection issue).
  SOFT THRESHOLD (yield_fit_si_soft.json): no help (best chi2 ~100; p2 at 6.9 eV stays ~0.64; strong softening worsens eps).
  DATASET COMPARISON (eta, E > 4.7 eV): best model is -0.12 vs Canfield 300 K, +0.19 vs WFC3 224 K, +0.29 vs Lewis 163 K, +0.05 vs the
  R-K/p100K model. => with no near-threshold tuning the first-principles cascade lands on the R-K level, between the warm (Canfield)
  and cold (WFC3, Lewis) measurements, which disagree with each other (temperature trend, or detector systematics: Lewis fit a
  surface dead layer and P_sat). Treat the Canfield-Lewis spread as the Si near-threshold systematic (tables p100K vs lewis2025;
  limits differ x3-17 at 1.3-2 MeV). Adopt: vertical first pair for photon comparisons, q-resolved first pair (light/heavy) for DM.
- FIRST BENCHMARK (queue 23, 15:15): data/benchmarks/yield_si_benchmark.json. Lewis p2 at 4.78/5.65/6.90/7.76 eV = 0.09/0.21/0.46/0.64;
  p100K 0.14/0.26/0.62/0.75; our cascade (round 6) 0.11/0.33/0.71/0.82; + momentum conservation 0.11/0.33/0.71/0.82 (no change: Si
  electrons ionize from ~Eg, the soft threshold). rms p2: cascade 0.167, p100K 0.105; rms eta: cascade 0.258, p100K 0.299. High E:
  eps(150 eV) 3.97 vs 3.71-3.75 measured (+6%), Fano 0.15 vs 0.119. -> the cascade makes the second pair too readily at 5.5-8 eV and
  is too lossy at high E; momentum conservation alone does not fix it. Next suspects: first-pair split (a: vertical), loss split (d),
  phonon rates (g). Queue 26 tests a-e.
- Yield queues running with full priority (nice removed): 23 (Si package + DOS -> benchmark incl. the momentum-conserving variant),
  25 (Ge/GaAs/C/CdTe rebuild + factors -> round-7 fit with posterior), 26 (SrSn2As2 bands -> variants a-f), 27 (Si e-ph workflow ->
  eval; full-band MC). Queue 23 had failed at large_q (pyscf missing): pyscf installed and added to scripts/setup_env.sh +
  requirements.txt (pdfplumber too). The waiting queues key on the LAST/real "queue 23 finished" line (old stale lines reworded).

### 2026-11-25 (14:30 UTC): GW running; reset-proof queues; CCDarkSens transport; ZrTe5 queued
User (2026-11-25): "start the next large job (GW), then work on material-dependent charge transport in CCDarkSens, then pick another
well-documented but less conventional material to test the pipeline; keep it running through the ~5 h cloud resets; and how can the
near-threshold yield model be improved (discrepancies even for Si)?"
- RESET-PROOFING: (1) scripts/queue/resume_all.sh now manages only the ACTIVE queues 20-22 (finished 9-19 retired to
  resume_all_q9-19.sh: never relaunch them), with an flock; (2) .claude/settings.json SessionStart hook runs it on every session
  start/resume; (3) hourly scheduled check-in trig_01JCCPxAs6ru3zTtxBj1FfgH (":19 every hour") wakes this session, runs resume_all,
  commits mirrored results, writes up finished stages, then continues this list. Every queue step skips finished work; GW caches per
  q-point and mirrors ~/work/gw into dft/SrSn2As2/runs/gw/ every 15 min (restored if ~/work is wiped). Do not put the queue name in a
  shell command line that also runs resume_all (pgrep then sees it as "running").
- Q20 GW (dft/SrSn2As2/gw_run.py): G0W0@PBE at Gamma (8 bands), SOC added on the GW-corrected bands (C2DB method), As-p weight decides
  the ordering. Stages A K=4/100 eV/PPA (first answer), B K=6/150 eV extrapolated/PPA, C K=6/150x/full-frequency. Smoke test passed
  (4 ranks). Caveat: G0W0 corrects energies, not states; from an inverted PBE start a large opposite correction is the flip signal.
- Q21 transport (CCDarkSens patch 0003 + src/dmtargets/transport.py): sigma^2(z) = -A ln(1-bz) derived from eps, T, N_net, V, d
  (Si card reproduces A 803 um^2, b 6.5e-4/um); charge loss p(z) = exp(-sigma0^2/(2L^2)), L = sqrt(D tau) (C++ per-carrier in the
  cloud MCs; for the pattern analysis, which reads a precomputed Si efficiency csv, applied to P(n_e|E) by run_cpp_trial);
  depletion (V_fd, N_max) and SRH dark current (T needed). Regression: no-loss Si light limits = 2026-11-17 benchmark exactly (41
  masses). Charge-loss scans (Si light, 1 kg-yr pattern): L = 300/100/30/10/3 um -> mean survival 0.999/0.990/0.893/0.432/0.050,
  median limit x1.001/1.012/1.16/3.1/29 (max x1.003/1.03/1.7/4.1/39). Q21 DONE. Cards (src/analysis/transport_cards.py -> data/transport/cards.json): depletion is
  the showstopper for the Zintl targets (need N_net <~ 3e11 cm^-3 for 670 um, <~1e15 for 10 um films; crystals are 1e17-1e19);
  dark current needs ~64 K (SrCd2Sb2), ~4-5 K (SrSn2As2/Sb2). Material parameters marked ASSUMED in the script.
- Q22 ZrTe5 (specs/ZrTe5_newmaterial.yaml; dft/ZrTe5/ZrTe5_expt.cif, measured Cmcm cell, positions relaxed r2SCAN-D4): starts after
  GW stage A, 2 cores, nice. Why ZrTe5: well documented (ARPES/magneto-optics/transport), weak/strong-TI boundary like SrSn2As2, and
  a published DM reach (Hochberg et al. PRD 97, 015004 (2018)) to compare with.
- NEXT (in order): (1) write up GW stage A when done (HANDOFF, logbook, full_report_z2 + dft_summary), PR+merge; (2) when Q21 ends:
  transport section in full_report (+ figure of limits vs L, cards table), PR+merge; (3) when ZrTe5 validate/limits finish: compare gap
  with experiment (ARPES/magneto-optics: few-tens meV, sample-dependent) and the reach with Hochberg 2018; transport card for ZrTe5;
  (4) NEAR-GAP YIELD MODEL (user 2026-11-25 "start work on the model near the gap"; plan docs/theory/yield_model_next.md):
      - step 1 DATA: data/benchmarks/si_yield_data.json (src/analysis/si_yield_data.py): Lewis et al. arXiv:2410.13033 p1/p2 at
        3.3-7.75 eV for 163/213/233 K and eta vs E (with Canfield 300 K, Korde, WFC3 224 K, R-K/p100K model), read exactly from the
        vector figures of the arXiv source; Skipper eps/Fano (Rodrigues 3.749 eV / 0.119 at 5.9 keV 123 K; Botti 3.71 +- 0.08 eV,
        F < 0.31 at 99-150 eV, 130 K). Lewis: measured yield BELOW Canfield and below p100K (fitted to Canfield) under ~8 eV.
      - Q23: rebuild Si package + extended DOS (lost with ~/work), then src/analysis/yield_si_benchmark.py (cascade, p100K vs data ->
        data/benchmarks/yield_si_benchmark.json, latex/figures/yield_si_benchmark.png).
      - step 2 MOMENTUM CONSERVATION: src/dmtargets/ii_kspace.py (exact momentum+energy-conserving final-state phase space by 4-D
        FFT on a full DFT k-grid; tests reproduce the parabolic-band thresholds 1.5 Eg / 1.33 Eg); CascadeELF(ii_factor=...) multiplies
        the ionization rate by f(E) = min(r/r_inf, 1) (suppression only, high-E calibration untouched). Q24: Si PBE bands on 24^3 ->
        data/benchmarks/ii_si.json (thresholds) -> benchmark rerun with variant cascade_kc.
      - ALL MATERIALS (user: "can this be applied to more than Si? take the most recent low-yield measurement into account"):
        ii_kspace.full_grid_bands/factors_from_bands (any material; de/emax scale with Eg) -> src/analysis/ii_material.py and the
        chain option ionization.momentum_conserving {enabled, nk, n_cond} (opt-in, not a default key: finished workspaces keep their
        hash). Si (ii_si.json, N=24): electrons ionize from ~Eg (indirect gap: X valleys absorb the momentum; Kane's soft threshold),
        holes suppressed to ~1.4-1.6 eV (f_h 0.02 at 1.4, 0.12 at 1.6, 0.71 at 2.0 eV).
        Q25: rebuild Ge/GaAs/C/CdTe packages+DOS, factors for all 5 (N=20), then src/analysis/yield_fit_v7.py: fits A (random-k,
        pair energies), B (momentum-conserving, pair energies), C (momentum-conserving, pair energies + Lewis p2), D (random-k + Lewis).
        Adopt C as default if it fits both (then ionization.momentum_conserving on by default + new calibration D).
      - Si REFERENCE with the measurement: src/analysis/si_table_lewis.py -> data/si_ionization/p100K_lewis2025.csv and card variant
        'lewis2025' (Lewis 163 K p1/p2 at 3.3-7.76 eV, blend to p100K by 10 eV; <n> 4-25% below p100K at 4-9 eV). Si limits rescanned
        with both (src/analysis/si_lewis_scans.py -> cpp_scan_Si_<med>_<an>_<variant>_v2026-11-25.json). If it matters, switch the Si
        reference curve of every comparison (fig_sensitivity_all, 'x better than Si' numbers) to lewis2025 and say so in the reports.
        RESULT (2026-11-25 15:00): limits lewis2025/p100K: unchanged below 1 MeV (single-pair regime); 1.3-2 MeV weaker by x3-17
        (heavy pattern x17 at 1.26 MeV, x5.3 at 1.6, x2.6 at 2; light ne20 x4.8/x9.4/x3.1 at 1.3/1.6/2 MeV); 3-5 MeV x1.3-3; 10 MeV
        x1.0-1.3. At 1 MeV the ne20 limits are x0.3-0.4 STRONGER (more 1-e events). The 7.76-10 eV blend is ad hoc; the 1.3-2 MeV
        change comes from the measured 5-8 eV region. TODO: redo every 'x better than Si' number and fig_sensitivity_all with lewis2025
        (targets with their own yield vs a Si baseline that now uses the measured yield) and state it in full_report / dft_summary.
      - ITEMS a-f IMPLEMENTED (user 2026-11-25 "start trying all of these; set up code for g while they run"):
        a/b dmtargets/first_pair.QSplit (vertical / DM light ~q^-3 / DM heavy uniform) -> CascadeELF(first_pair=); c ii_kspace
        coulomb_grid + phase_space(recip, q0); d ii_kspace.loss_table -> CascadeELF(loss_table=); e CascadeELF(discrete_phonons=True,
        T_K) (absorption only above threshold: below it is dark current); f yield_fit_v7 posterior (D16/50/84 -> uncertainty
        variants). Q26: src/analysis/yield_variants.py (Si: base/kc/kc_vert/kcC_vert/kcC_vert_loss/kcC_vert_loss_T/kcC_dm_light/heavy
        vs Lewis; SrSn2As2: continuous vs discrete 4 K/140 K; smoke test: eps(2 eV) 0.186 -> 0.161 (4 K) / 0.154 (140 K), P(n>=2)
        at 4 Eg 0.44 -> 0.54/0.62). Narrow-gap measured data: research agent -> docs/theory/narrow_gap_yield_data.md.
      - ITEM g SCAFFOLD: dmtargets/eph.py (GPAW LCAO finite-displacement e-ph -> golden-rule rates per state -> energy tables ->
        CascadeELF(phonon_rates=) replaces D) and dmtargets/fullband_mc.py (carriers keep band and k; momentum-conserving ionization
        final states; tests on parabolic bands). Q27 (after Q26): eph_si.py rates/eval (first-principles rates vs D; cascade with NO
        fitted constant vs Lewis) and fullband_si.py (full-band MC vs Lewis). DECISION RULE for g: worth it if (i) the first-principles
        rates reproduce the 5 pair energies within ~5% without fitting, or (ii) the full-band MC is clearly closer to Lewis p2 than the
        best energy-only variant (rms p2 smaller by > the 163-233 K spread); otherwise keep the energy-only cascade with factors.
        e-ph workflow is untested end to end (GPAW API calls written from the 26.7 signatures): fix on first failure.
      - remaining order (details docs/theory/yield_model_next.md):
        (a) photon benchmark with a VERTICAL first pair (optical transitions from the DFT bands) so the Lewis comparison tests the
            cascade, not the JDOS split; (b) step 3, the DM first pair from the q-resolved transitions (heavy vs light mediator);
        (c) screened-Coulomb matrix element |M|^2 ~ 1/(q^2 eps(q))^2 in the momentum-conserving rate (still one FFT convolution);
        (d) momentum-conserving energy split of the products of an ionization (sample from the k-resolved phase space, not the JDOS);
        (e) narrow-gap physics: discrete phonon steps when hw ~ Eg (SrSn2As2: 24 meV vs 47 meV), phonon ABSORPTION at T, thermal
            carriers; validate on narrow-gap measurements (HgCdTe / InAs avalanche-photodiode impact-ionization thresholds and gain);
        (f) uncertainty band from a fit with the Lewis error bars (posterior over D and the threshold), propagated to the limits;
        (g) larger: first-principles e-ph rates (step 4) and a full-band Monte Carlo that tracks k.
  (5) GW stages B, C write-ups.

### 2026-11-19 (06:00 UTC): TB09 ZPR DONE; queue 19 finished; nothing running
- TB09+SOC Gamma gap (normal): pristine SC 28.0, ZG+ 81.4, ZG- 33.7 meV -> ZPR = +29.6 meV on the normal gap (i.e. -29.6 in the
  inverted-positive convention), seed spread 47.7 meV. r2SCAN: -10.7 +- 1.0 meV on the inverted gap. Both push towards normal ordering;
  neither flips. Verdict unchanged (strong TI; PBE/r2SCAN/HSE06 + ARPES). Files dft/SrSn2As2/runs/zpr_tb09/. Written into
  full_report_z2.tex (ZPR paragraph + table), dft_summary.tex, logbook.
- Possible next steps: more ZG configurations (4-6 seeds) or a 3x3x3 SC to cut the TB09 ZPR noise; HSE06 parity on 4^3 if compute
  allows; GW+SOC at Gamma would be the definitive calculation.

### 2026-11-18 (23:30 UTC): ARPES comparison written; TB09 ZPR last step running
- Reports now compare with experiment: Rong et al., Sci. Rep. 7, 6133 (2017) ARPES shows band inversion at Gamma (nu0=1, near critical
  point) -> agrees with PBE/r2SCAN/HSE06, not TB09. ARPES gives no gap size (occupied states only) and includes zero-point motion.
  Full text not fetchable here (nature.com auth redirect, pmc.ncbi.nlm.nih.gov not allowed); details from search abstracts only.
- TB09 ZPR: pristine supercell Gamma gap 28.0 meV (As-p VB/CB 0.60/0.02), zgp 81.4 meV (0.41/0.17). zgm was OOM-killed at SCF init
  (zgp calculator still in memory, ~7 GB/rank); relaunched 22:15 in a fresh process (gaps resume from zpr_SrSn2As2.json). If it OOMs
  again, run with 1 rank. ETA ~03:30 UTC 2026-11-19.
- Container restarts 23:57 and ~00:50 UTC each killed the zgm SCF (iter 12, iter 6); relaunched 01:10 via resume_all.sh. Mid-SCF
  checkpointing tested and REJECTED: GPAW (old calculator + attach(write, n)) resumes correctly (GaAs TB09 gap identical to 4 ueV)
  but the restarted SCF needs about as many iterations as a fresh one (checkpoint at iter 20/29 -> 23 more), because the mixer history
  is lost. The new-style reader cannot read old TB09 gpw files (missing 'ked'). ETA now ~06:00 UTC if no further restarts.

### 2026-11-17 (20:30 UTC): CCDarkSens REBUILT; QUEUE 18 (all-material rerun) DONE; HSE06 parity + QUEUE 19 running
- CCDarkSens C++ rebuilt by scripts/setup_ccdarksens.sh: micromamba (from conda.anaconda.org; micro.mamba.pm / api.anaconda.org are
  blocked) env `ccd` with ROOT 6.40.04 at ~/opt/mamba/root/envs/ccd; `git archive origin/ccdarksens` -> ~/work/ccd_build/src, patches 0001
  (elf grid) + 0002 (millicharge), GCC forced includes. Validated: Si light limits reproduce exactly
  (data/benchmarks/integration/cpp_scan_Si_light_rebuild_2026-11-17.json).
- Queue 18 (scripts/queue/run_queue18.sh; log ~/work/queue18.log; markers ~/work/q18/): ionization + ccdarksens + limits rerun for every
  material. GaAs eps 4.35 -> 4.03 eV (calibrated yield model); SrCd2As2 unchanged; SrCd2Sb2 (TB09+SOC workspace
  tb09_k886_r2z_ecut100_soc) eps 2.79 eV, Fano 0.12, 10.6x (heavy) / 12.8x (light) better than Si at 1 MeV, 1.7-2.2x at 2 MeV, limits
  from 0.20 MeV (the stored soc limits were stale, pre low-mass fix); SrSn2As2 base + densek_kp/wan/wan03 and SrSn2Sb2 base + densek_kp:
  limits unchanged (SrSn2Sb2 eps 0.1605 -> 0.1602 eV, MC noise).
- fig_sensitivity_all.py: SrCd2Sb2 now from the _soc workspace; figure, full_report and dft_summary tables updated.
- Running: HSE06 parity (SrSn2As2, 4^3, 400 eV; ~/work/z2/z2_srsn2as2_hse06_k4.txt), started 20:04. If its SCF pace implies > ~1 day,
  kill it: queue 19 (scripts/queue/run_queue19.sh, log ~/work/queue19.log) then runs HSE06 + r2SCAN parity at 2^3 (fallback; r2SCAN 2^3
  measures the k-grid error vs 8^3), then the TB09 ZPR (zpr_run.py, XC=tb09, ~/work/zpr_tb09). r2SCAN ZPR (Oct): -10.7 +- 1.0 meV.
  Queues 16-19 are in resume_all.sh.
- 2026-11-18: 2^3 parity: r2SCAN nu0=1 (Gamma gap 94 meV vs 47 at 8^3, same parities); HSE06 nu0=1 but impure parities (HSE06 splits
  symmetry-degenerate states by > 2 meV) -> z2_parity.py DEGTOL env (default 2e-3 eV); HSE06 2^3 rerun with DEGTOL=0.03 (TAG _deg30) in
  queue 19, then the TB09 ZPR. Container restart 01:00 UTC kept ~/work but resume_all.sh relaunched queues 10-16 (their logs were lost in
  the earlier rebuild) and queue 16 redid old work: killed, and "queue N finished" markers written to ~/work/queue{9..17}.log. If ~/work is
  wiped again, write those markers before running resume_all.sh.
- 2026-11-18 03:15: HSE06 Z2 SETTLED (2^3): DEGTOL did not fix the impurity (GPAW hybrid states are mixed inside the occupied subspace),
  so z2_parity.py now also counts N_odd from the parity operator on the whole occupied SOC subspace (nu0_trace; trace_n_odd_from_eigs is
  the robust per-TRIM count; validated Si 0, alpha-Sn 1). HSE06 2^3: nu0 = 1, N_odd 24/26/26/26 (same as PBE, r2SCAN), Gamma gap 384 meV
  inverted (r2SCAN on the same grid 94 meV). Verdict written into full_report_z2.tex, full_report and dft_summary: inverted, strong TI,
  TB09 the outlier. Merged as PR #77.
- TB09 ZPR (queue 19): GPAW 26.7 (pip, no working BLACS) fails for the 96-atom supercell with domain or band parallelism (assert c == 1;
  BLACSDistribution has no .desc). Fixed with k-point-only parallelism: GPAW_PAR env (JSON parallel dict, src/dftkit/gpaw_gap.py
  gpaw_parallel(), used by scf() and zpr_run.py), 2 ranks x OMP 2. ~2 min per SCF iteration; started 03:19 UTC, expect ~1 day.

### 2026-11-17: FRESH CONTAINER; Z2 parity done; full report written
- Container was rebuilt: ~/work and ~/opt were empty (all scratch data lost; repo intact). Environment setup script fixed to
  `if [ -d DM_target_mats ]; then (cd DM_target_mats && bash scripts/setup_env.sh $HOME/opt); fi` (it ran from the checkout parent);
  ran it by hand (exit 0). CCDarkSens C++ build (ROOT/micromamba) and the chain workspaces are NOT rebuilt.
- Z2 (Fu-Kane parity; dft/SrSn2As2/z2_parity.py, queue 17; outputs dft/SrSn2As2/runs/z2/): validated Si nu0=0, alpha-Sn nu0=1. SrSn2As2
  (expt structure, SOC, 8^3): PBE nu0=1 (Gamma gap 155 meV), r2SCAN nu0=1 (47 meV), TB09 nu0=0 (24 meV). Only Gamma differs (even/odd
  pair exchange); L, F, T identical. ~70 meV margin < calibration biases -> still undecided; needs HSE06/GW or ARPES (surface Dirac state).
  Uses official gpaw_data setups (LDA setups for TB09); GPAW_SETUP_PATH unset.
- latex/full_report.tex/.pdf (16 pp): everything from DFT methods to the CCDarkSens implementation; Z2 section in full_report_z2.tex.

### 2026-11-08 (15:10 UTC): QUEUE 16 FINISHED; nothing running
- SrSn2As2 kappa_bg (r2SCAN RPA+LF, expt structure, w_c 0.3): x 19.59 / 19.01 / 19.20, z 11.48 / 11.47 / 11.23 at 8^3 / 10^3 / 12^3 ->
  converged to ~2% (the old +40% was 4^3 -> 8^3 with the PBE-relaxed structure). Files in dft/SrSn2As2/runs/kappa. dft_summary updated.
- Disk filled at the 12^3 gpw (1.9 GB, mode='all'): rate caches in dmchain/*/densek_*/limits/*/rates* deleted (results in limits.json);
  queue 16 now deletes each gs_r2scan_expt_k*.gpw after its kappa run.
- r2SCAN-quality dense-k (0.3-0.7 eV) not done: bracketed at <= 25%; recommended skip. Largest remaining uncertainty: SrSn2As2 band
  ordering (r2SCAN inverted vs TB09 trivial) and the near-threshold yield.

### 2026-11-08 (07:30 UTC): QUEUE 16 (user: "run the next steps and keep them running")
- SrSn2Sb2 k.p splice DONE. r2SCAN+SOC lines (dft/narrow_gap_lines.py; KZ_FULL=0.338 for the 3-fold axis): indirect gap 32 meV is G->L,
  direct gap at L 1.41 eV; smallest direct gap 94 meV on the 3-fold axis at kz ~0.10 1/A (149 meV at G). 3D BHZ fit (x |k|<=0.06, z
  |k|<=0.15; rms 0.8/0.6 meV) -> ~/work/densek_sb2/bhz_sb2.json, kappa_bg 12.7 from the chain optical eps (isotropic). kp table
  (dense_k_elf.py kp with BHZ_JSON/NAME/OUTDIR) and splice (MATERIAL=SrSn2Sb2 srsn2as2_densek_splice.py kp) -> densek_kp limits.
  Light pattern: 30 keV 6.7e-40 -> 6.7e-38, 50 keV 7.0e-41 -> 4.2e-40, 100 keV 1.0e-41 -> 3.4e-41; floor 13 -> ~26 keV (direct gap:
  light DM cannot reach L). The chain's sub-26 keV reach was a coarse-grid artefact. sensitivity_all uses densek_kp for SrSn2Sb2.
  k.p is 1.7x above the 8^3 DFT at the 0.3 eV seam (edge of the fit range).
- Lane B (SrSn2As2 kappa_bg at 10^3, then 12^3; gpaw_eps.py in ~/work/SrSn2As2/gpaw) still running; queue16 is in resume_all.sh.
- Deferred: r2SCAN-quality dense-k for 0.3-0.7 eV (bracket shows <= 25% effect on the SrSn2As2 limits).

### 2026-11-06 (16:30 UTC): SrSn2As2 DENSE-k CHECK DONE (user: "do this")
- New: src/dmtargets/wannier_response.py (RPA from the PBE+SOC Wannier TB, two-level k grid 40^3 + 0.01 1/A ball, scissor to 47 meV,
  Re eps background calibrated to kappa_bg), dft/SrSn2As2/dense_k_elf.py (wannier/kp tables -> ~/work/wannier_elf/*.npz, checkpointed per
  q), src/analysis/srsn2as2_densek_splice.py (variants densek_kp / densek_wan / densek_wan03 = workspace copies + spliced package; run
  `python -m dmchain run specs/SrSn2As2_densek_<v>.yaml --force ccdarksens,limits`), src/analysis/fig_srsn2as2_densek.py.
- Wannier PBE model is unusable below ~0.7 eV (PBE inversion 147 vs r2SCAN 47 meV at Gamma: ELF 2-100x too high); above 0.7 eV it agrees
  with the 8^3 DFT within ~2x. Main variant c = k.p (<0.3 eV) + DFT (0.3-0.7) + Wannier (0.7-1.5 eV), |q| <= 0.6 1/A.
- Limits (light, pattern, 1 kg yr), chain -> dense-k: 20 keV 1.5e-36 -> 5.5e-38; 30 keV 2.1e-38 -> 3.8e-39; 100 keV 1.9e-41 -> 3.6e-41;
  1 MeV 6.0e-41 -> 9.3e-41. The 0.3-1.5 eV region moves limits <= 25% (also for the 0.3 eV upper bracket). The k-sampling issue sits at the
  gap onset. sensitivity_all now plots densek_wan for SrSn2As2. dft_summary.pdf section "Dense-k check" + Fig. srsn2as2_densek.
- Next: k.p splice for SrSn2Sb2 (needs a BHZ fit to its bands); r2SCAN-quality dense-k for 0.3-0.7 eV; converge kappa_bg.

### 2026-11-05 (11:45 UTC): SrSn2As2 FULL CHAIN DONE (queue 15)
- Response forced insulating (TB09 scalar 70 meV on 8^3, fractional occupations) and scissored to r2SCAN+SOC 47 meV; two broadening
  passes (eta 0.1/0.2). Resume fix: run_response skips a pass whose npz exists with identical settings.
- Ionization: eps 0.188 eV, Fano 0.39 (SrSn2Sb2: 0.16 / 0.41).
- CCD limits, 1 kg yr: lightest mass 15.8 keV (floor 13 keV). Pattern light: 2.9e-40 at 50 keV, 1.9e-41 at 100 keV, 1.7e-41 at 300 keV;
  heavy pattern 7e-39 at 1 MeV. Within ~2x of SrSn2Sb2 everywhere; worse than Si above ~3 MeV (n_e <= 20 cut), as for SrSn2Sb2.
- Updated: latex/figures/sensitivity_all.png (adds SrSn2As2; ideal panel now reads data/benchmarks/ideal_reach_check.json because the
  Si/SCS rate caches were deleted), latex/dft_summary.pdf, latex/dft_summary_slides.pdf. Small outputs in data/dmchain/SrSn2As2/newmat.
- Nothing is running now. Queues 9-15 are all finished.

### 2026-11-04 (08:35 UTC): SrSn2As2 response bug fixed and restarted
- Relaxed SrSn2As2 was the 15-atom hexagonal R-3m cell: response full diagonalisation ~46 h on 1 core, and nbands 70 < 72 occupied
  (would have had no conduction bands). This was also the cause of the earlier OOMs. Fix: dmchain.stages.to_primitive (via
  atoms_from_ws: 5 atoms, other materials unchanged) + nbands guard (n_occ + 32) in dftkit.gpaw_elf.ground_state. Response is back on
  2 ranks; queue 14 rerun 3 started 08:34. Relax/validate were done in the 15-atom cell (same structure; their results stand).
- Write-ups added: latex/dft_summary.pdf (7 pp document), latex/dft_summary_slides.pdf (beamer). PRs #66-#68 merged.

### 2026-11-03 (late): millicharge clarifications + summary figure; SrSn2As2 response on 1 rank
- User learned that halo millicharge = the existing ultralight-mediator benchmark (same rate; sigma_e <-> Q). README now has a "read this
  first" note plus a massless vs massive dark-photon section (also in LaTeX). rates.dRdomega has m_med_eV (propagator [q^2/(q^2+m^2)]^2).
  New 6-panel figure: millicharge/scripts/plot_summary.py -> results/millicharge_summary.png (in PDF as Fig. summary). PRs #64, #65 merged.
- Open idea, not started: atmospheric MCP track search at DAMIC-M (genuinely new for Skipper-CCDs).
- SrSn2As2: response OOM-killed twice at 2 ranks -> spec stage_cores response: 1; queue 14 rerun 2 running (started 18:27 UTC).

### 2026-11-03 (17:00 UTC): millicharge/ module (first-principles halo MCPs) + limits; SrSn2As2 chain in response stage
- millicharge/ (user request):
  - Lindhard rate from the loss function (screened); identical to the light-mediator rate at sigma_e(Q) (test, 2%).
  - Freeze-in Omega(Q, m) via the Boltzmann equation (e, mu annihilation + transverse plasmon decay): within 0.74-1.35 of the
    published relic line.
  - Overburden ceiling ~5e-7 (irrelevant).
  - CCDarkSens patch: model.type 'millicharge' + grid axis 'Q', applied to ~/work/ccd_build and rebuilt.
- Screening: the unscreened (QEdark-like) rate is too high by 2.5-19x (Si, 100 -> 0.5 MeV).
- Limits (1 kg yr): Si pattern Q < 1.6e-13 (all DM), 1.7e-12 (frozen-in). SrSn2Sb2 from 15 keV, below the relic line from ~20 keV.
- docs/theory/millicharged_dm.md: literature + back-of-envelope (DAMIC-M 2025 recast Q < 6.7e-12; atmospheric MCPs not
  competitive).
- SrSn2As2 SOC gaps: PBE 42, r2SCAN 47 (direct 60), TB09 16 meV. Response target is r2SCAN (queue 14).

### 2026-11-02 (22:45 UTC): SrCd2As2 FULL CHAIN DONE (queue 12)
- Relaxed P-3m1, a 4.460 c 7.417 (r2SCAN-D4). SOC gaps (direct at G): PBE 0.11, r2SCAN 0.59, TB09 0.99 eV. Response target is TB09
  (in SrCd2Sb2, expt 0.63 eV: r2SCAN 73% low, TB09 34% low), so the true gap may be ~1.5 eV.
- Ionization: eps 3.45 eV, Fano 0.09 (Si-like). Lightest mass with a limit 0.316 MeV, same as Si.
- Si/SrCd2As2 ratios: 0.2-0.6 at 1 MeV (i.e. 2-5x weaker than Si); 0.4-3.7 at 10-100 MeV. No advantage over Si for DM-electron
  scattering.
- Queue 13 (SrSn2As2 retry) started 22:41.

### 2026-11-02 (18:45 UTC): SrSn2Sb2 FULL CHAIN DONE (queue 11); CCD limits on a 10 keV-1 GeV grid
- Ionization: eps 0.16 eV (first-principles cascade, 5 Eg), Fano 0.41. Empirical alt models give 0.8 / 1.9 eV (outside their range).
- CCD limits, 1 kg yr: lightest mass 12.6 keV. Pattern low-DC light: 1.8e-39 at 25 keV, 7e-41 at 50 keV, 1e-41 at 100 keV.
  Above ~3 MeV it is worse than Si (n_e > 20 cut).
- Narrow-gap specs (SrSn2Sb2, SrSn2As2): limits.masses_MeV logspace [0.01, 1000, 51].
- latex/figures/sensitivity_all.png updated. Now running: queue 12 (SrCd2As2 retry), then queue 13 (SrSn2As2).

### 2026-11-02 (13:40 UTC): FIRST SrSn2Sb2 REACH (ideal detector, SPLENDOR Fig. 9 setting) from the chain package (response done)
- Light mediator, 1 g yr: reaches 11.5 keV (kinematic floor 9 keV for 32 meV). Minimum ~3e-39 cm2 at 50-100 keV. Eu5In2Sb6 (SPLENDOR)
  ~8e-39; our SrSn2As2 k.p+DFT model ~4e-39.
- Heavy mediator: 1e-28 at 11.5 keV, 5e-34 at 100 keV. Si and SrCd2Sb2 start at 0.3 / 0.2 MeV.
- src/analysis/ideal_reach_srsn2sb2.py -> latex/figures/splendor_compare_srsn2sb2.png, data/benchmarks/ideal_reach_srsn2sb2.json.
- Caveats:
  - 8^3 RPA with eta-extrapolation near a 32 meV gap.
  - SOC correction factor (8.5x at 0.1 eV) not applied here.
  - CCD (ne20 / pattern) limits from the chain are not meaningful for a 32 meV gap.

### 2026-11-01 (02:30 UTC): response fix for SOC-only gaps; SrSn2Sb2 response failed ("no band gap" for the eshift)
- Scalar TB09 bands overlap (gap only with SOC), so GPAW's response saw a metal and refused eshift.
- run_response now forces integer band-index occupations (lowest N/2 bands) and applies an eigenvalue scissor to the target
  (forced_insulating flag in response.npz). Validated on alpha-Sn: scalar gap -0.21 eV -> 0.050 eV and ELF onset at 0.050 eV.
- Queue: SrCd2As2 is running (queue 10). Queue 11 runs SrSn2As2, then a full SrSn2Sb2 rerun (response onward).

### 2026-10-31 (22:00 UTC): SrSn2Sb2 SOC gaps: PBE 7 meV, r2SCAN 32 meV (JHU 20-30), TB09 6 meV (indirect G->L); direct 0.14-0.20 eV
- HSE06 dropped from validate for the 3 screening specs (~2.5 h/SCF iteration). Response gap target = r2SCAN+SOC (from_validation).
- Caveat: an 8^3 RPA with 0.05-0.1 eV broadening cannot resolve the 32 meV threshold; the keV region needs a k.p splice (as for
  SrSn2As2).

### 2026-10-31 (00:55 UTC): SrSn2Sb2 relax OOM-killed (gpaw rank 3.7 GB x4, cgroup ~15 GB) at fmax 0.0063 in the r2SCAN-D4 cell relax
- Fix: SrSn2Sb2 spec relax.auto.fmax 0.0065 (screening); rerun in a fresh process via scripts/queue/run_queue9b.sh. Queue 10 now
  waits for "queue 9b finished", and resume_all.sh handles 9b.
- Memory grows over long single-process BFGS runs (gentle retry = more bands). Watch the HSE/validate stage for OOM too.

### 2026-10-30 (01:15 UTC): QUEUES PAUSED IN PRACTICE; hourly check-ins stopped
- The container restarts within ~5 min of the session going idle, so relaunches from check-ins make no progress.
- SrSn2Sb2 r2SCAN cell relax is at fmax 0.0106 (step 5, 23:59). Its next stages are r2SCAN-D4, validate, response, soc, ...
- To continue: `scripts/queue/resume_all.sh` while the session is active, or run on the user's machine/cluster. Waiting for the
  user's choice.

### 2026-10-29 (21:05 UTC): CONTAINER RESTART killed queues 9-11 at ~17:01 (files kept); relaunched
- After any restart run `scripts/queue/resume_all.sh` (idempotent). Autorelax resumes from its .traj/.json; stages are hash-cached.
- The container restarted a few minutes after the session went idle, so long queues only survive while the session is active.

### 2026-10-29 (17:00 UTC): Ge cross-check (user: "even Ge would do better")
- src/analysis/ideal_reach_check.py: ideal reach (1 kg yr, 3 events, no background) for Si, Ge and SrCd2Sb2 from our packages, and for
  Si and Ge from DarkELF's published tables, all through the same rate code.
- Our Si and Ge reproduce DarkELF within ~1.2-1.5x above 0.6 MeV.
- SrCd2Sb2 vs Ge: about equal above 0.6 MeV. SrCd2Sb2 is better near threshold (0.2-0.4 MeV): 2-70x vs our Ge, up to ~500x vs
  DarkELF's Ge.
- Ge itself equals Si above ~0.6 MeV in DarkELF's own table.
- Conclusion: SrCd2Sb2 is a Ge-class target, which is physics (gap 0.63 vs 0.67 eV), not a chain error. Big leftward gains need
  tens-of-meV gaps (SrSn2As2/SrSn2Sb2 class).

### 2026-10-29 (16:30 UTC): SPLENDOR paper read in full; like-for-like comparison figure
- User concern: SrCd2Sb2 barely shifts left vs Si, unlike SPLENDOR's Eu5In2Sb6 (reach to ~18 keV).
- Answer: the floor scales with the gap (m_min = 2Eg/v_max^2, their Fig. 1). Eu5In2Sb6 is 60 meV and SrCd2Sb2 is 0.63 eV, so the
  floors are 17 keV vs 178 keV (Si 314 keV).
- In their exact Fig. 9 setting our SrSn2As2 model (45 meV) reaches 13 keV, with ~4e-39 at 100 keV vs their ~8e-39: the chain
  reproduces SPLENDOR.
- latex/figures/splendor_compare.png (src/analysis/fig_splendor_compare.py); notes in docs/theory/00_literature_notes.md.

### 2026-10-29 (15:30 UTC): SrSn2As2 FULL CHAIN QUEUED (queue 11); all-materials sensitivity figure
- specs/SrSn2As2_newmaterial.yaml (COD 1008468, autorelax mode both, SOC on, 0.1 MeV grid) runs via scripts/queue/run_queue11.sh. It
  waits for queue 10 (SrCd2As2), then refreshes the SrSn2Sb2 limits on the new grid. Logs: ~/work/queue11*.log.
- Caveat: the DFT k-grid cannot resolve a ~45 meV gap. The full-chain SrSn2As2 will not reproduce the keV reach of the k.p+DFT model
  (data/calculations/srsn2as2_full_elf_reach.json: ideal 3-event detector, no background).
- latex/figures/sensitivity_all.png (src/analysis/fig_sensitivity_all.py):
  - Top: CCD projections for Si, SrCd2Sb2 and GaAs. The GaAs limits were rerun on the new grid, but its ionization/ccdarksens stages are
    STALE (older yield calibration).
  - Bottom: ideal-detector reach for Si, SrCd2Sb2 and the SrSn2As2 k.p model.

### 2026-10-29 (14:45 UTC): LOW-MASS REACH FIXED (user flagged: no left shift vs Si)
- Three limits-step bugs, none in DFT/yield physics:
  - (1) The mass grid started at 0.5 MeV, and the figure cut the curves at 0.9 MeV.
  - (2) CCDarkSens samples dR/dE at the centres of 0.25 eV bins and zeroes any centre past the file end, which killed narrow light-DM
    spectra.
  - (3) P(n_e|E) nodes every 0.05 eV ramped P(1|E) across the gap.
- Fixes:
  - run_cpp_trial: DE_EV = 0.01 eV for both rate files and C++ bins (rates go in rates_dE0.01/), plus threshold_table() (gap rows;
    P1 = 1 on [Eg, 2Eg)).
  - spec.py limits defaults: masses logspace [0.1, 1000, 41], sigma_exp [-46, -20, 105].
  - fig_sensitivity: no mask, drops UL >= 1e-21.
- Result: lightest mass with a limit SCS 0.20 MeV vs Si 0.32 MeV (kinematic 0.18 / 0.31). Si/SCS at 0.5 MeV 6-37x, at 1 MeV 10-25x.
- The earlier "0.7 MeV = MC noise" note is WRONG. At 0.5-0.65 MeV the ne20 analysis' profiled dark current is degenerate with the signal
  (both n2/n1 ~ 1e-3).
- Si reference rerun: cpp_scan_Si_*.json; old copies are *_pre_lowmass_fix.json. SCS limits rerun; old: limits_pre_lowmass_fix.json in
  the workspace.
- TODO: rerun limits for SrSn2Sb2 (queue 9 started with the old defaults) and for anything else with limits. SrCd2As2 (queue 10) picks
  up the new defaults.

### 2026-10-28 (21:30 UTC): QUEUE 8 DONE (Froehlich + SOC in the main result); nothing running
- Froehlich polar phonons (CascadeELF frohlich=, yield_fit_v5.json): D 5.8e8, rms 4.3%, LOO 6.3% (round 4: 4.7%, 6.4%); per-material D
  spread (x2.5) unchanged -> opt-in only (ionization.frohlich {eps_inf: x|'auto', eps0, hw_LO_eV}). SrCd2Sb2 eps0 unknown: <=2% effect.
- SOC is in the SrCd2Sb2 main result (specs/SrCd2Sb2_ecut100_k886.yaml soc.enabled): eps 2.69 eV (2.63-2.82), Fano 0.12; limits vs SOC-off
  1.3-1.9x weaker at 1 MeV, <=1.3x at 10-100 MeV. vs Si: 7-18x better at 1 MeV, 2.4-5x at 2 MeV; 10-100 MeV ne=1-20 3.3x (heavy) /
  1.5x (light), pattern ~2x worse. 0.7 MeV limits are MC-noise dominated (kinematic edge): quote from 1 MeV.
- Summary (results_summary_2026-10-28.pdf) and T10 updated. Note: yield_fit_v5's SrCd2Sb2 numbers used the SOC-corrected loss function.

### 2026-10-28 (14:45 UTC): YIELD ROUND 4 = FIRST-PRINCIPLES CASCADE (default); queue 7 done, nothing running
- CascadeELF (dmtargets.ionization): ee rates from the material's own loss function (dielectric inelastic mean free path), phonons by a
  deformation potential D = 6.0e8 eV/cm (one parameter). Pair energies rms 4.7%, LOO 6.4%; Fano (0.084-0.121) and the Si near-threshold
  yield predicted. dmchain ionization.model = 'elf' (needs the material's _lq package; alt_models rk, const kept as variants).
- SrCd2Sb2 (8x8x6): eps 2.52 eV (2.47-2.65), Fano 0.12, P(n>=2|3 eV) 8%. vs Si: 7-25x better at 1 MeV, 3-9x at 2 MeV; 10-100 MeV
  ne=1-20 2-4x better, pattern ~2x worse. Yield uncertainty now <= 40% on the limits (was ~100x).
- Calibration loss functions: specs/yieldcal_{GaAs,C,CdTe}.yaml; fit: src/analysis/yield_fit_v4.py -> data/benchmarks/yield_fit_v4.json.

### 2026-10-28 (12:30 UTC): QUEUE 6 DONE; results summary + T10 + DFT guide written
- Yield round 3 (yield_fit_v3.json, + Si p100K near-threshold yield): golden-rule A = 1.15e4, E_th = 1.4 E_g is the chain default
  (LOO 13.8%, Si eps 3.72 eV); SrCd2Sb2 eps 3.23 eV, P(n>=2|3 eV) 0.3% vs 45% (const). Si cannot discriminate the models.
- SrCd2Sb2 8x8x6 limits (default yield): ~Si at 1-2 MeV (0.7-1.6x); 10-100 MeV ne=1-20 heavy 2.2-2.8x better, light ~1x, pattern
  0.4-0.7x. Constant model: 7-180x better at 1-2 MeV.
- soc stage (dftkit.soc_jdos) reproduces the standalone estimate (1 MeV limits 1.5-1.9x weaker); off by default.
- Docs: latex/results_summary_2026-10-28.pdf (13 pp), report T10 (latex/parts/T10_chain_round2.tex), latex/dft_guide_2026-10-28.pdf.
- Open: near-threshold yield of narrow-gap materials (needs a measurement); JHU structures.

### 2026-10-28 (10:35 UTC): QUEUES 5/5b/5c DONE, nothing running
- GaAs as a new material, end to end (specs/GaAs_newmaterial.yaml): lattice +0.06%, auto gap 1.398 eV (-8%; auto = mean(TB09, HSE06)
  after HSE06 alone was -19%), Ga/As 3d from own DFT within 0.7 eV, eps 4.35 eV (+4%), limits computed. Fixed on the way: profile now
  relaxes the full cell; HSE06 band count; HSE06 reference grid gap before setup switches; no offset on valence s shells.
- Yield round 2 (data/benchmarks/yield_fit_v2.json): DOS complete to ~60 eV + free-electron tail; golden-rule model (CascadeRK) rms 6.9%,
  LOO 11.6%, Fano 0.08-0.105 -> chain default (A = 46416, E_th = 1.8 E_g). Constant model: rms 13%, LOO 19%. SrCd2Sb2 eps 2.91 eV (rk) vs
  1.95 (const). Near-threshold yield of narrow-gap materials is model dependent: P(n>=2 | 3 eV) 1% vs 68%; cards carry alt_const variant.
- SrCd2Sb2 production now tb09_k886_r2z_ecut100 (8x8x6; 10x10x8 changes >= 1 MeV totals by <= 2%). Si/SrCd2Sb2 limit ratio:
  1-2 MeV 1.0-2.6x (rk) vs 8-355x (const); 10-100 MeV: ne=1-20 analysis ~3-6x better, low-dark-current pattern ~2x worse.
- SOC (soc_jdos.py, spin-allowed counting): SOC halves the near-threshold joint DOS of SrCd2Sb2 (0.5-0.6 to 2 eV above the gap);
  SOC-corrected limits 1.5-1.8x weaker at 0.7-1 MeV, <5% above 5 MeV (soc_correction_SrCd2Sb2.json; variant, not default).
- Si tetrahedron vs eta -> 0 at 3 q (tetra_check_Si.json): agree within 0-30% >= 2 eV above the gap; default unchanged. Full
  tetrahedron response is impractical (> 2 h per low-symmetry q).
- Biggest open item: near-threshold yield of SrCd2Sb2 (ask JHU for a low-energy single/multi-electron measurement). Next candidates:
  near-threshold constraint in the yield fit (Ge/InSb photon quantum-yield data), SOC variant into the chain, LaTeX write-up of round 2.

### 2026-10-28: ONE-COMMAND CHAIN + QUEUE 5 running (user goal this week: one function, then improve DFT + yield limits)
- dmchain now runs structure -> relax -> validate -> response -> package -> large_q -> ionization -> ccdarksens -> limits with one
  `python -m dmchain run SPEC`. New stages: large_q (IA tail; levels table/auto + spec binding_eV), limits (CCDarkSens C++ via
  integrations/ccdarksens/run_cpp_trial.run, per analysis x mediator x yield variant; skipped with a note without the ROOT build).
  `profile: new_material` (autorelax pbesol/r2scan/r2scan-d4 + rattle, validate 4 functionals, gap_target 'auto'). Yield default
  calibration = 5-material fit + LOO variants. Tests: src/tests/test_dmchain.py (24 pass in total).
- Verified on specs/SrCd2Sb2_ecut100.yaml (9.7 min with cached response): large_q reproduces the _lqcal package exactly; C++ limits
  equal the earlier ones within ~10% at 10-100 MeV; at 1 MeV 3.7x stronger, from the new yield calibration (lower threshold).
- Found: earlier yield DOS stopped at 9 eV (SrCd2Sb2) / 20-25 eV (others) above the CBM -> uniform energy sharing above. Fix: more
  bands + free-electron tail (ionization.dos_from_gpaw_ext/extend_dos; stage caches dos_target_x.npz). New CascadeRK (golden-rule
  rates from the DOS) to compare with the constant-probability model.
- New: dmtargets/semicore.py (own-TB09 semicore levels, large_q levels: auto), gpaw_elf.scissor_eigenvalues (tetrahedron + scissor),
  src/analysis/{yield_dos_ext,yield_fit_v2,soc_jdos}.py.
- QUEUE 5 (scripts/queue/run_queue5.sh, log ~/work/queue5.log, markers ~/work/q5): extended DOS (6 materials) -> yield refit
  (data/benchmarks/yield_fit_v2.json) || SOC joint DOS (soc_jdos_SrCd2Sb2.json) -> GaAs new-material end-to-end (specs/GaAs_newmaterial.yaml).
  After it: set the ionization default model/calibration from yield_fit_v2, rerun SrCd2Sb2 ionization+limits, Si tetrahedron check,
  SrCd2Sb2 response k-convergence (8x8x6).

### 2026-10-27 (late): WRITE-UP DONE; next steps proposed (awaiting user choice)
- LaTeX: new report T9 (latex/parts/T9_structures.tex: autorelax, lattice table, QHA, D4, MACE), T7 update (all-gaps + JHU overlay
  figures), T8 update (semicore levels, yield transferability, QCDark2 not feasible), logbook entries 10-25/26 and 10-27. main.pdf 183 pp.
- New results summary latex/results_summary_2026-10-27.pdf (12 pp, both materials + structures + C++ projections; source results_summary.tex).
- Figure script src/analysis/fig_lattice_accuracy.py. Overleaf zip rebuilt.
- Proposed next steps (docs/plan_next_runs.md "Next steps 2026-10-27"): N1 JHU XRD/CIF + their code settings; N2 SrCd2Sb2 gap shortfall
  (SOC magnitude check, HSE06/G0W0 at r2SCAN z); N3 ZPR convergence (3x3x3) + SrCd2Sb2 ZPR; N4 yield of SrCd2Sb2 (measurement or
  first-principles impact ionization); N5 CCDarkSens adoption items P3; N6 QCDark2 on a cluster.

### 2026-10-27 (evening): QUEUE 4 DONE
- R2: Zintls +0.4-0.5% (a), +0.4% (c) at 300 K. R1: MACE alone ~1% (Si +0.16 ... SrCd2Sb2 a +1.32%); pre-relax gave no DFT speedup on
  SrCd2Sb2 from the measured lattice (z 5 vs 4, cell 18 vs 12 steps). R4: r2SCAN-D4 static SrCd2Sb2 a +0.45% c +0.20%, SrSn2As2
  a +0.53% c +0.25%; with 300 K a +0.9-1.0%, c +0.6%. Summary: data/benchmarks/autorelax_validation.md.
- GPAW memory grows over long relaxations (SrSn2As2 r2SCAN-D4 OOM at step 14, 4 ranks x 3.5 GB); resume from the best frame works.
- New figures: latex/figures/srcd2sb2_gaps.png (all SrCd2Sb2 gaps), srcd2sb2_bands_vs_jhu.png (digitized JHU r2SCAN: no SOC; their
  CB 0.1-0.2 eV above ours, valence identical).
- Nothing running.

### 2026-10-27 (afternoon): QUEUE 4 (R2 -> R1 -> R4 -> tables) running
- ML potentials: micromamba env 'mlip' (CPU torch from conda-forge; download.pytorch.org blocked); MACE-MATPES-r2SCAN-0 works (Si 5.4395 A),
  PET-MAD not (Hugging Face 403).
- R2 src/dftkit/thermal_lattice.py (QHA with MACE, only Delta a/a, Delta c/c used): Si +0.10% (0 K) / +0.08% (300 K), GaAs +0.09/+0.17%,
  Ge +0.12/+0.27%. Bug fixed on the way: phonopy free energy kJ/mol -> eV had an extra 1e-3. SrCd2Sb2 + SrSn2As2 (25-point (a, c) grids) running.
- R1: src/dftkit/mlip_prerelax.py + autorelax option `mlip: {model: ...}`; MACE GaAs 5.698 A (+0.8%). R4: autorelax functional
  'r2scan-d4' (dftd4 4.3.0 + ASE SumCalculator), specs/autorelax/{SrCd2Sb2,SrSn2As2}_d4.yaml start from the r2SCAN cells.
- Queue 4b (scripts/queue/run_queue4b.sh) waits for QUEUE4_R2_DONE, then R1 checks and R4. Relaunch both after a restart.
- T3/T6 updated with the computed SrSn2As2 ZPR.

### 2026-10-27: QCDark2 SrCd2Sb2 cross-check (G1b) STOPPED as not feasible here
- PySCF PBE SCF never converged (def2-SVP+ECP, k 2^3): 50 cycles/38 min plain; 200 cycles/2 h with 0.25 Ha level shift (dE 4e-7, |g| 6e-3).
  Also: checkpoint restart -> 14 GB OOM kill (restart now opt-in in src/analysis/run_qcdark2.py; PySCF memory capped at 8 GB).
  QCDark2 assumes an insulator (no smearing); SrCd2Sb2 is nearly gapless in PBE. A full run (dense k + eps) would need a cluster.
- Nothing running now. Queue 3 finished; autorelax validation done; next candidates: R2 (zero-point/thermal lattice), R1 (MLIP
  pre-relax), R4 (r2SCAN-D4), T3/T6 tables with the ZPR.

### 2026-10-26 (22:50 UTC): disk cleanup, QCDark2 probe relaunched
- First probe run died after 9 min: disk allowance full (QCDark2 writes large temp HDF5 in /tmp). With the user's OK deleted: QE
  wavefunction scratch (~/work/SrSn2As2/tmp, ~/work/qe_soc *.wfc*/mix), HSE .gpw checkpoints (~/work/hse), my temp .mrp.h5 copies in
  /tmp, micromamba package cache. Free space 3.4 -> 16 GB. Those QE/HSE runs can no longer be restarted (results kept).
- Container restarted again before the relaunch; probe relaunched 22:49 UTC (~/work/run_probe.sh).

### 2026-10-26 (late night): autorelax validation COMPLETE; QCDark2 probe running
- Summary table: data/benchmarks/autorelax_validation.md. GaAs: PBE +1.64%, PBEsol +0.13%, r2SCAN +0.13% (gentle-SCF retry worked;
  rattle test now always gentle).
- QCDark2 probe: needed numba (pip installed), per-element basis syntax (Sr:def2-svp,...), and a wrapper for a string-ECP logging
  bug (src/analysis/run_qcdark2.py). Running since 19:55 UTC (~/work/run_probe.sh, log ~/work/qcdark2_srcd2sb2/probe.log, 4 h cap).

### 2026-10-26 (night): SrCd2Sb2 autorelax DONE; GaAs rerun + QCDark2 probe running
- SrCd2Sb2 (vs quoted a 4.704, c 7.822 A): PBEsol cell a -0.07% c -1.31%; r2SCAN cell a +0.90% c +0.73% (same pattern as SrSn2As2:
  PBEsol short c, r2SCAN ~+0.8% isotropic). z at quoted lattice reproduces the manual T7 relaxations to <=0.002 A (r2SCAN Cd 0.63134,
  Sb 0.25101). Rattle stable, P-3m1 kept. Data data/dmchain/SrCd2Sb2_autorelax/v1.
- Q4 probe failed (rc 127: /usr/bin/time not installed) -> ~/work/run_probe.sh (scripts/queue/run_probe.sh) reruns it after GaAs.

### 2026-10-26 (evening): SrSn2As2 autorelax DONE; GaAs retry fix; SrCd2Sb2 running
- SrSn2As2 (vs COD 1008468; hexagonal a 4.204, c 26.728 A): positions at measured lattice max error PBE 0.020, PBEsol 0.009,
  r2SCAN 0.007 A. Cells: PBE a +1.65% c +1.90% V +5.3%; PBEsol a +0.22% c -0.99% V -0.55%; r2SCAN a +0.89% c +0.90% V +2.7%
  (r2SCAN keeps c/a, PBEsol the volume). Data data/dmchain/SrSn2As2_autorelax/v1.
- Fixes: BFGS cell maxstep 0.05 + resume from lowest-energy frame (r2SCAN overshoot 9.312 -> 9.679 A); gentle-SCF retry (Mixer 0.05,
  130% bands) after GaAs r2SCAN cell cycle 1 failed in GPAW Fermi-level root finding. GaAs rerun waits for SrCd2Sb2
  (~/work/rerun_gaas.sh = scripts/queue/rerun_gaas.sh).

### 2026-10-26 (midday): autorelax validation in progress
- Si DONE (data/dmchain/Si_autorelax): PBEsol +0.14%, r2SCAN +0.35%, PBE +0.82% vs 5.431 A; symmetry kept; rattle stable.
- GaAs failed (gpaw-setup inside MPI env) -> fixed in autorelax (MPI env stripped, semicore cores); rerun scheduled after SrCd2Sb2
  (~/work/rerun_gaas.sh, waits for "Q3 autorelax SrCd2Sb2 end" in ~/work/queue3.log).
- SrSn2As2 partial (data/dmchain/SrSn2As2_autorelax/partial): conv 600 eV / 11^3 k. Positions at measured lattice, max error vs
  COD 1008468: PBE 0.020 A, PBEsol 0.009 A (r2SCAN running). Cell: PBE dV +5.3% (a +1.9%), PBEsol dV -0.55% (a -0.9%, alpha 26.62
  vs 26.32 deg). After restart: relaunch `nohup bash scripts/queue/run_queue3.sh &` and `nohup ~/work/rerun_gaas.sh &` (both resume).

### 2026-10-26: ZPR DONE; queue 3 at Q3 (autorelax)
- SrSn2As2 ZPR(Gamma) = -10.7 +- 1.0 meV (r2SCAN+SOC gap: pristine 42.8, ZG +/- 32.6/31.6 meV, all inverted; 2x2x2 SC, PBE fc).
  Shrinks the inversion by ~11 meV -> HSE06 inverted 11 -> ~0 meV (critical), r2SCAN ~28 inverted, TB09 ~24 trivial (assuming the
  same-sign shift of the inversion parameter). data/benchmarks/zpr_SrSn2As2.json; logbook entry. T3/T6 tables not yet updated.
- Queue 3 advanced at 07:15 UTC: Q3 autorelax Si running (then GaAs, SrSn2As2, SrCd2Sb2), then Q4 QCDark2 probe.

### 2026-10-25 (night): ZPR crash fixed, queue restarted
- ZPR pristine supercell DONE (SrSn2As2 Gamma gap 42.8 meV, inverted; zpr_SrSn2As2.json). Crash at 21:56 UTC: phonopy compact force
  constants (5,40,3,3) from phonopy_fc_k3.yaml rejected by the supercell Phonopy -> fixed in dftkit.zpr.zg_displacements (expand to
  full). ZPR restarted 23:09 UTC (displaced supercells next).
- Queue 3 had stalled: its ZPR check (pgrep -f zpr_run.py) matched a stale tool shell whose command text contained the name. Killed
  it, relaunched the queue with anchored patterns (23:10 UTC). Lesson: pgrep patterns must not match the launching shell's text.
- Research report on lattice relaxation: docs/research/lattice_relaxation_methods.md (plan items R1-R4).

### 2026-10-25 (evening): QUEUE 3 + AUTORELAX
- New src/dftkit/autorelax.py (dmchain relax mode 'auto'): PAW auto-generation, spglib symmetry, ecut/k convergence ladder, PBEsol +
  r2SCAN (z + cell, basis rebuilt until dV<0.1%), restartable (JSON per step, BFGS traj), rattle test, report vs reference
  lattice/positions. Si smoke OK (PBEsol +0.21%, PBE +0.88%). Improvement list: docs/dft_improvements.md.
- Queue 3: scripts/queue/run_queue3.sh (relaunch after restarts: `cd ~/DM... && nohup bash scripts/queue/run_queue3.sh &`), log
  ~/work/queue3.log. Q1 semicore TB09 DOS (src/analysis/semicore_levels.py), Q2 yield universality (src/analysis/yield_universality.py),
  Q3 autorelax specs/autorelax/{Si,GaAs,SrSn2As2,SrCd2Sb2}.yaml (after ZPR), Q4 QCDark2 probe specs/qcdark2/SrCd2Sb2_probe.in.
- Yield (Q2 DONE, data/benchmarks/yield_universality.json): joint fit Si/Ge/GaAs/diamond/CdTe r=19.6, Eth/Eg=1.6 (interior of
  wider grid), rms 12%; leave-one-out rms 19% (Ge -25%, CdTe -25%, diamond +23%, Si +10%, GaAs +5%). One (r, Eth/Eg) cannot fit
  Ge and diamond together -> missing physics. SrCd2Sb2 eps 1.96 eV, LOO band 1.77-1.96 -> quote 1.96+-0.37 eV (Klein 2.55).
- Semicore (Q1 DONE): TB09 underbinds 3d by 3.7-4.8 eV (Ge, Ga, As), Cd 4d by 1.4-1.9 (CdTe), Te 4d by 3.2. SrCd2Sb2 calibrated: Cd 4d
  11.0+-0.5, Sb 4d 32.2, Sr 4p 19.8+-1.5 eV (data/benchmarks/semicore_levels.json); package *_lqcal.mrp.h5 (heavy -7-9% vs literature levels),
  now in the SrCd2Sb2 card.

### 2026-10-25: OPEN ITEMS DONE (C++ scans, large-q tail G4, yield gap convention)
- C++ CCDarkSens: ROOT via micromamba env ~/opt/mamba/root/envs/ccd (root, nlohmann_json, cmake, cxx-compiler). Build copy
  ~/work/ccd_build/src (patched, elf package), built with CMAKE_CXX_FLAGS forced standard includes (cmath, vector, ...; GCC vs macOS);
  binaries in ~/work/ccd_build/src/build. Driver integrations/ccdarksens/run_cpp_trial.py [tag] [mediators] [scan template];
  results data/benchmarks/integration/cpp_scan_*.json; figure src/analysis/fig_cpp_limits.py -> latex/figures/cpp_limits.pdf.
  Pattern (low DC): SrCd2Sb2 7-70x better at 1-2 MeV, Si 1.4-3.6x better >5 MeV. ne 1-20 + DC 1e-3/pix/day: SrCd2Sb2 3.5-6x better >5 MeV.
- Large-q tail: src/dmtargets/large_q.py (IA, PySCF X2C ANO-RCC atomic orbitals cached in ~/.cache/dmtargets_atoms, measured semicore
  levels SEMICORE_EB). Validation src/analysis/large_q_validation.py (QCDark2: Ge 1.02-1.05, GaAs 1.05, Si 1.15-1.19 heavy >=30 MeV).
  Applied: src/analysis/large_q_apply.py -> *_lq.mrp.h5 (Si, Ge, SrCd2Sb2 ecut100); cards point to _lq packages. SrCd2Sb2 heavy x6.7-11.6.
- Yield: src/analysis/yield_gap_convention.py: Eth/Eg calibrated at Eg 1.2 (p100K); refit at 1.11 gives r=1.0 (grid edge), Eth 2.9 eV.
  Transferred eps +-9%. Chain default unchanged (calibration at 1.2), documented.
- Report latex/ccdarksens_integration_plan.pdf now 10 pp with "Second round" section. keybox now tcolorbox (old one had TeX errors).
- ZPR restarted again 17:34 UTC 10-25 (container restarts kill it; needs an active session or a keep-alive monitor).

### 2026-10-24 (night): CCDarkSens INTEGRATION PLAN report (broad audience) + material cards + first trials
- Report: latex/ccdarksens_integration_plan.tex/.pdf (standalone, 8 pp): flow diagrams, CCDarkSens config architecture, table of every
  remaining Si hard-coding (file:line), what changes / what does not, roadmap P0-P4, validation ladder + trials table (I1-I4, R1-R2,
  P1-P2, Y1-Y2, S1-S3), two findings. Figure script src/analysis/fig_plan_trials.py.
- New tools (integrations/ccdarksens/): materials/{SrCd2Sb2,Si}.json (material cards), resolve_config.py (templates + card -> plain
  CCDarkSens configs; conflicts refused), check_material.py (C1-C4), configs/ (SrCd2Sb2 generate + scan templates),
  run_integration_trials.py -> data/benchmarks/integration/trials.json. dmchain ccdarksens stage now writes <M>.card.json and a fragment
  whose charge_ionization labels match the table (old fragment had eh 2.55 with the cascade table 1.93).
- SrCd2Sb2 ecut 100 eV chain DONE (data/dmchain/SrCd2Sb2/tb09_k664_r2z_ecut100): vs 50 eV, <=3 MeV and light within 4%; heavy >=10 MeV
  +24-37% (q_max 5.0 1/A, package k_edges stop 5.01 -> needs G4 large-q tail; also raise package k_edges stop).
  data/benchmarks/srcd2sb2_ecut_convergence.json.
- Finding: CCDarkSens build_p100K_scaled.py saturates above 50*eps/3.8 eV (33 eV for SrCd2Sb2).
- dmchain Si (specs/Si.yaml) DONE 16:32 UTC; card regenerated, checker C1-C4 all pass. NOTE: the chain's Si cascade yield gives
  eps 3.42 eV (E_g 1.11, hw 63 meV) vs 3.74 eV in the calibration fit (p100K, E_g 1.2): calibration gap convention matters; to check.
- dmchain Ge (specs/Ge.yaml, semicore) DONE 16:46 UTC; checker C1-C4 all pass. Rates vs DarkELF Ge table (same backend, gap 0.67):
  1 MeV heavy/light 1.49/1.32, 3 MeV 1.12/1.14, 10 MeV 1.01/1.08, >=100 MeV heavy 0.84-0.86 (q-limited, G4), light 1.06
  (data/benchmarks/ge_chain_vs_darkelf.json). Same pattern as Si. Ge cascade eps 2.08 eV vs 2.96 measured (known transfer issue).
- RUNNING: ZPR resume (~/work/run_zpr.sh; container restart killed it at ~16:50 UTC 10-24, restarted 01:40 UTC 10-25, pristine supercell SCF); run_next queue finished.
- C++ CCDarkSens scans not run: no ROOT in this container (next trial I5).

### 2026-10-24 (evening): QCDark2 installed + cross-check; yield transfer test
- QCDark2 cloned at /home/user/meganhott/qcdark2 (pip-installed with pyscf 2.14). Cross-check src/analysis/qcdark2_crosscheck.py: rate codes
  agree 0-1.7%; Si rates vs DarkELF: QCDark2 ~1.0, ours 0.91-1.27; heavy >=100 MeV needs large q (QCDark2 47 1/A -> 1.6-1.7x). CCDarkSens
  uses Lindhard screening with QCDark2 (0.64-0.71x RPA at 1 MeV). material_response.from_qcdark2/to_qcdark2 added.
- Yield transfer: Ge -30%, GaAs +9% (Klein-type -10%/+17%); SrCd2Sb2 eps 1.93 (model) - 2.55 (Klein) eV; SrCd2Sb2 ionization table done.
- NEW plan items: G4 large-q tail (high priority), G1b QCDark2 PySCF run for SrCd2Sb2.

### 2026-10-24 (later): STATE + RUNNING (check these first)
- DONE: SrCd2Sb2 dmchain production (specs/SrCd2Sb2.yaml): CCDarkSens rates, reach vs Si in T8 (n_e>=2: ~10x better than Si at 1 MeV;
  Si better per kg above a few MeV; heavy-mediator values limited by ecut_resp 50 eV). Fixed: no ELF extrapolation beyond the response
  cutoff (from_shell_blocks). eta->0 Richardson broadening is the chain default (Si 1 MeV vs DarkELF 4.15x -> 1.27x).
- Charge-yield cascade MC (src/dmtargets/ionization.py) made ~1000x faster; 2-parameter fit to CCDarkSens Si p100K: r = 3.15,
  E_th = 2.25 Eg -> eps 3.74 eV, Fano 0.10, P(n_e|E) matches at 4.5/8/12 eV; now the dmchain ionization defaults.
- RUNNING: (1) SrCd2Sb2 ecut 100 eV chain (log ~/work/dmchain_srcd2sb2_ecut100.log, 4 cores, hours); (2) SrCd2Sb2 ionization stage
  (~/work/dmchain_srcd2sb2_ion.log); (3) yield transfer tests Ge, GaAs (~/work/yield_{Ge,GaAs}.log); (4) queue ~/work/run_next.sh
  (waits for (1), then dmchain Si and Ge validations, then ZPR resume; log ~/work/run_next.log).
- PLAN: docs/plan_next_runs.md (V0-V7 chain validation, G1-G3 pipeline validation). After a container restart: rerun the dmchain
  commands (they resume) and `nohup ~/work/run_next.sh &`.
- T8 (latex/parts/T8_dmchain_ccdarksens.tex) documents the flow + how to write the chain input file.

### 2026-10-24: CCDarkSens INTEGRATION (docs/theory/ccdarksens_integration.md)
CCDarkSens copied to branch `ccdarksens` (worktree /home/user/ccdarksens_wt; local uncommitted test edits there: patch applied + elf
package copied). Built: (1) src/dmtargets/material_response.py = HDF5 hand-off file (MRP); (2) integrations/ccdarksens/ = CCDarkSens
backend 'elf' + grid-generator patch + test (0.61% vs dmtargets.rates) + example config; (3) src/dmchain/ = modular chain driven by
specs/<material>.yaml: structure -> response (GPAW RPA, MPI: serial GS per rank) -> package (MRP) -> ccdarksens (rate CSVs, P(n_e|E) via
build_p100K_scaled, scan-config fragment); stage caching by spec hash. Si smoke passed. RUNNING: `python -m dmchain run specs/SrCd2Sb2.yaml`
(log ~/work/dmchain_srcd2sb2.log; rerun the same command after a restart: finished stages are skipped). QCDark2: not used by us; external
package (not on PyPI) used by CCDarkSens' qcdark2 backend -> candidate cross-check of our GPAW eps.

### 2026-10-21 04:40 UTC: SrCd2Sb2 off-grid edges + better structure DONE (cores IDLE; ZPR still paused)
Functional test on SrSn2As2 expt z: r2SCAN/PBEsol within ~1 sigma, PBE 2x off -> SrCd2Sb2 best structure = quoted lattice + r2SCAN z
(dft/SrCd2Sb2/relaxed_z_r2scan.json; structure.relaxed('r2scan') or env SRCD2SB2_Z=r2scan). Gaps there (meV, SOC): PBE -189, r2SCAN 173
(417 no SOC), TB09 414 (8x8x16), HSE06 456 grid / ~404 corrected with the r2SCAN Gamma-A dispersion. All ~30 meV below the PBE-z values
(dz_Sb = 0.018 A), i.e. further from the measured 630. Cell relaxations bracket the quoted lattice. Data dft/SrCd2Sb2/runs/{relax,r2z}/;
T7 updated (structure section, Table T7-struct, figure at r2SCAN z); logbook 2026-10-21 (later). NEXT: JHU CIF; DM reach via the Si route
(DFT RPA ELF + scissor to 0.63 eV) at the r2SCAN-z structure; optional dense-grid HSE06 (needs checkpointing, ~9 h).

### 2026-10-21 00:10 UTC: SrCd2Sb2 FIRST PASS DONE (all cores now IDLE; ZPR still paused, resume with ~/work/run_zpr.sh if wanted)
Gaps (meV, SOC unless noted): PBE -162 (no SOC 91), r2SCAN 204 (no SOC 450), TB09 445, HSE06 482 (4x4x2 grid, upper bound); measured ~630,
JHU r2SCAN 556 (SOC unknown; QE-like absolute energies). VBM Gamma, CBM on Gamma-A (~0.38 of the way). Written: T7 report (parts/T7_srcd2sb2.tex,
READY_T7, fig T7_srcd2sb2_bands via src/analysis/fig_T7_srcd2sb2.py), logbook 2026-10-21. NEXT for SrCd2Sb2: experimental CIF from JHU;
TB09/HSE06 edges off-grid (shifted-grid points along Gamma-A); DM reach via the Si route (DFT RPA ELF + scissor to 0.63 eV).

### 2026-10-20 21:26 UTC: USER PRIORITY = SrCd2Sb2 (ZPR STOPPED by user request; resumable via ~/work/run_zpr.sh later)
SrCd2Sb2 chain on 4 cores: ~/work/run_srcd2sb2.sh (resumable; each step skipped if its output exists; log ~/work/srcd2sb2/chain.log):
1 structure.py (expt a=4.704, c=7.822 A quoted in J. Solid State Chem. 2023; z relaxed with PBE: NO experimental z available here ->
ask JHU/McQueen for the CIF) -> 2 gap_benchmark PBE, r2SCAN (+SOC, HEX points) -> 3 TB09 (stock LDA setups, semicore already in) ->
4 path_bands PBE, r2SCAN (G-M-K-G-A-L-H-A) -> 5 GPAW HSE06+SOC (4x4x2, 400 eV, exx setups incl. new Cd/Sb -x). Expt gap 0.63 eV
(Chem. Eng. J. 2021), JHU r2SCAN 0.56 eV. After the chain: band-plot comparison with the JHU plot (docs/ccd_discovery_summary-2/figures/
dft_SrCd2Sb2.png), gap table, then the DM chain (gap ~0.6 eV -> full DFT RPA ELF with scissor, Si-like route) and a T7 report.
After a container restart: `nohup ~/work/run_srcd2sb2.sh >/dev/null 2>&1 &` and `nohup ~/work/periodic_sync.sh >/dev/null 2>&1 &`.

### STATE AT 2026-10-20 ~13:00 UTC (read this block first; older blocks below are history)
**Key results this session (all written into T3/T5/T6, logbook, results_summary_2026-10-20.pdf, Overleaf zip dist/):**
- SrSn2As2 band ordering: r2SCAN+SOC inverted (Gamma gap 47 meV); **GPAW HSE06+SOC (k4=q4, 400 eV) inverted, 11.4 meV**; TB09+SOC trivial
  (26.1 meV stock setups, **12.6 meV with semicore As 3d**). HSE06 and TB09 sit ~12 meV on opposite sides of the transition -> SrSn2As2 is at the
  critical point within DFT accuracy. Inzani's HSE06+SOC (trivial, 70 meV, VASP, lattice +1.5%) disagrees; cause open.
- TB09 validation (plan E6): GPAW TB09 loads LDA setups; stock ones freeze Ga/Ge/As/Se 3d, Te 4d. Semicore setups (~/opt/gpaw-setups-lda-sc,
  setup_env.sh) give c matching ELK (<=0.01); TB09 error 2-7% ordinary semiconductors, 25-45% InAs/InSb; tellurides change 120-170 meV
  (SnTe -62% -> +34%, PbTe +53% -> -10%). Bi2Se3 failed: generated Se setup does not converge even in LDA. T6 sec:T6-tb09sc.
- Si beyond DFT: G0W0@PBE 1227 meV; GPAW HSE06+SOC with the SrSn2As2 setting 1206 meV (static-lattice target ~1230). QE HSE06 nq=2 unconverged
  (Si 1570, Ge 1053, GaAs 1560) -> not used.
- Si loss function vs DarkELF: clean reruns confirm all ratios (k12 within 5%); eta->0 leaves ~1.3x at 1 MeV. T6 no longer provisional.
- ZPR SrSn2As2: k3 +-u force constants physical (0.19-5.87 THz); special-displacement supercell run in progress.
- Infrastructure: hse_gpaw.py resumable (checkpoint every 2 SCF iterations); container restarts happen even with active tasks.

**RUNNING at handoff (container ~/work; may be lost on restart):**
- run_gw_after_zpr.sh chain finished GW + QE HSE; now ~/work/run_zpr.sh (zpr_run.py, 3 ranks; resumes forces from GPAW logs).
- 1-core queue (~/work/queue_runner.sh, queue.txt): empty (HSE06 validation Si/GaAs/Ge done). After a container restart: `nohup ~/work/queue_runner.sh >> ~/work/queue_runner.out 2>&1 &`,
  `nohup ~/work/run_zpr.sh ... &` (see its header), `nohup ~/work/periodic_sync.sh >/dev/null 2>&1 &`. HSE_PRIORITY_DONE exists.

**NEXT (in order):**
1. DONE: GPAW HSE06 GaAs 1250, Ge 746 meV (written into T6/T3/logbook/summary). Optional: pin published HSE06 GaAs/Ge values to a source.
2. ZPR result -> T3 budget (replace +-15 meV), T5 reach band, logbook.
3. Remaining plan E: E2 c-scan (gap vs c for InAs, InSb, SnTe, SrSn2As2), E3 Si on a shifted grid, E4 TB09 paths/masses, E5 scSOC PbTe.
4. New SrSn2As2 path runs (path_pbe_expt/inzani, path_r2scan_expt/relaxed in ~/work/path_bands, synced to runs/bands) -> add to T3
   comparison figures (BAND-PLOT RULE).
5. Then plan D (dielectric): D1 eta->0/tetrahedron, D2 eps_inf vs expt, D3 SrSn2As2 kappa convergence, D4-D6.
6. Ask JHU: code/version and structure of their r2SCAN plot. Reconcile the Ge expt gap (0.744 vs 0.78).


**PRIORITY (user, 23:20): relaxed-z r2SCAN full path on all 4 cores (~/work/run_relaxed_priority.sh); GW chain and queue paused,
restarted automatically by that script when it ends (GW Si -> HSE Si nq4 -> HSE GaAs/Ge -> ZPR restart; queue: pbe expt, Si ELF
reruns, pbe inzani). ~/work/on_relaxed_done.sh regenerates + commits fig T3_compare_jhu_nosoc when path_r2scan_relaxed.json appears.**
**ZPR OOM-killed (2026-10-18 ~23:30) on the last k3 displacement (5/6 + ref saved, resumable). This released the GW/HSE chain
(run_gw_after_zpr.sh waits for ZPRDONE, which the kill wrote): Si G0W0 now running, then Si HSE nq=4, GaAs/Ge HSE; the chain
then restarts run_zpr.sh (appended). Memory rule: 40-atom ZPR (3 ranks) + any 1-core GPAW job can exceed 15 GB.**
**HSE06 PRODUCTION: ~/work/run_hse_gpaw.sh -> after smoke, dft/SrSn2As2/hse_gpaw.py k=4 400 eV on 4 cores (~10-12 h; gpw saved before SOC, so
SOC can be redone without the SCF); then touches HSE_PRIORITY_DONE and relaunches the GW/ZPR chain + queue. Log ~/work/hse_gpaw.log.**
**PLAN E6 DONE 2026-10-20 ~07:40 UTC: semicore LDA setups change TB09 gaps (tellurides 120-170 meV; sp3 20-50 meV); c matches ELK <=0.01;
mean error 24% -> 17%; Bi2Se3 failed (generated Se setup does not converge even in LDA); SrSn2As2 TB09+SOC with semicore As: Gamma gap 12.6 meV
(was 26.1), still TRIVIAL. => HSE06 inverted 11 meV vs TB09 trivial 13 meV: at the critical point. Written: T6 sec:T6-tb09sc, T3 (TB09,
calibration note, HSE interpretation, gap table), logbook, results_summary_2026-10-20 (TB09 table p.3), docs/theory/tb09_semicore_notes.md.
Remaining plan E: E2 (c scan), E3 (Si shifted grid), E4 (TB09 paths/masses), E5 (scSOC Pb/Bi). Queue continues with ELF reruns (plan D1).**
**PLAN E STARTED 2026-10-20 04:45 UTC: 9 TB09 reruns (gap_benchmark.py <mat> tb09) with semicore LDA setups (~/opt/gpaw-setups-lda-sc first in
GPAW_SETUP_PATH; Ga/Ge/As/Se 3d, Te 4d in valence) at the FRONT of ~/work/queue.txt (workdir ~/work/tb09_E); jsons now record tb09_c and the setups
used (dftkit.gpaw_gap.tb09_c/setup_info). Compare with the old stock-LDA-setup jsons in data/benchmarks/bench_*_tb09.json. Si K=12 ELF job requeued at
the end. Si G0W0 running on 3 cores (run_gw_after_zpr.sh chain).**
**HSE06+SOC DONE (2026-10-20 04:05 UTC): SrSn2As2 GPAW HSE06 k4 400 eV expt structure -> Gamma gap 11.4 meV (scalar 25.6), As-p 0.01/0.63,
Sn-s 0.20/0.36 = same character as r2SCAN -> INVERTED (TB09 trivial). SCF stopped after energy constant 1e-6 eV x10 iter (density stalled
10^-5.4..-6.0), checkpoint promoted. Written: T3 sec:T3-hse, gap table, budget, logbook 2026-10-20, results_summary_2026-10-20.pdf; HSE markers in
T3 gap summary + Inzani/Gibson/JHU figures (fig_T3_common.grid_on_path/hse_on_path, runs/hse/hse_grid_bands_k4.json). Open: q-grid convergence,
ring, Inzani discrepancy (their HSE06+SOC trivial 70 meV). Held jobs released 04:10 (Si G0W0 + queue running). NEXT: plan E (TB09 validation),
then plan D.**
**2026-10-20 00:07 UTC: container restarted AGAIN despite an active monitor task (so not only idle reclaim). HSE k4 had reached iter 18 (dens 10^-5.25, energy + eigenstates converged); checkpoint from 00:04 intact; resumed 00:07 via the watchdog. The checkpointing works as designed.**
**CONTAINER RECLAIMED ~04:52 (2026-10-19), ~2 min after my last background task ended: the container appears to be reclaimed when the
session has no active task. KEEP A BACKGROUND MONITOR TASK ALWAYS RUNNING (re-arm it on each notification) during long runs.
hse_gpaw.py is now RESUMABLE (checkpoint hse_gpaw_k4_ckpt.gpw every 2 SCF iterations, atomic rename; tested kill+resume on 4 ranks).
k4 relaunched 05:54 from scratch (~56 min/iteration, ~20 iterations -> SCF ~01:00 on 10-20, + SOC). Watchdog now allows 6 restarts.**
**HSE06 k4 RUNNING since 02:44 (2026-10-19) under ~/work/hse_watchdog.sh (old run_hse_gpaw.sh controller retired): logs procs/mem/SCF
iter every 5 min to ~/work/hse_watchdog.log, restarts the run up to 2x if it dies without ~/work/hse_gpaw/hse_gpaw_k4.json, and on
success touches HSE_PRIORITY_DONE + relaunches run_gw_after_zpr.sh and queue_runner.sh. AFTER A CONTAINER RESTART: `nohup
~/work/hse_watchdog.sh >/dev/null 2>&1 &` (it restarts the HSE run itself; if hse_gpaw_k4.gpw exists only the SOC step reruns; delete
a truncated gpw first) and `nohup ~/work/periodic_sync.sh >/dev/null 2>&1 &`. Do not start the GW chain/queue by hand before it finishes.**
**ORDER CHANGE (user, 2026-10-19 later): after HSE06+SOC -> FIRST plan section E (TB09 validation on all known semiconductors: are TB09 gaps accurate for all materials?), THEN plan D (dielectric). The held GW/ZPR chain + queue still release automatically when HSE finishes; run E alongside/before them.**
**NEXT FOCUS (user, 2026-10-19): after HSE06+SOC finishes, concentrate on the dielectric function: plan section D (D1-D6) in docs/plan_improvements.md.**
**HSE06 STATUS (2026-10-19 02:10): QE HSE06+SOC for SrSn2As2 is out of memory even at k2/nq1 (EXX buffers ~ nbnd x nk+q x 64^3 grid,
x4 with -nk 4; production k6/nq2 would need tens-hundreds of GB). Switched to GPAW self-consistent HSE06 (scalar) + nscSOC (same SOC
approach as r2SCAN), using setups with exact-exchange integrals ~/opt/gpaw-setups-exx (Sr/Sn/As regenerated with -x; same valence).
Smoke (k2, 400 eV) running at 1.5 GB in ~/work/hse_gpaw_smoke. All other jobs PAUSED (~/work/pause_all.sh); HSE_PRIORITY_DONE removed.**
**r2SCAN CODE DIAGNOSIS RESOLVED (2026-10-19 01:50; data/benchmarks/r2check/, docs/theory/r2scan_code_check_notes.md):
QE 7.3.1 r2SCAN is WRONG with our NLCC pseudopotentials (no core tau; fixed only in QE 7.6): Si 577 meV (= PBE 570), GaAs 195 meV
(< PBE 523), vs published VASP r2SCAN 787 / 957 meV (Kothakonda 2023). GPAW r2SCAN: Si 764, GaAs 1045 meV, insensitive to As 3d
(As-3d setup: GaAs 1048; SrSn2As2 CB(L) 59 vs 65 meV, CB(Gamma) 36 vs 30 meV). PBE agrees across codes to <=4 meV for Si/GaAs gaps and <=11 meV at SrSn2As2 L.
=> GPAW r2SCAN results stand; ALL QE r2SCAN numbers (runs/r2scan, delta_functional.py, QE diamonds on T3 JHU/Gibson plots,
"r2SCAN pushes pocket up 0.28 eV") are unreliable; JHU's agreement with QE suggests JHU used QE (ask JHU for code/version + structure).
HSE06 released (DIAG_DONE): smoke -> Si nq4 -> SrSn2As2 HSE06+SOC k6 nq2 (QE HSE uses native GGA+EXX, not the broken meta-GGA path).**
**JOB ORDER 2026-10-19 01:15 (user): (1) r2SCAN code cross-check ~/work/run_r2check2.sh (QE libxc build ~/opt/qe_xc: SrSn2As2
expt 11 k, Si, GaAs) -> (2) HSE06 PRIORITY ~/work/run_hse_priority.sh on 4 cores: SrSn2As2 smoke (k2,nq1) -> Si HSE nq=4 -> SrSn2As2
HSE06+SOC k6 nq2 (dft/SrSn2As2/hse_srsn2as2.py; ordering from As-p at Gamma) -> touches ~/work/HSE_PRIORITY_DONE -> (3) GW/HSE/ZPR
chain and 1-core queue (both wait for that flag). NOTE: plain ~/opt/qe has NO libxc (r2SCAN fails); use ~/opt/qe_xc for meta-GGAs.**
**CORRECTION 2026-10-19 00:50 (relaxed-z GPAW path done): GPAW vs QE r2SCAN DISAGREE at L (rel. VB(Gamma): CB +237 meV, VB +193 meV; QE minus GPAW) (no SOC, same relaxed
structure): GPAW SCF CB(L) 65 meV, VB(L) -1.45 eV (band-step values agree, so not an FD artefact); QE ~260 meV / ~-1.3 eV, matching
JHU. Relaxed vs expt z moves GPAW CB(L) by only 5 meV, so the earlier "JHU used relaxed z" claim (below) was WRONG (it compared QE
relaxed with GPAW expt). PBE agrees between the codes to 1-9 meV, so this is r2SCAN-specific (suspect: GPAW meta-GGA with PBE-generated
PAW setups). Consequence: all GPAW r2SCAN numbers (SrSn2As2 best estimate 39 meV, calibration r2SCAN column) carry this code
uncertainty until resolved. Next: QE r2SCAN at the expt structure on the same k (and Si/GaAs QE-vs-GPAW r2SCAN gaps) to quantify.**
**[WITHDRAWN 2026-10-19: the 'JHU used relaxed z' reading below compared QE relaxed with GPAW expt; see the r2SCAN diagnosis above.]** **JHU no-SOC comparison (2026-10-18 23:10, fig T3_compare_jhu_nosoc):** full-path r2SCAN no-SOC at the EXPT structure matches JHU's
valence bands along the whole path, but the L/F conduction bands lie ~190 meV below JHU; our QE relaxed-z points sit on JHU ->
JHU most likely used relaxed internal z. Queued: path_bands.py r2scan relaxed (next after pbe inzani); fig script plots it dashed
automatically. r2SCAN+SOC expt path gap 39.3 meV (SEEK) / 39.5 (GIBSON), consistent with 38.9 meV best estimate.
**Ge measured gap: 0.744 eV (0 K indirect, used in gap_benchmark) vs 0.78 eV in the T6 key-energy table (van Schilfgaarde 2006 compilation): reconcile/cite one value.**
**CONTAINER RESTART 2026-10-18 ~17:20: all jobs were restarted (ZPR from scratch with KFC=3 FC; queue; GW/HSE-after-ZPR; syncs).
TB09 SCF PATHOLOGY: TB09 can 'converge' to unphysical states (Si 12^3: E_F = -82000 eV, gap 180 keV; Si 8^3 ELF ground state
E_F = -210000 eV but gap/ELF looked normal = constant offset?). robust_scf/ground_state now reject |E_F| > 100 eV and retry.
The Si ELF runs (k8, eta 0.05/0.2, k12) are queued again with the check; the broadening conclusion must be re-confirmed from
those clean reruns. Tetrahedron mode refused the scissor ('no band gap' assertion) -> use eta -> 0 extrapolation for now.**
**STATE AT 2026-10-18 evening (session may have ended; read this first).** Plan: `docs/plan_improvements.md` (A = known
materials, B = SrSn2As2). Detached jobs in the container (all die on a container restart; check `ps -eo pid,args | grep -E "gpaw|pw.x|run_|queue"`):
1. ZPR (`~/work/run_zpr.sh`, dir ~/work/zpr): waiting for the pristine r2SCAN+SOC supercell gap, then `~/work/zpr_restart_fc.sh`
   restarts it with KFC=3, 0.1 eV, plus-minus force constants (old 2^3 FC gave -8.5 THz modes on the 8^3 q mesh). Resumable (forces parsed from logs).
2. After ZPRDONE, `~/work/run_gw_after_zpr.sh` runs: G0W0 Si (official setups) -> HSE06+SOC Si nq=4 -> HSE GaAs, Ge (nq=2, ecutfock 120).
   Si HSE nq=2 gave 1570 meV (suspect, q-grid); QE HSE needs the ZPR's memory (OOM otherwise).
3. 1-core queue (`~/work/queue_runner.sh`, jobs in ~/work/queue.txt, log ~/work/queue.log): Si ELF k=12 (elf_sens) -> Si tetrahedron ELF ->
   SrSn2As2 path bands r2scan/expt (refreshes fig T3_compare_jhu_nosoc) -> pbe/inzani -> pbe/expt.
4. Periodic sync+commit every 30 min (`~/work/periodic_sync.sh`) of small results into data/ and dft/SrSn2As2/runs.
If the container restarted: rerun 1 (resumes), then append the queue jobs again; rerun `bash scripts/sync_results.sh` first.
Next analysis steps when data land: elf_repro_compare.py for k12 and tetra (A5) -> apply near-gap rule to SrSn2As2 ELF (B6);
fig_T3_literature.py with path_bands JSON as main curves (B1/B2); soc_correction + HSE/GW rows into T6; T6 READY when all
V_bands figures exist. Ask JHU for their structure (B1).
**What is running (container-local, lost if the container dies; all inputs/scripts are in the repo):**
1. `~/work/run_elfq_then_bench.sh` (started ~16:50):
   - GPAW finite-q loss function for SrSn2As2 (experimental structure, r²SCAN, 6³ k, 4 MPI): q_c = (n/6) for
     200 300 110 1-10 210 111 222 333 → `~/work/SrSn2As2/gpaw/elfq_r2scan_expt_k6_*.npz` (~8 min each). q=(100) already done
     and copied to `dft/SrSn2As2/runs/elfq/`.
   - then the functional calibration (`dft/benchmark/gap_benchmark.py`, PBE/r²SCAN/TB09 + SOC) for InSb InAs GaSb PbTe SnTe
     Bi2Se3 → `~/work/benchmark/bench_<mat>_<xc>.json`, log `bench.log` (ends with ALLDONE).
2. GPAW rebuilt with ScaLAPACK (`~/.gpaw/siteconfig.py`, log `~/gpaw_rebuild.log`): BSE (parallel diag) and the 40-atom supercell need it.
   (rebuild needs pip build isolation; `--no-build-isolation` silently kept the old wheel). Smoke tests passed 23:20.
   `~/work/run_after_rebuild.sh` (23:25): BSE+ test (`dft/SrSn2As2/gpaw_bseplus_elf.py 1 1 1`: SOC-correct near-gap
   loss function, log `~/work/SrSn2As2/gpaw/bsep_test.log`, ends BSEPDONE), then `dft/SrSn2As2/vacancy_run.py`
   then `~/work/run_bench2_after_vac.sh`: calibration reruns (r²SCAN InSb/InAs/SnTe, TB09 all six) → `bench2.log` (ALLDONE2).
   **Never kill with patterns that also appear in your own command/heredoc** (killed the shell 3×); write scripts with the Write tool. (V_Sn, 40-atom supercell, GPAW PBE)
   → `~/work/defects/vacancy_SrSn2As2.json`, log `vacancy.log` (ends with VACDONE). Expect several hours.

**When they finish:**
- copy all `elfq_*.npz` to `dft/SrSn2As2/runs/elfq/` → `python src/analysis/s9_srsn2as2_full_elf_reach.py`
  → `data/calculations/srsn2as2_full_elf_reach.json`; add to T5 (reach figures + table) and logbook.
- copy `bench_*.json` to `data/benchmarks/`, make the calibration plot (DFT gap vs measured, per functional; use `signed_gap`
  for normal semiconductors, band-index gap for TIs: field `compare`), derive a correction for SrSn2As2, write it up.
- copy `vacancy_SrSn2As2.json` to `dft/SrSn2As2/runs/defects/`; compare E_f with the thresholds below.

**Fresh container:** `bash scripts/setup_env.sh $HOME/opt` (QE 7.3.1 + QE-libxc + Wannier90 from source, LaTeX, Python deps,
GPAW + locally generated PAW setups; `export GPAW_SETUP_PATH=$HOME/opt/gpaw-setups`; run GPAW as
`mpiexec -n 4 gpaw python script.py`). Setups for Sr Sn As In Sb Ga Pb Te Bi Se Cd were generated with `gpaw-setup X -f PBE`
(setup_env.sh now generates all of them and installs phonopy for the ZPR task). Large GPAW `.gpw` files are NOT in
the repo; regenerate with `dft/SrSn2As2/gpaw_soc.py` (`STRUCT=expt`) and `gpaw_eps.py K gs`.

**Disk/CPU rules learned:** 4 cores, 15 GB RAM, ~25 GB disk allowance. Use `setsid nohup` for long jobs; delete `tmp/*.save`
and `.gpw` files of finished stages; never put more than ~4 busy processes on the CPU (agents' Python counts).
Kill only with anchored patterns, e.g. `pgrep -f "^/bin/bash /root/work/<script>.sh"`.

## 1. Who / what
- **User:** Dylan Rosenmerkel (JHU, CCD Discovery: Skipper CCDs + new low-gap materials).
- **Role:** dark-matter physicist with materials-science skills: find and characterise materials especially sensitive to
  sub-GeV (keV–MeV) DM, document everything, run calculations.
- **User goal (restated 2026-10-17):** efficient, fast AND accurate DFT on materials, including new ones, with a pipeline
  directly to DM sensitivity for different DM models. Judge methods by accuracy per CPU-hour; automate; change course when it
  leads to better techniques for future calculations (user approved this explicitly).
- **Preferences:** CONTAIN TOKEN USAGE (session credits): few status checks, background waits, short outputs, no subagents unless essential, concise replies; explain basic → advanced; push periodically; scratchpad for exploration; Jupyter notebooks for all
  calculations (`notebooks/`); LaTeX for Overleaf (`latex/`) with a running logbook (`latex/sections/00_logbook.tex`, newest
  first); markdown in `docs/theory/`. The user wants figures, equations and enough detail to VALIDATE every result, and direct
  comparison plots with reference DFT (literature + JHU).

## 2. Best current results (SrSn2As2)
**Structure:** experimental a = 4.204, c = 26.728 Å, z(Sn) = 0.20845, z(As) = 0.40760 (COD 1008468, R3m → R-3m;
`dft/SrSn2As2/expt_z.json`). PBE-relaxed z(As) is 0.03 Å off and moves gaps by tens of meV — do not use.

| quantity | value | source |
|---|---|---|
| r²SCAN+SOC indirect gap | 38.9 meV (VB ring k≈0.03 Å⁻¹ → CB Γ) | GPAW, T3 |
| direct / Γ gap | 45.2 / 47.1 meV; inverted, M ≈ 0.022–0.024 eV | T3 |
| error bar | ±30 meV (functional ±20, internal z ±14, ZPR ±15); trivial gap within ~1.5σ | T3 |
| PBE+SOC (expt structure) | indirect 13 meV (off-L pocket), direct 83, Γ 147 | QE |
| v_∥ , v_z | (4.7 ± 0.3)e-4 c, 5.2e-4 c → nearly isotropic 3D inverted Dirac | BHZ fits, T3 |
| κ_bg (r²SCAN RPA, LF, 8³, ω_c 0.3 eV) | x 19.6 (+2/−3), z 11.5 (±1.5); k-convergence still FAILS (4³→8³ +40%) | T4 |
| DM reach, k·p only (ω < 0.3 eV) | light 1.16e-41 / 5.43e-42 / 1.69e-40 cm² (30 keV / 100 keV / 1 MeV); κ_abs 2.36e-16 | T5 |
| DM reach, full ELF (9 q-points, s9); adopt DFT ELF only for ω ≥ 0.5 eV (central) / 1.0 eV (conservative) | heavy@1 MeV 8.3e-36 → 1.8–3.3e-39 (robust); light@1 MeV 1.7e-40 → 0.45 / 0.66 / 1.0e-40 for DFT ELF from ω_a = 0.3 / 0.5 / 1.0 eV (central 0.66e-40); heavy@300 keV 2.2e-36 → 0.19–2.2e-36 (NOT robust); unchanged ≤ 200 keV | s9 |

**Key findings (2026-10-18, validation part 3: band structures vs published; T6, figs V_bands_<MAT>):** all 9 validation
materials plotted (PBE+SOC, r2SCAN+SOC lines; TB09 grid points; CB66 EPM for tetrahedral ones; expt critical points with citations,
data/benchmarks/bands/expt_critical_points.json). Valence bands match photoemission to ~0.1-0.2 eV; Si VB width r2SCAN -12.55 vs
expt -12.5+-0.3. CBs low by a near-rigid shift (gap problem); TB09 points on the expt CB positions. PbTe/Bi2Se3 curves are GPAW
nscSOC (shapes only; QE corrections in soc_correction.json). Missing refs: Ge VB width, GaAs VB bottom, SnTe gap source.
CB66 Si form factors: two code transcriptions agree, a third differs (noted in T6); converged-basis CB66 Si gap 0.82 eV.

**Key findings (2026-10-18, validation part 2: our Si ELF vs DarkELF; data/benchmarks/elf_repro_Si*.json, fig V_elf_repro_Si):**
- Our TB09+scissor RPA+LF Si ELF (8^3, 70 bands, 29 q; dft/benchmark/elf_repro.py, src/dftkit/gpaw_elf.py) matches DarkELF's
  published table to <=10% above 5 eV at all |k| (plasmon within ~1 eV for |k| >= 0.47 1/A; 16.8 vs 18.4 eV at 0.18 1/A); rates within 6-19% for m >= 10 MeV; Q2/Q3 <=12%.
- NEAR THRESHOLD the Lorentzian broadening dominates: 1 MeV heavy ratio 2.8 / 4.3 / 7.1 for eta = 0.05 / 0.1 / 0.2 eV
  (light 4.1/6.9/12.4; Q1 bin 1.20/1.25/1.34) -> ~1.3 (Q1 ~1.2) at eta -> 0. Rule: near-threshold ELF needs tetrahedron
  integration or eta -> 0 extrapolation. eps-vs-ELF shell averaging: <0.5% for Si.
- CONSEQUENCE FOR SrSn2As2 (plan item B6): the full DFT ELF (gpaw_elf_q.py, eta = 0.1 Lorentzian) is used from 0.3-1 eV up;
  Lorentzian tails of the plasmon/strong transitions likely inflate that window -> light-mediator reach at >= 1 MeV may be
  optimistic. Redo with tetrahedron (needs an IBZ-vertex k-grid) or eta extrapolation.
- Plan: docs/plan_improvements.md (A1-A7 known materials, B1-B6 SrSn2As2). 1-core job queue: ~/work/queue_runner.sh reads
  ~/work/queue.txt (append lines "<dir> | <command>"), log ~/work/queue.log.

**Key findings (2026-10-18, regular-semiconductor validation, part 1: rate code; `docs/theory/rate_validation_darkelf.md`):**
- Same ELF table (DarkELF's GPAW Si/Ge, Mermin GaAs) in DarkELF and our rates.py, same halo/thresholds: totals agree to
  2.6% (Si; light 1 MeV 0.974), 4.3% (Ge), 0.2% (GaAs) for 0.5 MeV–1 GeV, heavy+light; 2e- rates <=1.5%; residuals are DarkELF's own quad
  integration (dense re-integration of its integrand matches ours to <=0.7%). NO bug in our rate code.
- Our default q-grid (400 log pts) under-resolves single-omega spectra near the gap on noisy GPAW tables (-33% at one point);
  totals unaffected. Use a denser q_grid for spectra.
- DarkELF GPAW ELF recipe (arXiv:2101.08275): TB09 + scissor to the T=0 gaps, PW 500 eV, 8^3 (Si) / 12^3 (Ge) Gamma-MP, 70 bands
  (valid <~75 eV), RPA; they average eps_GG (LFE: 1/(eps^-1)_GG) over |q+G| shells and THEN form the ELF, while our dft_elf.py
  averages -Im eps^-1 (the physically averaged loss function for an isotropic halo). Follow theirs only to reproduce their tables.
- QEdark (unscreened) vs screened GPAW: Si rates drop to 0.18–0.36 of QEdark with screening (consistent with Knapen et al.).
- DarkELF venv: ~/work/venv_darkelf (system numpy/pandas untouched; DarkELF breaks with pandas 3). Loader: src/dmtargets/reference_elf.py.
- Ge setup: standard GPAW Ge has NO 3d (valence 4); regenerated with 3d (valence 14, `gpaw-setup Ge -f PBE -c "[Ar]"`, backup
  Ge.PBE.no3d.bak). soc_gap fixes from Si: 8 unconverged buffer bands not passed to SOC; signed-gap min-weight guard (Si was flagged
  inverted from noise weights). Si PBE+SOC indirect gap 553 meV (expt 1170).

**Key findings (2026-10-18, SOC-corrected calibration; `data/benchmarks/soc_correction.json`):**
- QE PBE+scSOC (PseudoDojo FR, 80 Ry; `dft/benchmark/qe_soc_bench.py`) vs GPAW PBE+nscSOC at k*: Delta = +29 (InSb), +1 (InAs),
  +37 (GaSb), +281 (PbTe), -42 (SnTe, band gap), -160 meV (Bi2Se3, band gap). GPAW nscSOC is fine for In/Ga/As/Sb, bad for Pb/Bi.
- Corrected (expt / r2SCAN / TB09, meV): InSb 235/10/292, InAs 417/97/588, GaSb 812/368/787, PbTe 190/90/292, SnTe 180/156/68,
  Bi2Se3 300/183/39. Both functionals get all 6 orderings right after correction; r2SCAN underestimates everything,
  TB09 overestimates InSb/InAs/PbTe gaps (+24/+41/+54%; GaSb -3%) and strongly UNDERestimates inverted (TI) gaps -> TB09's trivial SrSn2As2 is
  consistent with a TB09 bias against inversion; the SrSn2As2 ordering stays undecided (r2SCAN inverted, TB09 trivial ~26 meV).
- TB09 bands off the SCF grid: GPAW fixed_density silently loses the TB09 potential (InSb test) -> `dft/SrSn2As2/tb09_lines.py`
  (one SCF per line point on a shifted 8^3 grid). Running in ~/work/tb09_lines (chain ~/work/run_soc_tb09.sh, log ~/work/soc_tb09.log);
  then copy tb09_lines.json to dft/SrSn2As2/runs/tb09/ and run `BANDS=tb09 python src/analysis/s8_...py` then s9 with BANDS=tb09.

**Key findings (2026-10-18, error-source fixes):**
- **SrSn2As2 TB09+SOC (expt structure, 8³ grid): band ordering at Γ is OPPOSITE to r²SCAN** (As-p weight VB 0.61 / CB 0.02 vs r²SCAN
  VB 0.02 / CB 0.65; Sn-s swapped likewise) → with TB09 (pre-SOC-correction "best"; after the SOC correction both TB09 and r²SCAN order all 6 references right) SrSn2As2 is TRIVIAL,
  gap at Γ ≈ 26 meV (r²SCAN: inverted, 45 meV). TB09 = mBJ; Gibson 2015 assigns no topology, Rong 2017 mBJ-trivial unverified (paywalled); HSE06+SOC trivial (Inzani) verified. `runs/tb09/tb09_srsn2as2.json`.
  → DONE: TB09 k·p refit + reach (below).
- **TB09 k·p + reach (`runs/tb09/tb09_lines.json`, `data/calculations/srsn2as2_{kp,full_elf}_reach_tb09.json`):** 8 shifted-grid
  SCFs (validated: r²SCAN kx=0.05 gap 109.8 vs fixed_density 109.4 meV). BHZ trivial (ordering from As-p character; energies alone
  are degenerate in sign(MB) here since a trivial fit always has an inverted twin, (M,B,A^2)->(M,-B,A^2-4MB); r2SCAN's inverted fit has A^2<4MB so its energies DO fix the inversion): M 12.8 meV, A∥ 1.18, A_z 0.98 eV·Å (v 6e-4/5e-4 c), gap 25.5 meV direct at Γ, no ring.
  Light-mediator reach r²SCAN(inverted)/TB09(trivial): 20 keV 9.7e-41/1.8e-41, 30 keV 1.2e-41/9.5e-42, 100 keV 5.4e-42/1.4e-41,
  1 MeV (full ELF) 4.5e-41/5.3e-41; heavy@1 MeV (full) 1.8e-39 both; κ_abs(1.5 Eg) 2.4e-16/4.2e-16. → the ordering question moves the
  reach by ≤2.5× for light m ≥ 30 keV (5.5× at 20 keV, ~250× at 15 keV near threshold; heavy up to 3.9× at 50–100 keV) (TB09 better below 30 keV from the smaller gap, worse near 100 keV without the ring JDOS). Above ω_c the DFT ELF is
  still r²SCAN in both.
- **V_Sn band-filling correction** (host PBE DOS 16³): ΔE_bf = 0.73 eV (E_F shift 0.61 eV for 2 holes/40 atoms) → dilute-limit
  E_f ≈ 0.52 eV (Sn-rich) / 0.35 eV (Sn-poor) → p ≈ 9e20 cm⁻³ at 1173 K in Sn-poor (As-rich flux) growth ≈ the observed ~1e21.
  The observed p-type doping IS explained by Sn vacancies; Sn-rich, lower-T growth should lower it (~1e18–1e19 at 773–973 K). Rough
  (PBE no SOC, parabolic filling). `runs/defects/vacancy_bandfill.json`.
- **GPAW non-self-consistent SOC FAILS for Pb:** PbTe gap at L: QE fully-relativistic PBE+SOC 94 meV vs GPAW nsc-SOC 376 meV (and drifts
  461/534 meV with 40/80 extra bands); scalar gaps agree (QE 706 / GPAW 692 meV) → the error is the nsc-SOC step, not setups (official
  gpaw_data setups give identical numbers; they were installed all along — GPAW_SETUP_PATH override hid them). Sn/As were validated (5–7 meV)
  so SrSn2As2 stands, but calibration points with Pb/Bi (PbTe, SnTe?, Bi2Se3) are INVALID and Sb/In (InSb, InAs, GaSb) need a QE check.
  Fix: QE PBE+scSOC vs GPAW PBE+nscSOC per material → additive SOC correction applied to TB09/r²SCAN. Files `dft/benchmark/qe_pbte/`.
- GaSb with 3d Ga setup: PBE −138, r²SCAN 331, TB09 750 meV (vs −89/346/750 without 3d): small effect. Low-T PbTe/SnTe: superseded by SOC issue.

**Key findings (2026-10-18):**
- **V_Sn (PBE no SOC, neutral, 40 atoms, relaxed):** E_f = 1.24 eV (Sn-rich) / 1.08 eV (Sn-poor) → equilibrium holes 1e14–1e16 cm⁻³
  (773–973 K), 1e17–7e17 (1173 K): far below the observed ~1e21. (A commit message said 1.21/1.05 eV: wrong, it read the BFGS free energy.)
  Files `dft/SrSn2As2/runs/defects/`. Caveat: the 40-atom cell holds 2 holes per 1091 Å³ ≈ 1.8e21 cm⁻³ → band-filling penalty
  likely inflates E_f by several 0.1 eV → band-filling correction or 3×3×3 cell (135 atoms, feasible now with ScaLAPACK).
- **Calibration (signed gap, meV; expt / PBE / r²SCAN / TB09):** InSb 235/−452/−19/264; InAs 417/−337/96/586; GaSb 812/−89/346/750;
  PbTe 190/−375/−191/+11; SnTe (inverted) 180/214/198/110; Bi2Se3 (inverted) ~300/431/342/199. TB09 is the only functional with
  correct ordering in all normal semiconductors → recompute SrSn2As2 with TB09+SOC next. `data/benchmarks/`.
- **Error-source review:** (1) local Ga PAW setup has NO 3d semicore (valence 3 vs standard 13) → regenerate; all setups PBE-generated
  but used with r²SCAN/TB09. (2) nsc-SOC validated only for Sn/As; check Pb/Bi/Te vs QE fully-relativistic. (3) calibration uses 300 K
  lattices with 0–4 K gaps (PbTe/SnTe very T/lattice-sensitive) → use low-T lattices. (4) no ZPR. (5) V_Sn band filling (above), neutral
  only, no entropy, incomplete μ limits, non-equilibrium growth. (6) near-gap ELF: k-sampling. (7) job crashes were software/environment.

**Key findings (2026-10-17):**
- Inzani 2021 (PBE+SOC 57 meV) used the PBE lattice (+1.5%; our PBE E–V fit gives +1.50%): we reproduce 54 meV there.
  The off-L conduction pocket moves ~43 meV per 1% strain.
- **The JHU "r²SCAN 20–30 meV" band plot (docs/ccd_discovery_summary-2) has NO SOC** (unsplit Γ doublets, matches our no-SOC
  r²SCAN); its 21 meV is the k-path spacing at a band crossing. Gibson 2015 mBJ+SOC agrees with our r²SCAN+SOC at L/T/F (≤20 meV).
- **Grown ASn2Pn2 crystals are p-type metals** (~1e21 holes/cm³ from Sn vacancies; Shinozaki 2021, unverified journal ref).
  Full reach is unaffected for p ≤ 1e17 cm⁻³, 1.5–8× (light) and ~14× (absorption) worse at 1e21 → **carrier density target
  p ≲ 1e17 cm⁻³**. Required V_Sn formation energy: 0.84 eV (growth/equilibration at 773 K) – 1.27 eV (1173 K); the observed
  1e21 implies only ~0.23–0.34 eV (`dftkit.defects.required_formation_energy`).
- Inversion acts via a valence-band "Mexican hat" (ring k0 tiny); spectral weight near the gap ~2× massive Dirac.
- Reach ∝ κ^p with p ≈ 1.2–2; uncertainty at 30 keV ×0.13–15 (gap-dominated).
- The k·p-only reach for m ≳ 300 keV was a strong lower bound; the full DFT ELF confirms ×2500+ gains for heavy@1 MeV.
  But the DFT ELF at 0.3–1 eV / small q is unreliable: the no-SOC r²SCAN response is semimetallic near Γ (ELF 5–10× above k·p at
  ω_c, q = 0.1–0.2 Å⁻¹). Fix in progress: GPAW BSE+ (χ_irr = χ_BSE[SOC, e-h window] − χ0[window] + χ0[all]); the stock BSEPlus (mode='BSE') needs the screened
  kernel W: estimated 1 day 10 h on 4 cores → subclass `BSEPlusRPA` uses BSE mode='RPA' (no W; excitons ~2–3 meV, negligible) =
  `dft/SrSn2As2/gpaw_bseplus_elf.py`; |q+G| recovered from v_G. Then replace the DFT table at ω < ~1.5 eV, q ≲ 1.5 Å⁻¹.
  **RESULT (BSE+ RPA-mode, SOC, q=(111)/6, 23:40):** SOC changes the DFT ELF by ≲2× (0.2–1 eV); still ~10× above k·p at ω_c.
  → the cause is k-SAMPLING, not SOC: on 6³ the Γ point represents a ~0.3 Å⁻¹ region while the Dirac physics lives at ≲0.05 Å⁻¹.
  Real fix = dense-k ELF (Wannier-interpolated response, PDWF/SCDM Wannier with SOC). Until then quote reach with DFT ELF from
  0.5 eV (central) and 1.0 eV (conservative): heavy@1 MeV 2.1–3.3e-39, light@1 MeV 0.66–1.0e-40 cm².

## 3. The pipeline (template for any material; code in `src/dftkit`, `src/dmtargets`, `dft/`)
1. **Structure:** experimental lattice + internal coordinates (COD), with uncertainty. Relax only when no experiment exists, and
   then consistently (lattice + positions with the same functional).
2. **Band edges anywhere in the BZ:** QE PBE+SOC SCF → Wannier (32 WFs; `dft/SrSn2As2/wannier_run.py`) to locate candidates →
   direct-DFT spot checks + pattern search (`edge_descent.py`). The Wannier model is only for locating edges (fails accuracy/
   symmetry checks; use PDWF/SCDM later).
3. **Better functional at key k:** GPAW SCF + non-self-consistent SOC: `src/dftkit/gpaw_gap.py` (generic; orbital-character
   SIGNED gap detects band inversion) / `dft/SrSn2As2/gpaw_soc.py`. Validated vs QE scSOC to 5–7 meV. QE cannot do noncollinear
   meta-GGA.
4. **k·p fit + low-energy response:** `qe_tools.fit_bhz` → `dmtargets/kp_response.py` (4-band 3D BHZ, exact ELF on dense k-grid,
   validated vs analytic Dirac < 1%; NK=50 converged).
5. **Full loss function:** GPAW RPA with local fields; optical limit (`gpaw_eps.py`) + finite q via ε⁻¹_GG(q) diagonal at q+G
   (`gpaw_elf_q.py`, ~8 min per q on 4 cores, |q+G| 0.29–5.1 Å⁻¹); combined with k·p below ω_c = 0.3 eV by
   `dmtargets/dft_elf.py` (no double counting; κ_bg defined from the same spectrum).
6. **Rates/reach:** `dmtargets/rates.py` (validated: T1) for light/heavy mediators and absorption → `src/analysis/s9_*.py`.
7. **Materials reality checks:** defects/carriers (`src/dftkit/defects.py`), thermal floor (E_g/k_BT ≳ 125), radioactivity.
8. **Calibration:** `dft/benchmark/gap_benchmark.py` on measured-gap compounds → per-functional correction. First results
   (`data/benchmarks/`): PBE+SOC wrongly inverts InSb (−452 vs +235), InAs (−337 vs +417), GaSb (−89 vs +812), PbTe (−375 vs +190);
   r²SCAN+SOC fixes GaSb ordering but gives 346 vs 812 meV, PbTe still inverted (−191); Bi2Se3 (TI) r²SCAN 342 vs ~300 meV.
   → r²SCAN is NOT reliable for band ordering in strong-SOC narrow-gap materials (relevant for SrSn2As2's M = 23 meV inversion).

## 4. Write-ups
- LaTeX `latex/main.tex` (124 pp, compiles clean): sections 00–09 + **technical reports** `latex/parts/T1–T5` (subfiles; each
  compiles alone; included when `latex/parts/READY_T<n>` exists):
  T1 rate formalism (21 checks), T2 dielectric models (33 checks), T3 electronic structure incl. digitized Inzani/Gibson/JHU
  comparisons (22 checks), T4 background κ (11 checks), T5 DM reach (15 checks). Figures by `src/analysis/fig_T*.py` with the
  shared style `src/analysis/figstyle.py`; numbers in `latex/figures/T*_*.json`; per-report bib in `latex/bib/T*.bib`.
- Logbook entries through "Comparison with published band structures" (2026-10-17).
- Literature: `docs/Literature/{SrSn2As2 family, DFT Methods, DM Rate Calculations}/` (25 arXiv PDFs), notes
  `docs/theory/00_literature_notes.md` §F. Missing PDFs (paywalled): Rong 2017 Sci. Rep., Shinozaki 2021, Eisenmann 1991.
- Notebooks 01–06 exist; 07–09 (bands, κ, reach from DFT) NOT yet written (`notebooks/make_dft_notebooks.py`).

## 5. Next steps (user-approved order, adapted)
**BAND-PLOT RULE (user, 2026-10-18): every material we compute gets a band-structure comparison plot against published data**
(published DFT/GW bands digitized from papers, empirical-pseudopotential bands (Cohen-Bergstresser 1966) for tetrahedral
semiconductors, measured critical points/ARPES). Script src/analysis/fig_V_bands.py, figures latex/figures/V_bands_<MAT>, part T6.
SrSn2As2: EVERY new or different run (functional, structure, SOC treatment, ZPR-shifted, HSE, ...) must also be added to the T3
comparison plots (Gibson mBJ, Inzani PBE/HSE, JHU). TB09 (= mBJ, same functional as Gibson): grid-point markers from
dft/SrSn2As2/tb09_grid_bands.py (queued after the Si ELF run) + shifted-grid line points; add to fig_T3_compare_*.py.
**DATA RULE (user, 2026-10-18): every relevant result must be on GitHub.** `bash scripts/sync_results.sh` copies all small
results/inputs/logs from ~/work into data/ and dft/SrSn2As2/runs (no .gpw/tmp); a detached loop (~/work/periodic_sync.sh) runs it
and commits every 30 min while jobs run. Container restarts kill all jobs (happened 2026-10-18): long jobs must be resumable
(zpr_run.py now resumes forces from GPAW logs). Detached jobs do not show in the app's task list: arm a Monitor on their logs.
**Stale outputs to regenerate (after ZPR, cheap):** `srsn2as2_T5_scans.json` + fig_T5_*/fig_T1_* predate the ω-grid fix
(rerun t5_scans.py ~30 min, then the figure scripts); s8 massive-Dirac reference grid fixed 2026-10-18 → rerun s8 (both BANDS) + s9.
Gap-summary figure (fig_T3_gap_summary.py) lacks TB09. Concurrent latexmk runs clobber latex/main.log → agents must build in a copy.
**USER DIRECTION 2026-10-18: after the running ZPR (and the queued TB09 RPA), get the pipeline right on REGULAR, well-measured
semiconductors BEFORE more novel band-gap work.** Plan: Si and Ge first (then GaAs, diamond as a wide-gap check):
(a) gap and bands vs experiment (PBE / r2SCAN / TB09, SOC-corrected), (b) eps_inf and ELF(q, w) vs measured optical/EELS data,
(c) DM-electron rates and reach vs published codes/results (QEdark/QCDark, DarkELF, EXCEED-DM; SENSEI/DAMIC-M Si threshold
conventions) with identical halo, F_DM and exposure, (d) fix whatever disagrees and record the tolerances. Only then return to SrSn2As2 items.
1. **Full-range DFT ELF** (running) → final reach with s9; update T5 and logbook; regenerate T5 figures.
2. **V_Sn defects** (queued) → formation energy at Sn-rich/Sn-poor limits → hole density vs the 1e17 target; if unreachable,
   evaluate compensating donors (e.g. trivalent on the Sr site) — the defect workflow is generic.
   Full chemical-potential limits need competing-phase structures: COD coverage is poor and OQMD/AFLOW/JARVIS are blocked;
   Materials Project API is reachable but needs a key → asked user to add `MP_API_KEY` (environment secret).
3. **Functional calibration** (queued): calibration plot, correction model; add Zintl sisters with measured gaps when structures
   are available (SrCd2Sb2 0.63 eV — not in COD; ask the JHU group for CIFs/raw outputs).
4. **Zero-point renormalisation:** special displacement method in Python with phonopy (ZG.x would need a QE PHonon rebuild).
5. **Polish:** κ k-convergence (tetrahedron needs a k-grid containing the IBZ vertices:
   `gpaw.bztools.optimal_monkhorst_pack_grid(..., contains_ibz_vertices=True)` → new gs); [DONE 2026-10-17: ω-grid ends at E_c in s4/s7/t5_scans, tables updated (≤6.5%, one 11%); `_dirac_I` Im closed form; q>2Λ cut shown
   redundant; BHZ/Zhang bib verified, unverifiable Rong title removed]; PDWF/SCDM Wannier; notebooks 07–09; merge duplicate bib keys (Furness2020/T3Furness2020, Blochl).
6. Ask JHU for raw band-structure outputs/settings; resolve Inzani's v_z = 2e-6 c (ours 5e-4 c in two codes).

## 6. Conventions
- Commit messages end with the Co-Authored-By / Claude-Session lines given by the harness; never include model identifiers.
- Do not create PRs unless asked.
- Plot palette (validated, fixed order): `#2a78d6 #eb6834 #1baf7a #eda100 #e87ba4 #008300 #6250d6 #e34948` + line styles/markers
  as secondary encoding (`src/analysis/figstyle.py`).
- Tests: `python -m pytest -q src/tests` (14 pass).

### 2026-11-26 — pedagogical explainer PDF
- `latex/diffusion_pcc_pb210_explainer.tex/.pdf` (9 pages): step-by-step derivation and measurement of the diffusion model (A, b, bias law,
  temperature, acceptance), the PCC model (Fe-55 tail, SIMS physics profile, Beta identity, onset/floor), 210Pb point vs tracks (TikZ
  schematic, CSDA and Joy MC, backscatter validation), and the effect on Si limits. Figures from `src/analysis/fig_explainer.py`.
- TODO: add queue 38 (coating/outer 210Pb) and queue 39 (210Bi) results to this PDF and to si_detector_model_2026-11-26.tex.

### 2026-11-26 — H0-H3 back-contact CCE models (DAMIC-M PCC systematics, P. Perez Cobo)
- The backside dead stack is 3.3 um (poly + SiO2 + Si3N4, SIMS; user). Perez Cobo's CCE curves are vs depth from the backside, so
  z' = depth - 3.3 um. The earlier coating runs used 0.9 um; queue 40 reruns coating/outer (210Pb and 210Bi) with T_DEAD_UM=3.3.
- Our solver `src/dmtargets/cce_models.py` (Donolato adjoint eq., p0 = n_ie^2/n; H0 none, H1 1/N_D, H2/H3 BGN Slotboom/del Alamo +
  incomplete ionization), calibrated by `src/analysis/pcc_cce_models.py` so H2 = 1.7/3.1/4.0 um -> data/pcc/cce_models.json.
  Digitized study curves: data/pcc/cce_ppc.json. Figure: explainer_cce_models.png (fig_explainer.py section 5).
- Result: physically solved onsets give 470-674 210Pb point events/kg-yr in 1-5 e- (Gumbel fit: 19), H0-H3 spread < 1.5x.
  The study's curves give 24-163, but their onset is unresolved in the digitization.
- Explainer Sec. 3.4 added. TODO: track feeds + limits from queue 40 (PROFILE_SET=cce|ppc) into the explainer.

### 2026-11-26 — first-principles items (docs/theory/first_principles_directions_2026-11-26.md)
- Recoil implantation (`pb210_recoil_implant.py`): plated-out 210Pb sits 25-70 nm under the OUTER surface, 35 % retained.
- Fe-55 smearing (`fe55_deposit_smearing.py`): negligible beyond 0.2 um; the first 0.15 um is distorted/unconstrained.
- N-body repulsion (`cloud_repulsion_nbody.py`): Fe-55 kappa 1.06 at the back (measured 1.41) -> repulsion is not the explanation.
- DFT-ELF electron transport step 1 (`elf_electron_transport.py`): IMFP within 10 % of TPP-2M at 50-300 eV; S within 5 % of Joy-Luo
  at 0.2-2 keV (with a Bethe L-shell term). Next: discrete-loss MC + secondaries; L-shell from semicore.py.
- Many-body BGN (`cce_models.bgn_manybody`, model H4 = Fermi-Dirac + Altermatt ionization + many-body BGN): 69-81 / 127-132 /
  178 meV at 1e19/1e20/3e20, nearly T-independent. H4 calibrated to Fe-55 (data/pcc/cce_h4_manybody.json): 135->185 K changes the
  PCC by only ~6 % (H2: 20 %), surface CCE 0.26 %, 210Pb point feed 73/kg-yr. BUT the calibrated doping needs a ~1.4 um first
  e-fold (SIMS: 0.43-0.52) -> the real SIMS profile is the key missing input.

### 2026-11-26 — queues 39/40 finished, written up
- 210Bi (queue 39, 0.9 um coating) and the 3.3 um dead stack (queue 40, 210Pb + 210Bi) are in the explainer (Sec. 4.5 "Where the
  210Pb sits") and in si_detector_model_2026-11-26.tex. Pb+Bi limits (1-5 e-, physics profile, light/heavy): Si x33/x19; in the stack
  x9.1/x7.6; outer surface (expected from radon recoil implantation) x5.8/x5.1.
- H0-H3 track results (queue 40 A/B) are in explainer Sec. 3.4: limits x7-22 with Pb in Si.
- Queue 41 FINISHED (2026-11-26 3:22 PM EST), written up (explainer Sec. 3.4 H4 box + Level-4 transport box; detector report):
  * H4 (Joy tracks, Pb in Si): 503/506 per kg-yr (135/185 K), limits x17.2/12.3 (light/heavy) - inside the H0-H3 band.
  * DFT-ELF discrete-loss transport (dmtargets.elf_electron_mc), Pb in Si: 126/363/246/152 (linear/phys/floor1%/floor3%) vs Joy
    110/315/205/122; limits x14.4/10.9 vs 13.6/10.3. Outer surface of the dead stack: 26/54/34/19 vs 23/41/-/9; limits x5.4/4.8
    vs 5.0/4.6. => transport is no longer a significant uncertainty.
- PAIR ENERGY vs T (first-principles item 8, src/analysis/pair_energy_T.py -> data/benchmarks/pair_energy_T{,_eg_only,_ph_only,
  _shift}.json): best Si cascade + discrete phonons (n+1 / n) + Varshni Eg(T): eps(1 keV) 3.875/3.870/3.861/3.857/3.851/3.842 eV at
  100/135/163/185/230/300 K, Fano 0.11-0.12. Decomposition: all from Eg(T); phonon occupation negligible (hw 63 meV); shifting the
  momentum-conserving threshold with Eg changes nothing. Slope d eps/d Eg ~0.85 vs ~2.2 measured (2.15 Eg + 1.21, IEEE TNS 1972;
  3.76 @90 K vs 3.62 @300 K, LBL 1967): the model holds the rest of the band structure fixed. Either way eps(135 K) differs from
  eps(100 K, p100K table) by < 0.3 % => not a significant uncertainty. Possible follow-up: T-dependent band renormalization (ZPR-type
  e-ph shift of the whole band structure) if the absolute T slope is ever needed.
- POLY-CONTACT S DONE (src/analysis/poly_contact_S.py, data/pcc/poly_contact_S.json, 135 K): intact interfacial oxide -> S set by
  interface states, 10-1e4 cm/s (tunnelling 41 cm/s at 0.8 nm): 210Pb points 40-45; direct poly contact 3e4-1e6: 60-130. Deciding
  fact: is there an interfacial oxide? USER ANSWER (2026-11-26): stack = oxides / ISDP / nitride / ISDP gettering layer DIRECTLY on
  the Si (P diffuses into the bulk from it) -> no interfacial oxide: adopt S = 1e5 cm/s (range 1e4-1e6; 210Pb points 73, 45-130).
  Inner poly thickness W unknown (table in docs/theory/first_principles_directions_2026-11-26.md).
- WARM-HOLE DIFFUSION DONE (src/analysis/hot_hole_diffusion.py -> data/benchmarks/diffusion/hot_hole_diffusion.json): T_e from
  measured (Canali) hole velocities, generalized Einstein: kappa back 1.08 (1.06-1.11), depth-averaged 1.13 (1.10-1.18; muons
  measured 1.12), 100 um deep 1.22. => explains the muon excess, NOT Fe-55's 1.41 (residual x1.3: Fe-55-specific or bias offset).
  Prediction: kappa rises toward the front; test with muon widths in the first ~150 um.
- USER 2026-11-26 ~5:35 PM EST: "do all three, start with the phosphorus profile":
  (1) P DIFFUSION from the gettering poly DONE (src/analysis/p_diffusion_profile.py, data/pcc/p_diffusion_profile.json,
      cce_pdiff.json; dmtargets.cce_models.doping(table=...)): Fair-Tsai kink-and-tail (~1 h at 1000-1050 C) reproduces the Fe-55
      50 % point (2.85 vs 3.1 um), rms 0.35-0.5 um, eta(0) 0.7-1.5 %, 210Pb points 2-11/kg-yr; Fair box profile: eta(0) 0.03 %,
      points ~750. => the profile SHAPE (SIMS tail) decides the onset at the x100 level.
      Queue 42 A DONE (2026-11-26 23:43 UTC): 210Pb TRACKS 1-5 e/kg-yr: Fair-Tsai 950 C 182, 1050 C 248, Fair 1100 C 1100 (H4 S-adopted 503);
      light pattern limit x12.4 / x15.0 / x38.0, heavy x15.6 / x18.1 / x46.0 (default exposure). Tracks shrink the x100 point spread
      to x4.5. Written up in the explainer (table rows + stepboxes) and si_detector_model report.
  (2) NEAR-GAP LIGHT DONE (src/analysis/subgap_light.py, data/benchmarks/subgap_light.json): isolated 1e- per vertical muon 3.4-4.0,
      per 210Bi decay 1.4-1.7, per 210Pb decay ~0.008, per lost back hole 1.5e-6. Underground (DAMIC-SNOLAB 210Pb level):
      2e-8 e/pix/day, negligible; SURFACE lab (JHU): ~1e-2 e/pix/day from muon Cherenkov alone -> mask/veto around muons.
  (3) Pb MIGRATION BARRIERS (dft/pb_migration/pb_barriers.py, GPAW LCAO dzp PBE, Gamma, drag method; paths si_int, si_subv, quartz)
      RUNNING in queue 42 B (mpiexec -n 3; ~12-14 h, si_int DONE: T->H barrier 0.36 eV (T minimum, H saddle) -> interstitial Pb in Si is MOBILE at room T (well below 0.8 eV); si_subv DONE: no barrier, energy falls 0.56 eV to the split-vacancy Pb-V complex (ground state; complex migration not computed); quartz: first run used a malformed alpha-quartz cell (Si 1.30 A from O, settings mixed) and was stopped 02:21 UTC; fixed (ase.spacegroup P3_221, Si-O 1.61 A) and rerun as QUEUE 43 (scripts/queue/run_queue43.sh, log ~/work/queue43.log); quartz DONE (queue 43, 05:40 UTC): c-channel barrier 0.31 eV. => neutral interstitial Pb MOBILE in Si and quartz (L(3 yr) mm at 300 K, ~3/20 um at 135 K); lower bounds (no channels in a-SiO2/Si3N4; Pb2+ bonded state likely). Written up in explainer, report, docs. NEXT (user 2026-11-27 ~1 AM EST: "start next steps on your own"): QUEUE 44 RUNNING (scripts/queue/run_queue44.sh, log ~/work/queue44.log, 4 MPI ranks):
      si3n4 DONE 08:07 UTC: barrier 0.36 eV along the beta-Si3N4 c channel (profile 0/0.35/0/0.36/0, period c/2) -> neutral Pb mobile in crystalline nitride too; quartz_x (sideways hop between quartz channels through the 1.57 A-clearance ring
      window = proxy for a-SiO2, which has no straight channels), quartz_q2 (Pb2+ along the quartz channel).
      quartz_x DONE 11:38 UTC: ring-window hop barrier 1.96 eV (profile 0/0.34/0.73/1.53/1.96/1.77/1.28/0.38/0; quartz_q2 started 11:38) -> Pb in amorphous oxide (no straight
      channels) is IMMOBILE: radon-implanted 210Pb stays in the outer oxide. PLAN (user asked "think about what is next", 2026-11-27 ~6 AM EST):
      (1) re-baseline the background with 210Pb in the OUTER oxide = QUEUE 45 (waits for 44; h4 + pdiff profiles, outer + si, 210Pb and
      210Pb+210Bi; pcc_bi210_mc.py now takes PROFILE_SET) -> one best-estimate table + uncertainty band + measurement ranking;
      (2) Fe-55 photoelectron/Auger smearing DONE (fe55_smearing.py): deposit rms 0.054 um, crossings shift <= 0.01 um, eta(0) -25 %, eta(0.5 um) unchanged -> negligible, the Fe-55 fit is a point measurement; (3) kappa(Fe-55) (back_field_kappa.py), CORRECTED 2026-11-27: kappa is a sigma^2 factor (earlier analyses compared sigma ratios). A weak back field fits kappa 1.41/1.12 only at N ~1.30-1.33e11, which implies b ~1.50e-3, 3-4 sigma above the measured 1.407/1.396e-3 -> NOT underdepleted: measured b gives V_fd 40.1 +- 1.5 V (5 V margin at 45.1 V). Warm holes give 1.18/1.29 (do not explain muons either). Fe-55 kappa remains OPEN (both raw fits give A ~185; the muon 1.12 rests on the repulsion correction); (4) a-SiO2 model only if needed (lammps install blocked); materials program (GW, ZrTe5)
      stays paused until the user says. An a-SiO2 melt-quench model
      was NOT built: installing the lammps wheel was blocked by the permission classifier (would need the user's OK).; checkpointed per point in ~/work/pb_migration). Criterion: barrier < ~0.8 eV
      would allow 1 um migration in ~3 yr at room T.
- NEXT (later list): Pb diffusion barriers via DFT, Si/SiO2 interface S, pixel fields, Fano, 210Po recoil
  quenching; P-diffusion profile from the gettering poly (needs W, anneal T/t from the user)
  (kappa 1.41 candidate), then the later list in docs/theory/first_principles_directions_2026-11-26.md.
