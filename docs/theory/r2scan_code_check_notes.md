# r2SCAN code cross-check: GPAW vs QE vs VASP (research notes)

Context: for SrSn2As2, GPAW 26.7 r2SCAN (`xc='MGGA_X_R2SCAN+MGGA_C_R2SCAN'`, libxc, PBE PAW setups, PW 600 eV)
and QE 7.3.1 r2SCAN (`input_dft='r2scan'`, PseudoDojo PBE NC pseudopotentials, fully-relativistic `_r` UPFs, all with NLCC)
disagree by about 200 meV for L relative to Gamma. PBE from the two codes agrees to about 10 meV. A JHU calculation (likely VASP) agrees with QE.
These notes come from literature and source reading only. No calculations were run.

Labels: **[V]** means I checked it in the source code or in the cited text. **[I]** means it is my inference or hypothesis.

---

## 1. GPAW meta-GGA with standard PAW setups

### What the local source shows (GPAW 26.7.0, `/usr/local/lib/python3.13/dist-packages/gpaw`)
- **[V] MGGA calculations always use PBE setups.** In `xc/mgga.py`, `MGGA.get_setup_name()` returns `'PBE'`. GPAW does not
  ship MGGA-generated setups, and no r2SCAN/SCAN setup files are present in `gpaw_data/setups` (only LDA, PBE, revPBE,
  RPBE and GLLBSC). The project setups in `/root/opt/gpaw-setups` were generated with `gpaw-setup -f PBE` (generator gpaw-26.7.0).
- **[V] Core kinetic-energy density is included, on both the smooth grid and inside the spheres.**
  - The setup XML tags `ae_core_kinetic_energy_density` and `pseudo_core_kinetic_energy_density` are read into
    `tauc_g` and `tauct_g` (`setup_data.py` l.640-645).
  - The pseudo core KED `tauct` is added to the grid KED (`xc/mgga.py`: `taut_G += 1/nspins * self.tauct_G`; new code
    `new/density.py` l.242: `self.taut_sR.data[:self.ndensities] += self.tauct_R.data`).
  - The PAW one-centre correction uses `tau = D·tau_p + tauc` with the **all-electron** core KED (AE part) and `tauct`
    (pseudo part) (`xc/mgga.py` `mgga_radial`, l.230-240). The angular integration is non-spherical (Lebedev).
  - **Silent fallback:** if a setup has no core-KED data, `setup.py` l.338-340 sets `tauc_g = tauct_g = 0` and prints no warning.
  - **[V] The setups we use do contain core KED.** Sr, Sn, As (and Si, Ga, Ge) `*.PBE` files contain both KED blocks with
    nonzero data. Valences: Sr 10e (4s4p5s), Sn 14e (4d5s5p), **As 5e (3d frozen in the PBE core)**.
    For comparison, the PseudoDojo `As-d_r.upf` has 15e (3d in valence).
- **[V] libxc "FHC" warning.** In `xc/libxc.py`, for any MGGA GPAW calls `xc.disable_fhc()`. If that fails, it warns
  *"libxc should be compiled with --disable-fhc otherwise SCF calculations might not converge."* (added in GPAW MR !2141, 2024:
  "libxc has to be compiled with --disable-fhc to get gpaw working with libxc for mggas").
  On this machine GPAW is linked to **libxc 5.2.3** (Ubuntu package), and `disable_fhc()` returns **0 (failed)** for
  MGGA_X_R2SCAN+MGGA_C_R2SCAN. So the Fermi-hole-curvature enforcement in libxc stays active. The QE `qe_xc/pw.x` build links
  the same `libxc.so.9` (5.2.3).
  - [I] FHC enforcement clips sigma (or tau) wherever tau < tau_W. GPAW's grid quantities (nt+nct, taut+tauct) are smooth pseudo
    quantities that need not satisfy tau >= tau_W, so clipping may act in GPAW in places where it does not act in an all-electron
    code. I have not verified whether this changes eigenvalues at the 0.1 eV level. It is a cheap thing to test: build libxc
    with `--disable-fhc`, or use libxc >= 7, where `disable_fhc()` works at runtime.
- **[V] Non-SCF bands keep tau fixed in the new code.** `fixed_density` keeps `taut_sR` from the gpw file
  (`new/gpw.py` l.315 reads `density.ked`). Old-code bug, fixed in MR !1417 (Jan 2023): *"The fixed_density function did not
  constrain the kinetic energy density to be fixed, which is necessary to keep the potential the same."*

### GPAW docs / GitLab
- GPAW web docs (wiki.fysik.dtu.dk/gpaw, gpaw.readthedocs.io) could **not be reached** from this sandbox (proxy-blocked).
  I did not verify them. The GitLab API worked:
  - Issue #687 (open, 2022), "Using SCAN or TASK functional from LibXC library": for Si, *"the band gap ... should be about 1.2 eV
    ... However, it does even slightly decrease compared to the PBE result in the GPAW calculation."* That band path used
    `fixed_density` before the !1417 fix. https://gitlab.com/gpaw/gpaw/-/work_items/687
  - Issue #674 (closed 2022-12), "MGGA Total Energy has Unphysical Cell Convention Dependence": r2SCAN Si primitive vs
    conventional differs by 6 meV/atom in GPAW and by less than 10 neV/atom in VASP. The reporter suspected *"a bug in the generation of the kinetic
    energy density and/or orbital-dependent potential"*. https://gitlab.com/gpaw/gpaw/-/work_items/674
  - Issue #1620 (closed 2026), "Meta-GGAs convergence difficulties" (ill-conditioned Hamiltonian from atomic guess; MR !3431 "Mix
    kinetic energy density" still draft). https://gitlab.com/gpaw/gpaw/-/work_items/1620
  - MR !1928 (2023) "Use correct cutoff for pseudo (kinetic energy) density ACF".
  - I found no GitLab issue that discusses PBE-setup inconsistency for MGGA, and no MGGA-specific setups.
- **No published GPAW SCAN/r2SCAN band-gap benchmark against VASP or all-electron codes was found.** Doumont et al. (below) cite
  GPAW only for SCAN magnetic moments of transition-metal oxides.

## 2. Using PBE pseudopotentials/PAW with meta-GGAs

- **[V] QE 7.3.1 handles the core inconsistently for meta-GGA with NLCC** (`/root/opt/qe{,_xc}/PW/src`):
  - `setup.f90` l.157 prints *"BEWARE: nonlinear core correction is not consistent with meta-GGA"*.
    All three of our PseudoDojo UPFs have `core_correction="T"`.
  - In `v_of_rho.f90` `v_xc_meta`, the **gradient** is built from rho + rho_core, but the **density** passed to libxc is
    valence-only `rho%of_r`, and **tau is valence-only** (`tau = rho%kin_r/e2`). There is no core KED.
  - This was fixed only in **QE 7.6** (tag 2026-07-09). Commit 1d993d83 (2026-05-08) "adding NLCC to metaGGA XC calls plus core
    tau" adds `rhotot = rho + rho_core` and `tau = kin_r/e2 + tau_core`. The `tau_core` term requires UPFs with `with_metagga_info`.
    QE 7.5 has no `tau_core`. https://gitlab.com/QEF/q-e/-/commit/1d993d832cccb3018f5d4373a92d8bc7f2e8d22c
  - [I] So our QE r2SCAN numbers are *not* a clean reference. Their agreement with VASP may be partly fortuitous, or the
    core-region terms may simply be small for band energies. A QE 7.6 run on the same inputs would show directly how much the NLCC
    treatment moves the L-Gamma energy.
- **VASP.** It implements meta-GGAs in PAW following Sun, Marsman et al., PRB 84, 035117 (2011), doi:10.1103/PhysRevB.84.035117.
  It needs POTCARs that carry the core KED, and LASPH=.TRUE. is recommended. These statements come from VASP wiki METAGGA as
  relayed by a search snippet. The page itself was proxy-blocked: https://www.vasp.at/wiki/index.php/METAGGA.
  VASP has no MGGA POTCARs. Kothakonda et al.: *"As no meta-GGA pseudopotentials are available in VASP, we use the 'PAW 52' PBE pseudopotentials."*
  [I] So VASP and GPAW use the same scheme: frozen PBE core, AE core KED in the spheres, PBE-generated partial waves. A 200 meV
  GPAW-VASP gap is therefore unexpected from the formalism alone.
- **Size of the effect, code vs code (all [V], from the text):**
  - Doumont, Tran, Blaha, PRB 105, 195138 (2022), arXiv:2112.13145 (WIEN2k self-consistent MGGA vs VASP with PBE PAW, 30 solids,
    experimental lattice constants): *"in the majority of cases the difference ... between the two codes is below 0.05 eV.
    The mean absolute difference (MAD) is 0.03 and 0.04 eV for TPSS and SCAN"*. MAD is 0.06-0.07 eV for HLE17/TASK.
    One VASP literature outlier (AlSb TASK, 2.87 vs 2.15 eV) was a VASP-side error, and a recomputation gave 2.07 eV.
  - Borlido et al., JCTC 16, 3620 (2020), arXiv:2003.10177 (473 solids; WIEN2k vs VASP PAW vs ABINIT PseudoDojo; no SOC;
    experimental geometries). With consistent PP/PAW the MAD is 0.02-0.03 eV. With cross-functional PPs (LDA/PBE PPs for
    HLE16, SLOC, mBJ) the MAD grows to about 0.1 eV, with maximum errors up to 1.1 eV (HLE16@PBE, LaF3) and 3.9 eV (mBJ@LDA,
    VASP, Ne). Also: *"ABINIT does not currently support pseudopotentials with non-linear core corrections for meta-GGAs"*.
  - Bartók & Yates, PRB 99, 235103 (2019), arXiv:1901.11301 (CASTEP USPP with KED augmentation and KED NLCC, TB09):
    with consistent TB09 PPs the RMSE vs all-electron is 0.06 eV. With **PBE PPs the RMSE is 0.42 eV**. Si 1.08 vs 1.24 AE;
    GaAs 1.83 vs 1.67; Ge 0.68 vs 0.51; ZnS 4.39 vs 3.66. Relevant to our TB09 runs as well.
  - Bartók & Yates, JCP 150, 161101 (2019), arXiv:1903.01007 (rSCAN): many condensed-phase SCAN studies *"use PBE
    pseudopotentials ..., which at best is an uncontrolled approximation"*. The only SCAN NC library *"is lacking kinetic
    energy density augmentation terms and non-linear core corrections."*
  - Yao & Kanai, JCP 146, 224105 (2017), doi:10.1063/1.4984939: plane-wave PP SCAN implementation with SCAN-generated PPs.
    I could not obtain the full text, so its numbers are not verified.
  - Gareis, Schelter, Kümmel, PRB 114, 165112 (2026), doi:10.1103/sc2c-p4qd (abstract via search): *"the straightforward use of
    inconsistent, e.g., GGA-based pseudopotentials, can lead to substantial errors for modern meta-GGAs"*. They propose PPs that
    carry the atomic KED as a core-correction-like term.
  - Holzwarth, Torrent, Charraud, Côté, PRB 105, 125144 (2022): ATOMPAW r2SCAN-consistent PAW datasets for ABINIT.
    I could not fetch the full text (proxy).
- [I] **Typical magnitude:** for SCAN-family functionals, which are close to PBE in spirit, a PBE PAW/PP costs about 0.03-0.05 eV
  in gaps (WIEN2k-VASP). For functionals far from PBE (TB09/mBJ, HLE) it costs 0.1-0.4 eV RMS, with outliers near 1 eV.
  A 0.2 eV r2SCAN discrepancy between two PAW-type codes is therefore well outside the published code-to-code spread. It points to
  an implementation or settings issue (libxc FHC, setups such as As 3d frozen vs valence, Sn/Sr semicore, convergence), not to the
  generic "PBE pseudopotential" approximation.

## 3. Published r2SCAN gaps: Si, GaAs, Ge

**VASP (PAW, PBE "PAW 52" POTCARs, 600 eV), Kothakonda et al., ACS Mater. Au 3, 102 (2023), arXiv:2208.02841, Table S1 [V]:**

| | Expt | SCAN | r2SCAN | r2SCAN+rVV10 |
|---|---|---|---|---|
| Si | 1.12 | 0.827 | **0.787** | 0.748 |
| GaAs | 1.42 | 0.669 | **0.957** | 0.937 |
| Ge | 0.665 | 0.138 | **0.313** | 0.313 |

SOC is not mentioned, so it was presumably not included [I]. The geometry used for the gaps is not stated explicitly. It is
probably the structure relaxed with each functional [I]. The text notes that r2SCAN gives a larger gap than SCAN for GaAs.

**All-electron SCAN (not r2SCAN) at experimental lattice constants, WIEN2k, no SOC, Doumont et al. 2022 Table III [V]**
(the difference from VASP is in parentheses):

| | PBE | SCAN |
|---|---|---|
| Si | 0.58 (-0.04) | 0.83 (-0.04) |
| GaAs | 0.52 (-0.05) | 0.78 (-0.02) |
| Ge | 0.06 (-0.05) | 0.18 (+0.04) |

- Not found or not verified: Kingsbury et al., PRMaterials 6, 013801 (2022), doi:10.1103/PhysRevMaterials.6.013801. All copies
  were proxy-blocked, and the paper focuses on formation energies and lattice constants. Furness et al., JPCL 11, 8208 (2020),
  arXiv:2008.03374, has no solid-state gap table. Neupane et al., arXiv:2104.04053, covers 2D materials. I found no all-electron
  r2SCAN Si/GaAs/Ge gap table.
- [I] Sanity range for a GPAW/QE r2SCAN check on Si (diamond, a about 5.43 Å, no SOC) is about 0.8 eV. Compare with PBE about
  0.58-0.62 eV in the same code. For GaAs, the r2SCAN gap depends strongly on the lattice constant and on Ga 3d treatment
  (0.78 SCAN at experimental a with WIEN2k vs 0.67 SCAN with VASP in Kothakonda). The SOC lowering is about 0.1 eV.

## Suggested discriminating checks (not run)
1. Si and GaAs r2SCAN gaps in GPAW vs QE at the same lattice constant, compared with the tables above.
2. GPAW with libxc built `--disable-fhc` (or libxc >= 7) to remove the FHC clipping.
3. QE 7.6 (NLCC added to MGGA plus optional core tau) vs QE 7.3.1 on SrSn2As2 L-Gamma.
4. GPAW As setup with 3d in valence, to match PseudoDojo As-d. Look up the exact generator flag in `gpaw dataset --help`;
   I have not verified it. Also check the Sn 4d and Sr 4s4p treatment.

## Sources
- GPAW source: `xc/mgga.py`, `xc/libxc.py`, `setup.py`, `setup_data.py`, `new/density.py`, `new/gpw.py` (local install 26.7.0).
- GPAW GitLab: issues #674, #687, #1620; MRs !1417, !1928, !2141 (https://gitlab.com/gpaw/gpaw).
- QE source 7.3.1 (`/root/opt/qe/PW/src/v_of_rho.f90`, `setup.f90`); QE develop/7.6 commit 1d993d83 (https://gitlab.com/QEF/q-e).
- Doumont, Tran, Blaha, PRB 105, 195138 (2022), arXiv:2112.13145.
- Borlido, Doumont, Tran, Marques, Botti, JCTC 16, 3620 (2020), arXiv:2003.10177.
- Bartók & Yates, PRB 99, 235103 (2019), arXiv:1901.11301; Bartók & Yates, JCP 150, 161101 (2019), arXiv:1903.01007.
- Kothakonda et al., ACS Mater. Au 3, 102 (2023), arXiv:2208.02841.
- Sun et al., PRB 84, 035117 (2011); Yao & Kanai, JCP 146, 224105 (2017); Gareis et al., PRB 114, 165112 (2026);
  Holzwarth et al., PRB 105, 125144 (2022); Kingsbury et al., PRMaterials 6, 013801 (2022); Furness et al., JPCL 11, 8208 (2020).
  These are cited from abstracts or search snippets only; I did not read the full texts.
