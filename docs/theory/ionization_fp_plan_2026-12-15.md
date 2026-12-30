# First-principles low-energy ionization yield in Si: restart plan (2026-12-15)

The user's request (2026-12-15): develop a model of low-energy ionization in Si that improves on Ramanathan & Kurinsky (RK, PRD 102,
063026, 2020), whose largest errors are at the lowest thresholds; look for first-principles work that could help. This note
restarts the yield work of Nov 26 – Dec 2 (`yield_model_next.md`, `near_gap_plan_2026-12-02.md`) on Saturn.

## 1. Where the RK model fails (measured, `src/analysis/yield_rk_baseline.py`)

Against Lewis et al. 2025 (arXiv:2410.13033, SiPMs, 163–233 K) at 4.8–7.8 eV, RK p100K **over-predicts the two-pair probability
p2** by a median of +27%, and by up to x2.2 at 4.78 eV (163 K): RMS 0.107 in p2. Our existing loss-function cascade
(`si_bulk_cascade_light.csv`, one fitted constant) is worse: +42%, RMS 0.169. Figure: `latex/figures/Y_rk_baseline.png`; numbers
in `data/benchmarks/yield_rk_baseline.json`.

The data disagree with each other too: Canfield 1998 (photodiode, 300 K) sits **above** RK, while Lewis (163 K) and WFC3 (224 K)
sit **below** it. Either the yield depends on temperature more than RK assumes (RK puts T only into E_g), or the cold experiments
lose hot first-pair carriers at the surface. Earlier diagnosis (`yield_si_diag.json`, Nov): weaker *hole* impact ionization brings
the cascade onto Lewis (chi2 84 → 4), and a per-experiment surface-escape term fits all datasets jointly.

## 2. Literature (searched 2026-12-15)

| Work | What it does | What it leaves open |
|---|---|---|
| Nielsen & Fischetti, arXiv:2610.16949 (Oct 2026) | full-band MC with DFT bands, DFPT phonons, TDDFT loss function, up to 100 eV; **mean** pair energy for Si (3.10 eV DFT → 3.50 eV GW/BSE; expt 3.6–3.75) and AlN, SiC, SiO2 | no p_n(E), no Fano factor, no near-threshold yield, no temperature dependence, no photon vs dark-matter first pair; Si still 7% low |
| Nielsen et al. arXiv:2308.03893 (GaN), 2311.05011 (diamond, Ga2O3) | same method, "10–100 eV gap" | not Si near threshold |
| Fang, ..., Fischetti, Pantelides, IEEE TNS 66, 444 (2019) | full-band MC of sub-10 eV thermalization, ε = 3.69 eV Si, 2.62 eV Ge | mean only |
| Kotani & van Schilfgaarde, arXiv:0812.2923 | impact-ionization rates from the GW quasiparticle width (Im Σ) for Si, GaAs, ... | rate only, no cascade |
| Bernardi et al., PRL 112, 257402 (2014) | ab initio e–e + e–ph hot-carrier dynamics in Si after sunlight absorption | thermalization, not pair counting |
| Lewis et al. 2025 (EPJC), arXiv:2410.13033 | **measured** p1, p2, p3 to 7.75 eV, 163–233 K; lower than earlier data and RK | data: our main near-threshold benchmark |
| Rodrigues et al. 2020 (2004.11499); Botti et al. 2022 (2202.03924) | skipper-CCD ε = 3.749 eV, F = 0.119 at 5.9 keV; ε = 3.71 ± 0.08 eV at 99–150 eV, 130 K | high-energy anchors |
| QCDark2 (Dreyer et al., PRD 114, 035003, 2026) | DM rates; phenomenological Si yield | yield not first principles |
| MD nuclear-recoil yields (2506.03810, 2603.16702) | nuclear recoils | different process |

**Open niche:** the near-threshold *distribution* p_n(E) and Fano factor at detector temperatures (100–200 K), with the first pair
resolved by excitation (photon vs dark matter), from first-principles electron–phonon *and* electron–electron rates, validated on
Lewis p2, the eta(E) data and the skipper ε/F. Nobody has published this for Si.

## 3. What already exists (code in this repo)

- `dmtargets.ionization.CascadeELF`: loss-function (Ritchie/Penn) impact ionization and plasmons, DOS final states, effective-mass
  carriers, Fröhlich term, optional `phonon_rates=` (first-principles tables) and `first_pair=`. Fitted constant: deformation
  potential D.
- `dmtargets.first_pair.QSplit`: first-pair energy split for photons (vertical), light and heavy mediators.
- `dmtargets.ii_kspace`: momentum-conserving impact-ionization phase space.
- `dmtargets.eph.epw_energy_tables`: EPW Im Σ → per-energy phonon emission and absorption tables.
- `src/analysis/eph_si.py eval_epw`: the B3 test (cascade with EPW rates, **nothing fitted**) → `data/benchmarks/eph_si_epw.json`.
- `dft/Si_epw/run_si_epw_hot.sh`: Si hot-carrier EPW (18 Wannier s, p, d; 40 bands; 1500 random k; T = 1 and 163 K).
- Benchmarks: BEEM electron-injection yield (Bauer & Ludeke 1994; cascade matches with rms 0.056, no tuning), Lewis p_n, eta(E), skipper.

The DOS (`~/work/yield_univ/Si_dosx.npz`) and the hot-carrier EPW run were lost in the move to Saturn; the Si loss-function package
was restored from `data/dmchain/Si/darkelf_recipe/`.

## 4. Queued 2026-12-15 (dft lane)

| Job | What | Feeds |
|---|---|---|
| `yield_si_dosx` | GPAW PBE DOS complete to 35 eV above the CBM (4 cores) | every cascade run |
| `yield_si_hot_epw` | Si hot-carrier EPW Im Σ, electrons and holes to ~8 eV, at 1 K and 163 K (8 cores) | B3 |
| `yield_si_eval_epw` | the cascade with EPW phonon rates and nothing fitted, vs Lewis p2, ε(150 eV), Fano | first parameter-free result |

`dft/Si_epw/si_hot_matdyn.sh` (new) supplies the branch-mean phonon energies that eval_epw needs (done: 17/20/37/53/59/60 meV).

## 5. Next steps, in order

1. **B3 result** (after the queue): EPW rates, no fit. Pass criteria: ε(150 eV) within 5% of 3.71–3.75 eV, Lewis p2 RMS below
   RK's 0.107, Fano within 0.119 ± 0.02.
2. **Temperature**: rerun the hot-carrier EPW self-energy at 100, 135, 185 and 300 K (`temps` in epw2; cheap once epw1 exists),
   then p_n(E, T). This tests whether the Canfield (300 K) vs Lewis (163 K) spread is physics or surface loss, and gives tables at
   the CCD operating temperatures (RK: E_g(T) only).
3. **Holes**: compare the hot-carrier EPW hole rates at < 0.3 eV with our converged SOC+GW hole tables from the diffusion work
   (`$DMT_WORK/epw/Si_soc_gws_qp`), and extend them. The Nov diagnosis points at hole ionization being too strong.
4. **Electron–electron side**: replace the TDDFT/RPA loss function near threshold by a GW (Im Σ) impact-ionization rate (Kotani &
   van Schilfgaarde) or a BSE loss function (Nielsen & Fischetti found the GW/BSE loss function below 10–15 eV is what moves ε from
   3.10 to 3.50 eV). We have Yambo and GPAW GW set up (validate/gw stages).
5. **First pair**: photon (vertical) vs dark matter (q-resolved), already coded (`QSplit`); report both tables.
6. **Deliverables**: p_n(E, T) tables for E ≤ 50 eV in the RK format (for CCDarkSens / pysimdamicm), the DM-limit impact at 1–3 e⁻
   thresholds, and a paper ("first-principles near-threshold ionization yield of silicon at detector temperatures").

## 6. Update 2026-12-15 18:40 EST

- **Why it matters for DM** (`src/analysis/yield_dm_impact.py`, `latex/figures/Y_dm_impact.png`): replacing RK p100K by the
  Lewis-adjusted table (photon data, not first principles) changes the 2 e⁻ / 3 e⁻ rates at 5 MeV by −28% / −52% (heavy mediator)
  and −35% / −62% (light), approaching −20% / −25–40% above 20 MeV; below ~2.5 MeV the 2 e⁻ rate falls by orders of magnitude (pure
  threshold tail). The 1 e⁻ rate rises 15–20%. A 2 e⁻-threshold experiment's low-mass limits move by tens of percent to orders of
  magnitude with the near-threshold yield.
- Queue additions: `yield_si_bands24` (DONE: 24³ PBE bands, 20 bands, to 25 eV above the CBM), `yield_si_temperature`
  (`src/analysis/yield_si_temperature.py`: EPW rates at 100–300 K, Varshni E_g(T), first pair vertical / light / heavy, p_n tables
  `data/si_ionization/p{T}K_fp_{mode}.csv`, Lewis p2 at 163/213/233 K, Canfield eta at 300 K), `yield_si_dm_impact` (FP 135 K tables).
- `run_si_epw_hot.sh` now writes T = 1, 100, 135, 163, 185, 213, 233, 300 K in one EPW pass; `eph_si.py eval_epw` uses 163 K (EPW_T).

## 7. First parameter-free result (2026-12-16 06:56 EST, eph_si.py eval_epw, 163 K)
EPW phonon rates are ~0.5x the fitted deformation-potential model (electrons 0.53, holes 0.50). With them and nothing fitted:
eps(150 eV) = 3.54 eV (expt 3.71-3.75; Nielsen-Fischetti GW/BSE 3.50), Fano 0.144 (expt 0.119), p2 at 4.78/5.65/6.9/7.76 eV =
0.25/0.56/0.82/0.69 vs Lewis 0.09/0.21/0.46/0.64. => with correct phonon losses, impact ionization near threshold is too strong:
the electron-electron side (RPA loss function / random-k phase space below ~10 eV) is now the main error, as Nielsen-Fischetti found.
This eval uses the JDOS first pair and the old ii factor f0; yield_si_temperature (running) uses the vertical first pair + screened-
Coulomb momentum-conserving factor fC + loss table. Bug fixed: EPW file names linewidth.elself.163.000K (regex).

## 8. Vetted near-threshold impact-ionization rates (2026-12-16 ~07:30 EST)

User request: every piece of added physics must come from peer-reviewed, cited sources.

**What was wrong.** The loss-function (Ritchie/Penn) rate x fC (`CascadeELF`) is far above full-band calculations near threshold.
Rates at 163 K, model vs published:

| Carrier, energy | Model rate (1/s) | Published rate (1/s) | Ratio |
|---|---|---|---|
| Electron, 2 eV | 8e11 | 6e10 | ×13 |
| Electron, 3 eV | 1.3e13 | 1.9e12 | ×7 |
| Hole, 2.5 eV | 4e12 | 1.2e12 | ×3 |
| Hole, 1.5 eV | 7e9 | 2e5 | ×3e4 |

The two meet at about 8 eV for both carriers. This is the same direction as Nielsen & Fischetti (arXiv:2610.16949): their
loss-function rates give ε of 3.10 eV (DFT) and 3.50 eV (GW/BSE), below the measured value. They write that ε is set by the
phonon / ionization competition where the two rates cross.

**Published rates added.** `src/dmtargets/ii_published.py`, opt-in `CascadeELF(ii_rate='published')`:
- Electrons: W = 1.0e11 (E−1.1)^4.6 s⁻¹. Kamakura et al., J. Appl. Phys. 75, 3500 (1994): empirical-pseudopotential (EPM)
  bands and screened-Coulomb matrix elements. The prefactor is as quoted in Borzdov et al., Dev. Meth. Meas. 7, 161 (2016), eq. 7.
  The exponent 4.6 is supported experimentally by Cartier et al., APL 62, 3339 (1993) and by AIP Advances 16, 105116 (2026).
- Holes: W = 1.14e12 (E−1.49)^3.4 s⁻¹. Kunikiyo et al., J. Appl. Phys. 79, 7718 (1996).
- Independent first-principles check: QSGW impact-ionization rates (Kotani & van Schilfgaarde, PRB 81, 125201 (2010)) agree
  with both fits at low energy (Kamakura, Kotani et al., SISPAD 2016, Fig. 3).
- The published rate is used below its crossing with the loss-function rate (about 8 eV), and the loss-function rate above it.
  ii_factor is not applied where the published rate is used, because those rates already conserve momentum.
- Limits: both fits are Brillouin-zone averages, while the real rates are anisotropic below about 3 eV. The thresholds belong to
  300 K bands; shifting them with E_g(T) (pub_shift) is a sensitivity check only, and our own assumption.

**Results** (`src/analysis/yield_si_published_rate.py` → `data/benchmarks/yield_si_published_rate.json`,
`latex/figures/Y_published_rate.png`; EPW phonons, nothing fitted, 3000 events):

| Variant | Lewis p2 rms 163/213/233 K | ε150 (eV) | Fano | BEEM rms | Canfield η rms |
|---|---|---|---|---|---|
| lf (loss function x fC) | 0.253/0.229/0.243 | 3.51 | 0.114 | 0.195 | 0.179 |
| pub (published e + h) | **0.085/0.098/0.112** | 4.11 | 0.109 | 0.109 | 0.271 |
| pub_e (electrons only) | 0.159/0.153/0.167 | 3.88 | 0.115 | 0.101 | 0.188 |
| pub_h (holes only) | 0.204/0.190/0.206 | 3.71 | 0.113 | 0.175 | 0.144 |
| RK p100K (reference) | 0.107 (163 K) | fitted | fitted | | |

Measured targets:
- ε: 3.71 ± 0.08 eV (Botti, 130 K, 99–150 eV) and 3.749 eV (Rodrigues, 123 K, 5.9 keV).
- Fano: 0.119 (Rodrigues).

Reading:
- With the published rates, Lewis p2 at 163 K beats RK with nothing fitted (0.085 vs 0.107).
- The same rates make ε 11% too high, under-predict Canfield η (300 K, 5–8 eV) and under-predict BEEM at 2.5–3.5 eV.
  The loss-function rate errs the other way on all four.
- So the truth for electrons at roughly 2.5–6 eV lies between the two curves, with the published curve closer at the lowest
  energies, where the DM-relevant 2e⁻ bin sits.
- ε150 does not move when the 4–8 eV segment is changed (a 4 or 5 eV cap with log interpolation gives 4.11–4.13), so ε is set
  below 4 eV.
- The data sets are not mutually consistent at the 0.1 level. Canfield at 300 K sits above Lewis at 163 K at the same energy, and
  surface losses differ. Treat the spread as a systematic.

**Next (vetted only):**
1. Compute our own absolute momentum-conserving rate with the DFT 24³ bands: Kane (Phys. Rev. 159, 624 (1967)) / Sano & Yoshii
   (PRB 45, 4171 (1992)) form, with a screened Coulomb interaction from our ε(q,ω). Validate it against Kamakura/Kunikiyo
   (EPM) and QSGW. This removes the ad-hoc "fC → 1 at high E" normalisation and gives the rate's temperature dependence through
   E_g(T).
2. Check the phonon side in the 2–5 eV window: EPW rates vs Fischetti et al., APL 114, 222104 (2019) and Kamakura full-band
   phonon rates. ε is equally sensitive to the phonon rate.
3. Only after 1–2: rebuild the DM p_n tables (yield_si_temperature with ii_rate) and redo yield_dm_impact.

## 9. Our own k-resolved band rate; anisotropy; the ε tension (2026-12-16 ~07:45 EST)

User direction: published methods are cross-checks to reproduce, not the answer; the aim is to add physics they did not consider.

**Calculation.** `src/analysis/ii_fullband_gw.py` → `data/benchmarks/ii_fullband_gw.json`, `latex/figures/II_fullband_gw.png`.

Γ_nk = 2 Σ_{n',q} (4π/q²) |⟨n',k−q|e^{iqr}|n,k⟩|² W(q, ε_nk − ε_{n',k−q})

- This is the GW Im Σ with our RPA+LFE loss function. The ionizing carrier's final state lies on the real band.
- It reduces exactly to the Ritchie/Penn rate of CascadeELF for a free band. Checked numerically: ratio 0.98–1.13 at 2.5–3.5 eV.
- Bands and overlaps come from the EPW Wannier model on a 24³ grid, using the tight-binding-gauge overlap of Verdi & Giustino 2015.
  The Wannier bands reproduce GPAW to 0.01 eV, and the overlaps sum to 1 over all bands.
- Limits: minimal-image q only (umklapp G ≠ 0 dropped, so the rate is low above about 6 eV), and W is shell-averaged in |q|.

**Results.**
- The free-particle (Ritchie/Penn) kinematics was the cause of the old rate's 5–50× excess near threshold. The loss function itself
  is fine: it is tiny below the 3.4 eV direct gap except at the finite q of indirect transitions, and broadening is removed.
- With real final states and overlaps, the rate reproduces the published full-band rates from our own ingredients.
  - Electrons vs Kamakura 1994 (rates in 1/s):

    | E (eV) | Ours | Kamakura |
    |---|---|---|
    | 1.9 | 2.1e10 | 2.8e10 |
    | 3.4 | 3.5e12 | 4.2e12 |
    | 5.4 | 7.5e13 | 7.9e13 |

  - Holes come out about 2× below Kunikiyo 1996 at 2–3 eV, and about 1.4× below at 4 eV.

**Cascade with our band rates**, EPW phonons, nothing fitted (163 K):
- Lewis p2 rms 0.049; RK gives 0.107 and the published rates 0.085.
- ε150 = 4.29 eV (measured 3.71); Fano 0.107; BEEM rms 0.137.

**Which levers move ε?**

| Change | ε150 (eV) | p2 rms |
|---|---|---|
| Phonons ×0.5, all energies | 4.05 | 0.114 |
| Phonons ×0.5, above 3 eV | 4.12 | 0.106 |
| Ionization rate ×2, above 4 eV | 4.27 | 0.050 |
| Ionization rate ×2, below 4 eV | 4.05 | 0.115 |
| No near-threshold loss table | 4.30 | 0.045 |

- No factor-2 change in either rate fixes ε without spoiling p2. The ≈0.6 eV ε excess is structural.
- Candidates: how the cascade's secondaries are born, i.e. the pair-energy split and plasmon decay (photon first pairs and
  cascade secondaries differ exactly there); deep-valence holes; energy bookkeeping of sub-threshold carriers.
- The data themselves (BEEM interface, Canfield surface losses) also carry systematics.

**Anisotropy** (per-state rates on the same energy shell):

| Energy range | Spread of rates across k (90th / 10th percentile) |
|---|---|
| 1.4–1.9 eV | 5–30× |
| 2–4 eV | 1.5–4× |

- At 1.4–1.9 eV, ⟨111⟩-directed states are 3–10× faster than ⟨100⟩ ones, for both electrons and holes. This agrees with the
  "anisotropic below ~3 eV" statements of Kamakura and Kunikiyo.
- For the cascade, the relevant rate is the time-weighted average over the states a carrier visits. Phonon scattering
  (~10¹⁴ s⁻¹, mostly large-q intervalley) is 10³–10⁵× faster than ionization below 2 eV, so k is randomized within a shell long
  before ionization. The shell (DOS-weighted) mean used here is then correct.
- Device fields (≤ 10⁴ V/cm) add negligible energy per mean free path, so field-driven anisotropy is irrelevant.
- Where anisotropy can matter: (i) the first collision of a photo-excited (vertical-transition) or DM-excited carrier, which starts
  at a specific k; (ii) the shell-averaged W(|q|), which smears the direction-specific pair excitations (indirect gap along X).

**Next physics candidates (not yet in any of these rate models):**
1. Phonon-assisted (second-order) impact ionization, and collision broadening of hot states (ħΓ_ph ≈ 60–100 meV at 2–5 eV).
   Both relax momentum conservation near threshold and are temperature dependent through phonon occupation. They are an
   alternative to "E_g(T) only" for the Lewis 163/213/233 K trend. Order of magnitude: Γ_ph/ω × the direct rate. Also check
   intracollisional broadening (Bude, Hess, Iafrate PRB 45, 10958 (1992)).
2. Direction-resolved W(q, ω), instead of shell-averaged, for the near-gap indirect pair excitations.
3. Secondary-birth energetics: the k-resolved energy-loss and pair-split distribution from the same Γ_nk integrand, replacing
   the JDOS split. This is the prime suspect for the ε excess.
4. First-collision memory for photo/DM-excited carriers (vertical k, q-resolved for DM).
5. Exchange (≤ ×0.75, Kotani) and the GW/BSE loss-function reduction (Nielsen & Fischetti), both as bounds.

## 10. Five physics items benchmarked (2026-12-16 ~08:50 EST, yield_si_band_physics.py, 3000 events)

chi2 over the 16 Lewis p2 points (data sigma from the figure + binomial MC; at 163 K sigma is an upper bound 0.0122, so chi2 is conservative there). RK p100K: chi2 599.

| variant | chi2 | p2 rms 163/213/233 | eps150 (eV) | Fano | BEEM rms | Canfield rms |
|---|---|---|---|---|---|---|
| band | 286 | 0.054/0.095/0.087 | 4.29 | 0.109 | 0.136 | 0.344 |
| +sec | 278 | 0.051/0.093/0.086 | 4.30 | 0.103 | 0.145 | 0.347 |
| +dir | 256 | 0.054/0.086/0.086 | 4.29 | 0.107 | 0.134 | 0.338 |
| +brd (T-matched) | 295 | 0.054/0.093/0.094 | 4.27 | 0.103 | 0.125 | 0.323 |
| +first | 267 | 0.049/0.090/0.089 | 4.29 | 0.100 | 0.136 | 0.346 |
| all | 278 | 0.058/0.085/0.094 | 4.26 | 0.107 | 0.128 | 0.324 |
| all_U (umklapp corr.) | 527 | 0.095/0.118/0.125 | 4.11 | 0.104 | 0.076 | 0.253 |
| all_U x0.75 | 344 | 0.069/0.093/0.102 | 4.21 | 0.102 | 0.099 | 0.296 |

Figure: latex/figures/Y_band_physics.png (plot_band_physics.py).

Reading:
- Own band rate halves RK's chi2, but chi2/dof ~ 17 is still not a fit.
- The five items move chi2 by <= 30, the size of the MC noise: none is individually significant. Their physics is still needed for an honest model; it just does not decide p2.
- The residual is a shape, not a level: the model is too low at 4.8-5.7 eV (most at 213/233 K) and too high at 7.76 eV (0.76 vs 0.65) at every T. The onset is too steep.
- The data change with T at 4.78 eV (0.06 at 163 K vs 0.13 at 213 K, ~4 sigma with the extracted bars) although Lewis report no significant T dependence; Canfield at 300 K is higher still. The model's T dependence (gap shrinkage, broadening) is far smaller. Either a real T effect we lack (phonon-assisted absorption distributing the first pair, thermal population of the initial state) or a measurement systematic (Lewis' P_sat analysis). Open.
- Tension: the umklapp correction U (rate x1.7 at 2-3 eV) fixes eps (4.11), BEEM and Canfield but doubles chi2. The low-E rate that p2 wants is lower than what eps/BEEM/Canfield want. The exact N16 overlaps decide what the true rate is; if U holds, the p2 shape must come from the first-pair (absorption) side, not the rate.

- Full eps^-1_GG' (ii_eps_full_8, 8^3 IBZ, ecut 50, 1.5 min): the summed off-diagonal |Im W_GG'| is 0.4-6x the diagonal at 1.5-4.5 eV, largest near threshold and at large q. This metric overstates the effect (|.| removes phase cancellation, and nG^2 entries vs nG), but the diagonal approximation (a) is not safe a priori. Next: the rate with full W and exact rho_G, i.e. rho^* W rho per (k, q). The run is so cheap that a no-symmetry full-BZ eps^-1 (avoids rotating W with diamond's fractional translations) is the simplest route.

## 12. Phonon step fix, energy budget, data tension, optical split (2026-12-16 ~14:00 EST)

Energy budget (yield_si_budget.py, 163 K, exact rates + five items, 150 eV), per pair: E_g 1.15 + phonons above threshold 1.04 +
residual kinetic 1.79 (two carriers) = eps 3.98. Klein's phenomenology (2.8 E_g + r hw, r hw ~ 0.5-0.6) puts the phonon term near
0.5-0.6 eV, so the remaining +0.25 eV excess sits in phonon losses above threshold.

Bug fixed (dmtargets/ionization.py, CascadeELF._phonon_walk): the discrete walk moved carriers by a fixed hw_ph = 63 meV per phonon
event, although the EPW tables give the rate-weighted mean phonon energy (40-54 meV). Default now uses the table value; the old
behaviour is phonon_hw_fixed=True. eps150: 4.11 -> 3.98 (exact rates), 4.29 -> 4.17 (Wannier rates). Tests: 62 passed.

After the fix (chi2 vs Lewis, 16 points; RK 599): band 456, all_X 774; BEEM rms 0.057, Canfield rms 0.19 (best so far), eps 3.98.
Lewis and Canfield disagree: (eta - 1) from Canfield (photodiode, 300 K) is ~2x Lewis (SiPM, 163-233 K) at every energy 4.8-7.8 eV.
all_X matches Canfield within ~10% up to 6.6 eV and overshoots Lewis by 35-55%; no model with weak T dependence fits both. Lewis'
P_sat = 0.85 alternative analysis moves Lewis up. The skipper measurement (absolute eta + variance/mean + spatial correlation) would
settle it.

First-pair split: fully vertical vs fully joint-DOS split changes p2 by <= 0.07, and phonon-assisted absorption is a few % of
absorption above 4 eV, so non-vertical absorption cannot reshape the onset. The dipole matrix element does matter: OpticalSplit
(GPAW nlopt PAW momentum matrix elements, EPW lifetime width at T) on a coarse 6^3 grid cuts all_X chi2 798 -> 412 vs the same grid
with flat weights (Canfield rms 0.196 -> 0.241). 24^3 table queued (si_optical_N24). eps_2 check at 6^3: peaks 3.22 / 4.12 eV vs
measured 3.4 / 4.27 (RPA + scissor, no excitonic shift).

Full W (ii_band_fullW.py): eps^-1_GG' on every q of the 8^3 grid (ecut 70, 80 bands), contraction n*_G A_GG' n_G' copied from GPAW
g0w0.py (A Hermitian PSD checked; the conjugation convention changes a state's rate by ~14%). Queued: ii_fullW_eps_N8 -> ii_fullW_rate_N8.

## 13. Device-level model of the Lewis SiPM data (2026-12-16 ~16:15 EST; user: model their device, then trust the bulk)

Goal: reproduce Lewis et al. with the device physics included, so the bulk prediction (deposits away from surfaces, e.g. dark
matter) can be trusted. Nothing fitted to Lewis; unknown device parameters carried as ranges.

What Lewis measure (arXiv:2410.13033 source, read in full): Hamamatsu VUV4 (p-on-n, SiO2 passivation; our p_n data are VUV4 at
163/213/233 K), 9 nm FWHM monochromator, p_n = distribution of ELECTRONS reaching the avalanche region normalised to photons giving
>= 1 (rho(V) = sum p_n [1 - (1 - P_a)^n]). Losses that remove all of a photon's electrons cancel; only differential losses change p2.
D_x < 1 nm (VUV4); P_sat = 0.847 +- 0.023 alternative (their eta slightly higher). Their 3-parameter fit gives p3 < 1.5e-6: an
independent shape test (bulk model: p3 ~ 0.10 at 7.76 eV).

Model (src/dmtargets/device_cascade.py; bulk limit verified, src/tests/test_device_cascade.py): same rates / pair creation / photon
split as the bulk cascade, plus absorption depth (Aspnes & Studna <= 6 eV; GPAW RPA+LFE scaled to Aspnes above, scale 1.02 +- 0.11;
si_optics_vuv.py), Wannier band velocities (~1e6 m/s at 2-3 eV: mean free path ~9 nm vs d ~5.5 nm), Si/SiO2 emission (normal-energy
criterion for amorphous oxide, step transmission; barriers 3.15 / 4.6 eV), oxide backscatter / return, specular or diffuse reflection,
free-hole-gas energy loss in the p+ layer (Lindhard RPA, Ritchie formula; 3 eV/ps at 1e19, 22 eV/ps at 1e20 vs phonons ~4.4 eV/ps;
rates 1e13-1e14 /s as in Fischetti PRB 44, 5527 (1991)), band-gap narrowing (systematic), D_x, bandpass, Lewis counting.

First look (163 K, 20k photons): oxide emission 5-7 % of photons at 6.9-7.76 eV (-0.02..-0.04 in p2); surface doping dominates:
p2(6.9 eV) 0.64 / 0.54 / 0.30 for N_s = 0 / 1e19 / 1e20 (data 0.467), p3(7.76) 0.10 / 0.06 / 0.015. VUV4 surface doping is not
public -> scanned (0 - 1e20) with a full one-at-a-time error budget (yield_si_device.py; queued dev_lewis_scan, 50k photons/point).

### 13a. Result of the device scan (dev_lewis_scan, 50k photons/point, 2026-12-16 17:38 EST; analyze_yield_si_device.py)

Correlated treatment (each device/model parameter = one nuisance shared by all 16 points; C = diag(data, MC) + sum s s^T):
| N_s (cm^-3) | 0 | 1e18 | 3e18 | 1e19 | 2e19 | 3e19 | 5e19 | 1e20 |
|---|---|---|---|---|---|---|---|---|
| chi2_corr / 16 | 51.3 | 53.1 | 45.9 | **40.4** | 49.3 | 47.6 | 63.5 | 69.6 |
| data+MC only | 492 | 438 | 349 | 184 | 142 | 167 | 543 | 801 |
| p3(7.76 eV) model | 0.10 | 0.10 | 0.085 | 0.06 | 0.037 | 0.034 | 0.019 | 0.015 |
The earlier diagonal (quadrature) chi2 23.1/16 was optimistic: correlated systematics cannot absorb shape mismatches.
(Bulk-only all_XW/optical: chi2 712 vs data errors.)
* The data are not T-consistent within their errors: a T-independent p2 at each energy gives chi2 10.5 (4.78 eV) and 21.0
  (5.65 eV) for 2 dof; saturated T-independent fit chi2 34.0 / 10 dof. No smooth-in-T model can go below ~34. PDG-style
  scale factor S = 1.84; with S-scaled data errors chi2_corr = 17.2 / 16 at N_s = 1e19 (25.0 at N_s = 0).
* Mean yield at 7.76 eV (163 K): model 1.83 vs Lewis I-V 1.62 and waveform 1.66 (independent of the p_n fit); at 6.90 eV
  1.54 vs 1.49 / 1.48; at 5.65 eV 1.16 vs 1.17 (waveform). The excess is at 7.76 eV only, carried by p3 = 0.06 that Lewis
  exclude (p3 consistent with 0). Best-fit nuisance pulls point the same way (kpar -2.0, bgn -1.2, f_bs -1.2: the data want
  more loss of the second/third carrier at the highest energies than the device model gives).
* Device effects are large: at 6.9 eV bulk p2 0.67 vs device 0.52 (N_s = 1e19), so the raw SiPM numbers must not be used as
  bulk yields. Figure: latex/figures/Y_device_lewis.png. Open: p3/eta excess at 7.76 eV (bulk hot-carrier multiplication
  too strong at 7-8 eV, or missing near-surface loss of secondaries).

### 14a. First AHC numbers (production, 2026-12-16 ~17:50 EST)
On-shell Fan+DW gap shift at Gamma -> Delta_1 min: N=24 -58.9 meV, N=32 -58 meV (T=0); linearised -55 meV. Literature AHC
-56 to -64 meV. T dependence: -68/-69 meV at 150 K, -94/-97 meV at 300 K, i.e. E_g(300) - E_g(0) = -37 meV (measured -46 meV
incl. thermal expansion). Relaxed lattice: LDA 5.394, PBE 5.469 A -> a* = 5.432 +- 0.037 A; PBE gap 0.571 eV at a*;
=> E_g(0 K) ~ 0.571 + 0.644 - 0.058 = 1.157 eV (measured 1.170).
FINAL (N = 24/32/40, 1/N extrapolated; si_gap_abinitio.json): E_g = 1.159 / 1.149 / 1.146 / 1.135 / 1.132 / 1.119 eV at
0 / 135 / 163 / 213 / 233 / 300 K, +- 0.063 eV (lattice 0.037, G0W0 0.05, e-ph <= 0.009, expansion 0.005). Measured (Varshni):
1.170 / 1.159 / 1.154 / 1.145 / 1.141 / 1.124 -> differences -0.011 to -0.009 eV, i.e. 0.2 sigma. dEg/da = +1.0 eV/A.

## 14. Bulk (DM) prediction with no empirical input: audit and replacements (2026-12-16 ~16:45 EST)

User: the Lewis comparison may use measured device inputs, but the general bulk prediction must be entirely ab initio.
Rule adopted: device-only inputs (Aspnes n,k, oxide barriers, doping, monochromator, f_ret, ...) live only in
device_cascade.py / yield_si_device.py. Everything the bulk cascade uses must come from a first-principles calculation,
with its theory uncertainty propagated. The Lewis comparison must use the SAME ab initio bulk model, otherwise the
validation does not transfer to the bulk.

| Input (bulk path) | Now | Status | Ab initio replacement |
|---|---|---|---|
| E_g(T) (thresholds, scissors) | Varshni fit to measured gaps | empirical | PBE(a*) + G0W0 + AHC e-ph ZPR and T dependence (si_gap_abinitio.py) |
| lattice constant | measured 5.431 A | empirical | a* = mean(LDA, PBE relaxed) +- half spread (Haas, Tran & Blaha 2009 bracketing); test: 5.395 / 5.470 -> 5.433 +- 0.037 A |
| loss function W(q,w) | GPAW RPA+LFE, TB09 xc, scissor to 1.11 eV | semi-empirical (mBJ parameters fitted to gaps; 1.11 measured) | PBE RPA+LFE, scissor to E_g^ab(135 K) (si_abinitio_elf_spec.py -> specs/Si_abinitio.yaml) |
| band energies, DOS, band tables | GPAW/Wannier PBE, scissored to Varshni | PBE ab initio; scissor empirical | same bands, scissor to E_g^ab; G0W0 stretch (1.07 c / 1.06 v) kept as the v_scale systematic |
| impact-ionization rates (X, XW) | exact PW overlaps x W (above) | ab initio once W is | inherit the PBE package; E_g change propagated by Eg_shift (to be checked against a rebuild) |
| phonons and e-ph rates | EPW DFPT | ab initio | unchanged (hw_ph = 0.063 and D_eV_cm in the CascadeELF call are overridden by the EPW tables) |
| first pair (photon) | GPAW nlopt |p_cv|^2, EPW width | ab initio; photon-only | not used for DM (DM energy enters via the ELF) |
| e_eh_eV = 3.6 in the package | spec value | unused by CascadeELF | none needed |
| density | 2.33 g/cm^3 | measured | from a* and the natural-abundance mass |

Test-scale numbers (ecut 12, coarse meshes, NOT results): PBE indirect gap 0.537 / 0.575 / 0.611 eV at a_LDA / a* / a_PBE
(dEg/da ~ +0.99 eV/A, so sigma_a -> +-0.037 eV on E_g); PBE gap at 5.431 A 0.573 eV (GPAW N24: 0.569). G0W0 correction
+0.644 eV (ii_g0w0.json). Production AHC (ecut 24 Ha, DFPT 8^3, fine q 24/32/40) queued.
Error budget on E_g (planned): lattice (+-0.037), G0W0 convergence/PPA (+-0.05, Klimes et al. PRB 90, 075125 (2014)),
G0W0 k-transfer (spread of QP shifts near the CB edge), AHC q convergence (|extrapolated - N=40|), on-shell vs linearised
QP, thermal/zero-point lattice expansion (+-0.005, not computed). Expected total ~0.06-0.07 eV, i.e. ~5 % on E_g; it
propagates to the bulk p_n and is part of the ab initio prediction's error (measured E_g is a cross-check, not an input).

### 14b. Fully ab initio bulk chain: benchmarks and Lewis device comparison (2026-12-16 ~20:40 EST)
DMT_ABINITIO=1 (abinitio_switch.py): PBE loss package scissored to E_g^ab, E_g^ab(T), density from a*, band tables and exact
rates rebuilt (ii_band_build_ab 19 min, exact N16/N20 25/78 min). Band rates with the PBE package / TB09 = 0.65-0.73 (1.5-4 eV),
0.77-0.83 (5-7.5 eV).
Bulk benchmarks (optical split, 3000 ev): all_X chi2 435 / eps150 4.10 / BEEM 0.071 / Canfield 0.263; all_XW 539 / 4.05 / 0.060
/ 0.236 (legacy 606 / 3.99 and 712 / 3.93 / 0.059 / 0.183). Removing the empirical inputs helps the near-threshold shape and
worsens eps (+9 % vs 3.71-3.75): the eps excess is not an artefact of the TB09/Varshni inputs.
Device comparison (correlated chi2, 16 pts): N_s = 0 / 3e18 / 1e19 / 2e19 / 3e19 -> 54.3 / 50.1 / 43.8 / 58.9 / 63.9;
S-scaled (S = 1.84 from the data's own T scatter) 20.8 / 19.1 / 18.3 / 24.6 / 26.3. Mean yield at 163 K: 5.65 eV 1.13 (data
1.10-1.17), 6.90 eV 1.46 (1.48-1.49), 7.76 eV 1.75 (1.62-1.66; legacy 1.83). p3(7.76) 0.04.

### 14c. Gap-error propagation fixed; ab initio DM tables (2026-12-16 ~23:50 EST)
Shifting E_g alone (first attempt) left band tables and the loss-package scissor at the central gap: eps150 stayed 4.06 for
E_g +- 1 sigma, i.e. the gap error was underestimated. Now DMT_EG_NSIGMA = +-1 rebuilds the whole gap-dependent chain (loss
package abinitio_pbe_p1/_m1, band tables _ab_p1/_ab_m1; exact/Wannier ratio formed at the central gap).
* DM tables, 135 K (yield_si_dm_abinitio.py, 3000 ev/E; data/si_ionization/abinitio/p135K_{heavy,light}[_err].csv,
  pn_135K_abinitio.json): eps150 heavy 4.06 (+0.11/-0.11 gap, +0.04 model), light 4.06 (+0.11/-0.10, +0.05); Fano 0.11.
  <n> (heavy): 6 eV 1.36, 8 eV 2.03, 10 eV 2.43, 15 eV 3.66, 20 eV 4.91, 30 eV 7.35, 50 eV 12.3. Distributions much narrower
  than RK p100K (p2 peaks 0.84 at 8 eV vs RK 0.80 at 7.6 eV; p3 0.68 at 12 eV vs RK 0.67 at 10.8 eV; p3(10 eV) 0.40 vs 0.67).
  Figure latex/figures/Y_dm_pn_abinitio.png. Above ~8 eV the gap chain dominates the error (+-0.03-0.06 per p_n).
* Bulk photon prediction regenerated (yield_si_bulk_abinitio.json): 163 K p2 = 0.065 +- 0.026 (4.78), 0.190 +- 0.042 (5.65),
  0.601 +- 0.074 (6.90), 0.798 +- 0.022 (7.76); p3(7.76) 0.076 +- 0.029; <n>(6.90) 1.62 (1.54-1.70 for E_g +- 1 sigma).
* Status vs measured eps (3.71-3.75 at 123-130 K): 4.06 +- 0.12 -> ~2.7 sigma high. Combined with the 7.76 eV yield excess vs
  Lewis (model too many pairs there), the residual is energy dependent (too many pairs at 7-8 eV, too few by 150 eV): points
  at the hot-carrier energy-loss channel between ~8 and ~50 eV (plasmon/ELF loss sharing, phonon loss at high E), not the gap.

### 14d. Working the discrepancies: what is ruled out, and the missing created-pair e-h interaction (2026-12-17 ~08:15 EST)
Targets: eps150 4.06 +- 0.12 vs 3.71-3.75 measured; Lewis 163 K p2 low at 4.78/5.65 eV (device 0.041/0.131 vs 0.062/0.159);
7.76 eV p3 0.04 (Lewis fit p3 ~ 0); 213/233 K low-E points.
Ruled out / bounded (scratch, DMT_ABINITIO=1, 135 K, 400-500 events; eps stat +-0.02):
* band -> loss-function handover window (6,8) vs (5,6), (7,9), (7.25,10) eV: eps150 +0.00..+0.016, eta(7.76) +0.00..+0.015 ->
  small systematic (+-0.02), not the cause (CascadeELF band_blend kwarg, opt-in).
* e/h split of created pairs (band split vs joint-DOS everywhere): -0.02.
* PAW augmentation of the pair densities: <= 5-12 % only at |q+G| > 2 (2 pi/a) (paw_pair.py).
* Exact-rate k convergence: N16 vs N20 agree within MC scatter at 2-7 eV for both kinds; the hole deficit vs Kunikiyo (0.45x at
  3 eV, 0.6x at 4 eV) is not a grid artifact. Swapping in the published rates (both kinds) still gives eps150 3.99.
* Phonon rates are the strong lever (x0.7: eps -0.16; x1.3: +0.07): eps is set by the ii/phonon competition at 2-5 eV, as in
  Nielsen & Fischetti (sec. 11). Our EPW rates (1.0-1.7e14 /s at 2-5 eV, 300 K) are in line with full-band literature; no reason
  to rescale.
* 213/233 K: the data are non-monotonic in T (p2(4.78 eV) = 0.062 / 0.129 / 0.093 at 163 / 213 / 233 K; T-scatter chi2 10.5/2
  and 21.0/2 at 4.78/5.65 eV); no smooth physical T dependence can produce that -> data-side systematic, absorbed by the PDG S.
All three remaining discrepancies point the same way: near-threshold (2-4 eV) ionization is too weak (BEEM QY 30 % low at
2.5-3 eV, p2 low at 4.78/5.65 eV, eps high). The ingredient missing from the RPA loss-function rate there: the screened
attraction of the CREATED electron-hole pair (BSE direct kernel). Impact ionization is the time reverse of band-to-band Auger
recombination, which in Si is strongly enhanced by e-h correlations (PRL 65, 215 (1990)); detailed balance requires the same
pair factor on the ionization rate.
* Size estimate (parabolic 3D Sommerfeld factor, R_x 14.7 meV, scratch sommer.py): rate x1.5-1.6 at 2.5 eV, x1.4 at 3 eV, x1.2
  at 7 eV; eps150 4.07 -> 3.91; QY_e(3 eV) 0.16 -> 0.22; bulk 163 K p2(4.78) 0.066 -> 0.107, p2(5.65) 0.198 -> 0.279; but
  eta(7.76) 1.95 -> 2.07, p3 0.075 -> 0.14. The parabolic factor never returns to 1 (no f-sum rule), so it overstates the high-w
  part -- exactly what drives 7.76 eV. Not used; motivates the ab initio calculation.
* Ab initio: si_bse_ratio.py = GPAW BSE vs RPA (same 4v+4c basis, W from 50 bands / 50 eV, scissor to E_g^ab(135 K), PBE at a*)
  at finite q along Gamma-X and Gamma-L -> R(q, w) = L_BSE / L_RPA (0.2 eV smoothed). First point N=8, q = 0.75 X (0.87/A):
  R ~1.3 at 1.3-2.5 eV, 1.1-1.4 at 3-4 eV, ~1.6 at 5-6 eV, ~1.2 at 8-12 eV; f-sum BSE/RPA 0.95 (weight moved out of the
  basis-truncated plasmon region). Convergence set queued (dft lane): bse_N8_q (all q), bse_N8_conv (nc 8; W 100 bands/80 eV),
  bse_N10 (all q), bse_N12_X5 (0.83 X).
* Application: si_bse_package.py multiplies the ab initio package by R(|q|, w) (w <= 8 eV, taper to 1 at 12 eV; |q| above the
  computed range: 'hold' or 'taper' -> systematic) -> DMT_EXC=bse_hold|bse_taper in abinitio_switch (package + band tables
  suffix; exact/Wannier ratio from the central build). Then band tables -> eps150, BEEM QY, Lewis device fit, DM tables.

## 11. Related work: is a fully ab initio near-threshold p_n new? (searched 2026-12-16)

The search was web search plus earlier reads. It was not a systematic database search, so treat "new" as provisional.

**Semi-empirical pair-creation models.** These carry fitted constants and only energy (or random-k) kinematics:
- Kane, PR 159, 624 (1967);
- Alig, Bloom & Struck, PRB 22, 5565 (1980): rate ratio with one constant A;
- Ramanathan & Kurinsky, PRD 102, 063026 (2020), the RK model: Alig-type rate, first-pair split fitted to Scholze, temperature via
  E_g(T) only. RK is the standard p_n in Si dark-matter analyses. The first-principles crystal-response papers (e.g.
  arXiv:2306.14944; QCDark; the 2025 CCD dark-state paper arXiv:2511.02023) still take p_n from RK.

**Full-band impact-ionization rates** (rates only, no near-threshold pair statistics):
- Kamakura et al., JAP 75, 3500 (1994) and Kunikiyo et al., JAP 79, 7718 (1996): empirical-pseudopotential bands;
- Sano & Yoshii (1992, 1994); Bude & Hess (1992);
- Kotani & van Schilfgaarde, PRB 81, 125201 (2010): QSGW;
- Kamakura, Kotani et al., SISPAD 2016.

**Full-band Monte Carlo of the mean pair energy and quantum yield:**
- **Fang et al.**, "Understanding the average electron–hole pair-creation energy in Si and Ge based on full-band Monte Carlo
  simulations", IEEE TNS 66, 444 (2019). Their ε in Si is about 3.69 eV, with semi-empirical full-band rates.
  - **Read in full next.** Our cascade gets 4.29 eV with comparable rates, so the difference (energy-loss distribution,
    secondaries, phonons) is directly informative for our ε excess.
- **Nielsen & Fischetti**, arXiv:2308.03893 and arXiv:2311.05011 (2023), arXiv:2610.16949 (2026). First-principles DFT/EPW
  plus a turboEELS loss function, and GW/BSE.
  - ε in Si: 3.10 eV (DFT), 3.50 eV (GW/BSE).
  - Quantum yield vs Bauer & Ludeke.
  - They report the mean pair energy and the quantum yield; no p_n, no photon or dark-matter first pair, no temperature
    dependence. Their loss rate uses a spherically isotropic loss function.
- **Bernardi et al.**, PRL 112, 257402 (2014): ab initio hot-carrier thermalization in Si (electron–phonon plus GW electron–electron
  lifetimes), solar-spectrum carriers. Not pair statistics.
- **Govoni, Marri, Ossicini et al.**: first-principles carrier multiplication in Si nanocrystals (review arXiv:1809.07548), with
  bulk Si as a reference. Not near-threshold p_n in bulk.

**Measurements:**
- Lewis et al., arXiv:2410.13033 (EPJC 2025): p1 and p2 at 3.3–7.75 eV, 163/213/233 K. Statistical errors dominate; **no
  temperature dependence observed**; an alternative analysis assuming a saturated avalanche probability P_sat = 0.85 gives
  slightly higher η.
- Canfield 1998, Korde 1987 (300 K); Scholze (ε, 300 K); Bauer & Ludeke PRL 72, 928 (1994) (BEEM).
- Lowe & Sareen, NIM A 576, 367 (2007): ε(T), 80–270 K, 3.737 eV, −0.0132 %/K; Fano 0.118 constant.
- Rodrigues 2020 and Botti 2022 (skipper-CCD ε and Fano).

**What would be new here**, provisionally:
- p_n(E) near threshold, not only ε or the mean quantum yield;
- impact ionization from the k-resolved GW-type Im Σ on real bands, validated against exact plane-wave pair densities with umklapp
  (and later the full ε⁻¹_GG′);
- EPW phonons with temperature-dependent collision broadening;
- band-resolved secondaries;
- first-pair kinematics for photons and dark matter;
- benchmarked with χ² against Lewis at three temperatures, plus ε, Fano, BEEM and Canfield.

To do before claiming priority: read Fang 2019 and the full Nielsen & Fischetti 2026 paper. Search arXiv 2025–26 for
"ionization yield", "pair creation probability", "quantum yield silicon" together with dark matter / skipper.
