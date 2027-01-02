# From the photon benchmark to dark matter in the CCD bulk: doping, kinematics, and the error budget (2026-12-17)

Goal (user, 2026-12-17): an ab initio p_n(E) for dark-matter deposits anywhere in a skipper CCD, with airtight systematics.
Physical correctness first, agreement with data second. The Lewis device comparison validates the model; it is not used to tune it.

## 1. What changes between a photon in Lewis's SiPM and dark matter in a CCD

| | VUV photon (Lewis) | DM in the CCD bulk |
|---|---|---|
| where | first 5-100 nm (absorption length), next to a doped, field-carrying surface | uniformly in 675 um of fully depleted high-resistivity Si |
| surface losses | escape, back-scatter, surface recombination (device model, measured inputs) | none (bulk is > 1 um from any surface for > 99.7 % of the mass) |
| free carriers | n+ surface layer (N_s ~ 1e19) | none: depleted, ~1e11 ionized donors, carriers swept out |
| first pair | vertical transition (q ~ 0), optical matrix elements | momentum transfer Q >= w / v_max (DM kinematics), any mediator |
| temperature | 163-233 K | ~135 K |

## 2. Doping (what it does, and where it matters)

Free carriers, not the dopant concentration as such, are what change the cascade. In depleted Si they are absent.

* **Depleted silicon** (the CCD bulk, and every depleted junction): ionized dopants only.
  * They scatter hot carriers elastically (rate proportional to N). Energy is conserved, so the energy-only cascade is unchanged.
  * The depletion field (~1e3 V/cm) heats carriers by about 1e-5 of the phonon energy-loss rate. Estimate: drift mobility of a
    hot carrier ~35 cm^2/Vs over ~0.5 ps of thermalization, giving 2e-5 eV gained, against ~5 eV/ps lost to phonons.
  * So the bulk yield is the intrinsic yield, independent of N for any depleted region.
* **Neutral (undepleted) doped silicon**: the backside contact layer, and gate-side implants if undepleted. Module
  `dmtargets/doping.py`, driver `src/analysis/doping_yield.py`. Inputs are all ab initio:
  * Wannier/PBE band DOS and masses: ml 0.967, mt 0.193, m_cond 0.264, m_d/valley 0.331; holes from the top 3 bands, no SOC.
  * eps(q, 0) from the loss package by the exact sum rule: eps_inf = 11.56 (measured 11.7).
  * Tests passed: k_s equals Thomas-Fermi from the DOS (within 6 % at 1e20); the plasmon pole equals the analytic omega_p for the
    mass used; the f-sum rule closes to 1.00-1.03.

  The physics included:
  1. **Hot-carrier energy loss to the free-carrier gas.** Finite-T Lindhard in the ab initio background, with the plasmon pole
     (cf. Fischetti PRB 44, 5527 (1991)).
     * Only transfers w <= WCAP (1 eV; varied 0.5-1.5 eV) count as heat. A larger kick makes a new hot carrier.
     * Net loss at 3 eV: 0.05 eV/ps at 1e17, 0.4 at 1e18, 4-5 at 1e19, about 30 at 1e20 (n-type). Compare ~5 eV/ps to phonons.
  2. **Screening of the ionizing interaction by free carriers.** Factor <|eps_val / (eps_val + d eps_fc)|^2> over the band-table
     collisions, with eps_val from the loss function by Kramers-Kronig on 1/eps. Effect < 1e-3 even at 1e19: negligible.
  3. **Band-gap narrowing (RPA, GW-type).** Dynamic band-edge correlation (continuum + plasmon pole), majority exchange screened
     by the occupied-state term, and second-order impurity shift on the metallic side only (Berggren & Sernelius PRB 24, 1971).
     * Result: 23 / 94 / 171 meV at 1e18 / 1e19 / 1e20. Photoluminescence data: ~20-30 / 65-75 / 120-150 meV.
     * The static COHSEX version gave 40 / 122 / 222 meV, the known overestimate.
     * Systematic: +-30 %.
  4. **Burstein-Moss blocking** (degenerate): carriers must be created above E_F. E_F - E_c = 7 / 68 meV at 1e19 / 1e20.
  5. **Freeze-out at 135 K.** Effective-mass binding R* = 26.9 meV, screened to 0 at the Mott density 1.4e18. A variant uses the
     measured 45 meV with N_M 3.7e18.

  First number, 1e19 n-type neutral: eps150 = 4.41 +- 0.02 vs 4.06 intrinsic. The free-carrier loss outweighs the 0.10 eV gap
  narrowing. Full grid 1e11-1e20, n and p, with systematic variants: job doping_yield -> data/si_ionization/doping/doping_yield.json.

* **Relevance to DM.** Neutral heavily doped layers are a tiny fraction of the target: backside ~ 1 um of 675 um. Their main
  effect on DM searches is through partial charge collection (device physics), not through the ionization yield.

## 3. DM channels and momentum matching

Channels (user: heavy and light mediator, complex scalar DM; dark photon):

* **DM-electron scattering via a dark-photon-type mediator.** The DM couples to the electron density like a photon and is
  screened by the medium.
  * Rate: dR/(dQ dw) ~ Q^3 |F_DM(Q)|^2 ELF(Q, w) eta(v_min). F_DM = 1 (heavy) or (alpha m_e / Q)^2 (light);
    v_min = Q / 2m_chi + w / Q (Knapen, Kozaczuk & Lin PRD 104, 015031 (2021); Hochberg et al. PRL 127, 151802 (2021)).
  * Complex scalar vs Dirac fermion: identical at leading non-relativistic order. Only the relic targets differ.
  * SHM: v0 238, v_esc 544, v_E 250.5 km/s (Baxter et al. EPJC 81, 907 (2021)).
* **Dark-photon absorption** (bosonic DM, m = w). Q = m v ~ 1e-3 w, so the transitions are vertical: the photon first pair in the
  bulk. This is exactly the case benchmarked against Lewis once their device is modelled. The bulk photon prediction
  (yield_si_bulk_abinitio.json, at 135 K) *is* the dark-photon absorption p_n.

**Momentum matching (new; the old QSplit 'light' and 'heavy' modes ignored it).**
* Since v <= v_esc + v_E ~ 795 km/s, Q >= w / v_max: 1.0 / 2.0 / 3.9 1/A at 5 / 10 / 20 eV (m_chi >= 10 MeV).
* So a light-mediator deposit is **not** a nearly vertical transition. It sits at Q_min, which is comparable to the BZ size
  (2 pi / a = 1.16 1/A) and grows linearly with w.
* At m_chi = 1 MeV only w <~ 3-4 eV is open.
* Heavy-mediator weight extends far out: median Q = 5.2 / 3.5 / 4.1 / 11 1/A at 3 / 5 / 10 / 20 eV (m_chi 100 MeV). The large-Q
  ELF (impulse-approximation tail beyond q_join 4.975 1/A) matters.

**First-pair split.** New `dmtargets/dm_first_pair.py` (DMSplit) draws Q from the kernel and the e/h split from the momentum-resolved
pair spectrum S(Q, w, f). The table comes from new `src/analysis/dm_pair_split.py`: PW pair densities with umklapp, |Q| <= 8 1/A,
PBE at a*, scissor to E_g^ab.
* Mean electron share <f>: ~0.35-0.45 at 3-5 eV, ~0.65-0.69 at 10 eV, ~0.87 at 20 eV (Compton-like). Coarse N=4 table.
* Sensitivity of <n> to the split model (vertical / optical / old heavy / old light): up to 6-7 % at 6-14 eV, so it matters.

Open items:
* (i) N=10/12 tables (queued).
* (ii) The split beyond Q = 8 1/A: test saturation in Q, or extend.
* (iii) All-electron (PAW) pair densities at large Q: does the AE/PS ratio vary between band pairs? If not, the conditional split
  is unaffected.
* (iv) Large-Q ELF tail (impulse approximation far off the Bethe ridge) as a rate systematic.

## 4. Created-pair electron-hole interaction (BSE), as a function of energy and momentum

R(q, w) = L_BSE / L_RPA, same basis (src/analysis/si_bse_ratio.py). A ratio of 1 means no effect.

| q (1/A) | 1.5-2.5 eV | 3-4 eV | 5-6 eV | 8 eV |
|---|---|---|---|---|
| 0.25-0.3 | ~1.06 | ~1.06 | ~1.0 | ~0.8 |
| 0.4-0.6 | 1.1-1.4 | 1.1-1.2 | 1.0-1.2 | 1.05-1.15 |
| 0.75-1.0 (N8, N10) | 1.3-1.5 | 1.1-1.4 | 1.6-1.7 | 1.15-1.25 |

* At small q the weight is redistributed (f-sum). At the indirect-gap q, which dominates near-threshold ionization, the rate is
  enhanced.
* nc 4 -> 8: ratio unchanged within 0.03 up to 8 eV.
* Pending: W basis (100 bands / 80 eV), N=10 all q, N=12 at 0.83 X. Then package -> band tables -> eps, BEEM, Lewis, DM.

## 5. Error budget: every input of the bulk DM p_n, how it is varied, status

Propagation: each systematic k is run through the full chain at its +-1 sigma (or bracket) and gives a shifted table
delta_k p_n(E). Covariance C(E, E') = sum_k delta_k(E) delta_k(E') + MC (independent sources). The tables ship with C, not only
diagonal errors. Script to write: pn_error_budget.py, with a registry of nuisances.

| # | input | sigma / bracket | how propagated | status |
|---|---|---|---|---|
| 1 | gap E_g^ab(T) (G0W0@PBE + AHC) | 0.063 eV (lattice 0.037, GW 0.05, e-ph 0.009) | full chain +-1 sigma | done |
| 2 | band dispersion beyond scissor (GW stretch) | G0W0 band energies vs scissor | rebuild tables with GW-corrected bands | open |
| 3 | spin-orbit (44 meV split-off) | with / without SOC bands | hole statistics, hole tables | open (small) |
| 4 | loss function k convergence (8^3 overshoots optics by 44 %) | 8^3 vs 12^3 / 16^3 package | full chain | open: high priority |
| 5 | local fields beyond diagonal (full-W / diag 1.13, legacy N8) | recompute on the PBE package; all_X vs all_XW | chain | partly (variant spread) |
| 6 | created-pair e-h interaction (BSE) | k mesh N8/N10/N12, W basis, large-q hold/taper | chain with R(q, w) package | running |
| 7 | large-Q ELF tail (impulse approximation) | IA vs smooth continuation of the RPA at q_join | DM kernel + split | open |
| 8 | exact-overlap / Wannier ratio X | N16 vs N20 | stat in X | done |
| 9 | PAW augmentation of pair densities | <= 5-12 % above 2 (2 pi / a) | rate factor at large Q | bounded; add as nuisance |
| 10 | collision broadening gamma (Lorentzian) | gamma x 0.5 / x 2 | band tables | open |
| 11 | exchange (direct-exchange interference) in ii matrix elements | spin-averaged \|M_d - M_x\|^2 on a k subset | rate factor | open: important |
| 12 | band -> loss-function handover | (5,6) to (7.25,10) eV | +-0.02 in eps | done (small) |
| 13 | EPW phonon rates (mesh, quadrupoles, functional) | denser mesh / quadrupole on-off | rate tables | open: largest lever (x0.7 -> eps -0.16) |
| 14 | phonon quantum (rate-weighted mean vs mode-resolved) | mode-resolved walk | cascade | open (small) |
| 15 | energy-only (random-k) walk vs full band | full-band MC on a subset (fullband_mc.py) | cascade | open |
| 16 | secondary split rule | band split vs JDOS | -0.02 | done (small) |
| 17 | DM first-pair split (table N, Q > QMAX, PAW) | N10 vs N12; saturation; AE test | split table | running / open |
| 18 | halo (SHM) | v0 220 / 238, v_E, v_esc 528 / 544 | DM kernel | open (cheap) |
| 19 | MC statistics | binomial | diagonal | done |
| 20 | temperature of the CCD | 130-140 K | gap, phonons | open (cheap) |

Validation, kept separate from the budget (never used to tune): Lewis device chi^2; BEEM QY; measured eps 3.71-3.75 and
Fano 0.119 (Rodrigues; Botti); Canfield eta.

## 6. One model, three cases (09:45 EST)

There is one core: the ab initio gap, loss package, band tables, exact-overlap ii rates, EPW phonons, the optional BSE
exchange (`DMT_EXC`), and the `dmtargets.doping` material physics. Three thin case layers sit on top of it. The API is
`src/analysis/si_yield_model.py`.

| case | what it is for | first pair | extra layer | inputs from measurement |
|---|---|---|---|---|
| A `device_photon_command` | show the core reproduces Lewis (and later devices) | optical (q ~ 0) | optics, oxide barriers / escape, N_s(z) profile | device only |
| B `bulk_photon` | regular photons in the bulk; dark-photon absorption (q = m v ~ 0) | optical | none (optional uniform neutral doping) | none |
| C `bulk_dm` | DM-electron scattering, heavy / light mediator, per m_chi | `DMSplit` S(Q, w, f) x Q^3 F_DM^2 eta(v_min) | none (depleted bulk = intrinsic; optional neutral doping) | none |

Case A previously used its own material physics: Slotboom BGN, and a T=0 Lindhard free-carrier loss with eps_inf 11.7 and
m_h 0.55. Both are now replaceable by the shared doping physics. `doping.FreeCarrierTables` is built by
`build_fcl_abinitio.py` and loaded through `DEV_FCL`; the RPA BGN is enabled with `DEV_BGN=abinitio`. Case A's agreement
with Lewis therefore tests the same doping physics that B and C use. One known simplification: a single 163 K table is used
at all three temperatures (open).

Every nuisance in sec. 5 enters through the core, so shifting it moves A, B and C together. The validation (A) and the
predictions (B, C) therefore carry correlated errors, and `pn_error_budget.py` (to write) assembles the covariance.

**First DM results.** Settings: 135 K, central core (no BSE), 2000 events per point, statistical error on <n> about 0.011.

| E (eV) | photon (B) | DM heavy 100 MeV, N4 table | DM heavy 100 MeV, N10 | DM light 100 MeV, N10 | DM heavy 10 MeV, N10 |
|---|---|---|---|---|---|
| 5 | 1.088 | 1.096 | 1.062 | 1.062 | 1.063 |
| 7 | 1.671 | 1.848 | 1.695 | 1.688 | 1.684 |
| 10 | 2.520 | 2.298 | 2.456 | 2.452 | 2.453 |
| 14 | 3.486 | 3.477 | 3.434 | 3.433 | 3.444 |

- **The k mesh matters.** Going from N4 to N10 moves <n>(7 eV) by −8% and <n>(10 eV) by +7%. The 10% DM-photon gap seen
  with N4 was a table artefact. N12 (`dm_split_N12`, running) decides whether N10 is converged; the N10 → N12 shift becomes
  registry item 17.
- **The DM-photon difference is small.** At N10 it is at most 3%: DM is 2–3% lower at 5, 10 and 14 eV and equal at 7 eV.
  This matches the earlier analytic split sensitivity (5–7%; sec. 3).
- **Mediator and DM mass barely matter.** The difference between heavy and light, and between 10 and 100 MeV, is below
  0.5%, inside the statistics. The split is set by w, and the Q weighting moves f only weakly.
- **Very light DM.** At m_chi = 1 MeV only w <~ 3–4 eV is kinematically open. `bulk_dm` reports `kinematically_open` per E.
  The p_n it returns for closed E is meaningless (the rate is zero there) and must not be used.

**ELF k-mesh convergence (registry: ELF k), 10:00 EST.** The k12 and k16 packages are done. Below is the ratio of the
omega-integrated ELF to the central k8 package, quoted as k12 / k16 per omega band. q grid and omega grid are identical across
the three packages.

| q (1/A) | 1.1–3 eV | 3–5 eV | 5–8 eV | 8–12 eV | 12–20 eV |
|---|---|---|---|---|---|
| 0.08 | 0.40 / 0.23 | 1.22 / 1.01 | 1.03 / 1.05 | 0.95 / 0.97 | 1.00 / 1.01 |
| 0.58 | 2.77 / 2.77 | 3.09 / 2.67 | 0.98 / 0.94 | 0.87 / 0.86 | 1.00 / 1.00 |
| 0.98 | 1.66 / 1.99 | 1.06 / 1.05 | 0.87 / 0.87 | 1.06 / 0.98 | 0.89 / 0.93 |
| 1.98 | 0.67 / 0.64 | 0.95 / 0.92 | 0.98 / 0.97 | 0.99 / 0.99 | 1.00 / 1.00 |
| 3.98 | 0.85 / 0.86 | 0.97 / 0.99 | 0.97 / 0.99 | 0.98 / 0.98 | 0.99 / 0.99 |

- Above 5 eV the three meshes agree to <~ 10%.
- Below 5 eV, at q ~ 0.5–1 1/A, k8 is unconverged by up to x3. k12 and k16 agree to <~ 15% there.
- The low-omega weight is small in absolute terms: |eps| is large there, so the ELF is small. That is why the ratios swing
  so much.
- The band tables are built from this package, so the effect is propagated as a whole chain rather than estimated. New
  switch `DMT_ELFK=12|16`, appended to `abinitio_switch.py`, selects the denser package, its band tables (`_ab_k{n}`) and
  the yields (`raw_135K_k{n}.json`).
- Jobs: `ii_band_build_ab_k12/k16` → `dm_pn_ab_k12/k16`. If k12 → k16 is small, k16 becomes the central package and the
  k12 → k16 shift goes into the error budget.

## 7. Error budget machinery, a units bug in the exact ii rates, exchange, and the RK comparison (10:45 EST)

### 7a. A units bug: exact-overlap and full-W ii rates before 2026-12-17

GPAW returns G vectors in 1/bohr (`G_Qv`, atomic units; checked in `gpaw/old/pw/descriptor.py` and numerically: |G|max =
5.34 1/bohr at 400 eV). Several scripts multiplied by BOHR before converting to Miller indices.

- **What went wrong.** At 400 eV, 725 plane waves collapsed onto 187 index slots, and the indices were non-integer by up
  to 0.47. Cross-k pair densities were therefore wrong. Same-k overlaps, and hence the self-checks, were unaffected.
- **Affected scripts.**
  - `ii_band_exact.py`: the X ratio, central in all_X and all_XW.
  - `ii_band_fullW.py`: both the wavefunction Miller indices and the integer G labels of W(G, G') (qpd vectors treated
    as 1/A). This is the XW ratio, central.
  - `ii_band_validate.py`.
  - `ii_eps_full.py`: a uniform |Q| scale only, which cancels in its off-diagonal/diagonal ratio.
- **Fix.** All are corrected, and an integrality assertion now guards each conversion. Backups: `~/work/device/*.bak_1030`;
  old outputs in `~/work/device/exact_bug/`.
- **Size.** A fixed N8 run against the buggy N16/N20 gives rates ~1.5–2x higher for electrons and 2–6x higher for holes
  near threshold. The "real" hole deficit vs Kunikiyo (0.45x at 3 eV, plan doc sec. 14d) was this bug. Because X has
  been suppressing the ii rates, the bug is also a likely part of the ε150 excess.
- **Requeued.** Exact N16/N20 (ab initio), full-W N8, validation, and every consumer (`*_fix` jobs): DM p_n tables, gap
  chains, budget, device, doping, k chains.
- **Unaffected.** The dm_pair_split Miller conversion (already correct, /BOHR into 1/A recip) and the dftkit/BSE codes.

### 7b. ELF k-mesh (registry 4): closed

Full chain (package → band tables → p_n), run before the X fix. The shift is relative, so the bug cancels.

| quantity | k8 → k16 shift |
|---|---|
| ε150 | 4.061 → 4.041 (−0.5%) |
| <n> | <= 1% at every E |
| P(n>=2) at 5–6 eV | <= 6% |

The x3 low-omega ELF differences barely reach the yield, because the band tables carry ii below 6–8 eV. Decision: k16
becomes central, and k12 → k16 becomes the nuisance. The `*_k*_fix` reruns are queued.

### 7c. BSE basis (registry 6, partial)

Ratio R(q, w) at N8 X3 and L2:

- W basis ecut 50 → 80 and nbands 50 → 100: changes <= 0.02.
- nc 4 → 8: <= 0.03 below 6 eV (0.07 at 8 eV).
- Ground-state bands 60 → 120: identical.

The earlier conv failures (exit 42) were the 60-band gpw, not memory. Open: k mesh (N10 running, N12 X5 done).

### 7d. Exchange in impact ionization (registry 11): computed, not a placeholder

New `ii_exchange.py`. Monte Carlo over energy-conserving four-state configurations with exact PW pair densities and
f_x = 1 − <Re M_D M_E*> / <2|M_D|^2>.

- **Preliminary values.** f_x ≈ 0.6–0.8 for electrons and holes at 2.5–6.5 eV (N4 and N6 meshes).
- **Why so far from 1.** M_D and M_E are strongly in phase (weighted cos 0.6–0.9). Coincident final states carry none of
  it. For a contact interaction M_D = M_E exactly (the same four-function overlap), giving f_x = 0.5. Near-threshold ii
  in Si needs large momentum transfers, so the effective interaction is short-ranged.
- **Consequence.** The direct-only (GW / loss-function) rates overestimate ii by 20–40%, partly offsetting 7a.
- **Check.** Relabelling identity <|M_E|^2> = <|M_D|^2>: 0.75–1.2 at low statistics.
- **Queued.** N10 (production), N10 static W, N10 gamma 0.05, N12. f_x(E) then becomes a central rate factor, and its
  N / gamma / static-vs-dynamic spread becomes the nuisance.

### 7e. Budget machinery

`pn_error_budget.py` turns the registry into signed shift vectors delta_k(E, n) plus the covariance. The first run (old X)
gave these relative 1-sigma values:

| E (eV) | P(n>=2), computed | P(n>=2), + placeholders | <n>, + placeholders |
|---|---|---|---|
| 4 | 50% | 60% | 0.8% |
| 4.5 | 38% | 42% | 1.7% |
| 5 | 25% | 34% | 3.2% |
| 6 | 18% | 21% | 5.8% |
| 7 | 9% | 11% | 5.0% |
| 8 | 3% | 4% | 3.8% |
| above 8 | – | – | 3–4% |

- The gap chain (E_g^ab sigma 63 meV) dominates near threshold.
- Temperature now enters through E_g(T), because the EPW tables snap to 135 K. At +-2 K it is negligible.
- Note: at 135 K the band tables fall back to the 163 K broadening (dirbrd163). Registry 10 (gamma).

### 7f. Comparison with Ramanathan & Kurinsky (RK)

From the paper (arXiv:2004.10709 v2; PRD 102, 063026), read in full.

- **No per-energy uncertainty on p_n or ε.** Their "systematics on the order of 50%" (Sec. I, Sec. IV.4, Fig. 9) is the
  change in DM limits between charge-yield prescriptions.
- **The band.** It is the +-1 sigma of a one-parameter (alpha) fit to Scholze, bracketed by the all-to-one / uniform /
  equal-split sharing models.
- **Other quoted numbers.** "Factor of 2" applies to the Fano assumptions below ~100 eV. No uncertainty is given for
  1.2–5 eV, A, W or phonon loss.
- **Against Lewis 2025** (our baseline, `yield_rk_baseline.json`; RK 100 K table vs 163/213/233 K data, as published):
  - 4.8–7.8 eV: RK p2/data = 1.06–2.2, median 1.27;
  - 3.3–4.2 eV: RK p2 = 0.013–0.06 where the data are <= 0.002, i.e. x8–35.
- **Our counterpart.** A per-energy, per-n covariance with every input propagated through the same chain.

### 7g. Exchange converged; the ii correction is now split by blend part (11:30 EST)

**Exchange (`ii_exchange.py`).** f_x, the factor exchange multiplies the ii rate by:

| setting | f_x at 3–6.5 eV, electrons and holes |
|---|---|
| N10 | 0.66–0.73 |
| N12 | 0.67–0.73 (agrees with N10 within 0.03) |
| energy window gamma 0.05 | same |
| static W | +0.04–0.06 |
| relabelling check | 0.9–1.1 |

f_x is now central (`exchange_factor()`; `DMT_IIEXCH=0` switches it off). It is held below 3 eV and tapered to 1 by 12 eV, where the
loss is collective. N10 to 10 eV is running and will test the taper.

**The rate correction is now split.** The exact rates (fixed N16) compared with the two models the cascade blends:

| ratio | electrons, 4 → 7 eV | holes, 4 → 7 eV |
|---|---|---|
| exact / Wannier band tables | 2.3–2.4 | 2.2–2.6 |
| exact / this cascade's loss-function rate | 0.53 → 0.92 | 0.70 → 1.65 |

The old construction applied a single exact/Wannier factor to the BLENDED rate, clamped at its 7 eV value, at all E. Above the
6–8 eV handover the rate is the loss-function rate, so that over-corrected high-energy carriers.

New construction: `CascadeELF` accepts `ii_scale = {kind: dict(E, band, elf_E, elf_target, common, elf_hold_to)}` and applies

    g = (X_band g_band)^(1-a) (X_elf g_elf)^a x common

- X_elf is formed inside the cascade against the rate actually blended.
- common = f_x (all_X), or f_x x full-W/diag (all_XW).
- The old single-factor form is kept as `all_X_legacy`. Tests: 64 pass.
- X_elf above the last exact point is held by default (`DMT_XELF=taper` is the nuisance).
- Exact rates to 12 eV (`ii_band_exact_N16_ab_E12`) are queued, and every rerun waits for them.

**Update, 11:10 EST.** The N10 run to 10 eV shows f_x does not relax toward 1:

| E (eV) | electrons | holes |
|---|---|---|
| 8 | 0.69 | 0.66 |
| 10 | 0.75 | 0.64 |

The 12 eV taper was wrong. f_x is now taken as computed up to 10 eV, held to the plasmon-emission onset, and tapered to 1 over
17–25 eV. `DMT_IIEXCH_TAPER=hold` is the nuisance. Changed before any rerun started.

### 7h. Results after the X fix, the split correction and exchange (12:45 EST)

**Bulk photon benchmarks** (optical first pair):

| | before | after |
|---|---|---|
| ε150 (all_XW) | 4.05 | 3.98 |
| BEEM rms | 0.060 | 0.058 |
| Canfield rms | 0.263 | 0.214 |

ε150 is still about 0.25 above the measured 3.71–3.75. Fano is 0.105–0.110 (measured 0.119).

**DM tables, 135 K** (heavy / light, all_XW):

| | ε150 |
|---|---|
| central | 3.99 / 4.00 |
| gap +1σ | 4.10 |
| gap −1σ | 3.89 |
| k12 / k16 package | 4.00 / 3.99 |

**Lewis device** (correlated χ² / 16 points; in brackets, with the data's own T-scatter scale S = 1.84):

| run | χ² | best N_s |
|---|---|---|
| fixed | 44.0 (18.5) | 1e19 |
| shared ab initio doping | 45.4 (19.0) | 3e18 |
| before the fix | 43.8 (18.3) | 1e19 |

The fit holds. The 7.76 eV mean-yield overshoot remains: model 1.79 vs data 1.62–1.66.

**Doping grid** (ε150 relative to intrinsic 3.991):

| N (cm^-3) | n-type | p-type |
|---|---|---|
| 1e11 (depleted bulk) | identical to intrinsic | identical to intrinsic |
| <= 1e17 | <= 0.2% | <= 0.2% |
| 1e18 | +1.0% | +0.9% |
| 1e19 | +8% | +5% |
| 3e19 | +14% | +11% |
| 1e20 | +24% | +19% |

**Budget** (`pn_budget_135K_heavy`, before the exchange registry update):

- <n>: 0.7–4.8% computed; <= 6% with the phonon placeholder.
- P(n>=2): 48 / 39 / 35 / 17 / 7 / 3% at 4 / 4.5 / 5 / 6 / 7 / 8 eV (threshold position; gap dominated).
- Exchange in the registry is now the computed +-7%, not the +-15% placeholder; rerun `pn_budget_135_fix2`.

## 8. Closing the systematics for publication (13:00-13:30 EST)

### 8a. BSE ratio: spurious basis plasmon leaked through Lorentzian tails (registry 6)
The truncated 4v+4c BSE basis has a collective mode at 17-20 eV with a large share of the f-sum at some q (N8 L3, N10 X3, N10 L4).
GPAW's Lorentzian broadening (eta = 0.1 eV) has 1/w^2 tails, so this mode leaked into R(q, w) = L_BSE/L_RPA at 1-8 eV: up to 0.5
at 2-4 eV and 0.05-0.15 at 5-8 eV for those q, <= 0.05 elsewhere. Fix (si_bse_ratio.py): write the BSE/RPA poles and oscillator
strengths (w_T, C_T) and build L from Gaussian-broadened poles (sigma = 0.1 eV), which have no long tails. Checked at N4:
integral over 0.5-12 eV, Gaussian vs Lorentz: RPA 2.096 vs 2.135, BSE 2.829 vs 2.897 (the difference is the tail outside the
window, as expected). N8/N10/N12 reruns (bse_*_g) are queued; the N8/N10/N12 convergence at equal |q| will be redone on them.

### 8b. Exact ii rates per chain
The split correction (7g) uses X_elf = exact / (this cascade's ELF rate). With one central set of exact rates, X_elf undoes a chain's
own shift (gap +- 1 sigma, ELF k mesh, BSE) in the ELF regime, so the nuisance would be underestimated. Now every chain has its own
exact rates (abinitio_switch.exact_json uses the chain TAG; exact_{p1,m1,k16}_{N16,E12,N20} queued), and yield_si_band_physics
raises if they are missing rather than falling back silently. Band tables are rebuilt with 135 K included (temps 135,163,213,233,300)
so the DM-temperature chain does not snap to 163 K for the band part.

### 8c. DM first pair: computed split is now central; mesh convergence
Both mediators use the screened loss function Im(-1/eps) in the kernel. This holds for a vector (dark-photon) mediator and for a
scalar mediator coupling to the electron number density (Knapen, Kozaczuk & Lin, PRD 104, 015031 (2021), arXiv:2101.08275, who
treat both, write the rates in terms of the ELF, and note that screening applies to scalar-mediated scattering too). The DM spin
(complex scalar vs fermion) does not enter at leading non-relativistic order.
Until today the shipped DM tables used the model split (QSplit), while the case-C API used the computed pair spectrum (DMSplit).
At 135 K, <n> for QSplit vs DMSplit N10 vs DMSplit N12 (same seeds):

| E (eV)        | 4     | 5     | 6     | 7     | 10    | 14    | 20    |
|---------------|-------|-------|-------|-------|-------|-------|-------|
| heavy QSplit  | 1.010 | 1.120 | 1.381 | 1.734 | 2.454 | 3.495 | 4.970 |
| heavy N10     | 1.008 | 1.075 | 1.340 | 1.749 | 2.494 | 3.483 | 4.985 |
| heavy N12     | 1.014 | 1.108 | 1.339 | 1.711 | 2.466 | 3.465 | 4.996 |
| light QSplit  | 1.028 | 1.127 | 1.368 | 1.756 | 2.513 | 3.470 | 4.983 |
| light N10     | 1.007 | 1.081 | 1.335 | 1.731 | 2.502 | 3.489 | 4.971 |
| light N12     | 1.013 | 1.111 | 1.345 | 1.709 | 2.454 | 3.462 | 5.001 |

The model and computed splits differ by up to 3-4 % at 5-6 eV. Decision: the computed split is central everywhere
(si_cascade_setup: DMT_DM_FIRST=split default, table DMT_DM_SPLIT default N12, reference m_chi 100 MeV; si_yield_model reads the
same table). N10 -> N12 moves <n> by up to 3 % (5 eV) and -2 % (7-10 eV). The table uses a random subset of 192 valence k, so
part of this may be sampling noise: an N12 run with another subset (dm_split_N12_s2) and N14 (dm_split_N14) are queued to
separate sampling noise from the mesh trend. The PW Miller indices of dm_pair_split.py were checked (integral to 4e-9, unique per
k; it divides GPAW's 1/bohr vectors by BOHR correctly, so it was not affected by the 7a bug).

### 8d. Phonon rates (registry 13) and SOC (registry 3): EPW convergence set
run_si_epw_hot_conv.sh: every run computes mode-resolved self-energies at 1 K and 135 K on ONE fixed list of 300 random k
(conv_klist_300.txt), so run/reference ratios are paired. Runs: production set Si_hot (8^3/4^3, sp3d) re-run on the fixed k
(base), fine q 24^3, smearing 0.01 / 0.04 eV, a new coarse 12^3/6^3 sp3d set (DFPT + Wannier), and SOC: sp3 no-SOC reference
(Si), SOC sp3 (Si_soc), SOC + dynamical quadrupoles (Si_soc_qp), SOC 12^3/6^3 (Si_soc_c6). epw_conv_compare.py bins emission,
absorption and the net energy-loss rate sum_nu hw_nu (Gamma_em - Gamma_ab) per state by kinetic energy (exact VBM from scf, since the
random sample misses Gamma by 39 meV) and gives paired ratios with a bootstrap over k. Sanity on the production data: net loss
4-6 eV/ps at 1-3 eV for both carriers, absorption/emission ~0.1 at 135 K.
Nuisance (pn_error_budget.phonon_from_epw): sigma(E)^2 = sum of squared deviations of the net-loss ratio (fine q, coarse mesh,
smearing half-range, SOC, quadrupoles, SOC coarse), each smoothed over 1 eV with its bootstrap noise subtracted in quadrature,
applied as an energy-dependent scale to emission and absorption for e and h separately. It replaces the +-20 % placeholder
automatically once all runs exist (unit-tested on synthetic inputs).

### 8e. The pair-creation energy: where the 7 % excess comes from (13:25 EST)
Central model (135 K, all_XW, exchange on): asymptotic eps = 4.00 (differential 150-800 eV 3.98-4.01, so not a ramp effect),
F = 0.10-0.11. Measured: 3.72-3.75 near 100-135 K, F ~ 0.115-0.119. The one-at-a-time budget gives +-0.14 on eps (gap 0.106,
phonon placeholder 0.077, exchange 0.030, local fields 0.023): 1.8-1.9 sigma.
Energy per pair (150 eV, instrumented cascade): E_g 1.149 + net phonon emission 1.055 (e 0.56, h 0.50) + kinetic energy left
below threshold 1.79 (0.9 eV per carrier; Klein's estimate is 0.9 E_g). The phonon share is about twice Klein's empirical
r hw ~ 0.5 eV.
Windowed sensitivity (rates x1.5 in one carrier-energy window; d eps):

| window (eV)    | 1.1-2.5 | 2.5-3.5 | 3.5-5  | 5-8    | 8-60   |
|----------------|---------|---------|--------|--------|--------|
| ii x1.5        | -0.051  | -0.113  | -0.034 | -0.003 | -0.018 |
| phonon x1.5    | +0.015  | +0.069  | +0.027 | -0.001 | -0.012 |

eps is set by the ii-vs-phonon competition at 1.1-5 eV. Reaching 3.73 would take ii x1.9 below 3.5 eV or phonons /3. Neither is
supported:
- The exact rates are mesh-converged there (N16 vs N20 within ~10 % at 1.6-3.4 eV, e and h).
- Electron rates lie between the full-band fits of Kamakura et al. (x0.8-1.4) and Cartier et al. (x0.4-1.5).
- EPW net loss (4-6 eV/ps) is standard (Bernardi et al. 2014).
- Raising ii lowers F (it is already low), and the photon yields at 7.76 eV already overshoot.
- Exchange off gives eps 3.86 (F 0.109) but raises <n>(7.76 eV) from 1.99 to 2.08 in the bulk; exchange is computed physics and stays.
Independent first-principles result: Nielsen & Fischetti, arXiv:2610.16949 (Oct 2026), give eps(Si) = 3.10 eV with a k-resolved
full-band MC, a TDDFT loss function and EPW phonons, and 3.50 with a GW/BSE loss function. They name the same control parameter (the
ii/phonon competition near the rate crossing) plus the plasmon peak shape. Two first-principles approaches therefore bracket the
measurement: theirs (full-band, loss-function ii, no exchange stated) is low, ours (energy-only, exact matrix elements, exchange)
is high. Our earlier scaffold full-band MC (dmtargets.fullband_mc, Nov 30, deformation-potential phonons) gave MORE second pairs than
the energy-only walk at the Lewis energies (p2 at 7.76 eV: 0.82 vs 0.64).
Conclusion: the leading unquantified systematic is the transport model form (registry 15: energy-only random-k walk vs a k-resolved
full-band walk), not any single rate. Closing it properly means a production full-band walk: per-state EPW rates and per-state
exact ii rates (with exchange) on the N20 states already computed. Until then eps is a validation discrepancy to report, not a number
to tune.

### 8f. Full-band (state-resolved) walk: built, validated on mechanics, production runs queued (14:40 EST)
Requested to close registry 15. Code: src/dmtargets/fullband_walk.py (engine), src/analysis/fb_ii_states.py (exact per-state ii
rates + final-state draws + optical strengths on the irreducible grid states), fb_epw_klist.py (irreducible k for EPW),
fb_walk_ladder.py (validation ladder).
Physics below E_fb = 6.9 eV (above it: the central energy-only cascade, event by event, unchanged):
- ii: per-state exact rate (same code path as ii_band_exact.py) x the central cascade's common factor (exchange x full-W). Each
  event samples the exact final configuration: the primary goes to s' (k' rotated by the point-group operation that maps the
  irreducible state onto the current one), and the pair gets (Q, w) with its e/h split from S(Q, w, f) (the DM pair-spectrum table).
- phonons: per-state, mode-resolved EPW emission and absorption at 135 K on the grid's irreducible k. Landing after a phonon event
  is proportional to the landing state's own rate for that mode ('micro'). This is the separable-coupling form that obeys
  microscopic reversibility: at fixed energy the time-averaged occupation is uniform. 'uniform' landing (the usual full-band MC
  choice) violates detailed balance when out-scattering rates differ between states; it is run as a model-form variant (5u).
  Consequence worth stating: with microreversible landing and k randomisation much faster than ii, the walk reduces to the
  energy-only model. The full-band walk therefore measures (i) per-state branching where ii competes within a few phonon steps,
  (ii) the exact ii final-state distributions, and (iii) k memory of new carriers (step 6: k-resolved photon first pair).
- photon first pair (step 6): vertical transitions weighted by |p_vc|^2/3 from the pseudo plane-wave coefficients, with the
  OpticalSplit Gaussian width; this replaces the energy-only first-event boost. Kane-energy check at Gamma: E_P = 14.8 eV vs
  ~21.6 eV (k.p fits). The 69 % is the missing PAW augmentation; only relative weights at a given energy enter.
Checks so far:
- Point-group orbits: 16 / 145 / 256 irreducible k at 6^3 / 16^3 / 20^3 (the known counts); band energies symmetric to
  < 0.001 meV over the grid.
- Exact ii rate invariant under the group: k vs R k to <= 0.07 %, from the finite umklapp sphere.
- Stored draws conserve energy to 1e-7 eV.
- Step 0 (walk mechanics with the cascade's own rates and collisions) reproduces CascadeELF: <n> at 4-150 eV within statistics
  (z = +0.15, -0.41, +1.74, +0.69, +0.78; rerun at 7.76 eV with 40k events and two new seeds: z = +0.09, -0.44).
- The created-pair split falls back to the JDOS for 5-7 % of pairs (empty S(Q, w) bins of the N12 table); reported per step.
Queued: fb_ii_N20 (exact states, ~1.5 h on 16 cores), eph_fb_N20, fb_ladder_N20 (steps 0-6), and the N16 mesh check
(eph_fb_N16, fb_ii_N16, fb_ladder_N16).

### 8g. BSE correction: Gaussian reruns analysed; a rigid 70 meV overbinding shift isolated (16:45 EST)
The Gaussian-pole reruns (N8 X1-4 L1-4, N10 X1-5 L1-5, N12 X6 L6 + X3/X5) give R = L_BSE / L_RPA at finite q. At equal |q| the three
meshes agree to about +-0.15 at 4-6 eV (q = 1.157 X: 1.72 / 1.86 / 1.75 at 6 eV). R is large near each q's onset (2-4 at 2 eV).
Pole analysis:
- In every row the BSE poles sit rigidly below the RPA poles: the lowest pole is 72-79 meV lower at N10 and 60-70 meV at N12,
  falling slowly with N. This is the coarse-k overbinding of the exciton; the measured Si exciton binding is 14.7 meV.
- A pointwise ratio of two steep, discretely sampled onsets shifted by ~70 meV is dominated by the shift. At 1.5 eV it is 10^2-10^11
  for sigma = 0.05 eV and 2-9 for sigma = 0.2 eV. So pointwise R near threshold is not a converged physical enhancement.
- After removing the shift (aligning lowest poles) with sigma = 0.3 eV, the enhancement is moderate and consistent across N:
  1.1-1.5 at 1.3-3 eV for q >= 0.6 1/A, and 1.2-1.5 at 4-6 eV (largest at large q along X).
- Part of the red-shift of continuum spectral weight is real physics (the excitonic E1 shift; Albrecht et al. 1998, Rohlfing &
  Louie 1998), so near-threshold ii lies between the two forms.
Implementation: si_bse_package.py form=align (shift-free enhancement; R = 1 below each q's RPA onset - 2 sigma). A first version
floored R at 1e-3 of the global maximum of L_RPA; that maximum is the 17-20 eV basis mode, which wrongly set R = 1 near threshold.
Fixed and checked.
Chains queued (each: package -> band tables -> per-chain exact N16/E12/N20 -> DM tables, photon yields):
- bse_align (aligned, hold above the computed |q|): central candidate;
- bse_alignt (aligned, taper to 1 at 2 q_max): large-|q| bracket;
- bse_hold (pointwise, includes the shift): form bracket.
Plan: central = aligned (hold/taper midpoint); nuisances = hold-vs-taper half range and align-vs-pointwise. Also queued: full-band
inputs and a ladder for the aligned chain (fb_ii_N20_bse_align, fb_ladder_N20_bse_align).
Update (17:25 EST, N12 X3/X5 now in):
- The rigid BSE shift falls with mesh: 92 -> 78 -> 66 meV (L) and 92 -> 78 -> 67 meV (X) for N = 8 -> 10 -> 12. A fit
  shift = a + b/N gives a = 14 meV (L) and 17 meV (X), i.e. the measured Si exciton binding (14.7 meV). The shift is
  overbinding from the coarse k mesh, and its converged value (~15 meV) is negligible here (the gap sigma is 63 meV).
- Decision: the aligned (shift-free) enhancement is the central BSE correction. The pointwise form is NOT a valid bracket; its chain
  (bse_hold) is kept only as an illustration.
- The aligned R is mesh-converged: at equal |q|, N10 vs N12 agree to about +-0.05 at 3-6 eV and +-0.1-0.15 at 2-2.5 eV
  (largest: L, q = 1.0, 2 eV: 1.49 / 1.61 / 1.77 for N8 / N10 / N12). This is carried as a nuisance: (R - 1) x 1.2
  (chain bse_aligns, si_bse_package.py rscale=1.2). The large-|q| behaviour is the hold (bse_align) vs taper (bse_alignt) bracket.

### 8h. Full-band walk: landing bug fixed; first look (18:10 EST)

- Bug: in `FullBandWalk.pairs()`, the landing call after a phonon event passed the full flagged-mode
  array while only the still-alive carriers were being placed. With `ph='state'` this raised an
  IndexError, so steps 3 to 6 could not run. Fix: pass `mode[alive]`. Steps 0 to 2 never used this
  path, so their validation (step 0 reproduces CascadeELF, z within ±1.8) still stands.
- Quick check with the N20 tables, the EPW per-state rates (epw_check: e median |dE| 6.8 meV, h 8 meV,
  no missing states) and 4000 events:

| step | ⟨n⟩ at 4.5 eV, walk vs cascade | ⟨n⟩ at 7.76 eV, walk vs cascade | ε at 150 eV (200 events) |
|---|---|---|---|
| 3 (state phonons) | 1.043 vs 1.044 | 1.965 vs 1.982 | 4.05 |
| 5 (full model) | 1.034 vs 1.045 | 1.935 vs 1.973 | 4.04 |

- First reading: resolving the k-states does **not** move ε toward the measured 3.73. This is what the
  microreversibility argument predicts (§8f). The final numbers come from fb_ladder_N20, which has
  higher statistics, several seeds and all steps.

### 8i. Like-to-like comparison figure (19:00 EST)

- `src/analysis/fig_yield_like2like.py` writes `latex/figures/Y_like2like.{pdf,png}` and `data/si_ionization/like2like_summary.json`.
  Rule: a measurement or another model sits on a panel only if it shares the quantity, the device physics (device or bulk) and
  the temperature, or the temperature difference has been shown to be negligible.
- New `src/analysis/si_eps_vs_E.py` gives ε(E) and F(E) from 20 to 1000 eV, 4000 events, for the central gap, gap ±1σ and 163 K:
  - ε∞ (differential, 150–1000 eV) = 3.999 ± 0.002 (stat);
  - gap ±1σ: 4.102 / 3.915;
  - 163 K: 3.986, so the temperature effect is −0.013 eV per 28 K;
  - F (E ≥ 250 eV) = 0.109 ± 0.002, vs 0.119 ± 0.002 measured.
- Device panels use the 12:26 shared-operator run (correlated χ² 45/16 at N_s 3e18; data error scale S = 1.84 from the
  data's own temperature scatter). `dev_lewis_ab_v2` is queued and runs on the current tables; the figure picks it up
  automatically.
- Open tension: at 7.76 eV the device model gives η = 1.84 (p2 0.72, p3 ≈ 0.06) vs 1.62–1.66 measured. Lewis report
  p3 < 1.5e-6.
- Not compared, by the rule: the Canfield/Korde (300 K) and WFC3 (224 K) photodiodes (no device model), and the bulk
  model or RK vs Lewis.
- BEEM temperature has not been verified from the PRL text; the panel says "assumed 300 K".

### 8j. ε audit: no bookkeeping bug; the 4.00 came from an inconsistent vertex treatment (19:45 EST)

Prompted by the user ("our epsilon is most likely wrong, resolve this now").

**Bug candidates checked and cleared**
- *EPW conversion.* EPW 5.x `selfen.f90` writes `sigmai_mode` = π Σ |g|² δ (|g|² already holds 1/2ω) to `linewidth.elself`. That is
  ImΣ, despite the header line "linewidth = 2*Im(Sigma)". So `eph.epw_energy_tables` is right to use Γ = 2ImΣ/ħ; the phonon rates
  are not doubled.
- *Exchange spin sum.* `ii_exchange.py` uses f_x = 1 − ⟨Re M_D M_E*⟩/⟨2|M_D|²⟩, the Kane / Sano–Yoshii result for identical
  fermions (re-derived). f_x = 0.58–0.73 near threshold is physical: both final electrons sit near the CB minimum, so M_E ≈ M_D and
  f_x → ½.
- *Spin factor in the exact rates.* exact/ELF = 1.00–1.09 for electrons at 8–10 eV, where both forms apply.
- *Full-W ratio.* 1.0–1.1, which raises the rates slightly.

**The actual issue**
The central chain combined exchange in Σ (a vertex in the self-energy) with RPA W (no e-h vertex in the screening). Results
(ε∞ = differential 150–1000 eV, 135 K; BSE chains use N16 exact rates while N20 is still running; the same N16-only shortcut on the
RPA chain gives 4.0025 vs 3.999 in full, so it is unbiased):

| W (screening) | exchange in Σ | ε∞ | F |
|---|---|---|---|
| RPA | on (old central) | 4.000 | 0.109 |
| RPA | off | 3.86 | 0.109 |
| BSE aligned | on | 3.886 | 0.10–0.11 |
| BSE aligned | off | 3.749 | — |
| BSE aligned, tapered | on | 3.926 | 0.109 |
| BSE pointwise (shift artifact) | on | 3.790 | 0.115 |

The two consistent treatments agree to 0.03 eV: both vertices (3.89) or neither (3.86). Each single inclusion moves ε by ±0.14.
This matches the known cancellation between the vertex in W and the vertex in Σ (Mahan & Sernelius, PRL 62, 2718 (1989);
Del Sole, Reining & Godby, PRB 49, 8024 (1994), for Si quasiparticle energies). Applying that cancellation to ii decay rates is our
interpretation, not a quoted result.

Decisions:
- **New central: BSE-aligned W + exchange, the complete consistent treatment.** ε∞ = 3.89 (preliminary) vs 3.72–3.75 measured:
  +0.14 eV (3.8 %), about 1σ of the remaining budget (gap ±0.10, phonon placeholder ±0.07, ELF mesh 0.03).
- Registry: the consistent "neither" result (3.86) is the vertex-treatment check, and its spread from the central (0.03) is the
  nuisance. Single-vertex results (4.00, 3.75) are inconsistent and are not used as brackets.
- Queued (after the N20 exact rates of each chain): eps_E_{bse_align, bse_alignt, bse_hold, bse_aligns}, eps_E_bse_align_noexch,
  eps_E_noexch. si_eps_vs_E.py now tags its outputs by chain (XSUF) and _noexch.
- Remaining excess (0.14) candidates, not yet resolved: EPW phonon convergence (q24/d01/q6/SOC running → replaces the 0.07
  placeholder), the gap (−1σ gives −0.09), and transport form (fb_ladder_N20 queued; a quick test gave no shift).

### 8k. Completeness inventory for ε and p_n: everything physical that enters, and its status (20:10 EST)

Purpose (user): include all physics so the model is as close to reality as we can get, **without** steering toward the data. Each
missing item is to be computed and adopted on physics grounds, whatever its sign.

**In the central chain**
- ab initio gap (G0W0 + AHC, 135 K)
- exact plane-wave ii with umklapp; the medium side is the full loss function, so the created pair's e-h interaction comes in
  through the BSE ELF
- exchange, vertex-consistent with BSE (§8j)
- full-W / local-field ratio
- EPW mode-resolved phonons, emission and absorption at T
- discrete phonon walk
- band tables near threshold
- computed DM first pair; optical first pair for photons
- collision broadening of ii ("dirbrd")

**Missing or approximate** (ordered by plausible size; sign unknown unless stated)

| # | physics | where it enters | status / evidence | action |
|---|---|---|---|---|
| M1 | PAW augmentation of pair densities | exact ii primary matrix elements, exchange, optical P2 | registry 9 bounds it at large Q (5–12 %), BUT E_P(Γ) = 14.8 vs ~21.6 eV says small-q interband elements are also low (|p|² × 0.69) | compute: GPAW PAW-corrected pair densities, rate ratio per shell |
| M2 | quasiparticle (G0W0) band dispersion | DOS, thresholds, ii and e-ph final states, velocities | ii_g0w0.json: kinetic stretch ~6 % (valence slope 1.059); only a device prior so far | QP-corrected eigenvalues through band tables + exact + EPW (eig_read) |
| M3 | finite-q excitonic ratio R(q, ω) | ELF at the q of ii (0.5–2 Å⁻¹ with umklapp) | BSE only at small q, Γ-X/Γ-L; large q bracketed hold/taper: ε 3.886–3.926 | finite-q BSE on the ii q range |
| M4 | e/h energy sharing for large-ω losses (plasmon region) | which carrier gets the energy | energy-only JDOS split above 8 eV; the momentum-resolved S(Q, ω, f) exists (DM table) but is unused there | use S(Q, ω, f) in the cascade; sensitivity first |
| M5 | core shells (L2,3 99.8 eV, L1 ~150 eV, K 1.84 keV) + Auger/fluorescence | deposits > 100 eV; the measurements themselves (Botti steps = L-shell ionisation; Rodrigues 5.9 keV = K photoabsorption) | valence-only ELF (4-electron PAW) | core loss channel + Auger decay; needed for like-to-like too |
| M6 | e-ph beyond PBE-DFPT: GW vertex in g (GWPT), SOC, quadrupoles, q/k convergence | phonon loss | convergence + SOC runs in progress; GWPT not included (usually raises g) | finish convergence; GWPT bound from literature or compute |
| M7 | transport form (k memory, anisotropy) | all | fb_ladder_N20 queued; quick test no shift | ladder |
| M8 | off-shell (lifetime) broadening of phonon events at large total rates | near threshold | ii broadened (dirbrd), phonons not | consistent treatment or bound |
| M9 | lattice constant / thermal expansion at 135 K | gap, bands | open user request | better lattice calc + measured-gap variant |
| M10 | higher-order: two-pair events (one collision), phonon-assisted ii | onset tails | neglected | bound (expected small) |
| M11 | dynamical BSE kernel | ELF near edge | static kernel | bound (literature) |
| M12 | free carriers (doped targets, 1e17–1e20) | extra ii/plasmon and screening channels | doping_yield failed 08:51 | fix and run (case C) |

**Measurement-side** (for like-to-like comparison, not bulk physics): core-hole decay and fluorescence escape (M5), and charge
collection. These are handled by the experimenters' fits but must be mirrored in what we compare.

### 8l. Completeness build, night of 2026-12-17 (items M1–M12): what was built, first numbers, what is queued

Rule kept throughout: each item is added because it is physics the model lacked, with its own ab initio input. None is tuned
toward a measurement. Every new piece is **opt-in** (env switch). Default output names are unchanged; opt-in runs carry suffixes
(`_paw`, `_qp`, `_x<ext>`, `_bse_align`) via `src/analysis/opt_suffix.py` and `abinitio_switch.XSUF`.

**Results already in**

- **M1 PAW augmentation, done at N8** (`ii_paw_ratio.py`, `data/benchmarks/ii_paw_ratio_N8_ab.json`).
  - The all-electron pair density is N_c Σ c*c + Σ_a e^{-iK·R_a} P* Q̄_a(K) P, built from GPAW's `calculate_pair_density_correction`.
    The self-test passes (AE orthonormality 1e-8; pseudo off-diagonals up to 0.05).
  - AE/pseudo exact ii rate per 0.5 eV shell: electrons 0.98–1.01; holes 0.99–1.03 (mean +1.5 % above 4 eV).
  - **The PAW correction is ≤ 3 %.** It cannot be the source of the E_P(Γ) deficit; that deficit sits in the optical matrix
    element, not in the ii pair densities at the q that dominate.
  - End-to-end smoke test (DMT_IIPAW=8, 60 events per E): ε∞ 3.996 ± 0.006 vs 3.999 central.
  - N10 and N12 are queued. Production uses DMT_IIPAW=10, pinned so results do not depend on which file finished first.
- **M9 measured gap.**
  - Linear in the consistent gap chain: dε150/dE_g = 1.54.
  - E_g,meas(135 K) (Varshni) − E_g^ab = +0.010 eV, so ε shifts by **+0.016**.
  - That is 1/6 of the ±1σ ab initio gap error (±0.097 in ε). It is a cross-check, not an input.
  - A better lattice-constant calculation remains open (user request). It enters only through E_g and the density.
- **M12 free carriers.** The 08:51 failure was a first attempt; the retries `doping_yield2/3` succeeded
  (`data/si_ionization/doping/doping_yield.json`, RPA chain).
  - ε150 is flat (3.99–4.00) to 1e17 cm⁻³, 4.03 at 1e18, 4.31 at 1e19 (n), and 4.7–4.9 at 1e20.
  - Plasmon and free-carrier losses take energy from pair creation. The variant spread is in the JSON.
  - The BSE-chain rerun is queued (`doping_yield_bse` → `doping_yield_bse_align.json`).
- **Mislabeled file removed.** `eps_vs_E_135K_bse_align_N16prelim.json` was bit-identical to the RPA central file, so it was
  not a BSE run. It was moved out of `data/`.
  - The BSE_align ε = 3.886 in §8j came from the printed output of the N16 scratch wrapper, not from that file.
  - The official N20 number comes tonight (`eps_E_bse_align`).

**Built and tested, production runs queued**

- **M2 QP bands** (`ii_band_exact_qp.py`).
  - The GPAW kinetic energies are mapped onto the G0W0 fits of `ii_g0w0.json`, anchored at the edges, with linear continuation
    beyond the fitted range. PBE orbitals and the loss package are kept.
  - Kinetic stretch: electrons 1→1.06, 3→3.15, 5→5.19, 8→8.15 eV; holes 1→1.05, 3→3.11, 5→5.12, 8→8.03 eV.
  - The QP/PBE exact-rate ratio per shell (N16 to 7 eV, E12 above) enters `split()` as an opt-in factor
    (`qp_factor()`, DMT_IIQP=1).
  - **Limitation, stated:** this is rate-level only. The phonon and DOS side of the cascade stays on the PBE Wannier bands. A
    stretch lowers the DOS at fixed E for both ii and phonon final states, so the two partly cancel in ε. A full QP remap of the
    band tables and EPW (eig_read) is the next step if the rate-level effect is ≳ 1 % in ε.
- **M3 Γ-K BSE.**
  - The existing X and L points already reach the zone boundary (X 1.157, L 1.002 Å⁻¹). What was missing is the third direction.
  - `si_bse_ratio.py` now has dir=K ([110], K at j/N = 3/8).
  - `bse_K_N10` runs j = 1–5 (|q| 0.33–1.64 Å⁻¹). It writes `bse_ratio_N10_K.json` and never changes the production X/L table,
    so it is a direction-anisotropy check.
  - Above the computed |q| the hold/taper bracket (bse_hold vs bse_alignt chains) stays the systematic.
- **M4 / M5 / M5b, `CascadeExt`** (`src/dmtargets/cascade_ext.py`, DMT_CASC_EXT=…). Each switch was tested alone:
  - `sqwf` (momentum-resolved e/h sharing above 8 eV from S(Q, ω, f)): ε +0.005–0.01.
  - `hi` (collision-only high-energy stage above 60 eV on a geometric grid to 12 keV, replacing the clamp of the 130 eV grid):
    1 keV ε 4.015 vs 4.000.
  - `valext` (the valence ELF extended above the package's ω max of 60.4 eV with Chantler f2 and Ashley dispersion): negligible.
    This closes the M5b truncation: the package ELF ends at 60.4 eV, and the tail there is the grid-end taper, not missing
    oscillator strength (f-sum 0.91–1.03 over q).
  - `core`: L2,3, L1 and K channels from the f2 core shares; LVV/KLL Auger, CK and fluorescence with tabulated yields; K
    fluorescence reabsorbed.
    - The L23 step gives B/⟨n⟩ = 3.97.
    - A 5.9 keV photon gives ε 4.015 ± 0.003 and F 0.121 ± 0.012 (200 events).
  - Queued on the BSE chain: each switch alone, plus all together with DMT_EPS_KEV=1 (2 and 5.9 keV). The full set is also run on
    RPA. `si_core_events` (photons 3000, steps 6000) is run on BSE and on RPA.
- **BSE-central gap chain.**
  - Packages ±1σ (`si_bse_package.py` with DMT_EG_NSIGMA): N10, hold, align, σ 0.3, identical to the central bse_align
    provenance.
  - Then band tables → exact N16 / E12 / N20 → `dm_pn_bse_align_{p1,m1}` → `--combine`, which now writes
    `pn_135K_abinitio_bse_align.json`.
  - Assumption to check: the BSE ratio is computed at the central gap and held for ±1σ. The `align` form removes the rigid edge
    shift, so this is consistent to first order.
- **M6 EPW convergence.**
  - q24 and d01 are running; d04, sp3, SOC, SOC-QP and SOC-c6 are waiting; then `epw_conv_cmp`.
  - The coarse 12³/6³ check (eph_hot_q6) **hung in epw1 after the symmetry setup for 2 h 45 min**, then died (SIGTERM). The
    Wannierization had completed. The production q8 epw1 takes 1 h 27 min in total.
  - Requeued as `eph_hot_q6b` (8 ranks, `timeout 6h`, after eph_soc_c6).
  - GWPT (GW vertex in g) remains a literature bound.
- **M7 transport form, done on the RPA chain** (`fb_walk_ladder.py`, `data/si_ionization/fb_walk_ladder_N20_ab.json`, ±0.006 each).
  - The ladder from the shell cascade (step 0) to the full-band walk (step 5: state-resolved ii and phonons, micro-landing, exact final states) raises ε150 from 4.005 to 4.057, i.e. **+0.052 (+1.3 %)**.
  - Uniform landing (5u) gives the same, 4.055. With the k-resolved photon first pair (step 6) it is 4.060.
  - ⟨n⟩ at 7.76 eV goes 1.980 → 1.940 (−2 %). DM ⟨n⟩ at 10 eV goes 2.466 → 2.436.
  - So k memory and state-resolved rates are a +1 % effect in ε, with the sign away from the measured 3.73. The bse_align twin (fb_ladder_N20_bse_align) is queued. **M8** bounded by the d01/d04 smearing pair (off-shell broadening of
  phonon events ↔ δ-function width).
- **M10 / M11 bounds** (written; nothing to compute):
  - Two-pair events in one collision are absent from RPA/BSE-level losses (second order in the screened interaction). Near
    threshold they are suppressed by phase space (∝ (E − 2E_g)^n with n ≥ 4).
  - Phonon-assisted ii only broadens the onset by ~ħω_LO = 63 meV. That is inside the collision broadening ("dirbrd") already
    applied.
  - Dynamical BSE kernel: for Si the dynamical correction to the absorption edge is ≲ 0.1 eV and partly cancels the
    static-kernel overbinding. It is bracketed by the align vs pointwise forms (§8j).

**Morning:** `si_completeness_summary` (queued after the key jobs) writes
`data/si_ionization/completeness_summary.{md,json}`. If one of its dependencies failed, run it by hand:
`python src/analysis/si_completeness_summary.py`. Then adopt BSE_align central with its own gap chain in `pn_error_budget`, and
update fig_yield_like2like panel (d).

### 8m. Overnight results, 2026-12-18 morning (data/si_ionization/completeness_summary.md)

All completeness jobs finished with no failures. Still running: eph_soc_c6; q6b and epw_conv_cmp wait on it.

All numbers are on the BSE_align + exchange chain at 135 K. ε∞ is the differential value over 150–1000 eV, statistical error
±0.002.

| item | ε∞ | shift vs central | note |
|---|---|---|---|
| central (BSE_align + exch, N20) | 3.885 | — | confirms the N16 scratch value 3.886 |
| gap ±1σ (own BSE gap chain) | 4.000 / 3.801 | ±0.10 | same size as the RPA chain (±0.095) |
| M1 PAW (N10) | 3.887 | +0.002 | N8/N10/N12 ratios agree to ±1 %: closed, negligible |
| M2 QP bands, rate level | 3.928 | **+0.044** | QP/PBE shell ratios 0.77–1.02 (noisy, 12 states per shell); ≳1 % so the full QP remap is needed |
| M4 sqwf | 3.889 | +0.004 | |
| M5b hi (no 130 eV clamp) | 3.908 | **+0.023** | the clamp was a real truncation |
| hi + valext | 3.903 | +0.018 | |
| hi + valext + core | 3.905 | +0.020 | |
| all four | 3.905 | +0.021 | 5.9 keV photon: ε 3.906 ± 0.001, F 0.108 ± 0.003; L23 step B/⟨n⟩ 3.854, L1 3.863 |
| M7 full-band walk (ladder step 5) | 3.942 (ε150) vs 3.895 | **+0.047** | RPA chain gives +0.052 |
| M12 doping (BSE) | 3.887 flat to 1e17; 3.935 at 1e18; 4.236 at 1e19 | | |

- **M3 Γ-K.** At |q| ≈ 0.65–1.0 Å⁻¹ the K-direction BSE/RPA ratio differs from the nearest X/L point by 20–50 % at ω 3–4 eV,
  and by up to ×2 at 2 eV, where the ELF is small. The direction anisotropy of R(q, ω) is therefore not small.
  - The production package averages X and L only.
  - Next: rebuild with an X/L/K average, and treat the spread across directions as a systematic alongside hold/taper (that
    bracket already spans 3.787–3.928).
- **p_n tails.** BSE raises P(n≥2) by 30–40 % at 3–4 eV relative to RPA, e.g. at 3.6 eV 4.9e-3 vs 3.3e-3. PAW changes nothing.
  QP lowers the tails by ~8 % at ≥ 4 eV.
- **Reading.** Every missing effect that turned out non-negligible pushes ε **up**: QP +0.044, full-band walk +0.047, high-energy
  stage +0.021.
  - If they add, the BSE central goes from 3.885 to ≈ 4.00 ± 0.10 (gap), against 3.73 measured.
  - Additivity is not established: the next step is one combined run (full QP remap + walk + ext).
  - Per the standing rule, none of these is dropped for moving away from the data.

### 8n. Morning of 2026-12-18: the full QP chain, the X/L/K quadrature, and four problems found and fixed on the way

**Results first.**
- The full G0W0 quasiparticle (QP) chain (`DMT_EXC=bse_qp`) is built, tested and queued together with the combined run (every
  adopted piece in one cascade), the X/L/K BSE quadrature, and a generalized p_n error budget.
- Four problems were found while testing. Each one was checked against what it actually changes:
  1. **Photon first pair above 13 eV.** The optical transition table ends at E_e + E_h = 12 eV. Beyond it, `OpticalSplit` rescales
     the single top table entry. A 150 eV photon becomes a 15.5 eV electron plus a 133 eV "hole".
     - Affected: the walk-ladder ε150 and the `eps_150` diagnostic of yield_si_band_physics. Production ε∞ uses the DM first pair
       and is unaffected; the Lewis and Canfield photon fits (≤ 7.8 eV) are inside the table.
     - Fixed: the ladder now uses the heavy-mediator DM first pair at 150 eV, and `OpticalSplit` warns once beyond its table.
     - Re-run ladder (RPA, N20): walk correction ε150 4.000 → 4.064 (+0.064); it was +0.050 with the artefact.
  2. **DM first pair above about 142 eV.** Above w = 25 eV, beyond the S(Q, ω, f) table, the split falls back to the joint DOS. The
     conduction DOS is defined only to 130 eV and g_v only to 15.8 eV. All candidates then have zero weight and the split is
     uniform: the "hole" averages 75 eV at 150 eV.
     - Effect: with a valence-confined hole (free-electron √E conduction tail beyond 130 eV), ⟨n⟩ at 150/250/400/600/1000 eV
       changes by +0.03/−0.03/−0.08/−0.06/−0.01 %, all within statistics. Above ~15 eV both carriers lose energy through the same
       loss function.
     - Left unchanged and recorded here: no effect on ε or p_n.
  3. **BSE overbinding shift at K2/K3.** The aligned BSE ratio removes the rigid coarse-k red shift δ. Until now δ was the lowest
     pole with oscillator weight > 10⁻⁶ of the maximum. At K2/K3 that threshold picks different transitions in the BSE and RPA
     spectra (δ = 0.651 / −0.070 eV).
     - New definition `median20`: the median of the 20 lowest sorted eigenvalue differences. It gives 0.077–0.081 eV at every
       X/L/K point; the lowest poles have weights ~10⁻¹⁶ by symmetry, but δ is a property of the Hamiltonian.
     - Default of every new build (`si_bse_package.py shift=`). The old X/L central is reproduced exactly with `weighted`
       (max |ΔR| = 0); on X/L the two definitions differ by at most 0.028 in R.
     - Corrected anisotropy (N10, R at ω = 2/3/4/6 eV):

       | q (Å⁻¹) | X | L | K |
       |---|---|---|---|
       | 0.65 | 1.19/0.96/1.15/1.30 | 1.49/1.20/1.19/1.11 | 1.75/1.61/1.40/1.32 |
       | 0.99 | 1.37/1.13/1.32/1.65 | 1.62/1.40/1.21/1.23 | 1.85/1.55/1.74/1.35 |

       K is 20–60 % above X/L at 2–3 eV. The "×2" in 8m came from the bad K shifts; it is superseded.
     - The first bse_align3 package used the bad K shifts. It was rebuilt, and its two running jobs were restarted on the fixed
       package.
  4. **Full-band walk mesh.** The walk correction is +0.064 at N20 but zero at N16 (3.998 vs 4.000). Step by step (ε150, RPA chain):

     | step | 0 | 1 ii shell | 2 exact final | 3 + per-state phonons | 4 micro landing | 5 per-state ii |
     |---|---|---|---|---|---|---|
     | N20 | 3.994 | 4.028 | 4.019 | 4.031 | 4.037 | 4.064 |
     | N16 | 3.994 | 4.031 | 4.025 | **3.949** | 3.982 | 3.998 |

     - Only the per-state phonon step differs. The EPW per-state rates of the two runs agree shell by shell within their
       state-to-state scatter (about ±15 %).
     - The difference is discreteness: N16 has 20–50 states per 0.5 eV shell, and its landing window had to be widened 310 times
       (16 at N20).
     - N24 is queued (k list → EPW per-state rates, ii states → ladder and table). Until it is in, the walk-mesh systematic is the
       full N16 → N20 change.

**QP chain (completeness M2, full remap).**
- Kinetic map:
  - Refit to the raw G0W0 8³ data: binned ratios r = x_QP / x_PBE, PCHIP through the bins (`dmtargets.qp_bands`,
    `data/benchmarks/ii_g0w0_kinmap.json`). Conduction r: 1.040 (0.6 eV), 1.048 (1.5–2.6 eV), 1.032 (4.6 eV), 0.990 (11 eV).
  - The anchored global quadratic used overnight overstated the near-edge stretch. Its outputs are renamed `*_quadmap`.
- What moves to QP energies (orbitals stay PBE, Hybertsen & Louie 1986): exact ii rates and the full-band grid
  (`ii_band_exact.setup`), band tables, DM pair spectrum, optical first-pair table, DOS (g(m⁻¹(x)) / m′), and EPW per-state rates
  (moved to m(x), divided by m′).
- What stays at the PBE energy m⁻¹(E): f_x, full-W and PAW factors.
- Loss package: BSE on QP energies (GPAW `gw_kn`) over the scissor RPA, aligned by its own overbinding (form `align_qp`), X/L/K
  quadrature. The QP-BSE test (N8, X2) shifts the lowest RPA pair energy +0.022 eV, the BSE onset +0.04 eV and the 2–8 eV mean
  +0.04 eV.
- The QP bands are tied to the chain name (`*_qp`), so a QP package on PBE bands cannot be run by accident.
- Controlled mechanics test (same coarse settings, QP vs PBE): ε150 −0.3 %, F +0.01 at 20–150 eV; small, as expected. The
  production number comes from the queued chain.

**The full-band walk becomes the central for the p_n tables.**
- For deposits ≤ 50 eV the `hi`, `valext` and `core` stages never act: they start above 60 eV or at the 99.4 eV L-shell. The walk
  already contains `sqwf` (through the cascade's collision routine) and PAW (through the common factor).
- So the walk on the combined chain is the most complete physics there. `fb_walk_ladder.py table=1` writes full walk and cascade
  p_n tables (`rawwalk_*`).
- ε∞ stays the cascade differential with all extensions. The walk's ε150 ratio is reported next to it.

**Generalized p_n budget** (`pn_error_budget.py`, any central chain via the environment):
- Rows:
  - gap: own ±1σ chain;
  - local fields;
  - ELF k mesh: RPA, transferred;
  - BSE large-|q| hold/taper, half-range;
  - BSE mesh: (R − 1) × 1.2;
  - BSE direction quadrature: X/L/K − X/L, full; this includes the ≤ 0.03 δ-definition change;
  - QP bands: ±50 % of the computed QP correction (assessed: no higher-level GW);
  - handover, split rule, temperature, ii exchange;
  - PAW convergence ±1 %;
  - EPW phonon rates: energy-dependent, from the convergence set once `eph_hot_q6b` and `epw_conv_cmp` finish;
  - walk mesh.
- Statuses: computed / assessed / placeholder, totals reported both ways.

**Queued (2026-12-18 08:13–08:22):**
- QP-BSE N10 X/L/K → bse_qp packages (±1σ) → band tables, exact N16/E12/N20 → dm_pair_split_N12_qp, fb_ii_N20_bse_qp → ε(E),
  p_n (±1σ, combine), tails, core events, doping, photon yields, walk ladder.
- Combined `xall_paw` runs (QP + BSE-XLK + exchange + PAW + sqwf/hi/valext/core): ε(E) to 5.9 keV, p_n ±1σ, tail.
- bse_align3 (PBE bands, X/L/K) for the direction and QP rows.
- Walk tables N16/N20/N24 and the combined chain; budgets for heavy and light mediators.

### 8o. 2026-12-18 08:50 EST: the remaining publication items, built and queued

The publication-readiness review left six open items. Five are now built and queued; the sixth (phonon item 13, the c8qp EPW
job) stays on hold until the user has spoken with Carter.

**1. Lattice constant (largest piece of the gap error).** `si_lattice_abinitio.py`, all stages tested at coarse settings.
- Static lattice from the RPA equation of state: EXX@PBE + E_c^RPA, response cutoff extrapolated as E_cut^-1.5, k8 (k6 for the
  k error). Harl & Kresse PRL 103, 056401 (2009); Olsen et al. npj CM 5, 106 (2019).
- Functional ladder on the same datasets: LDA, PBE, PBEsol, r2SCAN, HSE06. Datasets generated with core-core exact exchange
  (`gpaw dataset Si -f XC -w`), because the chain's Si.PBE has none and HSE06 / EXX need it. r2SCAN uses the generated Si.PBE.
- Zero-point and thermal expansion by QHA (phonopy, 64-atom cell, 7 volumes), LDA and PBE; their spread is the QHA error.
- σ_a² = (RPA / r2SCAN / HSE06 spread / 2)² + RPA convergence² + QHA spread². Experiment (Okada & Tokumaru 1984) is a cross-check
  only.
- `gap_update`: shift_Eg = dE_g/da × (a(T) − a*_old) with dE_g/da = 0.996 eV/Å. The new σ_Eg replaces the 0.037 eV bracket and
  the 0.005 eV expansion term by dE_g/da × σ_a; G0W0 convergence (0.05 eV) stays.
  - Check: a = 5.4300 ± 0.010 Å gives a shift of −0.0016 eV and σ_Eg 0.063 → 0.051 eV.
- `gap_lattice.py` applies the update linearly to finished results, using the ±1σ chains already built:
  - X_new = X_c + (shift/σ_old)·(X_p1 − X_m1)/2;
  - gap error × σ_new/σ_old;
  - raises an error if |shift| > σ_old, because the chain must then be rebuilt.
  - Used by the p_n budget (central and gap row), figure panels (d) and (e), and the device χ² band. Until the lattice table
    exists it is the identity.
- Queued (dft lane, behind the QP-BSE q jobs): `lat_eos_sl` (LDA/PBE/PBEsol/r2SCAN), `lat_eos_hse`, `lat_rpa_k8`, `lat_rpa_k6`,
  `lat_qha_LDA`, `lat_qha_PBE` → `lat_table`. The budgets now wait for `lat_table`.
- After this, G0W0 convergence (0.05 eV) is the dominant gap error.

**2. Case A on the final chain.** The device model reruns on the QP-BSE central with every completeness extension.
- `build_fcl_abinitio.py` has a new opt-in `tag=`, so each chain's free-carrier table has its own file. Default unchanged.
- `dev_lewis_bse_qp`, with `_p1` / `_m1` now over the full N_s scan.
- New `analyze_yield_si_device.load_gap` + `analyse(gap=...)`: the ±1σ device runs enter the device χ² as a nuisance row
  (lattice-scaled). Before this, the device band had no gap term.
  - Test on the RPA runs at 1e19: the band (mean over points) goes 0.034 → 0.042 and χ² 43.8 → 43.7.
- The figure defaults to `_abinitio_bse_qp` once it exists.
- The device model still uses the cascade, not the walk. Lewis photon energies are where the two differ least, but this is a
  stated limitation.

**3. m_chi row.** `dm_mass`: DMSplit at m_chi = 10 vs 1000 MeV around the 100 MeV reference, half-range.
- The shipped p_n is one table for all masses, so this is the error of using it at any mass.
- It acts only below w = 25 eV (the S(Q, w, f) table range); deposits closed by kinematics fall back to the JDOS split, as in the
  central.

**4. Fano factor.**
- Every budget row now carries d_F150, the change of var(n)/⟨n⟩ at 150 eV.
- The summary carries F150_central, F150_stat and the systematic totals.
- The 150-eV run now uses the full event count (was events/10), as the producers do.
- The cascade and first-pair generators are reset in place before the 150-eV run, so all tasks share random numbers there.
  - Without this, rows that cannot act at 150 eV (dm_mass) showed pure MC noise.
  - With it, they give exactly zero (smoke test).
- Panel (e) now shows the gap chain band plus the total band (gap ⊕ budget d_F150 ⊕ stat).

**5. Walk-mesh contingency.** `walkmesh_gate.py`, after the N24 ladder.
- It compares the walk correction ε150(step 5) − ε150(cascade) at N24 vs N20 and opens if the difference exceeds 2σ (σ = the
  two step-5 MC errors in quadrature, ≈ 0.008).
- Gated N28 jobs (`fb_klist_N28`, `eph_fb_N28`, `fb_ii_N28` at 130 GB, `fb_ladder_N28`, `walktab_N28`, dft lane) exit 0
  immediately unless the gate flag exists.
- The walk_mesh row uses the densest mesh run. If the gate opens, the choice of central mesh is reviewed by hand, not
  automatically.
- Dry run with N16 in place of N24: Δ = −0.067 vs σ 0.008, open. This is the known N16 non-convergence.

**6. Phonon item 13 (16³/8³ c8qp EPW):** on hold (user, pending Carter). The phonon row is computed from the EPW convergence set
once `eph_hot_q6b` and `epw_conv_cmp` finish; the c8qp mesh check is the one piece still missing.
