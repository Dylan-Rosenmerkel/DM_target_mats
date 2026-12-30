# eph_doping: does the electron–phonon gap renormalization of Si change with n-type doping?

## Question

Photoluminescence (Wagner 1985) shows less band-gap narrowing at 300 K than our many-body BGN calculation, by about 20 meV
at 8e19–1.5e20 cm^-3. At 20 K the two agree. The BGN calculation has no doping-dependent electron–phonon (e-ph)
renormalization. Here we compute

    delta_eph(n, T) = [E_CBM − E_VBM]_eph(n, T) − [E_CBM − E_VBM]_eph(n = 0, T)      (positive = gap larger when doped)

at 20 and 300 K for 1e19–2e20 cm^-3. If delta_eph(300 K) − delta_eph(20 K) were about +20 meV at 1e20, it would explain the data.

**Answer (test-level runs, both EPW models): no.** Every doping-dependent e-ph piece is ≲ 5 meV. The 300 K − 20 K
difference of the best estimate is +0.3 to +1.5 meV over 1e19–2e20, with a slope of +0.5 to +0.6 meV per decade. The
upper bracket, the deformation-potential form, gives at most +3.2 (8-WF) or +4.4 (18-WF) meV. The production run will tighten these
numbers (see "Production"), but it cannot move them by an order of magnitude.

## What is computed

The static, on-shell real part of the Fan–Migdal self-energy with occupations (Giustino, RMP 89, 015003, eq. 146):

    Sigma_nk = sum_{m,nu} ∫ dq/Ω_BZ |g_mn,nu(k,q)|^2 [ (N+1−f_m,k+q) R(e_nk − e_m,k+q − w) + (N+f_m,k+q) R(e_nk − e_m,k+q + w) ],
    R(x) = x / (x^2 + eta^2).

This is evaluated for the CBM at the +x valley minimum (non-degenerate, Δ1) and for the VBM at Γ (average over the 3
states). The g are EPW's own couplings, interpolated in Python by `auger/epw_wannier.EPWModel`. The batched version used
here agrees with `EPWModel.g` to 1e-13 (`--check-g`, both models).

The rigid-ion Debye–Waller term has no electron occupations in it. It therefore drops out of the Pauli-blocking change
exactly, and the free-carrier screening leaves it unchanged (see "Acoustic sum rule").

### 1. Pauli blocking (PB)

    dSigma_PB = sum_{m in CB} f_m |g|^2 [R(e − e_m + w) − R(e − e_m − w)]

The phonon occupation N cancels, so PB depends on T only through the Fermi–Dirac f (smearing and E_F(T)). The k' = k + q
points are taken on a midpoint grid in a box around each of the six pockets. Each box covers
E_c − E_CBM ≤ max(E_F, 0) + 10 kT, times 1.15 in k. The ±x boxes are clipped at the X face, as the project's
`electron_pool` does, and both lowest conduction bands are kept. The weight of a point is the cell volume divided by Ω_BZ.

E_F comes from the project's `solve_ef` on the project's `electron_pool`. The same integral on our grid reproduces n to
better than 1.5 %.

The principal value is hard to resolve: once E_F exceeds the intervalley phonon energy (above about 1e20), the resonance
e_m = e + w lies inside the Fermi sea. By default the grid therefore uses cell-adaptive broadening. In each cell, R and f
are averaged over the energy spread of band m across the cell (width = |v_m| · cell edges, velocities from dH/dk; this is
the adaptive-smearing idea). The extra eta (1, 2, 5, 10 meV) then changes the result very little. `--no-adaptive` turns
this off.

### 2. Free-carrier screening of the coupling

The dielectric function of the gas is eps_e(q) = 1 − v(q) chi_e(q,T), with v = 4π e²/(eps_b q²) and eps_b = 11.7.
chi_e is the static finite-T Lindhard function of the 6-valley gas from `bgn/bgn_rpa.py`: Herring–Vogt anisotropic
valleys with m_l = 0.94 and m_t = 0.1915, the same gas as the many-body BGN calculation. `--chi model` rescales it to the
EPW model's dn/dmu.

The screening is applied with the doped occupations, so dSigma_scr = Sigma_Fan(screened) − Sigma_Fan(unscreened). The q
points are a dense sphere |q| < R (composite Gauss–Legendre in |q|, GL in cos θ, uniform φ) plus scrambled Sobol points
over the rest of the zone. Three treatments are reported, each split into acoustic and optical modes, intraband and
interband terms, and |q| bins:

| key | what is screened | comment |
|---|---|---|
| `naive` | \|g\|² → \|g\|²/eps_e² for every band and mode (as asked) | Also screens the interband rigid-translation part of the acoustic g, which the DW term cancels (acoustic sum rule). This produces a **spurious** negative acoustic part. |
| `dp_intra` | Only acoustic, intraband (m in the edge manifold) terms, \|g\|²/eps² | The deformation-potential form, sum_q (2N+1) Ξ² q²/(2ρω) [1/eps² − 1] / (e_k − e_k+q). It respects the sum rule. It is an **upper bracket**, because it screens the shear (Ξ_u) part as if it were a charge. |
| `hartree` (**best estimate**) | Only the macroscopic potential the electrons actually build: g_mn → g_mn − (1 − 1/eps) h̄ S_mn | h_v = intravalley coupling of valley v (g_m'n / S_m'n at the valley minimum), h̄ = valley average. For 6 equally filled valleys only the dilatation part Ξ_d + Ξ_u/3 creates a net charge; the shear part only moves electrons between valleys. Interband terms with S → 0 are untouched, so the sum rule holds. |

The deformation potentials of the models come out at Ξ_u = 8.3 eV (8-WF) and 8.8 eV (18-WF), against 8.6–9.2 eV
measured, and Ξ_d = 1.5–1.8 eV, so Ξ_dil = Ξ_d + Ξ_u/3 = 4.3–4.7 eV (`model.deformation_potentials`). A check on the
magnitude: the analytic deformation-potential estimate of the screened intraband acoustic shift, Ξ² kT (2m/ħ²) κ / (ρc² π²),
is about 2.7 meV at 1e20 and 300 K. The code gives 2.8 meV (`dp_intra` CBM part).

The screening part depends on T through N (the Bose factor: the 300 K acoustic part is about (2N+1) ≈ 2kT/ħω times its
20 K value), through f and through chi(T). PB depends on T only through f.

## Results (test level, eta = 2 meV, meV; figure `eph_doping.png`)

The 8-WF model `si12` (`results/eph_doping_test_si12.json`):

| n (cm^-3) | T | PB gap | naive (ac / op) | hartree | dp_intra | delta_naive | **delta_hartree** | delta_dp |
|---|---|---|---|---|---|---|---|---|
| 1e19 | 20 | 0.11 | −0.20 / 0.71 | 0.06 | 0.12 | 0.62 | **0.17** | 0.23 |
| 1e20 | 20 | 0.44 | −0.39 / 2.21 | 0.25 | 0.33 | 2.25 | **0.69** | 0.77 |
| 2e20 | 20 | −0.20 | −0.50 / 3.03 | 0.38 | 0.46 | 2.33 | **0.18** | 0.26 |
| 1e19 | 300 | 0.08 | −2.51 / 0.75 | 0.40 | 1.32 | −1.69 | **0.48** | 1.40 |
| 1e20 | 300 | 0.30 | −4.43 / 2.63 | 1.07 | 2.81 | −1.50 | **1.37** | 3.11 |
| 2e20 | 300 | 0.00 | −5.24 / 3.68 | 1.42 | 3.47 | −1.57 | **1.42** | 3.47 |

300 K − 20 K, over n = 1e19, 3e19, 1e20, 1.6e20, 2e20, with the slope over 1e19–1.6e20:

| model | hartree (best) | dp_intra (upper bracket) | naive (as asked; spurious sign) | PB alone |
|---|---|---|---|---|
| si12 | +0.32, +0.32, +0.68, +1.14, +1.23 (slope +0.63 meV/dec) | +1.2 … +3.2 (+1.5/dec) | −2.3 … −3.9 (−1.2/dec) | −0.2 … +0.2 |
| hot18 | +0.43, +0.54, +0.47, +1.30, +1.48 (slope +0.52 meV/dec) | +1.7 … +4.4 (+1.8/dec) | −4.2 … −8.0 (−3.1/dec) | −0.6 … +0.2 |

Changing eta between 1 and 10 meV moves the hartree difference by ≤ 0.3 meV.

How the pieces behave:
- PB is ≤ 1 meV. It is dominated by the f-type intervalley phonons; the intravalley part is ≈ 0.
- The naive screening has a large acoustic part with the wrong sign, which comes from screening interband
  rigid-translation terms. It is not physical.
- The T-dependent part is the screened intraband acoustic coupling, which scales with (2N+1) ≈ 2kT/ħω.

## Checks

- (a) Intrinsic Fan (valence f = 1, conduction f = 0), sphere plus outer zone: si12 gives CBM −4.5 / +8.3 meV and VBM
  +22.4 / +8.1 meV at 20 / 300 K; hot18 gives CBM −16.7 / −17.9 and VBM +0.4 / −42 meV (outer 2^12 points, noisy). These
  are of order tens of meV. They are Fan only (no DW) and band-truncated (8 or 18 bands, no Sternheimer), so they are not
  comparable with the −57 meV Fan+DW gap ZPR. Their T dependence is dominated by interband terms that the DW term cancels.
- (b) PB → 0 as n → 0, and is linear: PB/n = 0.0086 meV per 1e18 at 300 K from 1e16 to 1e18
  (`results/eph_doping_test_lown_si12.json`).
- (c) eps_e = 1 (`--eps-one`): every screening entry is exactly 0 (`results/eph_doping_test_epsone_si12.json`).
- (d) q convergence of the small-q sphere: going from 37k to 98k q points changes the screening part of the gap by
  ≤ 0.003 meV (hartree) and ≤ 0.14 meV (naive, at high n, where the sphere also cuts the g-type pocket); see
  `final[..]['scr_*_total_gap_conv']` and `convergence.sphere_outer`. PB between the two finest pocket levels changes by
  ≤ 0.1 meV. The production run adds a finer sphere, R = 0.6 1/A, and two finer pocket levels.
- Batched g, phonons and bands against `EPWModel` (`--check-g`): max rel. diff 7e-14.
- Band velocities from dH/dk against finite differences: max deviation 2e-7 eV·A, for |v| up to 6 eV·A
  (`logs/test_velocity.log`).
- Adaptive PB grid: 16x24 and 24x36 per valley agree within 0.04 meV (si12), against 0.1–0.5 meV with plain eta
  (`results/eph_doping_test_pbadapt_si12.json` against the earlier plain-eta run). The grid density reproduces n within
  1.5 %, and f at the box edges is below 1e-4.
- Smoke run (si12, 1e20, 20 + 300 K, 4 workers, 3.0 min wall, 2.3 GB): delta_hartree 0.71 / 1.34 meV, so the difference is
  +0.63 meV; dp_intra +2.3 and naive −3.8 meV (`results/eph_doping_smoke_si12.json`).

## Approximations and caveats

- The Fan sum runs over the Wannier bands of the model only (8 or 18). This matters for the absolute Fan, not for PB or
  for the small-q screening change.
- Static screening. The plasma energy is 0.21 eV at 1e20 but 0.07 eV at 1e19, so at 1e19 the optical phonons are not in
  the static limit. Dynamical screening would reduce the optical screening further.
- The phonons are not renormalized by the carriers (no Kohn anomaly, no plasmon–phonon mixing).
- The intervalley (large-q, umklapp) density response of the gas is ignored. eps(q) is the intravalley Lindhard function
  at the folded q.
- S_mn uses the Wannier-centre approximation.
- Minority holes are neglected (f = 1 for valence states).
- No donor disorder and no donor-bound states.
- The gap enters only valence–conduction denominators. It is taken from `auger/ctn_points.txt`; T < 100 K uses the
  100 K row + Varshni(T) − Varshni(100 K), and n = 0 uses Varshni(T).

## Production (not run yet; to be queued)

Measured cost per point with 4 workers on the loaded machine: pocket grid 0.7 (si12) / 1.1 (hot18) ms per point per
worker; sphere 2.5 ms per q per worker. The `prod` level has these grids:
- pocket: 16x24, 24x36, 36x54 and 48x72 per valley (1.58 M points per (n, T), 10 (n, T));
- sphere: R = 0.4 at 98k and 369k q, and R = 0.6 at 553k q;
- outer: Sobol 2^15 and 2^17 per radius.

At 8 cores this comes to about 30–40 min for si12 and 45–60 min for hot18. Each run uses about 2.5 GB in the parent plus
about 0.3 GB per worker, so ≤ 6 GB in total. Both runs together take about 1.5–2 h, far below the 6 h that would need
chunking. Every level is checkpointed anyway.


    source ../../scripts/env.sh
    export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMPY_MADVISE_HUGEPAGE=0
    python eph_doping/eph_doping_shift.py --check-g --model si12                    # validation of g
    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1   # 8 workers x 1 thread = 8 cores
    python eph_doping/eph_doping_shift.py --model si12 --level prod --nproc 8 --out results/eph_doping_si12.json
    python eph_doping/eph_doping_shift.py --model hot18 --level prod --nproc 8 --out results/eph_doping_hot18.json
    python eph_doping/eph_doping_shift.py --plot results/eph_doping_si12.json results/eph_doping_hot18.json   # -> eph_doping/eph_doping.png

Every grid level (pocket, sphere, outer) is checkpointed in `eph_doping/cache/ckpt_<out>.json`. A rerun with the same
arguments skips the finished pieces. The pre-contracted g at the edge k points is cached in `eph_doping/cache/T_*.npz`
(nothing is written into the EPW folders).

Output JSON: `final[n|T][eta]` holds the CBM/VBM/gap shifts by part. `difference[eta][key]` holds delta(300) − delta(20) and
its slope per decade over 1e19–1.6e20. `convergence` holds all grid levels. `doc` holds the module docstring.
