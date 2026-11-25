> **Superseded by round 2** (`user_pcc_diffusion_round2_2026-11-18.md`): the Fe-55 illumination is wide-angle, not normal incidence.
> Adopted now: A = 185 um^2, B = 1.40e-3 /um, PCC w = 3.1 um, no near-back cap. Kept for the record.

# User analysis (received 2026-11-25): lateral diffusion and backside partial charge collection
# DM07/DM27/DM28 Image_8 (Fe-55), A_GMX, VSUB = 45.1 V

Summary of the user's analysis (the result files `results/diffusion_main.json`, `results/pcc_fits.json`, `results/closure.json` and
`diffusion_pcc_figures.pdf` are not in this repository yet):

- **Diffusion** σ² = −A ln(1 − Bz), T = 669 µm, back side, Kα+Kβ, normal incidence, mean ± spread over 11 CCDs:
  - A = 238 ± 21 µm² and B = (1.320 ± 0.052)e-3 /µm (ρ ≈ −0.95);
  - σ(T − 28 µm) = 1.408 ± 0.024 px, σ(T) = 1.51 ± 0.04 px, σ(mid-depth) = 0.78 ± 0.01 px.
- **Rescaled SNOLAB model validated:** A = 285, b from SNOLAB Eq. 2 with V_b ≈ VSUB → b = 1.244e-3 /µm. It predicts a back median of 1.41 px (measured 1.37–1.45) and a front median of 0.16 px (measured 0.14–0.20).
- **Excluded for this 45 V data:** the pysimdamicm defaults (216.2, 8.86e-4) and SNOLAB at 70 V (285, 8.2e-4).
- **VSUB rule (untested at other voltages):** 1/b = 10.4 µm/V · V_b + 334.5 µm.
- **Near the back surface widths saturate:** over the last ~30 µm the local slope is ≈ 0.0013 px/µm instead of 0.003, possibly from the field of the back-contact phosphorus gradient. Cap σ at ~1.44 px for z > 640 µm.
- **PCC:**
  - Linear ramp w = 5.00 ± 0.04 (stat) ± ~0.3 (syst) µm, i.e. DAMIC-SNOLAB's nominal 5 µm. The pysimdamicm table is also validated with depth stretch k = 0.955 ± 0.008 ± ~0.04.
  - The data prefer a slower approach to full collection (two-slope model deviance 383 against 2060 for the linear ramp; knee at ε ≈ 0.82–0.93), but this is indicative only.
  - Leading systematic: source geometry. Lambert illumination gives w ×0.55 and A −22 %. Normal incidence is preferred (ΣΔlnL = 65).
- **Issues found in pysimdamicm `Diffusion`:** the repulsion `beta` has a stray 1e-3 factor; the PCC table uses `u.ccd_thickness` = 675 µm while `z_max` = 669 µm.
- **Recommendations:**
  - For 45 V: A = 238, B = 1.32e-3, z_max = 669 µm (or 285 / 1.244e-3); keep the σ_xy < 1 px front/back cut.
  - Simulation: `apply_pcc = 1` with the existing table; keep repulsion off.

## Cross-check against our transport derivation (dmtargets.transport, 2026-11-25)
For uniform net doping N, full depletion and bias V_b, our derivation gives
σ² = −A ln(1 − bz) with A = 2kTε_s/(e²N) and b = eN/(ε_s E_0), E_0 = V_b/d + eNd/(2ε_s).

**Bias dependence.** This gives **1/b = (ε_s/(eNd)) V_b + d/2**, linear in V_b:
- The intercept d/2 = 334.5 µm is exactly the user's empirical intercept.
- The slope 10.4 µm/V gives N = 9.3e10 cm⁻³. That implies V_fd = eNd²/(2ε_s) = 32 V (user: ~35 V) and b(45 V) = 1.246e-3 /µm (= rescaled SNOLAB 1.244e-3).

The user's VSUB rule therefore follows from the electrostatics of a uniformly doped, fully depleted layer; it is not just an empirical fit.

**The amplitude A.** Lattice-temperature diffusion at this N predicts A = 156–168 µm² at 130–140 K, against the fitted 238 (SNOLAB 285). Matching 238 needs T_eff ≈ 200 K. Candidates for the excess transverse spread:
- field-enhanced (hot-carrier) transverse diffusion of holes;
- the initial charge-cloud size (energy-dependent α + βE);
- weak repulsion.

**Back-surface saturation.** This is consistent with a non-uniform N near the back contact (the phosphorus gradient): the field there is larger than the uniform-N solution, so drift is faster and σ grows more slowly.

These are research questions for the transport model (backgrounds review, path 1/2).
