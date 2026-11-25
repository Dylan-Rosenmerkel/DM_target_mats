# User analysis, round 2: lateral diffusion and back-side PCC (2026-11-18; foil distances 2026-11-19)

Supersedes round 1 (`user_pcc_diffusion_2026-11-18.md`), which assumed normal-incidence Fe-55. All runs at VSUB 45.1 V. The user's
result files (`results/summary_round2.json`, other `results/*.json`, `diffusion_pcc_round2_figures.pdf`) are not in this repo.

## Adopted values (used in this repo from 2026-11-25)
- **Diffusion, few-e prior at 45 V:** A = 185 um^2, B = 1.40e-3 /um, z_max = 669 um (sigma_max ~ 1.52 px). No near-back cap.
  - Fe-55, geometry-corrected, 11 CCDs: A = 183 +- 10, B = (1.407 +- 0.027)e-3; sigma(T-28) 1.374, sigma(T) 1.52, sigma(mid) 0.718 px.
  - Surface muons (19 modules): A = 186 +- 16, B = (1.396 +- 0.035)e-3, sigma(mid) 0.720 px.
  - Muons need a line-charge repulsion correction (c = 0.35 +- 0.03 per 100 e-/um; lambda -> 0 gives A ~ 162, B ~ 1.33e-3). This
    applies to muon-based calibrations including SNOLAB's a = 285.
- **Back-side PCC: linear ramp w = 3.1 +- 0.1 (tape) +- 0.1 (method) um.**
  - Fitted w = 2.79 um with the agent's strip geometry; pysimdamicm table stretch k = 0.54.
  - Final value uses the measured back-foil distance (4.825 mm) and the Kapton tape over the foil faces (40-130 um tape: 3.04-3.27 um).
  - Clustering-independent: A_GMX w = 2.787 um, WADERs w = 2.812 um.

## Why round 1 changed
- The Fe-55 illumination is wide-angle: <cos theta> = 0.66-0.69. This comes from the strip foils a few mm from the CCD (13 x 2 cm^2
  activated 25 um Fe foils, arXiv:2509.06943).
  - It is confirmed by the PCC tail vs position (gamma = 0.86 +- 0.05) and by muons.
  - The inferred PCC width scales as 1/<1/cos theta>: normal incidence would give 5.19 um.
- Deviances on 120 bins:
  - shipped pysimdamicm table (k = 1): 7283;
  - SNOLAB 5 um ramp: 6978;
  - two-slope: 388;
  - physics model: 630.
- SNOLAB 4-9 um PCC / 5 um ramp: disfavoured.

## Physics model of the PCC
- Chain: ISDP phosphorus tail -> Poisson -> drift-diffusion with built-in field and BGN -> Donolato collection probability.
- With 2 parameters it reproduces the PCC shape, but needs a phosphorus gradient shallower than the SNOLAB SIMS average.
- Rice TOF-SIMS of a DAMIC-M CCD:
  - coating stack ~0.9 um;
  - ~3e20 cm^-3 plateau;
  - tail with an e-folding length of 0.43-0.52 um, measured down to 3e19 cm^-3.
- The data need the tail to flatten below ~3e19 to ~0.7 um/e-fold, the "kink-and-tail" shape of high-concentration P diffusion. With
  that tail, eps = 10/50/90 % is reached at 1.7/3.1/4.0 um.
- The PCC is predicted to be VSUB-independent (barrier-limited).
- Temperature test, 135 -> 185 K: the far tail rises only 13-17 +- 7 %, against the model's +40-74 %. So the PCC is nearly
  T-independent, and the model's T scaling is overstated.

## Other results
- **No near-back saturation of sigma(z)** for fully collected events: Am-241 rejects the 30 um cap (dNLL +37). Partially collected
  events are ~0.05 px narrower than predicted (unexplained).
- **Charge dependence 6-60 keV:** at most a few %. SNOLAB's (0.956 + E/170) is excluded.
- **Module survey:** 102 CCDs, back K-alpha sigma_x = 1.398 +- 0.034 px (2.4 % rms).
- **Temperature:** back sigma_x High/Low = 1.250 against 1.171 from Einstein, so the field is T-dependent.
- **Einstein consistency:** kappa = 1 gives V_b = 27.0 +- 0.5 V; at 45.1 V, kappa ~ 1.4-1.7 is needed. Unresolved without a VSUB scan.
- **Am-241 through the Al lid:** the 48-57.5 keV continuum is lid scatter, not PCC.

## Open questions
- Narrower partially collected events.
- The V_b vs kappa question.
- A deeper SIMS (to <~1e17) on the same device.
- The temperature-dependent field.
- delta-rays vs repulsion in the muon coefficient.
