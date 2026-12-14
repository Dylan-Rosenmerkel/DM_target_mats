# Handoff: PCC back contact from first principles (status 2026-12-14 13:40 UTC = 08:40 EST)

Read with README.md (physics and results) and the top of /HANDOFF.md. Everything here is research code: nothing in src/ or
the ccdarksens branch is edited. cce_models is patched at run time only (auger/predict_cce.py: set_bgn, set_transport).

## Where things stand

| task | state |
|---|---|
| 14 band-gap narrowing (bgn/) | code done; DFT inputs done; production run (run_bgn.py) was RUNNING at this push |
| 13 minority-hole mobility (transport/) | user's first-principles phonon part now IN (default); prediction not yet rerun with it |
| 10/11 Auger + no-fit prediction (auger/) | queue 77: nd135 and a135_3e19_static finished; a135_3e19_eg109 running since 13:00 UTC |
| why_pcc.py | edited for the RPA narrowing, NOT yet rerun |

### Outputs that are STALE in this push (rerun in this order)
1. `python bgn/run_bgn.py` (~30 min, 1 core) -> results/bgn_rpa.json, figures/bgn_rpa.png. The committed bgn_rpa.json is
   the OLD format (before the DFT corrections: its `dEg` is the effective-mass value and it lacks `dEg_ema`, `dEg_dft_eps`),
   so predict_cce.py's BGN-variant loop fails on it. The run started 13:33 UTC (pid 560); if the container was recycled, rerun it.
2. `python -m pytest research/pcc_firstprinciples/bgn/test_bgn_rpa.py` (9 tests, ~20 s). The 6 limit tests passed; the
   exchange-route and form-factor tests passed; test_dft_background_screening was rewritten for the Lebedev average and NOT
   rerun (interrupted). It uses the [211] points if present.
3. `python auger/predict_cce.py` -> results/cce_firstprinciples_prediction.json/png. The committed version predates the DFT
   narrowing, the user's mobility and the nd135 Auger point.
4. `python why_pcc.py` -> results/why_pcc.json, figures/why_pcc.png (README numbers there still use the jellium narrowing).
5. README: write section 4 (narrowing) from the tables below, update the Task-11 and why_pcc tables, logbook paragraph
   (latex/sections/00_logbook.tex, before the InAs anchor; pdflatex twice, 0 errors), /HANDOFF.md line 9, PR + merge.

## 1. Band-gap narrowing (bgn/)

dEg = -[mu_x + mu_c + mu_ei] - [dmu_h_ring + dmu_h_ion]: finite-T RPA free energy of the 6-valley anisotropic electron gas
(exchange + ring, Matsubara sum), random ionized donors in linear response, minority hole as a test particle (HH/LH k.p DOS
masses, spherical-Luttinger overlaps), hole-donor term to all orders by Beth-Uhlenbeck phase shifts (ratio R ~ 0.5-0.65 to
second order, cached in $DMT_WORK/pcc_fp/bgn_bu_{T}K.json). No fitted parameter. Files: bgn_rpa.py (model), run_bgn.py
(production + figure), test_bgn_rpa.py, eps_si_gpaw.py, bloch_overlap.py.

New today (after the effective-mass version): two DFT corrections of the same order in q and opposite sign.
- **Valence screening eps_M(q)** (eps_si_gpaw.py; GPAW 26.7, PBE, RPA with local fields, omega = 0). Converged: k 12^3 / 16^3
  / 24^3 agree to 0.3 % at the same q ([110] at 0.409 1/A: 7.747 at 16^3 and 24^3); 32 vs 80 bands and 60 vs 120 eV
  response cutoff change the q shape by 0.2 %. eps_M(0) = 12.11 (RPA@PBE) is rescaled to 11.7 via eps - 1; only the q shape
  is from DFT. eps_M(q) is anisotropic already at order q^2 ([111] falls ~30 % faster than [100]); the interaction uses the
  26-point Lebedev average (2/7, 16/35, 9/35 on [100], [110], [111]; exact to l = 6). The l <= 4 two-direction rule missed
  [110] by 2 % at 0.3 1/A and 6.5 % at 0.5, so it was replaced (the production run was restarted for that). A fourth
  direction, [211], was being computed as a check (results/eps_si_gpaw_k24_nb32_ec60.json, direction 'M').
  Average eps_b(q) = 11.60 / 11.29 / 10.19 / 8.83 / 6.42 at q = 0.05 / 0.1 / 0.2 / 0.3 / 0.5 1/A. Resta's model gives
  11.65 / 11.51 / 10.99 / 10.23 / 8.40, so the DFT screening weakens much faster with q.
- **Bloch form factors** (bloch_overlap.py; QE 7.3.1, SG15, 40 Ry, |<u_{k0-q/2}|u_{k0+q/2}>|^2). Conduction valley:
  F_c = 1/(1 + 0.136 q_l^2 + 5.09 q_t^2) (q in 1/A; fit error 0.23 %, 45-degree check 0.02 %); the lost weight goes to the
  valence bands (the k.p mixing that makes mt light). Valence (top three bands at Gamma): F_v = 1/(1 + 6.73 q^2 - 9.06 q^4)
  for q <= 0.3, Lorentzian beyond (fit error 0.4 %). F_c(q_t = 0.11) = 0.94, F_v(0.11) = 0.93.
- Together they nearly cancel. 135 K, meV (default = DFT eps + form factors; ema = eps 11.7, F = 1; eps only = one-sided):

| N (cm^-3) | default | ema | eps only | jellium (cce_models) |
|---|---|---|---|---|
| 1.03e18 | 23.88 | 23.85 | 24.05 | 35.96 |
| 2.90e18 | 36.47 | 36.37 | 36.95 | 50.26 |
| 1.36e19 | 66.35* | 65.79 | 69.19* | 74.29 |
| 3.81e19 | 88.99* | 87.52 | 96.02* | 97.47 |
| 1e20 (spot check) | 116.75* | 113.14 | 132.06* | - |

  (* from the run with the old l <= 4 angular average; the restarted Lebedev run will differ slightly at high density.)
- Variants written by run_bgn.py: dEg (default), dEg_ema, dEg_dft_eps, dEg_resta (ema + Resta, ratio-interpolated),
  dEg_2nd (hole-donor 2nd order), dEg_e_nl (electron-donor Fumi phase shifts, n >= 1e19 only; upper bound below), ema_parts.
  predict_cce.py keys: rpa, rpa_ema, rpa_eps, rpa_resta, rpa_2nd, rpa_e_nl, jellium (BGN_DEFAULT = 'rpa').
- Not included / open: electron-donor nonlinearity below the Mott density (the main unresolved piece); neutral donors
  (~ -2.7 meV at 1e18, rough estimate); conduction-band nonparabolicity; beyond-RPA vertex corrections; split-off band
  (dropped); the BU ratio R and the Fumi ratio are computed in effective-mass theory and applied as ratios.

Last crossing results (effective-mass RPA narrowing, placeholder mobility; Fe-55 targets 1.70 / 3.10 / 4.00 um):
first-principles mobility + Fossum SRH 1.53 / 2.50 / 3.77 (rms 0.385); Arora mobility 1.94 / 2.90 / 4.00 (rms 0.179);
narrowing variants moved the 50 % point between 2.50 and 2.76 um (first-principles mobility).

## 2. Minority-hole mobility: the user's phonon part

User's model (their Monte Carlo, GW bands + quadrupole e-ph, 30 scattering directions, run gwsqp360k20; nothing fitted to
mobility or diffusion data): zero-field 3010 / 1420 cm^2/Vs at 135 / 185 K (Einstein relation), 2581 / 1220 at 0.15 kV/cm,
measured 2700 / 1360. Known defect being fixed on their side: Monte Carlo holes settle 0.5 (135 K) / 0.9 (185 K) meV hot;
fixes due ~10:20 am and ~3-4 pm (their time). The hot holes probably bias their Einstein mobility high by ~2 % (D ~ T_h^1/2
for acoustic-like scattering; a rough estimate). When their updated values arrive: edit transport/phonon_gwsqp360k20.json
and rerun `python transport/hole_mobility.py --phonon transport/phonon_gwsqp360k20.json`, then steps 3-4 above.

- transport/phonon_gwsqp360k20.json (default), phonon_gwsqp360k20_015kVcm.json (lower bracket).
- hole_mobility.py: outside the given T range the phonon mobility continues as a power law from the end segments
  (T^-2.38 -> 448 at 300 K, flagged EXTRAPOLATED in phonon_source; measured 470). New --tag option writes variants.
- results/hole_mobility_fp.json (default), _015kVcm.json, _placeholder.json (measured pure-Si lattice mobility, the old one).
- Effect at 135 K vs the placeholder: +10 % at 1e15, +5.6 % at 1.5e17, +3 % at 1.5e18, +1.2 % at 1e19 and above (donors and
  electrons dominate the scattering there). At 300 K -4.5 %.
- predict_cce.py transport variants added: fp_015kVcm, fp_placeholder.

## 3. Auger (queue 77)

Finished: nd135 (135 K, 1e18; results/auger_direct_nd135.json) and a135_3e19_static (C_direct 3.97e-32 cm^6/s at
sigma 6 meV; static-screening bound). Running: a135_3e19_eg109 (del Alamo gap variant) since 13:00 UTC; log
~/work/queue77.log. predict_cce.load_direct picks up the unscreened many-body-gap runs automatically; until nd135 is used,
C below 1e19 was held at the 1e19 value.

## 4. Housekeeping
- Keep-alive watcher (background shell bg2dg0ws7) expires ~14:21 UTC. Restart it with:
  `cd /home/user/DM_target_mats; until tail -n1 ~/work/queue73.log 2>/dev/null | grep -q "queue 73 finished"; do bash scripts/queue/resume_all.sh >/dev/null; sleep 60; done`
- GPAW work files: $DMT_WORK/pcc_fp/gpaw_eps (gs.gpw, si_k{12,16,24}_nb*.gpw; the k24 one is large, regenerable).
  QE form-factor runs: $DMT_WORK/pcc_fp/bgn_bloch, bgn_bloch_vb (regenerable).

## 2026-12-14 13:57 UTC: ON HOLD (user)

The user asked to stop PCC work for now (DFT and materials interfaces only). State at the pause:
- Queue 77 (Auger) is paused in `scripts/queue/paused.txt`. Stage a135_3e19_eg109 was killed mid-run; nd135 and a135_3e19_static are done. Remove the line to resume.
- The [211] eps_M(q) run finished. `bgn_rpa.eps_ratio` now uses the four-direction average, exact to l = 8 (commit da291281); the tests pass.
- BGN run 3 crashed at json.dump (numpy arrays; fixed in run_bgn.py). Run 4 was stopped before writing, so `results/bgn_rpa.json` is still the old file. The rerun order below still applies, starting with run_bgn.py (~25 min).
