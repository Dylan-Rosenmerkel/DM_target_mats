# External validation of research/ldm_models (2026-12-06)

Report: Appendix B of `latex/ldm_report.tex` (Fig. `figures/validation.png`). Scripts in this folder; results in the `*.json`
next to them. Input numbers were read from the arXiv HTML full texts (v-numbers below) and copied verbatim.

## Inputs taken from the literature

| source | what is used | where |
|---|---|---|
| DAMIC-M, PRL 135, 071002 (2025), arXiv:2503.14617v2 | D2 exposure 1.257 kg-day; Table 1 pattern counts D / B^rc / B^rad: {11} 144 / 141.4 / 0.039, {21} 0 / 0.111 / 0.039, {111} 0 / 0.042 / 0.016, {31} 1 / 0.019 / 0.052, {22} 0 / 2.5e-5 / 0.011, {211} 0 / 5.8e-5 / 0.035; pattern efficiency (2,3,4,5) e- ≈ (38,65,79,86) %; charge yield Ramanathan & Kurinsky 2020; halo per Baxter et al. 2021; toy-MC PLR | text, Table 1, End Matter |
| DAMIC-M published curves | DM-e heavy / ultralight (QEdark), hidden photon, Migdal heavy | CCDarkSens `data/previous_limits` (collaboration release github.com/DAMIC-M/LBC_2025_HSBenchmark_Limits) |
| SENSEI@MINOS, PRL 125, 171802 (2020), arXiv:2004.11378v3 | Table I: eff. exposure 1.38 / 2.09 / 9.03 / 9.10 g-day, observed 1311.7 (758 after 2σ-low spurious-charge subtraction) / 5 / 0 / 0, 90 % rate limits 525.2 / 4.449 / 0.255 / 0.253 per g-day; step model 1+floor((E−1.2 eV)/3.8 eV), no Fano; ρ 0.3, v0 230, vE 240, vesc 600 km/s | Table I and text |
| SENSEI curves | DM-e heavy / light | CCDarkSens `data/previous_limits/{heavy,light}_mediator/SENSEI.csv` (which SENSEI run: **unverified**) |
| Chavarria et al., PRD 94, 082007 (2016), arXiv:1608.00957 | Table 1, E_e vs E_r, 0.68–2.28 keVnr | `ref/si_quenching_chavarria2016.csv` |
| Izraelevitch et al., JINST 12, P06014 (2017), arXiv:1702.00873 | Table 1, efficiency 1.79–20.67 keVnr | `ref/si_quenching_izraelevitch2017.csv` |
| Berghaus, Esposito, Essig, Sholapurkar, JHEP 01 (2023) 023, arXiv:2210.06490 | Fig. 3 (Si, Ge; 5, 10 MeV) digitised | `ref/berghaus2210_fig3_*.csv` (test) |
| Kuflik, Perelstein, Rey-Le Lorier, Tsai, JHEP 08 (2017) 078, arXiv:1706.05381 | Fig. 3 ELDER / WIMP lines digitised | `../data/kuflik1706_fig3_*.csv` (test) |
| Lewin & Smith, Astropart. Phys. 6, 87 (1996) | truncated boosted Maxwellian, η(v_min) | Monte-Carlo check |
| Feldman & Cousins, PRD 57, 3873 (1998); Cowan et al., EPJC 71, 1554 (2011) | Poisson 90 % limits; Asimov PLR | statistics checks |
| f-sum rule (Pines & Nozières) | ∫ω Im[−1/ε] dω = (π/2) ω_p², ħω_p(4 valence e⁻) = 16.6 eV → 433 eV² | `sum_rule_optical.py` |
| DarkELF Si GPAW RPA+LFE loss function (Knapen, Kozaczuk, Lin, PRD 105, 015014 (2022)) | independent ELF | `../data/ext` (fetch script; data only, code not run) |
| QCDark2 (Dreyer, Essig, Fernandez-Serra, Hott, Singal, arXiv:2603.12326), github.com/meganhott/QCDark2 @6d22f93, CC0 | all-electron RPA ε(q,ω), Si_comp.h5, q ≤ 25 αm_e, ω ≤ 50 eV | `../data/ext/Si_comp.h5`; `validation_qcdark2.py` |
| IMPACT, PRL 131, 091801 (2023), arXiv:2303.02196, Table 2 | Si yield 0.10–3.91 keVnr; power law Y = 0.302 (E/10 keV)^0.261 | `ref/si_quenching_impact2023.csv` |
| SENSEI at SNOLAB, PRL 134, 011804 (2025), arXiv:2312.13342v2, Table 1 (combined) | per-charge exposure / events / pile-up: 2e 46.61 g-d, 55, 48.62; 3e 57.71, 4, 0.07; 4–10e 63.03–70.89, 0, 0 | `validation_recasts.py` |
| Aspnes & Studna PRB 27, 985 (1983); Jellison Opt. Mat. 1, 41 (1992); Green SEMSC 92, 1305 (2008); Franta et al. Appl. Surf. Sci. 421, 405 (2017) | measured n, k of c-Si (refractiveindex.info, CC0) | `../data/optical_refs/*.yml` |
| Sun et al., CJCP 29, 663 (2016) (Mermin fit to optical data, via DarkELF `Si_mermin.dat`); Yubero et al., SIA 20, 719 (1993) (Zenodo 6022426, CC-BY) | optical-limit ELF / REELS oscillators | `../data/ext/` |
| Rajkanan, Singh, Shewchun, SSE 22, 793 (1979) | full indirect + direct absorption model (130/300 K ratio) | `scripts/build_optical_v2.py` |
| DAMIC-M 2025 Earth-shielding ceilings (verne): heavy 2e-27 cm² at 1 MeV, 7e-36 at 1 GeV; ultralight above 1e-27 | overburden check | `validation_overburden.py` |

## Results

| check | ours / reference | verdict |
|---|---|---|
| DAMIC-M Migdal heavy, our ELF | 1.07–1.32 (2–30 MeV) | **pass** |
| DAMIC-M Migdal heavy, DarkELF GPAW ELF | 1.10–1.75 | pass |
| DAMIC-M DM-e heavy vs QEdark curve | 1.4–1.9 (≥5 MeV); 3.7 (2 MeV); 205 (1 MeV) | pass ≥5 MeV after screening (1.25–1.32); 1–2 MeV kinematic edge **not validated** |
| DAMIC-M DM-e ultralight vs QEdark | 2.2–2.5 (≥5 MeV) | pass after screening (1.44–1.76) |
| SENSEI 2020 (MINOS) recast vs CCDarkSens "SENSEI" curve, heavy / light | 2.4–3.7 / 5.7–8 (≥10 MeV) | does not match |
| SENSEI 2023 (SNOLAB) recast vs the same curve, heavy / light | 0.6–1.9 / 2.0–2.8 (≥5 MeV) | **closer: the curve is likely SNOLAB 2023**; light ratio flat ≈2 (screening 1.4–1.8); heavy shape differs; provenance to confirm |
| DAMIC-M hidden photon κ, CCDarkSens optical table | 0.40–0.77 (3–8 eV), 1.8–3.6 (12–18 eV) | fail |
| DAMIC-M hidden photon κ, measured table v2 | 0.82–1.33 (2.5–16 eV), 1.9–2.3 (18–20 eV) | **pass** (fixed) |
| CCDarkSens optical table f-sum (to 60 eV) | 606 vs 433 eV²; ELF max 0.99 at 20 eV | **fail** (GPAW: 405 eV², peak 3.7) |
| CCDarkSens optical table 3.4–6 eV vs Aspnes/Jellison/Green/Franta (which agree to 1–5 %) | ELF 2.5–4.5× high; ε2 peak 16 vs 45–46 | **fail**; also its 130 K Rajkanan term lacks A_j (α 10²–10³ low below 3 eV) |
| v2 table (measured) | f-sum 415 eV² to 60 eV; plasmon 4.49 at 16.4 eV | **pass** |
| full Rajkanan vs Green 300 K | 1.0–1.5 at 1.15–3 eV | pass (used as 130/300 K ratio only) |
| package ELF vs QCDark2: DM-e rates | 1.04–1.18 (2–3 e⁻), 1.15–1.45 (1 e⁻); elastic limit 1.09–1.17 | **pass** |
| package ELF vs QCDark2: Migdal weight at large k | 12× (1.5 eV), 4× (2 eV), 1.9× (3 eV), ≤1.16 (≥5 eV); Migdal 1e⁻ rate 4–33× | **F1 confirmed** → Higgs portal uses QCDark2 |
| Migdal with QCDark2 vs DAMIC-M 2025 | 1.13–1.27 (5–30 MeV) | pass |
| IMPACT power law vs IMPACT data; Lindhard vs IMPACT | 0.89–1.26; 1.09–1.62 | IMPACT default |
| Chavarria-based extrapolation vs IMPACT (0.1–0.5 keVnr) | 0.29–0.52 | rejected as lower edge |
| overburden (threshold-aware) vs DAMIC-M verne | 1.05 (1 MeV), 2.1 (1 GeV); ultralight (2–8)e-27 vs >1e-27 | **pass** (old v_E criterion ×700 at 1 MeV) |
| Lindhard vs Izraelevitch 2017 | 0.95–1.05 (>4 keVnr), 1.36 (1.8 keVnr) | pass above 4 keVnr |
| Lindhard vs Chavarria 2016 | 1.38–2.25 (2.3–0.68 keVnr) | fail below 2 keVnr (Chavarria in tension with IMPACT at 0.9 keVnr) |
| BEES Fig. 3 | 0.91–1.16 | pass (test) |
| η closed form vs MC | < 0.75 % | pass (test) |
| Poisson / CLs+b / CLs | 2.303; CLs(b=1) 3.272 | pass (test) |
| classical vs CCDarkSens asymptotic | 2.65–2.75 for all 18 models | documented; `<model>|pattern_lowdc_classical` |

Recast method: per-bin Poisson with the published background, bins combined in a one-sided profile likelihood with toy-MC
(4000 toys) Neyman construction (`validation_recasts.combined_ul`; checks 2.30 for n=0, 3.79 for n=1, b=0.117). DAMIC-M's
radiogenic nuisance parameter is not modelled (the paper: ≤30 % effect). For SENSEI only the zero-count 3e+4e bins are joined;
1e and 2e have unmodelled excesses and are used singly. `--single-bin` gives the best single-bin limits (in
`validation_recasts_singlebin.json`).

## Update 2026-12-06 (evening): QCDark2 is the default Si response; onset-corrected tail

- Every result now uses QCDark2 (`core.default_response`). The GPAW package is available as `resp='package'` (step IA tail)
  and `resp='package_onset'` (IA tail × g(ω−E_b) = x^n/(x^n+Δ^n), Δ = 5.65 eV, n = 2.5).
- Onset calibration (`src/analysis/large_q_onset_calibration.py`, `data/benchmarks/large_q_onset_calibration.json`): joint fit
  to QCDark2 Si/Ge/GaAs at q = 5.5–20 1/Å, ω ≤ E_gap + 10 eV; per-material Δ = 4.5–6.0 eV; leave-one-out (without Si) returns
  the joint values. Tail/QCDark2 within 3 eV of the gap: step 8–470×, onset 0.9–2.0 (Ge ≈ 2 at all ω: IA normalisation).
- Si package re-extended with the onset vs QCDark2: Migdal weight 0.47 / 0.78 / 1.24 at 1.5 / 2 / 3 eV (step: 12.1 / 4.0 / 1.9);
  Migdal 1e bin 1.19–1.53 (step 4.4–33), 2e bin 1.06–1.20; DM-e 1e bin heavy ≥ 10 MeV 1.09–1.15 (step 1.36–1.43).
- DAMIC-M 2025 DM-e recasts with QCDark2: heavy 1.6–2.2, light 2.2–2.6 (≥ 5 MeV); Migdal 1.13–1.27 (5–30 MeV).
- Overburden ceiling with the QCDark2 electronic stopping: 2.3e-27 cm² at 1 MeV (×1.15 vs verne), 1.5e-35 at 1 GeV (×2.1).
- Recasts rerun with QCDark2 (`validation_recasts.py`, now `core.default_response`): DAMIC-M heavy 1.6–2.2, light 2.2–2.6;
  SENSEI SNOLAB 2023 vs the CCDarkSens curve heavy 0.7–2.1, light 2.1–3.0; MINOS 2020 heavy 2.9–7.6, light 6–19 (≥ 5 MeV);
  hidden photon 0.82–1.33 (2.5–16 eV); Migdal 1.13–1.27 (with the DarkELF GPAW ELF as used by DAMIC-M: 1.10–1.24).
