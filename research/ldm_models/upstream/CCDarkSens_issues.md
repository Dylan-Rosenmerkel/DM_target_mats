# Issues found in CCDarkSens while validating research/ldm_models (for the CCDarkSens maintainers)

CCDarkSens is only called from this project, never modified. These are the problems we found and what we used instead.
Details and numbers: `audit/VALIDATION.md`, report App. E.

## 1. Silicon optical table (`utils/build_si_optical_limit.py` -> `data/Si_eps_optical_130K.dat`)
- **Below 3 eV:** the 130 K Rajkanan–Singh–Shewchun absorption keeps the phonon factors C = 5.5, 4.0 but drops the amplitudes
  A_j = 323.1 and 7237 cm⁻¹ eV⁻², the second indirect gap and the direct term (Solid-State Electron. 22, 793 (1979)). The
  absorption coefficient comes out 10²–10³ too small.
- **3.4–6 eV:** the loss function is 2.5–4.5× above four independent measurements of crystalline Si (Aspnes & Studna 1983,
  Jellison 1992, Green 2008, Franta et al. 2017), which agree with each other to 1–5 %. ε₂ peaks at 16 instead of 45–46 (4.2 eV).
- **10–30 eV:** there is no 16.7 eV plasmon (loss-function maximum 0.99 at 20 eV, measured about 4.4 at 16.4 eV), and the f-sum
  to 60 eV is 606 eV², against 433 eV² exact.
- **Effect:** recasting the DAMIC-M 2025 hidden-photon limit with this table gives 0.40–0.77 (3–8 eV) and 1.8–3.6 (12–18 eV).
  A table built from the measurements gives 0.82–1.33 over 2.5–16 eV.
- **Suggested fix:** `research/ldm_models/scripts/build_optical_v2.py` builds the table from measurements: Green 2008 with the
  full-Rajkanan 130/300 K ratio below 3 eV, Franta 2017 with a +65 meV critical-point shift up to 40 eV, and a Mermin optical fit
  above. All inputs are CC0 refractiveindex.info files.

## 2. `threshold_toys` statistics mode
For background-free pattern templates it returns a zero critical value (q_target = 0), so no toy-based limit can be computed. We
use the asymptotic (Asimov/Wilks) limits and add a classical CL_s+b recalibration from the scan's own q(σ) table
(`ldm/ccdarksens.py: classical_limits`); the classical limits are 2.67–2.72× weaker.

## 3. Provenance of `data/previous_limits/{heavy,light}_mediator/SENSEI.csv`
There is no source note, and the git history has only the export commit. Recasts with QCDark2 match SENSEI at SNOLAB 2023 (heavy
0.7–2.1, light 2.1–3.0) much better than SENSEI@MINOS 2020 (2.9–7.6 / 6–19). Please confirm which publication and figure they
come from.

## 4. Default ionization model
The Si card's default variant is `p100K` (Ramanathan & Kurinsky 2020). The DAMIC-M-style projections in this project use the
dmchain `cascade_mc` variant; both are stored in `results/limits.json` (`|pattern_lowdc` and `|pattern_lowdc@p100K`).
