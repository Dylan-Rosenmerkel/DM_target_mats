# PCC back contact from first principles (research; does not touch CCDarkSens)

User requests (2026-12-14): "Is there a way that we can somehow calculate the partial charge collection layer from first
principles" ("In silicon"), and "Calculate these from first principles and make no mistakes."
**Corrections from the user the same day:**
1. "that plateau is the polysilicon, anything after it is the silicon and the phos that diffuses into the silicon." (An earlier
   version of this README put a 3e20 cm^-3 plateau inside the crystalline Si; that misread the user's answer.)
2. "The poly is about a micron and I believe it's from the outer layer of the CCDs. Also when these operate the polysilicon is
   acting as an ohmic contact for a frontside applied substrate voltage." So the Fe-55 depths 1.7/3.1/4.0 um count from the
   OUTER back surface, and the poly is the ohmic back contact.
Everything below uses this picture.

## What runs from a fresh clone

The transport, Auger, band-gap narrowing and collection calculations run as they are. The comparisons with collaboration data
(`compare_paula*.py`, `tscan/fig_vs_T.py`, the Fe-55 folds in `fe55fold/`, the EAG tail in `tail/`) need files that are not in this public
repository. The folds take their input folders from `FE55_CLUSTER_DIR` and `FE55_SURVEY_DIR`; `private_data.py` looks for them in the git-ignored `private/` and says what is missing. `HANDOFF_PCC.md` is the working log.

## The physical picture

- Back-side stack, outside in: oxides / ISDP poly / nitride / ISDP gettering poly lying directly on the Si; ~1 um of poly in all
  (user). The measured ToF-SIMS (docs/ccd_discovery_summary/figures/tofsims_back.png, digitized by
  src/analysis/sims_back_digitize.py into data/pcc/sims_back_P_digitized.json) puts the poly/Si interface at D_STACK_UM = 1.45 um
  below the outer surface: the ~3e20 plateau (the gettering poly) ends there, the interfacial-oxide Cs2Si+ bump sits at ~1.4 um.
  The depth axis is Si-calibrated (oxide/nitride widths +-30 %); the fit below does not depend on d = 1.35-1.55 um.
- Everything above the Si is dead. The gettering poly is the phosphorus source and the ohmic contact through which the substrate
  voltage applied on the front reaches the back. An ohmic contact keeps the carriers at equilibrium, so minority holes that reach
  it are lost as fast as the interface allows: the thermionic (Richardson) velocity S = sqrt(kT / 2 pi m*_h) = 2.2e6 cm/s at
  135 K, 2.6e6 at 185 K (m*_h = 0.66 m0; cce_models.s_ohmic). This is the boundary condition at z' = 0.
- The crystalline Si holds only the phosphorus that diffused in: ~2.5e20 at the interface, measured down to 3e19 at 2.42 um
  (local e-folds 0.31-0.43 um near the top, ~0.66 um below 5e19). There is NO plateau inside the Si.
- Figure: figures/backside_P_profile.png (fig_backside_profile.py): SIMS, layers, interface, model tail, and the collection curve
  against the Fe-55 points, all vs depth from the outer surface.

## Why there is a PCC at all (why_pcc.py -> results/why_pcc.json, figures/why_pcc.png; 2026-12-14)

User question: "why exactly is there a pcc". The no-fit model (first-principles Auger and minority mobility, empirical SRH,
SIMS + its own tail, ohmic poly, H4, 135 K; crossings 1.59 / 2.56 / 3.91 um) taken apart:

1. **The back of the Si is an n+ layer that cannot be depleted.** The ~1 um gettering poly is the ohmic contact that carries
   the substrate bias, and its phosphorus diffused ~3 um into the Si during processing (2.6e20 at the interface,
   1e18 at 2.5 um in). The depletion stops where the doping rises: a back field of order 1e4 V/cm is ended by
   ~6e10 donors/cm^2, which the tail already holds beyond the point where N ~ 1e15 (N x 0.47 um = 5e10 cm^-2). Between that
   point and the poly there is no drift field to sweep a hole out: it random-walks.
2. **Auger recombination kills holes there.** The electron gas is so dense that a hole lives 0.08 ns at the interface,
   8 ns at 1 um and 242 ns at 1.65 um into the Si (first-principles C ~1.9e-31 cm^6/s). Its diffusion length
   sqrt(D tau) grows from 0.14 um at the interface to 1.4 um at 1 um in, 4.5 um at the Fe-55 50 % depth and
   21 um at the 90 % depth. So a hole born a few tenths of a um from the poly dies on the spot, and one born
   2-3 um in usually escapes into the depleted bulk. Collection is "partial" because each hole is a random walker: from a
   given depth some walks escape and some do not.
3. **The built-in field would rescue them, but band-gap narrowing cancels most of it.** The hole potential energy
   U = -kT ln p0 has two parts: the electron Fermi level, which rises with doping and pushes holes AWAY from the back by
   184 meV, and the band-gap narrowing, which raises the valence band at high doping and pulls holes TOWARD it by 142 meV.
   Net: a 42 meV (3.6 kT) push away from the back, a quarter of what the doping gradient alone would give.
4. **The poly contact itself barely matters.** A perfect sink or a perfectly reflecting contact moves the Fe-55 crossings
   by <= 0.08 um: the holes that would reach the poly are mostly dead by Auger anyway.

Fate of a hole by birth depth (outer surface; collected / Auger / SRH / into the poly):

| depth | collected | Auger | SRH | poly |
|---|---|---|---|---|
| 1.70 um (Fe-55 10 % point) | 0.15 | 0.63 | 0.08 | 0.14 |
| 2.50 um | 0.47 | 0.39 | 0.09 | 0.04 |
| 3.10 um (Fe-55 50 % point) | 0.74 | 0.19 | 0.05 | 0.02 |
| 4.00 um (Fe-55 90 % point) | 0.91 | 0.06 | 0.02 | 0.01 |

What sets the thickness, as the move of the 50 % point (no-fit 2.56 um) when one piece is removed: band-gap narrowing off -1.00 um; Auger and SRH both off -0.92 um; Auger off -0.67 um; all built-in fields off +0.55 um; majority instead of minority mobility +0.28 um; SRH off -0.08 um; contact reflecting -0.01 um; contact perfect sink +0.00 um.
In one sentence: **the PCC is a race between diffusion out of an undepletable n+ layer and Auger recombination in it, and
the race is close because band-gap narrowing has removed most of the back-surface field.**

## Result: the calibrated back contact (src/analysis/pcc_h4_calibrate.py -> data/pcc/cce_h4_manybody.json)

Doping in the Si = the measured SIMS from the interface to its end, then an e-folding tail lam2 (the only free shape parameter).
Model H4 (Fermi-Dirac statistics + Mott-transition ionization + many-body band-gap narrowing), 135 K, ohmic poly. Fit of lam2 and
an effective eeh Auger coefficient to the Fe-55 points (targets 1.7/3.1/4.0 um - 1.45 um in the Si coordinate):

| quantity | value |
|---|---|
| lam2 (tail below the SIMS) | 0.49 um per e-fold |
| C_eff (eeh Auger) | 8.9e-32 cm^6/s (standard 2.8e-31; first-principles expectation at 135 K ~2e-31) |
| 10/50/90 % from the outer surface, 135 K | 1.81 / 2.78 / 4.11 um (targets 1.7 / 3.1 / 4.0), rms 0.20 um |
| same, C = 2.8e-31 (no Auger fit) | 2.10 / 2.92 / 4.20 um, rms 0.28 um |
| same at 185 K (same C_eff) | 1.69 / 2.54 / 3.77 um |
| collection at the interface, 0.5 um, 1 um into the Si | 1.7e-3, 0.14, 0.34 |

Other models on the same measured doping, ohmic poly, C = 2.8e-31 (src/analysis/pcc_cce_models.py -> data/pcc/cce_models.json,
figure latex/figures/cce_models_outer_origin.png;
10/50/90 % from the outer surface, rms vs Fe-55):
H0 diffusion only 2.31/3.34/4.82 (0.61); H1 ideal built-in field 1.86/2.48/3.33 (0.54); H2 Boltzmann + Slotboom BGN 2.86/4.18/5.30
(1.18); H3 Boltzmann + del Alamo BGN 2.74/3.73/4.55 (0.77); H4 2.10/2.92/4.20 (0.28). Only Fermi-Dirac + many-body BGN gets
close, and with C free H2/H3 still miss (rms 0.47/0.49 um, C driven to its bound; fe55_sims_table_fit.py).

Independent check, no Auger fit (src/analysis/p_diffusion_profile.py): diffusing P from a 3e20 poly source with the Fair-Tsai
kink-and-tail model and asking which anneal reproduces the Fe-55 points with H4 and C = 2.8e-31 gives 850 C (the coolest anneal
scanned, so the optimum may lie lower and longer), ~8 h: crossings
2.10/2.92/3.90 um from the outer surface (rms 0.26 um) and a profile whose e-folds, 0.46 um (3e20-3e19) and 0.50 um (3e19-3e18),
match the measured SIMS slope that the fit was never shown.

### What the contact does and does not change

The Fe-55 depths do not depend on the contact's recombination velocity: S from 1e3 cm/s to a perfect sink moves them by
< 0.02 um, because the holes that reach the interface would mostly have recombined by Auger anyway. The collection right at the
interface does depend on it (eta(0) = 3.4e-2 at 1e4 cm/s, 1.9e-2 at 1e5, 1.7e-3 at the ohmic 2.2e6, 0 for a perfect sink), and
with it the few-electron feed of surface 210Pb (point deposits, 1-5 e per kg-yr): 0.06 / 0.49 / 6.7 / 13 for the same four S.
The ohmic contact the user describes is the high end. (210Pb source exp(-z'/3 um) from the poly/Si interface, the convention of
all PCC scripts; counted from the outer surface it is x exp(-1.45/3) = 0.62 on every k >= 1 bin.)

### Which densities matter, and so what is computed from first principles

In the doped tail the hole lifetime is eeh Auger, 1/tau = C n^2 (n = free-electron density). Scaling C by x0.1 in one density
window at a time (H4, 135 K, shifts of the 10/50/90 % points in um):

| n window (cm^-3) | production H4 profile (before the outer-origin fit) | SIMS slope (lam1 0.47, lam2 0.513) |
|---|---|---|
| 1e20 - 1e21 | 0.000 / 0.000 / 0.000 | -0.018 / -0.003 / -0.002 |
| 3e19 - 1e20 | -0.447 / -0.085 / -0.055 | -0.230 / -0.069 / -0.045 |
| 1e19 - 3e19 | -0.058 / -0.067 / -0.043 | -0.045 / -0.061 / -0.040 |
| 3e18 - 1e19 | -0.006 / -0.014 / -0.013 | -0.005 / -0.015 / -0.013 |
| 1e17 - 3e18 | ~0 | ~0 |

1. **The electrically active fraction of P does not matter** (activation_sensitivity.py): with every P atom above n_max inactive,
   the points move by < 0.01 um for n_max = 2e20, 1e20, 5e19; only an unphysical 3e19 ceiling moves the 10 % point (-0.18 um).
2. **The one first-principles number that matters is C(n, T) at 135 K for n = 1e19-1e20.** The fit says C_eff ~ 9e-32, about
   x2-3 below the first-principles expectation (~2e-31 at 135 K, Bushick & Kioupakis T-model) and x3 below the standard 2.8e-31.
   At 3e19-1e20 and 135 K the electrons are degenerate (E_F - E_c ~ 33-74 meV against kT = 11.6 meV), a regime no published
   calculation covers. Queue 77 computes the direct part at 1e19, 3e19, 1e20 (validation at 300 K / 1e18 first); then the
   collection depths are PREDICTED with no fit (Task 11).

### How the depth origin was settled (fe55_outer_origin_fit.py, fe55_sims_table_fit.py, sims_constrained_fit.py)

With the Fe-55 depths counted from the poly/Si interface and the measured slope, no H4 fit works (rms >= 0.59 um, and a smaller C
makes it worse). Letting the origin float puts it 0.74-1.2 um above the interface (C and the origin are degenerate). Counted from
the outer surface, as the user then confirmed, the fit works with the interface anywhere in 1.35-1.55 um: rms 0.17-0.21 um with
the analytic slope, 0.20 um on the measured SIMS table (production). The remaining shape mismatch (the model rises fast from 10 to
50 % and slowly to 90 %, the targets the other way round) is in every variant.

### Downstream products made with the old origin (STALE until rerun)

The code now uses the outer origin everywhere (Gumbel through the Fe-55 points at FE55_SI_UM = 0.25/1.65/2.55 um in z', whose own
eta(0) is 7.3 %; dead stack D_STACK_UM = 1.45 instead of 3.3 um; ohmic S), but these outputs on disk predate it: the 210Pb/210Bi
track MCs and their scans and templates (pcc_track_mc*, pcc_bi210_mc*, pcc_track_scans*), the Fe-55 smearing studies
(fe55_smearing.json, fe55_deposit_smearing.json, cce_pdiff_smear.json), the Gumbel point templates and ratios (si_pcc_profile,
pcc_surface_floor), the explainer figures (fig_explainer.py) and the best-estimate / LEE budgets built on them. They are rerun
with Task 11 (first-principles C). P. Perez Cobo's digitized curves (data/pcc/cce_ppc.json) are still shifted by 3.3 um, the
stack of the DAMIC-M CCDs in that talk; whether to re-shift them is a separate question.

## 1. Active phosphorus (dft/): CANCELLED 2026-12-14

Planned: formation energies of P_s, V, P_nV (n = 1-4), P pairs and the Chadi donor pair in 64-site PBE cells, FNV charge
corrections, mass action at the anneal temperature. Not needed (see above). If it is ever revived: dft/p_defects.py stores as
`fermi_eV` the Fermi level pw.x prints, which with smearing in an insulator lies somewhere in the gap; the VBM must be taken from
the band eigenvalues of the Gamma-centred bulk run. And n_e = 4.65e21 exp(-0.39 eV/kT) (src/analysis/p_diffusion_profile.py) is
the Fair-Tsai KINK concentration (J. Electrochem. Soc. 124, 1107 (1977)), not the electrical solubility.

## 2. Auger coefficient (auger/, in development)

Direct eeh Auger from DFT wavefunctions: e1 + e2 -> e4 + hole (k3), with exact crystal momentum conservation on a common k lattice,
screened Coulomb matrix elements (model dielectric function plus free-carrier screening of the actual degenerate electron gas),
direct minus exchange with the spin sums written out, Fermi-Dirac electrons at 135 K. Validated at 300 K / 1e18 against the
published direct values (Bushick & Kioupakis 0.86e-31; Govoni et al., PRB 84, 075215 (2011)): **passed** (below; 4.5e-32 in
our counting, 9.0e-32 in theirs).
The phonon-assisted part: Bushick & Kioupakis's first-principles parameterization (Bose factors, screening), with its range
of validity stated.

### Band model: checked OFF the Wannier grid (auger/validate_bands.py, 2026-12-14)

direct_eeh.py takes every band energy (occupations and the 3-12 meV energy-conservation widths) from a Wannier Hamiltonian. A
Wannier model reproduces DFT exactly on its own grid, so the check that matters is between grid points: validate_bands.py runs a
QE nscf at random k where the sampling lives (holes within 0.15 1/A of Gamma; the +x valley box; final states at
k4 = k1 + k2 - k3, 0.95-1.40 eV above the CBM) and passes a model only with hole and electron errors <= 4 meV rms / 10 meV max,
final-state errors <= 10 / 25 meV, and no valence state above the VBM. Queue 77 waits for a pass
($DMT_WORK/pcc_fp/auger/bands_validated.ok).

| model | holes rms / max | electrons rms / max | final states rms / max | valence above the VBM |
|---|---|---|---|---|
| 18 s/p/d WFs, 12^3 (used until now) | 136 / 388 meV | 7.8 / 19 meV | 18 / 28 meV | **+440 meV** |
| 8 sp3 WFs, 12^3, frozen to VBM + 2.3 eV | 1.2 / 3.6 meV | 2.2 / 4.5 meV | 15 / 37 meV | none |
| 8 sp3 WFs, 16^3 (wan16sp3; PASSED, used by queue 77) | 0.23 / 0.76 meV | 2.2 / 4.5 meV | 8.5 / 13.5 meV | none (top VB 0.06 eV below the VBM off the grid) |

The 18-function model is exact on its grid (0.06 meV) but between grid points near Gamma its top valence band rises up to
0.44 eV above the true maximum. The 300 K validation run had just started on it: it was stopped and no result from that model
exists. (si_bands.py itself is right: it matches wannier90's own interpolation to < 0.3 meV.)

### Validation at 300 K, 1e18 (queue 77 val300, 2026-12-14)

Band model wan16sp3; 300 000-point pools, 400 000 phase-space draws and 1500 exact matrix elements per valley class; Cappellini
screening, no free-carrier screening; gap scissored to 1.1245 eV. Result `results/auger_direct_val300.json`:

| delta width | C_direct (this counting) | xx (same valley) | x-x (opposite) | xy (perpendicular, x4) |
|---|---|---|---|---|
| 3 meV | 4.51e-32 +- 0.12e-32 | 2.86e-32 | 0.004e-32 | 1.64e-32 |
| 6 meV | 4.54e-32 +- 0.08e-32 | 2.79e-32 | 0.004e-32 | 1.75e-32 |
| 12 meV | 4.41e-32 +- 0.24e-32 | 2.69e-32 | 0.004e-32 | 1.72e-32 |

Converged in the delta width (3 % across 3-12 meV). Final states use only the lowest two conduction bands, so the 4-band
model is not limiting. **Against the literature:** Bushick & Kioupakis (PRL 131, 076902 (2023), arXiv:2207.08028, Table I)
give 0.86e-31. Their rate (supplement Eq. S1, from Kioupakis et al., PRB 92, 035207 (2015), arXiv:1412.7555, Eq. 1) is
R = 2 (2 pi/hbar) sum_1234 P |M|^2 delta, with |M|^2 = |M_d - M_x|^2 + |M_d|^2 + |M_x|^2, the sum running over both electrons
and "the factor of 2 accounts for spin". In that convention our number is 2 x 4.5e-32 = **9.0e-32, 5 % from their 8.6e-32**.
The code is therefore validated against their calculation (same physics: no SOC, three degenerate valence bands, Cappellini
screening). Govoni et al. (~1.07e-31) is close to the same value.

**The factor 2 itself.** The derivation below gives no extra 2, and I checked it two more ways. (1) Per electron: an electron
with spin s decays with a partner of the same spin (|M_d - M_x|^2) or of the opposite spin (|M_d|^2 + |M_x|^2: two final
states, since a and b are in different bands). Summing over all electrons counts every event twice, so R V =
(1/2)(2 spins) sum_{c,d} f f [..] = sum over ordered spatial pairs, with no extra 2. (2) The same per-pair bookkeeping
reproduces the textbook quasiparticle e-e rate, 2|W(q)|^2 - Re W(q) W*(k-p+q). The formula of Eq. S1 counts the
two-electron initial state once per ordering of the pair, so its unrestricted sum carries one factor of 2 too many. If that
reading is right, the published first-principles silicon values (direct 0.86, phonon-assisted 2.33, total 3.19e-31) are
twice the physical ones, and the physical total, ~1.6e-31, falls 1.75x below Dziewior & Schmid's measured 2.8e-31.
**How this enters the PCC work: it does not.** The 135 K / degenerate values are used as ratios to 300 K computed with one
counting, C(135 K, n) = C_exp(300 K) x [C_dir + C_pa](135 K, n) / [C_dir + C_pa](300 K, 1e18). Our direct part goes in
x2 (their convention) next to their phonon-assisted part, so the convention cancels and the absolute scale stays the
measured one.

### Electron valley: Wannier vs DFT energies (auger/check_valley.py -> results/valley_check_wan16sp3.json, 2026-12-14)

The curvature at the Wannier CB minimum gives m_l = 1.06 m0, while the DFT Gamma-X line gives 0.93-0.95 m0. A curvature at
one point can be dominated by a small interpolation ripple, so the energies themselves were compared at 150 DFT (QE nscf)
points covering the occupied valley (E < 0.3 eV): **3.0 meV rms, 5.9 meV max**; along the valley axis the two agree within
6 meV from 0 to 137 meV (the X point). A smooth correction (degree-4 polynomial in the longitudinal offset and kt^2,
leave-one-out 0.9 meV rms) changes what the Auger code uses by little: E_F moves by +0.7 / +1.1 / +1.8 meV at 135 K and
1e19 / 3e19 / 1e20, dn/dmu by 1-2 %, and the Boltzmann DOS mass by -2.9 % at 135 K and -2.6 % at 300 K. That is the same at
both temperatures, so it cancels in the 135 K / 300 K ratio that the prediction uses. The 135 K runs were not redone.

### 135 K results (queue 77; our counting, delta width 6 meV; 12 meV is too broad at kT = 11.6 meV)

| case | E_F - CBM | C_direct | xx | xy (x4) | ratio to val300 |
|---|---|---|---|---|---|
| 300 K, 1e18 (val300) | -88.6 meV | 4.54e-32 +- 0.08 | 2.79e-32 | 1.75e-32 | 1 |
| 135 K, 1e19, gap 1.090 | +5.4 meV | 4.38e-32 +- 0.08 | 3.81e-32 | 0.57e-32 | 0.96 |
| 135 K, 3e19, gap 1.068 | +26.5 meV | 4.31e-32 +- 0.08 | 3.43e-32 | 0.88e-32 | 0.95 |
| 135 K, 1e20, gap 1.032 | +65.9 meV | 4.49e-32 +- 0.09 | 2.77e-32 | 1.71e-32 | 0.99 |

Opposite-valley pairs contribute nothing at 135 K (< 1e-60). The direct part barely moves between 300 K / 1e18 and
135 K / 3e19: the same-valley channel gains what the perpendicular-valley channel loses. nd135 (135 K, 1e18), the
static-screening bound and the eg 1.089 variant follow (queue 77).

### No-fit prediction of the collection profile (Task 11; auger/predict_cce.py; PRELIMINARY, 2026-12-14 10:40 UTC)

C(135 K, n) = 2.8e-31 (measured, 300 K) x [2 C_dir(135 K, n) + C_pa(135 K, n)] / [2 C_dir(300 K) + C_pa(300 K)], with our
direct values and Bushick & Kioupakis's phonon-assisted temperature model (Eq. S10: 2.33e-31 at 300 K -> 1.25e-31 at 135 K,
fewer phonons to absorb). It gives C(135 K) = 1.83-1.89e-31 for n = 1e18-1e20 if free carriers do not screen the ~Eg exchange
(dynamic), 1.9-2.4e-31 with their static-screening density model. Doping: the SIMS, continued past its end with the SIMS's
own e-fold (0.47 um from its last 0.8 um). Contact: ohmic poly. Nothing is fitted to the Fe-55 points.

| H4 at 135 K | 10/50/90 % from the outer surface | rms vs Fe-55 (1.7/3.1/4.0) |
|---|---|---|
| **no fit, dynamic screening** | **1.98 / 2.83 / 4.08 um** | **0.23 um** |
| no fit, static screening | 2.02 / 2.84 / 4.09 um | 0.24 um |
| C = 2.8e-31 (300 K value) | 2.08 / 2.88 / 4.12 um | 0.26 um |
| C_eff = 8.9e-32 (fitted) | 1.79 / 2.75 / 4.02 um | 0.21 um |
| no fit, tail e-fold 0.57 um (last 0.5 um of the SIMS) | 2.05 / 3.01 / 4.52 um | 0.37 um |

So the first-principles Auger coefficient reproduces the Fe-55 points within 0.02 um rms of the two-parameter fit. The
remaining mismatch (10 % point too deep, 50 % point too shallow) is the same for every C, so it is the model's shape, not the
Auger rate. The largest no-fit uncertainty is the doping beyond the end of the SIMS. Preliminary: the 135 K direct values
below 1e19 (nd135 = 1e18) are still running and are held constant at the 1e19 value meanwhile.
Figure: figures/cce_firstprinciples_prediction.png.

**With the first-principles minority-hole mobility (section 3; updated 2026-12-14 11:50 UTC).** Same Auger (dynamic), same
SIMS tail. The mobility's phonon part is still a PLACEHOLDER (measured pure-Si lattice mobility) until the user's
first-principles phonon-limited mobility is plugged in.

| H4 at 135 K, dynamic Auger | hole mobility | SRH | 10/50/90 % from the outer surface | rms vs Fe-55 |
|---|---|---|---|---|
| empirical transport | Arora majority fit | Fossum (empirical) | 1.98 / 2.83 / 4.08 um | 0.23 um |
|  | Arora majority fit | off | 1.90 / 2.74 / 3.95 um | 0.24 um |
| **first-principles transport** | **minority, this work** | Fossum | **1.59 / 2.56 / 3.91 um** | **0.33 um** |
| **most first-principles** | **minority, this work** | **off (intrinsic)** | **1.56 / 2.48 / 3.78 um** | **0.39 um** |
| anchored | minority, x (2x Arora / this work) at 300 K | Fossum | 1.65 / 2.61 / 3.77 um | 0.31 um |
|  | same | off | 1.61 / 2.53 / 3.66 um | 0.39 um |
| bracket | minority, Erginsoy neutral donors | Fossum | 1.67 / 2.74 / 3.87 um | 0.22 um |
|  | same | off | 1.62 / 2.66 / 3.77 um | 0.29 um |
| bracket | minority, neutral donors off | Fossum | 1.58 / 2.53 / 3.91 um | 0.34 um |
|  | same | off | 1.56 / 2.45 / 3.77 um | 0.40 um |

Minority holes move 2.4-4.6x faster than the majority fit says (135 K, 1.5e18-1.3e20), so they reach the poly from deeper: every crossing moves toward
the contact. The 10 % point lands near the data (1.59 vs 1.7 um), but the 50 % point is 0.54 um short of 3.1 um. The
first-principles treatment of neutral donors (a hole on a neutral donor scatters ~10x less than Erginsoy's electron formula
says) makes the 50 % point worse; Erginsoy happens to land closer. Anchoring the mobility to the measured 300 K ratio barely
moves it (it lowers the mobility only above ~1e18, which squeezes the curve rather than shifting it). The measured
profile is steeper between 50 and 90 % (0.9 um) than any version of the model, and shallower between 10 and 50 %: faster or
slower holes, a different Auger C, SRH on or off and a longer SIMS tail all move the three points together. The 50 % point is
the outlier in every version, so the remaining mismatch is the model's shape, the doping beyond the end of the SIMS, or the
50 % point itself, not the Auger or mobility inputs.

## 3. Minority-hole mobility (transport/hole_mobility.py, 2026-12-14)

**Update 2026-12-14 13:40 UTC:** the phonon part is now the user's first-principles phonon-limited mobility (zero field,
transport/phonon_gwsqp360k20.json: 3010 / 1420 cm^2/Vs at 135 / 185 K; 0.15 kV/cm values as a lower bracket), no longer the
measured placeholder. It raises the 135 K minority mobility by 10 % at 1e15 and 1-6 % in the n+ layer. The tables below
were made with the placeholder; see HANDOFF_PCC.md.

The CCE model needs the diffusion constant of MINORITY holes in n-type Si. cce_models uses the Arora fit for MAJORITY holes in
p-type Si, and measurements at 300 K show the minority value is about 2x larger in heavily doped Si (del Alamo & Swanson):
donors repel holes where acceptors attract them, and the electrons a hole meets are mobile and partly Pauli-blocked.
hole_mobility.py computes it from:

- hole bands: 6-band k.p with OUR DFT Luttinger parameters (gamma1 4.525, gamma2 0.378, gamma3 1.506 from the wan16sp3
  curvatures, which fit the Luttinger form exactly) and our fully relativistic DFT spin-orbit splitting (47.8 meV). Checks:
  [100]/[111] masses reproduce the analytic Luttinger values; k.p vs Wannier at |k| <= 0.08 1/A: 2.4 % rms.
- screening: static finite-T Lindhard function of the 6-valley electron gas (checked against a direct k-space integral to 3
  digits). It screens less than Thomas-Fermi at the momentum transfers that matter (2k_F).
- ionized donors (repulsive): Born rates with the p-like hole overlap factors, times the exact/Born ratio of the transport
  cross section from a variable-phase partial-wave solution (ratio -> 1 at weak coupling; 0.15-0.9 at the 135 K values).
- electron-hole collisions (attractive): full two-body kinematics with Pauli blocking of the final electron, exact/Born ratio
  for the reduced-mass problem. Tests: Maxwell molecules give n mu / m_h exactly; the infinitely heavy hole reproduces the
  slow-hole friction formula (0.2-0.6 %). The slow-hole formula overestimated e-h scattering by up to 5x when degenerate.
- plasmons: emission and absorption of electron-gas plasmons (plasmon-pole coupling, q below the screening wavevector), as a
  momentum-balance rate of the drifting hole population (positive by detailed balance; checked on 144 cases). +9-16 % on the
  e-h rate at 300 K, nothing at 135 K above 3e19 (hbar w_p >> kT).
- neutral donors (the localized fraction of the Altermatt statistics): a hole on a neutral hydrogenic donor is the
  positron-hydrogen problem (no exchange; repulsive static field, attractive polarization), not the electron-hydrogen one
  Erginsoy treated. Partial waves on the static + polarization potential, its one cutoff fixed by the exact positron-hydrogen
  scattering length (reproduced: -2.104 vs -2.10 a0; static only +0.58 a0, the textbook value). For holes the cross section
  is 4-11 % of Erginsoy's at thermal energies (heavy holes), ~1 % (light holes). Erginsoy and "off" are kept as brackets.
- phonons: the phonon-limited mobility mu_L(T) enters as tau = tau_0 (kT/E)^1/2 with tau_0 set to give mu_L on the same bands.
  **PLACEHOLDER until the user's first-principles phonon-limited mobility is supplied:** measured 470 (T/300)^-2.2.
  Format to drop in: {"T_K": [...], "mu_cm2_Vs": [...]}, run `python transport/hole_mobility.py --phonon file.json`.

| N (cm^-3) | 300 K minority | 300 K, Erginsoy | 300 K majority (Arora) | ratio | 135 K minority | 135 K, Erginsoy | 135 K, neutral off | 135 K majority (Arora) |
|---|---|---|---|---|---|---|---|---|
| 1.5e+18 | 297 | 269 | 122 | 2.43 | 654 | 381 | 699 | 144 |
| 4.5e+18 | 223 | 186 | 83 | 2.70 | 331 | 189 | 353 | 105 |
| 1.4e+19 | 177 | 151 | 65 | 2.70 | 309 | 199 | 322 | 92 |
| 4.2e+19 | 157 | 145 | 58 | 2.69 | 297 | 248 | 301 | 88 |
| 1.3e+20 | 136 | 132 | 56 | 2.44 | 262 | 246 | 262 | 86 |

Validation at 300 K: 2.4-2.7x the majority value between 1.5e18 and 1.3e20, against the measured ~2x (del Alamo &
Swanson): 20-35 % high. Neither plasmons nor the neutral-donor treatment closes that (Erginsoy's formula, which over-scatters
holes, gives 2.2-2.5x). Not included: dynamic screening of the single-particle e-h collisions, the overlap factors in e-h
scattering, band tails. At 135 K the minority mobility dips near the Mott transition and rises above it, as the electron gas
becomes degenerate and stops scattering holes efficiently. The measured data (del Alamo & Swanson's papers on mtlsites.mit.edu
and the NASA report) could not be downloaded here; a quantitative test needs them. Figure: figures/hole_mobility_fp.png.
Results: results/hole_mobility_fp.json.

### Counting (spins, identical electrons): derivation used by auger/direct_eeh.py

Spin-orbital matrix element between the initial pair {c, d} (two conduction electrons) and the final pair {a, b} (a = the
valence state that receives an electron, i.e. the hole; b = the high conduction state):
A = v_{ab,cd} - v_{ab,dc}, with v_{ab,cd} = <a b|W|c d>. Coulomb conserves spin along each line, so with spatial elements
M_d = <a b|W|c d> and M_x = <a b|W|d c>:
- same-spin pairs (up-up or down-down): final spins fixed, |M_d - M_x|^2 each;
- opposite-spin pairs: two distinct final states (the hole takes the spin of c or of d): |M_d|^2 + |M_x|^2.
Rate per volume, each physical pair counted once:
 R V = (2 pi/hbar) [ sum_{opposite-spin pairs} + sum_{same-spin pairs} ] ...
     = (2 pi/hbar) sum_{c,d ordered spatial} f_c f_d sum_{a in VB, b in CB} (1-f_a)(1-f_b) [|M_d-M_x|^2 + |M_d|^2 + |M_x|^2] delta.
(The opposite-spin pairs are already ordered by spin, one per ordered spatial (c,d); the same-spin pairs are unordered,
1/2 sum_{ordered} for each of the two spin species.) With Bloch states normalised in the crystal volume V = N_k Omega,
M = m/V, m = sum_G W(|k_c-k_a+G|) rho_ac(G) rho_bd(-G) (eV A^3), n = (2/V) sum f, p = (2/V) sum (1-f):
 C = R/(n^2 p) = (pi/(4 hbar)) sum f_c f_d (1-f_a)(1-f_b) [..] delta / ( (sum f)^2 sum (1-f) ),
an occupation-weighted average with no volume or k-grid factors left. Bushick & Kioupakis (supplement, Eq. S1) write a prefactor
2 in front of an unrestricted sum with the same |M|^2; the 300 K comparison above shows their numbers carry that 2 (ours x 2
= 9.0e-32 vs their 8.6e-32). This derivation is the one used here; the PCC prediction uses ratios, where the 2 cancels.

## 4. Band-gap narrowing (bgn/; IN PROGRESS 2026-12-14, see HANDOFF_PCC.md)

Finite-temperature RPA thermodynamics of the 6-valley electron gas, the ionized donors and one minority hole, with no fitted
parameter (bgn_rpa.py, tests in test_bgn_rpa.py), plus two DFT corrections to effective-mass theory that nearly cancel: the
q dependence of the valence screening (eps_si_gpaw.py, GPAW RPA with local fields) and the Bloch form factors of the
conduction valley and the valence band (bloch_overlap.py, QE). At 135 K it gives 24 / 36 / 66 / 89 meV at
1e18 / 2.9e18 / 1.4e19 / 3.8e19 cm^-3, against 36 / 50 / 74 / 97 meV from the jellium model in cce_models. Production
numbers, tables and the effect on the Fe-55 crossings are pending the run listed in HANDOFF_PCC.md.

