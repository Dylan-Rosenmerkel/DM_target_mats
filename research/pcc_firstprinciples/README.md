# PCC back contact from first principles (research; does not touch CCDarkSens)

User request (2026-12-14): "The sims plateaus at the end, in the silicon after the polysilicon layer. Calculate these from first
principles and make no mistakes."

## What sets the partial-charge-collection (PCC) layer, and what is computed here

Basic picture: a hole created in the heavily P-doped layer behind the thinned back surface must diffuse out of it before it
recombines. The sensitivity study (docs/theory/first_principles_directions_2026-11-26.md, 2026-12-14 section) showed that the depth
of the 50 % collection point is set mainly by the minority-hole lifetime in the 3e20 cm^-3 plateau (x10 in lifetime moves it by
1.2 um). Mobility and band-gap narrowing are next (~0.25 um); the surface recombination velocity, donor level, Mott density and
120-150 K do not matter. In the plateau the lifetime is eeh Auger: 1/tau = C n^2, with n the FREE-electron density. Two numbers
are therefore needed, and neither has been measured for this device:

1. **n: the electrically active part of the 3e20 SIMS plateau.** SIMS counts every P atom. Only substitutional P (P_s) donates
   an electron; excess P sits in electrically inactive complexes (P_nV clusters, donor pairs) or SiP precipitates. Since Auger
   goes as n^2, n = 1.5e20 instead of 3e20 is a factor 4 in lifetime.
2. **C(n, T): the eeh Auger coefficient of degenerate n-Si at 135 K.** The standard value (2.8e-31 cm^6/s) is a 300 K value for
   non-degenerate carriers. The first-principles values (Bushick & Kioupakis, PRL 131, 076902 (2023)) are 300 K / 1e18:
   direct 0.86e-31, phonon-assisted 2.33e-31, with the phonon-assisted part screened away at high density. The degenerate,
   135 K regime (E_F ~ 0.15 eV above the band edge at 3e20, kT = 11.6 meV) is outside every published calculation.

Then the collection model (src/dmtargets/cce_models.py, H4) gets n(z) and C(n, T) with no fitting. The Fe-55 crossing points
(1.7 / 3.1 / 4.0 um) become a test, not a fit.

## 1. Active phosphorus (dft/, queue 76)

Method (standard defect thermodynamics; Freysoldt et al., RMP 86, 253 (2014)):

- Total energies of P_s+, the vacancy V (+, 0, -, 2-), P_nV n = 1-4 (+, 0, -), nearest- and second-neighbour P pairs, and the
  Chadi et al. donor pair (PRL 79, 4834 (1997)) in 64-site cells, relaxed in PBE (dft/p_defects.py). Checks still to run: k mesh
  (single points at 3x3x3) and cell size (216 sites for the key species).
- Formation energies E_f(X, q) = E(X, q) - E(bulk) - sum n_i mu_i + q (E_VBM + E_F) + E_corr, with mu_Si = bulk Si (vacancies in
  equilibrium with surfaces and interfaces) and mu_P fixed by the total P (mass balance); E_corr from the FNV scheme with the PBE
  dielectric constant (dft/eps_si.sh). The full V_bare+V_H grid of every run is kept (<tag>.pot.npz), so the correction can be
  redone with any scheme.
- Band-gap problem: PBE puts the conduction band ~0.6 eV too low. Forming P4V0 moves four electrons from the conduction band
  (E_F) into P lone pairs, so a gap error enters each reaction several times over. Planned correction: HSE06 single points on
  the PBE geometries of the key species (cost decided after phase A), checked against the band-edge-shift estimate.
- Equilibrium at the anneal temperature T: mass action for all species plus charge neutrality with Fermi-Dirac carriers,
  the gap at T, and orientation and spin degeneracies. Vibrational formation entropies are not computed in phase A; they are
  the largest remaining uncertainty (a few k_B for vacancy complexes, i.e. a factor ~e^2-e^5 in a cluster concentration),
  stated with every result.
- Kinetics: what survives at 135 K is the state frozen in during the last cool-down. The equilibrium n(T) is computed for
  500-1100 C; the freeze-in temperature needs the process cool-down (not known here) and the vacancy supply rate.

Validation (must pass before the numbers are used):
- Known PBE results: V0 formation energy ~3.6 eV in 64-216-site cells (HSE ~4.4 eV); E-centre (PV) acceptor level (expt
  Ec - 0.44 eV) and PV binding (~1 eV).
- Measured electrically active P in equilibrium with inactive P, from quenched samples (Nobili et al., J. Appl. Phys. 53, 1484
  (1982); Solmi et al., Phys. Rev. B 53, 7836 (1996)). Solar-cell diffusion studies quote ~3-4e20 active against ~6e20 total at
  their diffusion temperatures; the original temperature-dependent fits still have to be read (blocked hosts, 2026-12-14).
  Note: n_e = 4.65e21 exp(-0.39 eV/kT) in src/analysis/p_diffusion_profile.py is the Fair-Tsai KINK electron concentration
  (J. Electrochem. Soc. 124, 1107 (1977)), where the diffusion mechanism changes. It is not the electrical solubility, and it
  must not be used as one.

Status: phase A queued (queue 76, after queue 75). Bulk Si at 40 Ry: PBE a = 5.469 A; P-P interaction energy converged to 0.03
meV between 40 and 70 Ry (tests in $DMT_WORK/pcc_fp/conv).

## 2. Auger coefficient (auger/, in development)

Direct eeh Auger from DFT wavefunctions: e1 + e2 -> e4 + hole (k3), with exact crystal momentum conservation on a common k lattice,
screened Coulomb matrix elements (model dielectric function plus free-carrier screening of the actual degenerate electron gas),
direct minus exchange with the spin sums written out, Fermi-Dirac electrons at 135 K. Validated at 300 K / 1e18 against the
published direct values (Bushick & Kioupakis 0.86e-31; Govoni et al., PRB 84, 075215 (2011)) before any 135 K result is used.
The phonon-assisted part: Bushick & Kioupakis's first-principles parameterization (Bose factors, screening), with its range
of validity stated.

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
2 in front of an unrestricted sum; whether their |M|^2 carries a compensating 1/2 is not stated, so a factor-2 difference in
the comparison would be a convention question. This derivation is the one used here.
