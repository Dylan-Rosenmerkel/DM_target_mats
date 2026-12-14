# PCC back contact from first principles (research; does not touch CCDarkSens)

User requests (2026-12-14): "Is there a way that we can somehow calculate the partial charge collection layer from first
principles" ("In silicon"), and "Calculate these from first principles and make no mistakes."
**Correction from the user the same day:** "that plateau is the polysilicon, anything after it is the silicon and the phos that
diffuses into the silicon." An earlier version of this README put a 3e20 cm^-3 plateau inside the crystalline Si. That was wrong:
it misread the user's answer. Everything below uses the corrected picture.

## The physical picture (corrected)

- Back-side stack, outside in (user, 2026-11-26): oxides / in-situ-doped (ISDP) poly / nitride / ISDP poly gettering layer lying
  directly on the Si. The coating stack is ~0.9 um (Rice TOF-SIMS).
- The ~3e20 cm^-3 SIMS plateau is the inner P-doped poly. It is the phosphorus source and the electrical contact. In the collection
  model it enters only through the surface recombination velocity S at the poly/Si interface (direct poly contact, no
  interfacial oxide: S ~ 1e5 cm/s, range 1e4-1e6).
- The crystalline Si holds only the phosphorus that diffused in from the poly: ~3e20 at the interface, falling by one e-fold per
  0.43-0.52 um (measured down to 3e19); below 3e19 the SIMS says nothing (the Fe-55 data need a flatter ~0.7 um/e-fold tail in
  the user's physics model). There is NO plateau inside the Si. P above 1e20 exists only in the first ~0.5 um of Si.
- Figure: figures/backside_P_profile.png (fig_backside_profile.py). Model: src/dmtargets/cce_models.py now has no plateau in the Si
  (z_p fixed at 0; every earlier calibration had driven it to < 2e-5 um anyway, so H2/H4 results are unchanged).

## What sets the collection depth, and what is (still) computed here

A hole created in the P-doped Si behind the poly must diffuse or drift out before it recombines; in the doped tail the hole
lifetime is eeh Auger, 1/tau = C n^2 with n the free-electron density. Which densities matter (H4, 135 K, scale C by x0.1 in one
density window only; shifts of the 10/50/90 % points in um):

| n window (cm^-3) | production H4 profile | SIMS slope (lam1 0.47, lam2 0.513) |
|---|---|---|
| 1e20 - 1e21 | 0.000 / 0.000 / 0.000 | -0.018 / -0.003 / -0.002 |
| 3e19 - 1e20 | -0.447 / -0.085 / -0.055 | -0.230 / -0.069 / -0.045 |
| 1e19 - 3e19 | -0.058 / -0.067 / -0.043 | -0.045 / -0.061 / -0.040 |
| 3e18 - 1e19 | -0.006 / -0.014 / -0.013 | -0.005 / -0.015 / -0.013 |
| 1e17 - 3e18 | ~0 | ~0 |

So:
1. **The electrically active fraction of P does not matter** (activation_sensitivity.py, results/activation_sensitivity.json):
   with every P atom above n_max inactive, the 10/50/90 % points move by < 0.01 um for n_max = 2e20, 1e20 and 5e19; only an
   unphysical ceiling of 3e19 moves the 10 % point (by -0.18 um). The phosphorus-vacancy cluster DFT planned for this (dft/,
   queue 76) was cancelled before it ran; the driver stays in dft/ for reference.
2. **The one first-principles number that matters is C(n, T) at 135 K for n = 1e19-1e20** (mainly 3e19-1e20). The standard value
   (2.8e-31 cm^6/s) is a 300 K, non-degenerate value; at 3e19-1e20 and 135 K the electrons are degenerate (E_F - E_c ~ 33-74 meV
   against kT = 11.6 meV), a regime no published calculation covers. Queue 77 computes the direct part at 1e19, 3e19 and 1e20
   (plus validation at 300 K / 1e18 and bounds on screening and band-gap narrowing).

## The calibration tension the corrected picture exposes (sims_constrained_fit.py)

The production calibrations (src/analysis/pcc_h4_calibrate.py, pcc_cce_models.py) fit both tail slopes. H4 returns lam1 = 1.0 um,
twice the SIMS value; H2 returns 0.59 um. With no plateau in the Si, lam1 is MEASURED (0.43-0.52 um) and only the tail below 3e19
(lam2) is free. With lam1 held at the SIMS value and the Fe-55 depths counted from the poly/Si interface, H4 cannot reproduce
1.7/3.1/4.0 um: best rms 0.59-0.68 um at C = 2.8e-31 (10 % point at ~1.1 um, too shallow), and a smaller C makes it worse. So the
earlier "the Fe-55 shape prefers a x10-30 smaller effective Auger" depended on the free lam1 (fitted to 1.0 um, twice the SIMS
value) and does not hold with the measured slope and this depth origin.
If the Fe-55 depths are instead counted from a point d above the interface (fitted d with lam2 free), the rms comes back to the
production value (~0.24 um) with d = 0.74-1.2 um at C = 1e-30 - 2.8e-31: about the ~0.9 um coating stack. C and d are degenerate
(a smaller C needs a larger d: C = 3e-32 gives rms 0.16 um but needs d = 1.6-1.7 um, more than the whole stack). The open question for the user: is zero of the 1.7/3.1/4.0 um depths the poly/Si interface, the
top of the inner poly, or the outer surface of the stack? And how thick is the inner poly (the width of the SIMS plateau)?
The remaining shape mismatch (the model rises fast from 10 to 50 % and slowly to 90 %, the targets the other way round) is the
same in every variant and was already in the production fit.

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
