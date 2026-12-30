# Band-resolved impact-ionization rate and its free-band limit (derivation)

Companion to `src/analysis/ii_fullband_gw.py` and `src/dmtargets/ii_band.py`; plan doc section 10. Atomic units (ħ = e = mₑ = 1)
unless stated. Ω is the crystal volume V = N_k Ω_cell.

## 1. Rate from the screened interaction

A carrier in Bloch state |n k⟩ (energy ε = ε_nk above its band edge) scatters to |n′ k′⟩ and gives energy ω = ε_nk − ε_n′k′ and
crystal momentum to the valence electrons. To first order in the screened interaction (golden rule with the dynamically screened
Coulomb interaction, equivalent to the on-shell G₀W₀ imaginary self-energy; Hedin, Phys. Rev. 139, A796 (1965); Quinn & Ferrell,
Phys. Rev. 112, 812 (1958); Kotani & van Schilfgaarde, PRB 81, 125201 (2010)) the rate is

  Γ_nk = 2 |Im Σ_nk| = 2 Σ_{n′} (1/V) Σ_{q, G} v(q+G) |ρ_{n′n}(k, q+G)|² Im[−ε⁻¹_{GG}(q, ω)] θ(ω),        (1)

with v(Q) = 4π/Q², ρ_{n′n}(k, Q) = ⟨n′, k−q| e^{−iQ·r} |n, k⟩ the pair density, k′ = k − q (q in the first BZ) and
ω = ε_nk − ε_{n′,k−q}. Only ω ≥ E_g contributes, because Im ε⁻¹ = 0 below the gap. Pair creation and plasmon emission are both
inside Im ε⁻¹; plasmons in Si decay into pairs.

**Approximations used in the code (each stated in the module docstrings):**
- (a) diagonal in G, with W(|Q|, ω) ≡ Im[−1/ε(Q, ω)] the RPA+LFE loss function of our response package, spherically averaged
  over the direction of Q (section 4 lifts this);
- (b) only the G that makes |q+G| shortest is kept (minimal image);
- (c) ρ is taken from the Wannier tight-binding gauge, ρ ≈ [V(k′)† V(k)]_{n′n} (Verdi & Giustino, PRL 115, 176401 (2015)).

With these,

  Γ_nk = 2 Σ_{n′} ∫_BZ d³q/(2π)³ · 4π/|q|² · |ρ_{n′n}|² · W(|q|, ε_nk − ε_{n′,k−q}),                         (2)

using (1/V) Σ_q → ∫ d³q/(2π)³. There is **no energy delta function**: the final state fixes ω, and the sum over final states
*is* the q-integral. On an N³ grid each q carries weight Δ³q = (2π)³/(N³ Ω_cell). The q = 0 cell uses the exact spherical
average,

  ∫_{|q|<q_c} d³q 4π/q² = 16π² q_c,   with (4π/3) q_c³ = Δ³q,

so the 1/q² singularity is integrated, not sampled.

## 2. Theorem: for a free band, (2) equals the Ritchie/Penn rate exactly

**Claim.** For one parabolic band ε(k) = k²/2m with plane-wave states (|ρ| = 1 exactly, with no umklapp because the states are
plane waves and q runs over all of reciprocal space), (2) equals

  Γ_RP(E) = v λ⁻¹(E),   λ⁻¹(E) = (m/(πE)) ∫_{E_g}^{E} dω ∫_{q₋}^{q₊} (dq/q) W(q, ω),   q± = √(2mE) ± √(2m(E−ω)),     (3)

the dielectric inelastic mean free path (Ritchie, Phys. Rev. 106, 874 (1957); Penn, PRB 35, 482 (1987)) used in
`dmtargets.ionization.ee_kernel` and `CascadeELF`, with v = k/m and E = k²/2m.

**Proof.**
1. Put q along spherical coordinates around k, with cos θ = k̂·q̂. The final energy is ε(k−q) = (k² − 2kq cos θ + q²)/2m, so
   ω = (2kq cos θ − q²)/2m. Then
   Γ = 2 · (1/(2π)³) ∫₀^∞ q² dq ∫₀^{2π} dφ ∫_{−1}^{1} d cos θ · (4π/q²) W(q, ω(q, cos θ)).
2. The φ integral gives 2π, and 4π/q² cancels q². This leaves
   Γ = (2 · 2π · 4π/(2π)³) ∫ dq ∫ d cos θ W = (2/π) ∫ dq ∫ d cos θ W(q, ω).
3. At fixed q, change variables cos θ → ω, using dω = (kq/m) d cos θ. The range cos θ ∈ [−1, 1] maps to
   ω ∈ [(−2kq − q²)/2m, (2kq − q²)/2m]. So
   Γ = (2/π)(m/k) ∫ (dq/q) ∫ dω W(q, ω),
   integrated over the region R = {(q, ω): |2mω + q²| ≤ 2kq} ∩ {ω ≥ E_g} ∩ {ε(k−q) ≥ 0}.
4. Describe R at fixed ω. The condition 2kq ≥ 2mω + q² is q² − 2kq + 2mω ≤ 0, i.e. q ∈ [q₋, q₊] with
   q± = k ± √(k² − 2mω) = √(2mE) ± √(2m(E−ω)). This interval is real iff ω ≤ E, which is exactly the condition that the final
   state exists. The other inequality, −2kq ≤ 2mω + q², holds automatically for ω ≥ 0. Hence
   Γ = (2m/(πk)) ∫_{E_g}^{E} dω ∫_{q₋}^{q₊} (dq/q) W(q, ω).
5. Compare with (3): v λ⁻¹ = (k/m)(m/(πE)) ∫∫ = (k/(πE)) ∫∫ = (2m/(πk)) ∫∫, since E = k²/2m. ∎

**Remarks.**
1. The proof never uses the form of W. The identity holds for any loss function, including the LFE and large-q parts of our
   package, so it is a check of the formula and kinematics, not of the material.
2. Every difference between (2) on the real bands and (3) therefore comes from three places:
   - (i) the final state of the ionizing carrier must lie on the true band, ε_{n′}(k−q) instead of (k−q)²/2m;
   - (ii) the overlaps |ρ|² ≤ 1 (Σ_{n′,G} |ρ_{n′n}(k, q+G)|² = 1 by completeness);
   - (iii) the direction dependence of W(q, ω).
   These are exactly the physics that (3) leaves out. CascadeELF used (3) with a DOS effective mass m(E), which inflates m/k in
   step 3 near the band edges. That is part of its 5–50× excess at threshold.
3. **Crystal version (empty lattice).** On a periodic grid, plane wave p = k + G is band "G" at crystal momentum k. A transition
   p → p′ carries Q = p − p′, which may lie outside the first BZ (umklapp). (2) with the minimal image (b) replaces |Q| by
   min_G |Q + G|. That is exact only while |p − p′| stays inside the first BZ. This is why the earlier single-band numerical check
   (one folded parabola) agreed at 2.5–3.5 eV (|k| ≲ 0.5 bohr⁻¹) and drifted at 5 eV. Keeping all Q (the umklapp sum) restores
   exactness: see the numerical test in section 3.

## 3. Numerical verification (`src/tests/test_ii_band_free_limit.py`, `src/analysis/ii_band_validate.py`)

1. **Empty-lattice Riemann sum.** (2) is evaluated as Σ_{p′} Δ³q · 4π/|p−p′|² · W(|p−p′|, E − p′²/2), with all Q kept and the
   q = 0 cell integrated analytically, on N³ grids with N = 24, 32, 48, 64. Compared with (3) by quadrature, using our Si loss
   function. Expected and observed convergence: the error falls as N grows, at the rate set by the 1/q² cell (∝ 1/N).
2. **Wannier bands vs GPAW**, state by state on the common 24³ grid, with the k-points mapped by their Cartesian coordinates
   (the two codes use different reciprocal bases). Reported: max and rms |Δε| per band after aligning band edges, for bands
   inside the frozen window.
3. **Overlap approximation (c) vs exact PAW-pseudo plane-wave pair densities** from GPAW on a 12³ grid, including umklapp shells
   |G| ≤ 2·(2π/a)·√3. Reported:
   - (i) the distribution of |ρ_TB|² − |ρ_PW|² over final states;
   - (ii) the rate Γ_nk from (2) with ρ_TB and minimal image, vs the full Σ_G expression (1) with exact ρ_PW, for sample initial
     states near threshold.
   This tests approximations (b) and (c) together, which is what matters for the result.

## 4. Results of the verification (2026-12-16)

**Free-band limit (§3.1).** The empty-lattice Riemann sum, with all momentum transfers kept, equals the Ritchie/Penn quadrature.

| N | Ratio to Ritchie/Penn (8 cases: m = 1, 0.4; E = 2.5, 4, 6, 10 eV) |
|---|---|
| 24 | 0.995–1.008 |
| 32 | 0.990–1.007 |
| 48 | 0.999–1.002 |
| 64 | 0.998–1.002 |

The theorem of §2 holds numerically to 0.2% at N ≥ 48, for both masses and up to 10 eV. The earlier single-band drift at 5 eV
was purely the minimal image (remark 3).

**Wannier vs GPAW (§3.2), state by state on 24³.** The earlier "0.01 eV" was a quantile comparison and understated the
deviation.

| Band(s) | rms (eV) | max (eV) |
|---|---|---|
| Valence 0–3 | 0.005–0.010 | 0.016 |
| Conduction 4–5 | ≤ 0.007 | 0.036 |
| Conduction 6–7 | 0.011–0.017 | 0.05–0.07 |
| 8–10, inside the frozen window | | 0.10 |

Above the window (more than 9 eV above the VBM) the deviation reaches several eV. All states used (≤ 8 eV above the CBM, i.e.
≤ 8.6 eV above the VBM) are inside the window.

**Overlaps and umklapp (§3.3), 12³ grid.** Filled in when the job finishes; see plan doc section 10.
