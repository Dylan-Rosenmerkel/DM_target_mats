# `millicharge/`: halo millicharged particles for Skipper-CCD limits (CCDarkSens module)


> **Read this first.** Halo millicharged DM is *not* a separate DM model from the CCD point of view. Its rate is exactly the
> standard ultralight-mediator benchmark (F_DM = (αm_e/q)²), with σ̄e = 16πα²Q²μ²/(αm_e)⁴. Every published light-mediator limit is
> therefore already a limit on Q, assuming MCPs are all of the DM. This module adds in-medium screening, the self-consistent
> frozen-in abundance (f = (Q/Q_relic)², rate ∝ Q⁴) and limits quoted in Q. Genuinely different millicharge searches use
> relativistic MCPs from beams, reactors or the atmosphere, which leave tracks; see `docs/theory/millicharged_dm.md`.

This module computes 90% CL limits on the **effective charge Q** of halo millicharged particles (MCPs) as a function of mass. It
works from first principles for any target that has a dmtargets loss-function package (Si, SrSn₂Sb₂, SrCd₂Sb₂, …), and runs
through the full CCDarkSens detector chain and C++ profile likelihood.

## Is this a new model, or a rescaling?

**The interaction is not new.** A particle of charge Q e scatters on the electrons of a solid by exchanging a photon. This is either
a pure millicharge (a small Standard-Model hypercharge) or an effective one (χ charged under a dark U(1) whose massless dark photon
mixes kinetically with the photon, so Q = κ g_χ/e). The momentum dependence is exactly the "ultralight mediator" form factor
F_DM = (α m_e/q)², which is why light-mediator limits are often quoted as millicharge limits.

**The module is not a rescaling of published limits.** It computes each ingredient itself:

| Ingredient | How it is computed here | How the rescaling shortcut does it |
|---|---|---|
| Scattering rate | Energy loss of a slow charge Q e in the target, from the target's own loss function Im[−1/ε(q,ω)] (`mcp/rates.py`) | Light-mediator σ̄_e limit from QEdark (crystal form factors) |
| **In-medium screening** | **Included**: Im[−1/ε] = Im ε/|ε|² | **Not included**: QEdark uses the unscreened response |
| Abundance | Freeze-in Boltzmann equation, e⁺e⁻ and μ⁺μ⁻ annihilation plus plasmon decay (`mcp/abundance.py`) | Published relic curve |
| Overburden | Electronic plus nuclear stopping in rock → large-Q ceiling (`mcp/attenuation.py`) | Ignored |
| Detector and statistics | Full CCDarkSens chain: P(n_e\|E) yield, pattern efficiency, dark current, profile likelihood | Inherited from the σ̄_e analysis |
| Target material | Any loss-function package (Si, narrow-gap DFT materials) | Si only |

**Screening matters.** For a massless mediator the rate is dominated by the smallest momentum transfers, where screening is
strongest. With DarkELF's Si dielectric function, which provides both ε and Im[−1/ε], the unscreened rate is larger than the
screened one by:

| m_χ | 0.5 MeV | 1 MeV | 3 MeV | 10 MeV | 100 MeV |
|---|---|---|---|---|---|
| unscreened / screened rate | 19 | 10 | 3.8 | 2.7 | 2.5 |

So a QEdark-based (unscreened) limit, converted to Q, is too strong by √(ratio) ≈ 1.6–4.4. This module's limits are the
screened, physically correct ones.

## True millicharge vs dark-photon mediator (massless vs massive)

In the dark-photon model χ has **no electric charge** in the Lagrangian. It carries a dark charge g_χ under a U(1)′. The dark
photon A′ mixes kinetically with hypercharge (strength ε, which becomes κ = ε cos θ_W for mixing with the photon at low energy).
Whether χ then "is millicharged" depends on the dark photon's mass:

- **Massless A′.** The mixing term can be removed by a field redefinition, because with two massless gauge bosons the choice of
  which combination to call "the photon" is free. In the standard basis (Holdom 1986), the photon couples to the SM current and
  to χ with charge **Q = κ g_χ / e**, and A′ couples only to χ. This is an exact rewriting, not an approximation, so χ is
  physically millicharged and indistinguishable from a particle with a small hypercharge. It also has a dark self-interaction.
- **Massive A′.** The mass term picks out a basis, so no redefinition is possible and χ is electrically neutral at long distance.
  In scattering the propagator is 1/(q² + m_A′²). For q ≫ m_A′ this is the photon's 1/q², and the rate equals that of a charge
  Q = κ g_χ / e. CCD scattering has q ~ α m_e ≈ 3.7 keV, so any m_A′ ≪ keV is "effectively millicharged" in the detector.

`dRdomega(..., m_med_eV=m_A')` multiplies the integrand by [q²/(q²+m_A′²)]² (in-medium mixing corrections neglected), which gives
the following silicon rate relative to the massless case (`results/millicharge_summary.png`, panel e):

| m_A′ | 100 eV | 300 eV | 1 keV | 3 keV | 10 keV |
|---|---|---|---|---|---|
| m_χ = 1 MeV | 1.00 | 0.96 | 0.69 | 0.15 | 0.003 |
| m_χ = 10 MeV | 1.00 | 0.99 | 0.91 | 0.53 | 0.06 |
| m_χ = 100 MeV | 1.00 | 0.99 | 0.92 | 0.55 | 0.07 |

For m_A′ ≳ 100 keV the rate falls as m_A′⁻⁴: this is the heavy-mediator benchmark.

**What applies to which scenario:**

| | True millicharge / massless A′ | Light massive A′ (m_A′ ≪ keV) |
|---|---|---|
| CCD rate, screening, limits on Q (= κ g_χ/e) and σ̄e | yes | yes |
| Freeze-in relic line and frozen-in limit (f = (Q/Q_relic)²) | yes (photon-mediated production) | no: production depends on m_A′ (and on the A′ abundance) |
| Stellar cooling overlay | yes (plasmon decay) | modified: in-medium mixing suppression |
| Galactic magnetic fields and SN shocks acting on the halo | yes (open caveat) | no long-range force beyond 1/m_A′ |

The detector measures only the scattering rate, so the CCD measurement is identical in both scenarios; the abundance and
astrophysics layers are what change. Throughout this module "Q" means κ g_χ / e: an electric charge only in the massless case.

## Physics

**Rate** (Lindhard energy loss of a slow charge; in the dielectric formalism of Knapen, Kozaczuk & Lin, PRD 104, 015031 (2021) and
Hochberg et al., PRL 127, 151802 (2021), with a photon propagator):

    dR/dω = (f ρ_DM/m_χ)/ρ_T · (2 α Q²/π) ∫ dq/q  Im[−1/ε(q, ω)]  η(v_min),     v_min = ω/q + q/(2 m_χ)

Here η is the mean inverse speed of the standard halo (v₀ = 238, v_E = 253.7, v_esc = 544 km/s; CCDarkSens convention).
`tests/test_mcp.py` checks that this equals CCDarkSens's `elf` light-mediator rate at σ̄_e = 16πα²Q²μ²/(αm_e)⁴ to within 2%. That
is an identity, not a fit; the module never passes through σ̄_e.

**Abundance** f = ρ_MCP/ρ_DM, in one of three modes:
- `all_dm`: f = 1.
- `fixed`: f is given.
- `freeze_in`: the irreducible frozen-in population of Iles, Heeba & Schutz, PRL 134, 121002 (2025).
  - **Yield:** for any Q the MCPs freeze in with Ω(Q, m) ∝ Q², so f = (Q/Q_relic(m))², capped at 1. The rate then scales as Q⁴.
  - **Q_relic(m) is solved here**, from dY/dT = −2γ/(sHT), with:
    - f f̄ → γ* → χχ̄ annihilation for f = e, μ, thermally averaged with Maxwell–Boltzmann statistics (Gondolo & Gelmini 1991);
    - transverse-plasmon decay γ* → χχ̄, with ω_p² from the relativistic QED plasma (Braaten & Segel 1993) and Bose statistics
      (Dvorkin, Lin & Schutz, PRD 99, 115009 (2019); Chu, Hambye & Tytgat, JCAP 2012).
  - **Check:** it agrees with the published freeze-in line to a factor 0.74–1.35 from 10 keV to 300 MeV (tests).
  - **Approximations:**
    - the longitudinal plasmon is neglected;
    - the transverse plasmon mass is taken as the asymptotic m_T = √(3/2) ω_p;
    - g*(T) is tabulated to about 5%.

**Overburden ceiling** (`Q_ceiling`):
- **Electronic stopping:** the same Lindhard kernel, using a silicon response scaled to rock density.
- **Nuclear stopping:** Thomas–Fermi-screened Rutherford scattering on a standard-rock nucleus (Z = 11, A = 22).
- **Path:** straight-line continuous slowing down. Monte Carlo transport, as in Emken, Essig, Kouvaris & Sholapurkar, JCAP 2019
  (DaMaSCUS), would refine it.
- **Result for Modane (4800 m.w.e.):** Q_ceiling ≈ 5×10⁻⁷ at 10–100 MeV, or ~10⁻⁷ once diffusion through the rock is counted (independent
  review). Either way that is far above the Q ≲ 10⁻¹⁰ these limits reach, so
  attenuation is irrelevant. For m ≲ 1 MeV the halo particle's kinetic energy is below the rock's band gap and electronic stopping
  vanishes.

**Not modelled; these are caveats for any halo-MCP limit:**
- Galactic magnetic fields and supernova-remnant shocks can change the local MCP density and velocities (Chuzhoy & Kolb 2009;
  McDermott, Yu & Zurek 2011; Dunsky, Hall & Harigaya 2019; Li & Lin 2020).
- Solar-system and Earth magnetic deflection.
- Daily modulation.

## Results (Si, 1 kg yr; CCDarkSens C++ profile likelihood; `results/limits.json`, `results/millicharge_limits.png`)

| Analysis | Lightest mass | Best Q (all DM) | Best Q (frozen-in background) |
|---|---|---|---|
| Pattern, low dark current | 0.42 MeV | **1.25e-13** (~10 MeV) | **1.55e-12** |
| n_e = 1–20 at 1e-3 e⁻/pix/day | 0.42 MeV | 7.8e-13 | 3.9e-12 |

**Charge grid:** 73 points, 9 per decade. The internal consistency check Q_frozen-in / √(Q_all · Q_relic) = 0.95–1.00.

**Comparison with the QEdark-based recast.** DAMIC-M's own 1 kg·yr projection, recast via σ̄_e(Q), coincides with our screened Si
pattern curve. Screening alone lowers our rates by 2.5–4× at 3–100 MeV, so the two projections must differ in their assumed
exposure efficiency or backgrounds. Treat that agreement as coincidental, not as a validation.

**Freeze-in relic line:** cut at 300 MeV, since the τ and hadronic channels are not included and Q_relic is ~2× high at 1 GeV.
Frozen-in limits above Q_relic are masked (that population would overproduce DM).

**Stellar-cooling region (grey):** an approximate red-giant/HB shape for orientation only.

**Caveats:**
- Galactic magnetic fields and supernova-shock evacuation are the dominant unquantified systematic. A 10 MeV MCP with Q ≈ 1e-12
  has a ~4 pc gyroradius in the Galactic field.
- The heliosphere matters at low mass and large Q.

## Layout

```
mcp/rates.py          Lindhard rate from a loss-function package (screened, or unscreened if the package has eps; optional m_A')
mcp/abundance.py      freeze-in Omega(Q, m), Q_relic(m), abundance fraction modes
mcp/attenuation.py    electronic + nuclear stopping, overburden ceiling
mcp/ccdarksens.py     (m, Q) rate grids in the CCDarkSens contract, scan config, C++ limit
scripts/run_limits.py Si and SrSn2Sb2, pattern and n_e = 1-20 analyses, all_dm and freeze_in modes -> results/limits.json
scripts/plot_limits.py figure (results/millicharge_limits.png)
ccdarksens_plugin/0002-millicharge-model.patch   C++: model.type "millicharge" (ModelFactory) + coupling axis "Q" (scan app)
tests/test_mcp.py     identity with the light-mediator rate, freeze-in vs the published line, Q^2 scaling
```

## Summary figure

`python scripts/plot_summary.py` → `results/millicharge_summary.png`: six panels covering the Q limits (all DM and frozen-in),
the σ̄e plane, screening, rate vs dark-photon mass, and the massless-vs-massive table.

## Usage

1. **Install the plugin** in a CCDarkSens tree that already has the elf backend
   (`integrations/ccdarksens/patches/0001-*`): `patch -p1 < millicharge/ccdarksens_plugin/0002-millicharge-model.patch`, then
   rebuild `ccdarksens_scan_generic`.
2. **Python:**
   ```python
   from mcp.rates import load_response, total_rate
   from mcp.abundance import Q_relic
   resp = load_response('Si_darkelf_recipe_lq.mrp.h5')
   total_rate(resp, 10e6, Q=1e-11)       # events/kg/yr, ideal detector
   Q_relic(10e6)                         # freeze-in relic charge at 10 MeV
   ```
3. **Limits:** `python millicharge/scripts/run_limits.py --targets Si --analyses pattern_lowdc --modes all_dm,freeze_in`
4. **Tests:** `python -m pytest millicharge/tests`

## References

- **Dielectric formalism:**
  - Knapen, Kozaczuk & Lin, PRD 104, 015031 (2021) [2101.08275];
  - Hochberg, Kahn, Kurinsky, Lehmann, Yu & Berggren, PRL 127, 151802 (2021) [2101.08263].
- **Light-mediator benchmark and σ̄_e convention:** Essig, Mardon & Volansky, PRD 85, 076007 (2012); Essig et al., JHEP 05 (2016)
  046.
- **Freeze-in:** Chu, Hambye & Tytgat, JCAP 05 (2012) 034; Essig et al. (2012); Dvorkin, Lin & Schutz, PRD 99, 115009 (2019)
  [plasmon decay].
- **Millicharged background:** Iles, Heeba & Schutz, PRL 134, 121002 (2025) [2407.21096].
- **Overburden:** Emken, Essig, Kouvaris & Sholapurkar, JCAP 09 (2019) 070 [1905.06348].
- **Galactic MCP dynamics:** Chuzhoy & Kolb, JCAP 07 (2009) 014; McDermott, Yu & Zurek, PRD 83, 063509 (2011); Dunsky, Hall &
  Harigaya, JCAP 07 (2019) 015; Li & Lin, PRD 101, 043523 (2020).
- **Experimental context:**
  - DAMIC-M 2025 [2503.14617];
  - SENSEI at NuMI [2305.04964];
  - CONNIE and Atucha-II [2405.16316];
  - background review: `docs/theory/millicharged_dm.md`.
