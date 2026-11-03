# Millicharged particles (MCPs) with Skipper-CCDs: models, literature, a CCDarkSens module, and DAMIC-M reach

_2026-11-03. Back-of-envelope numbers: `src/analysis/millicharge_bote.py` → `data/benchmarks/millicharge_bote.json`,
`latex/figures/millicharge_bote.png`._

## 1. What is being searched for

A millicharged particle χ carries electric charge **Q e with Q ≪ 1**. There are two ways to get it:

- **"Pure" millicharge:** a tiny Standard-Model hypercharge for χ, so it couples directly to the photon.
- **Effective millicharge via a dark photon:** χ carries charge g_χ under a dark U(1) whose photon A′ kinetically mixes with the
  photon (mixing κ). If A′ is light compared with the momentum transfer (m_A′ ≪ q ~ α m_e ≈ 4 keV), χ scatters on electrons like a
  particle of charge **Q = κ g_χ / e**.

For direct detection both cases give the same scattering rate. They are exactly the *ultralight-mediator* DM–electron benchmark,
F_DM = (α m_e / q)²:

  σ̄_e = 16 π α² Q² μ²_χe / (α m_e)⁴          (Essig+ 2012; Iles, Heeba & Schutz 2025, Eq. 8)

**So every published light-mediator σ̄_e limit is already a limit on Q, under the assumption that MCPs are all of the DM.**

### Where an MCP population can come from

The populations differ in how fast the particles move, and the speed decides the detection strategy.

| Population | Speed | Signal in a CCD | Key references |
|---|---|---|---|
| Halo DM (all or a fraction f of the DM) | v ~ 10⁻³ c | eV–tens of eV electron recoil, 1–few e⁻ | Essig, Mardon & Volansky 2012; SENSEI, DAMIC-M light-mediator results |
| Freeze-in relic (sets Ω via Q; the "relic target" is Q ~ 10⁻¹¹) | halo | same | Chu, Hambye & Tytgat 2012; Dvorkin, Lin & Schutz 2019 (plasmon decay) |
| **Irreducible frozen-in background**: freeze-in at any Q gives f = (Q/Q_relic)² | halo | same; rate ∝ Q⁴ | **Iles, Heeba & Schutz, PRL 134, 121002 (2025) [arXiv:2407.21096]** |
| Thermalized terrestrial MCPs (large Q, f ≲ 1%) | ~300 K, v ~ 10⁻⁶ c | too slow for e⁻ recoils; needs ion traps or deflection | Emken+ 2019 (attenuation); ion-trap proposals |
| Cosmic-ray / atmospheric production (meson Dalitz decays, bremsstrahlung, Drell–Yan) | relativistic | straight track, mean ionization ∝ ε² | Plestid+ 2020 [2002.11732]; Harnik+ 2021 [2010.11190]; Wu, Hardy & Song 2024 [2406.01668]; LZ 2025 (first search) |
| Reactor production (Compton photons in the core) | relativistic | track, eV-scale plasmon-enhanced deposits | **CONNIE + Atucha-II, PRL 134, 071801 (2025) [2405.16316]** |
| Proton beam dump (NuMI) | relativistic | track, 3–6 e⁻ events | **SENSEI@MINOS, PRL 133, 071801 (2024) [2305.04964]**; 1 kg Skipper proposal [2304.08625] |
| Electron beam dump | relativistic | as above | [2412.09652] (ultralow-threshold sensors) |

### Existing constraints

These come from the sources above; values are approximate.

- **Laboratory, relativistic MCPs:**
  - SLAC mQ, MiniBooNE and ArgoNeuT (ε ~ 10⁻³–10⁻¹, 0.1–3 GeV) [1911.07996].
  - milliQan at the LHC (GeV masses).
  - **SENSEI-NuMI:** world-leading for 30–380 MeV [2305.04964].
  - **CONNIE + Atucha-II reactor:** best direct laboratory bound for m ≲ 700 keV, down to ε ~ 1×10⁻⁶ at m = 1 eV [2405.16316].
  - Super-K and atmospheric production: best for 0.1–0.5 GeV in 2020 [2002.11732]. JUNO is projected to go further for 2–10 GeV
    [2406.01668].
- **Astrophysics:**
  - SN1987A and stellar cooling (red giants, horizontal-branch stars).
  - Stellar magnetic fields may trap MCPs, which could weaken those bounds for Q ≳ 10⁻¹¹ (discussed in Iles+ 2025).
- **Cosmology:**
  - BBN and N_eff, for MCPs that thermalise.
  - CMB: MCP fractions above ~0.4% are constrained.
  - 21 cm: the thermal-MCP explanation of EDGES is ruled out [1903.09154].
- **Galactic dynamics (MCPs as all of the DM):** supernova-remnant shocks and Galactic magnetic fields can alter or evacuate the
  disk population. These effects are not fully characterised and are an open caveat on every halo-MCP direct-detection limit.
- **Overburden ceiling:** at large σ̄_e (large Q) the flux is slowed in the rock and shielding, so a detector loses sensitivity above
  a critical cross-section that depends on depth [Emken+ 2019, 1905.06348]. Modane's ~4800 m.w.e. sets DAMIC-M's ceiling.

## 2. How CCDarkSens handles DM models, and a millicharge module

**Architecture** (checked in `~/work/ccd_build/src`):

1. **Python rate entry point** (`python/ccdarkphys/<model>/entry.py`). It writes **dR/dE tables** (CSV, events/kg/yr/eV) on a grid
   of (mass, coupling). Existing ones: `qedark`, `qcdark`, `qcdark2`, `elf` (ours), `darkphoton`, `migdal`, `wimp_nucleon`, `exdm`.
2. **C++ model class** (`src/model/*Model.cc`). It loads the table through `RateTable` and builds the dR/dE histogram.
   `DarkPhotonModel` already supports `epsilon_ref`, which rescales one reference table by (ε/ε_ref)².
3. **`ModelFactory::MakeSignalSpectrumE`.** It dispatches on `model.type`; the code comment reads *"Adding a new model type only
   needs a new branch here."*
4. **Downstream, unchanged.** `ChargeIonization` folds dR/dE with P(n_e|E). Detector response, pattern efficiency, backgrounds and
   the profile-likelihood scan don't care which model produced the spectrum. The scan app needs the coupling name for its σ-axis
   (`apps/ccdarksens_scan_generic.cc`, the `mj.type` branches).

**A `millicharge` module, mode H (halo).** This is essentially free and could be done in a day.

- **Python** (`ccdarkphys/millicharge/entry.py`):
  - Reuse the light-mediator dR/dE from `qedark` or `elf` at a reference σ̄_ref.
  - Rescale by σ̄_e(Q, m)/σ̄_ref × f.
  - Options for f:
    - `fixed` (f given);
    - `all` (f = 1);
    - `freeze_in` (f = (Q/Q_relic(m))², from `data/previous_limits/light_mediator/Freeze_in_limit.csv`).
  - Optionally apply an overburden attenuation factor from DaMaSCUS-type tables (Emken+), so the limit gets its upper ceiling.
- **C++:**
  - `MillichargeModel`, a copy of `DarkPhotonModel` with coupling string Q and `Q_ref` scaling. The rate scales as Q² for `fixed`
    or `all` and as Q⁴ for `freeze_in`.
  - A `ModelFactory` branch `type == "millicharge"`, `ConfigManager` fields (`abundance`, `f`, `Q_ref`), and the scan-axis label.
- **Output:** limits directly in the (m_χ, Q) plane, for all three abundance assumptions.

**Mode R (relativistic flux: atmospheric, reactor, beam).** This is a genuinely new detector-response path, about weeks of work.

- **Flux tables:** dΦ/dE_χ for each (m, ε), from Plestid+ 2020 for atmospheric, the CONNIE/Atucha method for reactors, and the
  NuMI flux for beams.
- **Interaction:** the eikonal energy-loss cross-section dσ/dω ∝ (ε²α/v²) ∫ dq/q Im[−1/ϵ(q,ω)]. It needs exactly the loss
  function our `dmtargets` / dmchain packages already produce, including the plasmon peak that CONNIE exploited. **Our ELF chain
  plugs in directly, for Si and for new target materials.**
- **Topology:** a relativistic MCP crosses the 670 µm CCD and leaves several single electrons along a straight line. This needs a
  track generator in the pattern Monte Carlo (`efficiency_mc`), not the point-like diffusion model, and a line-pattern selection
  (multiple aligned 1–2 e⁻ hits). Dark current does not line up, so this selection could be nearly background-free.

## 3. Back-of-envelope: could DAMIC-M be competitive?

### (A) MCPs as all of the DM

The ultralight-mediator limits are converted to Q with the formula above.

| Experiment | Best Q (all DM) | Where it beats the freeze-in relic line |
|---|---|---|
| **DAMIC-M 2025 (1.3 kg·d)** | **6.7×10⁻¹²** at 12 MeV | **3.5–610 MeV** |
| DAMIC-M 1 kg·yr (projection) | 1.2×10⁻¹³ at 9 MeV | 1.4–980 MeV |
| SENSEI@SNOLAB | 4×10⁻¹¹ | nowhere |
| XENON / PandaX-4T | 2×10⁻¹⁰ / 7×10⁻¹¹ | nowhere |

**DAMIC-M already sets the world-leading direct-detection bound on halo millicharged DM.** The 2025 result excludes the freeze-in
relic target over 3.5–610 MeV in this recast. That fits the collaboration's own statement that it excludes the freeze-in target
over large mass ranges for its "ultra-light mediator" benchmark. It is just not labelled "millicharge". A dedicated millicharge presentation would mainly be a relabelling, plus two additions:
- the overburden ceiling at large Q;
- the Galactic-dynamics caveat.

### (B) Irreducible frozen-in MCP background (Iles, Heeba & Schutz recast)

The rate scales as f σ̄_e ∝ Q⁴/Q²_relic, so Q_lim = (Q_100 Q_relic)^{1/2}.

- **DAMIC-M 2025:** Q < 1.2×10⁻¹¹ at ~10 MeV, about 2× below the relic line, so it already constrains the bare existence of MCPs
  over ~3.5–600 MeV.
- **DAMIC-M 1 kg·yr:** Q < 1.6×10⁻¹² over ~2–1000 MeV, i.e. MCP sub-fractions down to f ≈ (1.6/20)² ≈ 10⁻². This matches the Iles+
  forecast of "Q ~ 10⁻¹² across nine decades".
- **Other experiments:** SENSEI, XENON and PandaX do not reach the relic line, so they give no background bound. **DAMIC-M is
  uniquely placed here.**
- **Below ~1 MeV:** silicon is blind (kinematic floor 0.3 MeV). Narrow-gap targets extend this, e.g. SrSn₂Sb₂ from our chain reaches
  ~10 keV.

### (C) Relativistic atmospheric MCPs crossing DAMIC-M

Inputs:
- **Detector:** 208 CCDs, about 4400 cm², 670 µm thick.
- **Ionization:** a minimum-ionizing particle gives ~80 e-h/µm, i.e. a mean of N_e = 5.4×10⁴ ε² per track.
- **Flux:** Φ ≈ 10⁻² ε² cm⁻² s⁻¹ for m ≲ 100 MeV, order of magnitude only, after Plestid+ 2020.

| ε | ⟨N_e⟩ per track | tracks/yr | tracks/yr with ≥2 hits |
|---|---|---|---|
| 10⁻² | 5.4 | 1.4×10⁵ | 1.3×10⁵ |
| 3×10⁻³ | 0.48 | 1.3×10⁴ | 1.1×10³ |
| 10⁻³ | 0.054 | 1.4×10³ | **~2** |
| 3×10⁻⁴ | 0.005 | 125 | 10⁻³ |

The event count scales as about ε⁶ near threshold, so a background-free line search reaches **ε ≈ 10⁻³** in one year. That is
**not competitive**:
- SENSEI-NuMI already covers 30–380 MeV at better ε;
- CONNIE/Atucha covers sub-MeV masses down to 10⁻⁶–10⁻⁵;
- ArgoNeuT, Super-K and milliQan cover the GeV range.

The flux scaling is ε², and detection needs ε² × thickness, so a thin-CCD array cannot beat kiloton neutrino detectors or
beam/reactor experiments sitting next to an intense source. Better geometries for DAMIC-type CCDs:
- DAMIC-M CCDs next to a reactor or beam dump (the CONNIE/Atucha and SENSEI-NuMI strategy, scaled to kg);
- cosmic-ray-*upscattered* MCP DM, which Harnik+ 2021 find favours low-threshold DM detectors.

## 4. Bottom line

1. **CCDarkSens is built for this.** Adding a halo-MCP model takes:
   - one Python entry point, which rescales the existing light-mediator rates;
   - one C++ model class, a clone of `DarkPhotonModel`;
   - one `ModelFactory` branch.

   It would output limits in the (m, Q) plane under "all DM", "fixed f" and "irreducible freeze-in" abundances. A relativistic-MCP
   (track) mode is a bigger job: a flux input, a track pattern simulation, and a dσ/dω from our ELF packages.
2. **DAMIC-M already draws this exclusion implicitly.** Its 2025 ultralight-mediator limit is a halo-MCP limit, the best of any
   direct-detection experiment at 3.5–600 MeV, and below the freeze-in relic line there. Recast as in Iles+ 2025, it is also the
   only current direct-detection bound on the irreducible frozen-in MCP background (Q < 1.2×10⁻¹¹), and the 1 kg·yr run would reach
   Q ~ 2×10⁻¹².
3. **Not competitive:** DAMIC-M underground is not competitive for relativistic, atmospheric MCPs (ε ~ 10⁻³). Reactor and beam
   deployments of the same CCDs are where Skipper technology is already world-leading.

### Caveats on these estimates
- The DAMIC-M 1 kg·yr curve is a projection (CCDarkSens `damic-m_1kgyear_mike.csv`).
- Freeze-in Q_relic is taken from the bundled curve.
- f ∝ Q² assumes pure freeze-in with no later depletion; Iles+ require g_χ < 3×10⁻⁴ (m/MeV)^{1/2} f^{−1/4}.
- The atmospheric flux normalisation is order of magnitude only.
- No overburden attenuation is applied in (A) or (B). It matters only well above these Q values.
