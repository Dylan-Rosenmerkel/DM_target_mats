# DFT code improvements (2026-10-25)

Ranked by how much each changes the science and how much it saves in effort. Status: **done**, **queued**, **proposed**.

## 1. Automated structure relaxation (`src/dftkit/autorelax.py`): **done**, validation queued

Before: the `dmchain` relax stage had one functional, a fixed cutoff and k grid, no convergence check, and no checkpoints (a
container restart lost it). It also had no symmetry or stability check, and the cutoff was raised by hand to 800 eV for stress.
The SrCd2Sb2 structure work (T7) was done with separate hand-run scripts.

Now `relax: {mode: auto}` in any chain spec runs these steps:

| Step | What it does | Why it matters |
|---|---|---|
| 0. PAW datasets | generates missing datasets (e.g. `Si.PBEsol`) with `gpaw-setup` | PBEsol existed only for Sr, Sn, As, Cd, Sb |
| 1. Symmetry | space group with spglib; `FixSymmetry` during relaxation; checked again at the end | catches symmetry loss and wrong input cells |
| 2. Convergence | raises the cutoff, then the k-point density, until forces change < 5 meV/Å and stress < 0.2 GPa | stress needs a much higher cutoff than forces; no more guessing |
| 3. Relaxation | for each functional (default PBEsol, r2SCAN): positions, then cell + positions; basis rebuilt at the new cell and relaxed again until the volume changes < 0.1% | removes Pulay stress; a BFGS trajectory per run lets a killed job resume |
| 4. Checks | residual forces and stress; optional rattle test (random displacement, short free relaxation, energy drop) | flags a dynamically unstable high-symmetry structure |
| 5. Report | lattice errors against a measured lattice, internal-coordinate errors against a measured structure, spread between functionals, chosen structure | the spread is a structural uncertainty that can be carried into the response |

Modes:
- `cell`: full relaxation.
- `z`: internal coordinates at a measured lattice.
- `both` (default): `z` is the chosen structure, and the cell relaxation is reported as a check on the lattice.

**Smoke test (Si, small settings):**
- PBEsol a = 5.443 Å (+0.21%), PBE 5.479 Å (+0.88%), the literature values;
- space group Fd-3m kept;
- basis-rebuild cycle converged;
- rattle test stable.

**Queued validation (`specs/autorelax/`):**
- Si and GaAs lattices from 1.3–1.7% off;
- SrSn2As2 internal coordinates from the old z, against the measured z (COD 1008468);
- SrCd2Sb2, compared with the manual T7 relaxations.

Possible next steps:
- **Dispersion correction (D3/D4)** for layered compounds. The `s-dftd3`/`dftd4` binaries are on conda-forge (installable like
  ROOT), and ASE's DFTD3 wrapper adds them to GPAW. This would add r2SCAN-D4 and PBEsol-D3 as functionals.
- **Thermal expansion to the measurement temperature** (quasi-harmonic, from the phonopy runs we already do for ZPR). Room-temperature
  lattices are about 0.1–0.3% larger than 0 K relaxations.
- **Automatic choice of functional by material family**, using the validation table (r2SCAN or PBEsol for Zintl compounds, per T7).

## 2. Robustness against container restarts: **partly done**

Observed: three restarts in two days. Each killed the ZPR run and any MPI job without checkpoints.
- Done: per-stage markers in `dmchain`, per-step JSON records in `autorelax`, cached DOS and atomic orbitals, and a resumable queue
  (`scripts/queue/finished/run_queue3.sh`).
- Proposed:
  - **finer GPAW checkpoints**: `.gpw` every N SCF iterations for long single points (ZPR supercells, HSE), and response
    checkpoints per q point;
  - **a watchdog** that relaunches the queue at session start (a SessionStart hook, or a check at the top of every queue script).

## 3. Large-q loss function: **done** (`src/dmtargets/large_q.py`)

Impulse-approximation tail with atomic orbitals, validated on QCDark2. Next steps:
- **semicore levels from our own DFT** (queued, G4b). TB09 and PBE both place semicore d levels about 4 eV too shallow (Ge, Ga, As),
  so we use TB09 plus a calibrated offset;
- **a `large_q` option in the chain's package stage**, so every new package gets the tail automatically (proposed).

## 4. Response stage

- **Tetrahedron integration with a scissor** (proposed). GPAW refuses tetrahedron integration together with a scissor. Shifting the
  conduction-band eigenvalues ourselves before the response would allow broadening-free loss functions, instead of the eta -> 0
  extrapolation.
- **Automatic k-grid convergence of the low-energy loss function** (proposed). The low-mass rates depend on the near-gap region,
  which converges slowly in k.
- **SOC in the response** (proposed, expensive). It is now absorbed in the scissor; for Sb/Bi compounds it also changes band shapes.

## 5. Charge yield

- **Joint calibration on five semiconductors with leave-one-out errors** (queued, Y3): Si, Ge, GaAs, diamond, CdTe. This gives an
  honest error bar on a predicted pair energy.
- **Phonon energy from DFT**: take `hw_ph` from the phonopy runs instead of the spec (proposed).
- **First-principles impact-ionization rates** (proposed, research): from DFT bands and screened Coulomb matrix elements, replacing
  the fitted (r, E_th).

## 6. Cross-checks

- **QCDark2 response for SrCd2Sb2** (queued, G1b). A timing probe comes first (def2-SVP with ECPs that keep Cd 4d and Sb 4d in
  valence; k 2^3; no local fields).
- **Unit tests for the chain** (proposed): the Si smoke spec and an autorelax smoke run in `src/tests`, so code changes are checked
  before long runs.
