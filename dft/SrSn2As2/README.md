# SrSn2As2 — first-principles calculations (Quantum ESPRESSO 7.3.1)

| File | Purpose |
|---|---|
| `qeio.py` | Writes pw.x inputs (structure from COD 1008468 lattice; R-3m primitive cell) |
| `kpaths.py` | seekpath hR1 band path (same as group slides) + fine lines through Γ for v_F fits |
| `pipeline.py` | relax → SCF(+SOC) → bands (SOC / no SOC) → fine lines |
| `dielectric.py` | DFPT ε∞ (ph.x) and independent-particle ε₂(ω) (epsilon.x) runs |
| `pseudo/` | PseudoDojo v0.4 PBE fully-relativistic ONCV norm-conserving UPFs (CC-BY 4.0) |
| `*.in / *.out` | inputs and outputs (wavefunctions in `tmp/` are not stored) |

Re-run: `export QE_BIN=/path/to/qe/bin; python pipeline.py` (≈2–3 h on 4 cores).
Analysis: `notebooks/06–09_SrSn2As2_*.ipynb`.
