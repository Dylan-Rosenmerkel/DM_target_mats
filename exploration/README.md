# Exploration

Open questions found while reading this repository, and what came out of following them. Started 2026-12-22.
Everything here stands beside the existing code: it reads `src/`, `dft/` and `research/`, and changes nothing in them.

| Folder | Question | Answer in one line |
|---|---|---|
| [`dft_studio/`](dft_studio/README.md) | Can DFT be used without first learning three input languages? | A local web page that goes from a material to checked results in GPAW, Quantum ESPRESSO and ABINIT, and on to dark-matter rates |
| [`physics/`](physics/README.md) | Which target is the best that nature allows? | Causality and the electron count cap every electron-scattering rate; today's targets, SrSn₂As₂ included, reach less than 1 % of the cap |
| | Is SrSn₂As₂ inverted? Why does its GW answer keep moving? | The k-point grids jump over the place where the two bands swap. With that repaired the drift stops, and one-shot GW puts the material on the transition: the order stays open |
| | Can a resonant neighbour raise the critical temperature of a superconductor? | Not if it responds causally (our own derivation, not reviewed); the published formula promises hundreds of kelvin |
| | Can spin-orbit gaps come from a cheap calculation? | Yes: with the relativistic correction that GPAW leaves out, the error against Quantum ESPRESSO falls from 71 to 16 meV |
| | Do the thin Ge wells follow a simple rule? | Yes: one square well fitted to four of them gives the fifth, Ge8, to 0.007 eV |
| [`speed/`](speed/README.md) | Can long calculations be made shorter? | Yes: every symmetry of the crystal in GPAW, better steps in relaxations, a coarser grid for forces in semiconductors; most solver settings of Quantum ESPRESSO change little. All measured |

```bash
python -m studio                 # in dft_studio/: opens the page
python -m pytest dft_studio/tests
python physics/sum_rule_bound.py # each script says at its top what it needs and how long it takes
```

What DFT Studio computes: bands, gaps and densities of states; relaxation, elastic constants and stability against other compounds; phonons
and the response to electric fields; optics, TDDFT and GW; topological invariants; magnetic order; electron–phonon coupling, the Eliashberg
function and the critical temperature of superconductors; surfaces, interfaces and defects; dark-matter rates from a Lagrangian. Its README
lists what each of these was checked against, including the cases that came out wrong.

Formatting and checks: `ruff format . && ruff check .` with the settings in `pyproject.toml`; for the JavaScript `npm install`, then
`npm run format && npm run check` with those in `eslint.config.mjs` and `.prettierrc.json`.
