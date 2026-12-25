# The files of a run

Every run is a folder that can be read, moved or repeated without Studio.

| File | Content |
|---|---|
| `job.json` | what was asked: structure, goal, program, settings, cores, and what each step runs |
| `state.json` | status, times, error |
| `run.sh` | the same commands, to run the calculation by hand or on a cluster |
| `calc.py`, `*.in` | the input files |
| `results.json` | everything the charts are made of, described below |
| `grids.json` | density and orbitals on a coarse grid, for the 3D view |
| `loss_q.npz` | loss function at finite momentum (TDDFT only) |
| `planewave.json`, `planewave/` | built-in engine: its results in eV and Å as they come, and the engine itself, so that `python calc.py` works anywhere with numpy and scipy |
| `trajectory.npz` | atoms in motion: `x` and `v` [picture, atom, direction] in Å and Å/ps, `cell`, `numbers`, `dt` (fs between two pictures), `first` (picture where the averages start) |
| `learned_forces.npz`, `learned_forces.py` | the forces learned during that run, and the code that uses them: `Model.load('learned_forces.npz')` |
| `phonopy.yaml`, `phonons.json` | phonon runs; readable by phonopy |
| `structure.cif` | the structure that was calculated |
| `results.tgz` | written by `run.sh`: the outputs, to be opened in Studio on another computer |

Results that were computed elsewhere (`Open results`) become the same kind of folder. Their `job.json` has a part `imported`:
the program and its version, the files that were read, the functional as the file names it, and remarks for the page. What the
files do not say is `null` in `params`.

Units: energies eV, lengths Å, forces eV/Å, momenta Å⁻¹, k-points in fractions of the reciprocal vectors, times s.
Arrays are lists of lists in the order given.

## results.json

Only the parts that belong to the calculation are present.

| Key | Content |
|---|---|
| `energy_eV`, `nelectrons`, `nk_ibz`, `forces` | total energy, valence electrons, k-points used, forces |
| `gap`, `gap_path` | `gap, direct_gap, vbm, cbm, k_vbm, k_cbm, direct, metal, fermi`, from the self-consistent grid and from the band path |
| `zone` | insulators, for the 3D view of the band edges: `grid`, `k` (irreducible), `e[spin][k][band]` from the highest filled state for a few bands on each side of the gap, `first` (number of the first one, from 0), `filled` bands of each spin, `turns` (the symmetries, where the program chose the momenta) |
| `path_vs_scf_eV` | largest difference between the bands on the path and the self-consistent energies at the momenta they share; close to zero when all is well |
| `magnetic_moments`, `total_moment` | with spin: moment on each atom and of the cell, Bohr magnetons |
| `datasets` | GPAW, elements whose PAW dataset was made by the run because the one that comes with GPAW freezes an outer shell: valence electrons in it |
| `bands` | `x` along the path, `ticks` [position, label], `kpts`, `e[spin][k][band]`, `electrons_per_band` |
| `gap.whole_zone` | built-in engine: the gap is the smallest in the whole zone, not only on the grid or the path |
| `metal` | whether the crystal is a metal, for goals that give no gap (volumes, strains, vibrations, hops) |
| `exchange_grid` | hybrids in Quantum ESPRESSO: the momenta at which the exact exchange was sampled |
| `reduced_basis` | built-in engine: `momenta` solved exactly, `functions` made from them, `error_meV` (largest residual error of a band), `mesh` of the density of states and its irreducible `mesh_momenta` |
| `film` | built-in engine, the crystal under strain: `pattern` (the cell becomes cell·(1 + s·pattern)), `s`, and for every `s`: `bands[k][band]` from the top of the filled bands, `gap`, `direct`, `top` (energy of that top), `k_top`, `k_bottom`; `energies` [s, total energy] of the full calculations; `test` {`strain`, `error_meV`, `shift_meV`}: one more full calculation against the interpolated bands |
| `bands_soc`, `gap_path_scalar` | bands with spin-orbit coupling added; the gap without it |
| `gap_scalar` | the gap on the grid without spin-orbit coupling, where `gap` includes it |
| `mass_stencil` | energies around the band edges for the effective-mass tensors |
| `dos` | `e` (zero at the top of the filled bands, or at the Fermi level of a metal), `total[spin]`, `parts` {element and orbital: values}, `how` (`spheres`: charge inside a sphere around each atom, adds up to less than the total; `orbitals`: projection on atomic orbitals), `ref` (the zero on the program's own energy scale) |
| `relax` | `symbols`, `frames` [`cell`, `pos`, `e`, `fmax` (largest force), `pressure_GPa`], `target` (the largest force aimed at), `cell` (whether the cell moved too) |
| `converged` | relaxations: whether the target was reached |
| `basis_stress_GPa` | relaxations with a moving cell in GPAW: the stress added for the finite cutoff (xx yy zz yz xz xy) |
| `eos` | `V, E, V0, E0, B_GPa` |
| `elastic_raw` | `patterns, delta, stress`: the strains applied and the stresses found |
| `optics` | `w`, `eta`, `scissor`, `directions` {x: `eps1, eps2, elf`} |
| `tddft` | `w`, `nbands`, `ecut`, `kernels` {name: {direction: `eps1, eps2, elf, f_sum`}}, `momenta`; from the Bethe-Salpeter equation also `excitons`: `edge` (smallest direct gap on the grid), `layer` (Coulomb interaction cut off), `list` of `E`, `count` (of equal energy), `f` (electrons that take part, for each direction of light), `points` (k-points it is spread over), `valleys`, `k`, `from` and `to` (strongest transition, bands counted from the gap) |
| `plasmon` | `lines`, one for each direction of momentum: `name` (Miller indices), `step` (reciprocal cell vectors to add up), `q` (1/Å, unsorted) and `loss` {kernel: [momentum][energy]}, on the energies `w` of `tddft`. A single layer: loss per layer. What is a plasmon is decided when the page is opened (`studio/plasmons.py`) |
| `casida` | molecules: `E`, oscillator strength `f`, and the orbitals involved |
| `orbital_energies` | molecules: orbital energies from the highest filled one, those that take part in the excitations |
| `loss_line` | Quantum ESPRESSO: `q_invA, w, elf, eps1, eps2` for each momentum |
| `dfpt` | `eps_inf[3][3]`, `born[atom][3][3]`, `born_sum` (before the sum rule is imposed), `qgrid` |
| `wannier` | `functions` [centre, spread], `omega`, `grid_error_meV`, `path_error_meV`, `bands`, `window` |
| `edges` | the usual cuts in short: `plane` (Miller indices), `name` (zigzag, armchair or empty), `rims` (the elements the two sides end in), `gap`, `depth` (Å, to 1/e in the middle of the gap), `in_gap` [lower, upper] energies above the filled states or null, `protected` [lower, upper] true, false or null (not decided), `carries` (e²/h in the middle of the gap), `error_meV` (from leaving out far couplings). The curves of a cut are computed when it is opened and kept in `edge_H_K_L_WHERE.json`. |
| `berry` | curvature of the bands: `grid` of the search, `gap`, `zero` (highest filled state or Fermi level on the scale of the Wannier model), `points` and `edges` [`name`, `k`, `W` (curvature, Å², `top` and `bottom`: of the highest filled and lowest empty band), `s` (spin), `split` (eV), `light` (−1 to 1: preference for one sense of circular light)], `largest`, `path`, `none` (inversion and time reversal together forbid it), `whole` (Wannier functions keep the symmetry), `uneven` (error against the rule for −k), `hall` and `spin_hall` [`E`, `y`, `at` the zero, `error`, `unit`] |
| `hamiltonian` | an own Hamiltonian: `number` of orbitals, `axes` along which it repeats, `spin`, `paired` (electrons and holes), `reversal` (same energies at k and −k for time reversal: true, false or null), `gap`, `invariants` [`name`, `value`, `note`], `couplings` (the strongest energies between orbitals), `zero` (what was subtracted from the energies of the file), `window` (energies around the gap worth a look), `before` (the bands of the run it started from, on the same scale), `levels` (a chain cut off at both ends, or a model that does not repeat) |
| `vary` | the gap while one or two options change: `keys`, `names`, `axes` (the values), and for every point `gap` (eV), `number` and `kind` (`chern`, `z2`, `strong`, `centre`, `ends` or null: what the number is) |
| `own` | what the file of a person returned itself: `numbers` [name, value, unit]; `curves` (`x`, `y` a list or {name: list}, `log`, `logx`, `dots`); `maps` (`x`, `y`, `z[row of y][column of x]`); `structures` (`structure` as in `job.json`); `tables` (`columns`, `rows`); `notes`. Large parts lie in files next to it, and only their descriptions here: `volumes` (`own_volume1.npz`: `values` [nx, ny, nz], and `cell` and `origin` if it is not the crystal's) and `movies` (`own_movie1.npz`: `x` [frame, atom, 3] in A, `cell`, `symbols`). The folder `earlier/` holds the finished run that it started from |
| `ribbon` | `reference`: `layer` and `H2` (total energies, eV) and `gap` of the endless layer; `runs`, one for each arrangement of the edge moments: `order` (opposite, parallel, none, spins), `energy`, `gap`, `moments`, or `failed`; `lowest`; `rims` (atoms of the lower and the upper edge); `bands`: `x` (1/Å), `e`, `low`, `high` [spin][momentum][band] (energy, and the share of the state in the outer fifth on either side), `first` (number of the first band listed), `fermi`. Size, edge and hydrogen are in `job.json` under `extra.info`. |
| `gw` | `points` [k, and for each band: `dft`, `gw` (energies), `Z`, `exx`, `sigma`, `vxc`], `bands` (first and last), `bad` (states whose Z lies outside 0.4 to 1.05: not used), settings. `gap` and `gap_path` hold the corrected gap |
| `gap_dft`, `gap_path_dft`, `gap_path_dft_scalar`, `bands_dft` | GW runs: the same quantities before the correction, the third one without spin-orbit coupling |
| `topology` | `nu` (four invariants, one for a layer), `points` [k, `odd`: filled pairs of odd parity, `levels`: energy and parity around the gap], `planes` [Wannier centres against momentum, `odd`], `layer` |
| `coupling` | electron–phonon: `width_eV` (ten widths of the Fermi surface) and for each `dos` (states per eV and spin), `direct` (coupling and mean energy, summed over the computed momenta), `spectra` (`w` in meV, `a2f`); `modes` [q, weight, energies, coupling of each mode at each width]; `qgrid`, `fine`, `pressure_GPa`; `phase`: factors that correct the number of electron pairs (`point`, `cell`: [q][width]) the `dos` summed with straight and with curved interpolation between the momenta (`dense`: the value shown) |
| `fermi` | metals: `grid`, `k` (irreducible), `e[spin][k][band]` in eV from the Fermi level for the bands within 0.4 eV of it, `first` (number of the first one, from 0), `electrons_per_band`, `electrons` of the cell. The surface itself is computed when it is asked for: `GET /api/fermi?id=…`, or `/api/bxsf?id=…` for XCrySDen and FermiSurfer |
| `md` | atoms in motion: `step_fs`, `steps`, `settle` (steps of warm-up), `done`, `temperature`, `thermostat`, `repeat`, `atoms`, `series` [time in ps, temperature, potential and total energy from the start], `learned`, `target`, `calls` (of DFT), `references`, `log` [step, novelty, error and size of the forces when DFT was asked], `confirmed` [time in ps, error of the energy per atom, error of the forces, their size] |
| `phonons_ready`, `supercell`, `phonons_from` | phonopy.yaml holds force constants from this supercell; `phonons_from: learned` when they come from the learned forces of a motion run and not from DFT |
| `heat` | the crystal at several sizes: `sizes` (edges, times the starting cell), `energies` (eV per cell), `cells`, `rested` (whether the atoms came to rest), `best` (size of the lowest energy), `states` (metals: `e`, energies from the Fermi level, and `states` per eV and cell, for each size), `shaken` (sizes with vibrations) and `files` (their force constants, readable by phonopy), `along` (1 for edges along which it repeats), `supercell`, `displacements` |
| `conduct` | heat conduction: `displacements`, `shaken` (repeats of the cell with all atoms displaced), `snapshots` (how many of them are done), `rested`; from conduct.json: `reach` (Å), `fit` (rms force in eV/Å: all, after the springs, after the forces between three atoms), `halves` (xx, yy, zz at 300 K from each half of the snapshots, coarse mesh), `T`, `meshes`, `simple` and `kappa` [mesh][temperature][xx, yy, zz, yz, xz, xy] in W/(m K), `ratio` of exact and simple solution on the coarse meshes, `modes` on the last mesh (`e_meV`, `time_ps` at 300 K, `cold_ps` at 0 K, `path_nm`, `share` along x, y, z, `weight`), `slowest_meV`, `lost` when the crystal falls out of its shape. The forces are in shaken.npz |
| `magnetic` | `runs` [name, cell and atoms, `start` (moments at the start), `moments`, `total`, `energy` or `failed`, `kpts`, `gap`]: every arrangement and, in the same cell, the ferromagnet; `axis` [direction in words, unit vector, energy with spin-orbit coupling] |
| `stability` | `phases` [`name`, `formula`, `role` (material, element, competitor), `symbols`, `energy` of the cell, `fmax`, `volume`, `kpts`, `moment`, `gas`, `failed`], `left`: names of the competitors that were too large or too many. Formation energies and the hull are computed from these when the page is opened (`studio/stability.py`) |
| `converge` | `ecut` and `kpts` series: setting, energy, gap, time |
| `barrier` | a hop: `s` (Å along the way), `E` (from the start), `slope` (eV/Å along the way) and `positions[picture][atom]` of each picture, `residual` (largest force left on the chain), `climbed` (number of the picture that sits on the pass, or null), `movers` (atoms that move most), `vibrations` {`start`, `pass`: frequencies of the moving atoms in THz, negative for an unstable one}, `dense` (change of the `pass` and of the `end` on the denser grid `kpts`) |
| `settled`, `ends_moving` | a hop: the chain reached its target; one of the two ends did not come to rest |
| `transport` | `parts`, one for the valence and one for the conduction band (metals: one): spectrum from `start` (eV from the edge) in steps of `step` (eV), `dos` (states per hartree) and `v2` (density of states times velocities, xx yy zz yz xz xy, atomic units); `valence`, `conduction` [`energy`, `k`, `valleys`, `masses`], `volume` (bohr³), `mesh`, `points` (momenta used), `bands` in the basis, `miss` and `fitted` (eV, largest errors in two tests against known energies) |
| `migdal` | `w`, and for each element `S(w)` of the exact matrix elements and `usual`, the formula that adds up the loss function, atomic units; `charge` (outer electrons, for `usual`), `active` (electrons of the atom that respond), `screen` (1/Å, plane waves that screen the ion), `scissor`, `momenta`, `bands` |
| `stm`, `pictures` | tunnelling microscope: `levels` (energies between which no state counts), `reach` (energy up to which all states were computed), `states`; for every voltage in `shots`: `relief` (Å), `decay` (factor by which the current falls for each Å), `bright` (atom under the brightest spot). The pictures themselves are in `stm.npz` |
| `faces` | crystal shape, one entry for each face: `hkl`, `area` (Å²), `cells` (how many cells of the reference crystal the slab holds), `bulk_energy`, `energy`, `unrelaxed` (energies), `takes` (eV to bring an electron out), `sides` (the same for both sides), `fmax`, or `failed` |
| `adsorb` | a guest on a surface: `free`, `half` (energies of the free guest and of two of its atoms as a gas), `clean` and `places` [`energy`, `gap`, `takes` (eV to bring an electron out), `moment`, `fmax`, `positions`, or `failed`], in the order of the job |
| `relaxed`, `fmax` | whether the atoms came to rest, and the largest force left |
| `window` | Wannier functions: the energies between which the bands had to be reproduced; the same as `wannier.window`, written before the functions are made |
| `symbols`, `positions`, `cell` | the atoms as they ended, where they moved |
| `no_charges` | GPAW's older code keeps the density in another form, so there are no charges on atoms |
| `bulk`, `bulk_a`, `bulk_b`, `profile` | surfaces and interfaces: reference crystals and the averaged potential |
| `host`, `charges`, `mu`, `nshell` | defects: host crystal, energy of each charge state, chemical potentials |
| `phonon_forces`, `supercell` | how many displacements were done |
| `warnings`, `wall_s`, `finished` | messages of the program, time, and whether it got to the end |

The property tables shown on the page (CSV download, or `GET /api/csv?id=…&table=…`) are made from these by
`analysis.tables`.
