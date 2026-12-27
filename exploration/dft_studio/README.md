# DFT Studio

A local web page for running density functional theory without writing input files, and for seeing exactly what was
written if you want to. Pick a material, pick a question, read the suggested settings and why they were chosen, press
start, watch it run, and get charts, a table of numbers and a list of reasons to trust them or not.

It runs on your own computer. Nothing is sent anywhere, except when you search the online databases.

## As an app

`app/` makes a download out of all this for Mac, Windows and Linux, with its own Python and the DFT programs, so that nothing has to be
installed first: see [app/README.md](app/README.md).

## Start

```bash
cd exploration/dft_studio
python -m studio                 # opens http://127.0.0.1:8765
python -m studio --port 9000 --no-browser
```

On a remote machine, forward the port: `ssh -L 8765:127.0.0.1:8765 you@machine`.

**Needed for the page itself**: Python ≥ 3.10 with `numpy scipy ase spglib` (NumPy 2 or newer). Browsing materials, building surfaces and
interfaces, the toolbox, the Rate Lab and the finished example runs work with only that.

**Needed to run calculations**: nothing more for simple crystals: the built-in engine (`studio/planewave`) is part of Studio and needs only a
pseudopotential file per element, which **Settings** fetches. Its functionals beyond LDA, PBE, PBEsol, revPBE and RPBE come from the libraries
`libxc`, `libvdwxc` and `dftd3`, which GPAW brings along. For everything else at least one program. One conda environment holds everything:

```bash
conda create -n studio -c conda-forge python=3.12 numpy scipy ase spglib phonopy phono3py h5py gpaw qe wannier90 dftd3-python
conda create -n abinit -c conda-forge abinit        # its own environment: it needs other library versions
```

The project's own Quantum ESPRESSO build (`bash scripts/install.sh dft`, then `source scripts/env.sh`) is found through
`$QE_BIN`. Studio looks for programs next to its own Python, on the `PATH` and in the folders given on the **Settings**
page, which also shows what it found. Quantum ESPRESSO and ABINIT need pseudopotential files: **Settings** fetches the PseudoDojo set
(72 elements, with and without spin–orbit coupling) with one click, the folders `dft/*/pseudo` of this repository are used, and you can
add your own. GPAW brings its own data sets.

Results that already exist, from a cluster or a colleague, open in the same pages: **Open results** on the Runs page, or

```bash
python -m studio open results.tgz                    # a run whose bundle was computed on a cluster
python -m studio open scf/vasprun.xml bands/vasprun.xml
python -m studio open ~/old_project/silicon --name "Silicon, 2019"
```

Runs are kept in `$DFT_STUDIO_DIR`, or `$DMT_WORK/dft_studio` when that is not set. *Back up everything* in the settings puts them, with everything else you made, into
one file that any other installation can read. **Export**, on the page of every run, gives all its tables as CSV, the crystal as CIF, POSCAR or XYZ, and the whole
run with inputs and outputs; it also shows the folder of the run and opens it. Every chart and map has buttons of its own for CSV, SVG and PNG.

## What it does

| Page | Content |
|---|---|
| **Materials** | 615 crystals, layered materials, molecules, organic crystals, zeolites and MOFs, and 244 further structure types, each entry a structure of its own (a test compares them all), with a 3D viewer, X-ray pattern, Brillouin zone, pores and voids; edit any structure; add your own (CIF, POSCAR, XSF, XYZ, PDB, pw.x input), or only a formula: Studio proposes structures, relaxes them and ranks them by energy; search 14 online databases; the page of a material is a data sheet: every property your finished runs found, with its method and the measured value, and the curves of all methods over each other |
| **New calculation** | three steps: material, question, settings. The settings are filled in, each with the reason it was suggested, and time and **Start** are always in view; 34 kinds of calculation or whole sets, for one material or many at once; time and memory estimates, warnings before you start, the input files (editable) |
| **Gallery** | finished results, one for each kind of question, with their pictures |
| **Tools** | leads to the pages below, up to *Add your own* |
| **Interfaces** | lattice-matched junctions of two crystals, surfaces with hydrogen caps, band alignment, an atom or a molecule on a surface, ribbons, quantum dots alone and in films |
| **Defects and doping** | substitutions, vacancies and interstitials in supercells; carriers against temperature |
| **Runs** | one table of all calculations with their answers; the page of a run with a list of its contents; live progress, checks that say whether to trust the result, with a button that repeats the run with the remedy, self-consistency charts, error messages in plain words; results as charts and maps (each saves its numbers and a picture), tables, CSV, CIF or one zip file; several runs laid over each other, with their gaps against the measured one; opens results computed elsewhere; stars and notes; a report page to print, with a methods paragraph and references |
| **Rate Lab** | from an interaction Lagrangian to event rates and projected sensitivity |
| **Neutrons** | from a finished run of phonons, DFPT, atoms in motion or magnetic order: what a spectrometer records of a single crystal along any path and of a powder, lattice waves and spin waves with their true intensities, and diffraction with nuclear and magnetic peaks; energy of the neutrons, detector angles, energy width, isotopes, domains; measured data drawn on top; the magnetic peaks that tell the computed arrangements apart |
| **Can it be made?** | from a finished run on stability, for a crystal that nobody has made as well: whether something else is lower, up to which temperature and under which gas pressure it holds, reactions from starting materials and what a powder turns into on the way, the range of chemical potentials, the first small crystals, plates to grow it on; says which questions are still open and starts the run that answers them |
| **Add your own** | functionals (another share of exact exchange, a weighted sum of library parts, or exchange typed as a formula), dark-matter interactions typed as a potential V(q), Hamiltonians on a lattice of their own or on the bands of a finished run, with sliders, and calculations as one small Python file: with new DFT, on the results of a finished run, or around any other program, returning numbers, curves, maps, volumes, structures and films; nine come ready to use and to change; each is a file in `own/` in the data folder |
| **Methods** | all functionals, programs and how they were tested |
| **Toolbox** | units, carriers and Fermi level, junctions, solar-cell limit, empirical bands, excitons and dopants (crystal or single layer) |
| **Speed** | what makes a run slow and what helps, measured |
| **Guide** | DFT from the beginning, one topic per page |
| **Help on this page** (or the key ?) | on every page: what one can do there, what comes next, and the article of the guide about it |
| **Find** (Ctrl or Cmd K) | materials, runs, calculations, guide pages and tools from one box |

Calculations: ground state and gap, relaxation (atoms or cell), band structure with orbital character and effective
masses, bonds and charges (where electrons went, Bader and Hirshfeld charges, moments of the atoms, electron localisation), convergence test, density of states, equation of state, optical and loss functions, phonons, elastic constants,
density-functional perturbation theory (dielectric constant, Born charges, infrared strengths, phonons at any
momentum), time-dependent DFT (RPA, ALDA, long-range and bootstrap kernels, Bethe–Salpeter with a list of excitons and a cut-off for single layers, Casida for molecules, the
loss function at finite momentum), plasmons (which peak is one, how its energy grows with momentum, where it breaks up, surfaces, small spheres and
layers), G0W0 quasiparticle gaps, Z2 topological invariants, electron–phonon coupling with the
Eliashberg function and the superconducting critical temperature, magnetic order (which arrangement of the moments is lowest, exchange
constants, ordering temperature, spin waves, preferred axis), stability (formation energy, convex hull, and what the material could fall
apart into), transport (masses, conductivity, mobility, Seebeck coefficient), hops and barriers of atoms, molecular dynamics with forces learned
on the way, the Migdal effect, Wannier functions, states of edges and surfaces for any cut (their bands, reach, conductance, and whether they are
protected), which way the bands turn electrons and where their spins point (Berry curvature, splitting by spin, Rashba strength, light that turns,
spin Hall conductivity), ribbons of single layers (energy of an edge, its hydrogen, its magnetic order, the gap), quantum dots and films of them (how far the size opens the gap, states on the surface,
absorption, coupling between neighbours), band edges of surfaces against vacuum, the
energies of the faces of a crystal and the shape it grows into, pictures of a tunnelling microscope, atoms and molecules on surfaces (where they land,
how firmly they hold, how long they stay), interfaces and defects. Metals also get their
Fermi surface in 3D, with the speed of the electrons on it and the plasma frequency. Every crystal shows its bands as a landscape over a plane of
momenta and the valleys of its electrons and holes; elastic constants become bodies of stiffness and sound speed by direction; densities can be cut.
Spin–orbit coupling: without, with, or both side by side.

| | GPAW | Quantum ESPRESSO | Built-in engine | ABINIT | VASP |
|---|---|---|---|---|---|
| Runs from Studio | yes | yes | yes | yes | writes the inputs, reads the results |
| Functionals (44 ready-made) | 35, and your own combinations of parts from libxc (`data/libxc_tests.json`) | 35; three of them, and libxc, only if compiled with it | 37, and combinations of parts from libxc | 7 | 38 in the inputs |

## How it is built

Standard library web server, plain JavaScript without a build step, one folder of text files per run.

```
studio/
  server.py       web server and JSON interface; only answers this computer, and only to its own page
  workflow.py     request -> checked job; recipes of several steps; time estimates; results
  runner.py       queue, start, stop, restart; survives a restart of the server
  track.py        reads running outputs: iterations, progress, remaining time, errors explained
  importer.py     results computed elsewhere -> runs    readers.py   outputs of other calculations
  archive.py      one file with all of a person's work  rate_book.py the kept results of the Rate Lab
  advisor.py      suggested settings with a reason for each, and warnings
  methods.py      functionals, programs, goals and the text about them
  support.py      which functional works for which question with which program, and why not
  own.py          what people add themselves: own_functionals.py, interactions.py, own_calculations.py, own_hamiltonians.py; formula.py reads typed formulas
  own_tools.py    what a person's calculation imports: the results of a finished run, other programs, the check of what it returns    calculations/   the ready ones
  hamiltonian.py  what a person's Hamiltonian file imports: orbitals, terms, bands, topological numbers    hamiltonians/   the gallery
  library.py      built-in materials          providers.py   online databases (OPTIMADE)
  structures.py   cells, surfaces, interfaces tools.py       toolbox
  analysis.py     charts, tables, trust       response.py    the same for TDDFT, DFPT and Wannier functions
  manybody.py     the same for GW and topology
  charges.py      charges of atoms and kinds of bonds from the density
  fermi_surface.py  the surface, its sheets and the integrals over it   valleys.py    bands in 3D: landscapes and surfaces of one energy
  stiffness.py    stiffness and sound in every direction
  neutrons.py     scattering lengths and magnetic form factors (data/neutrons.json, from data/make_neutrons.py), S(Q, E) of vibrations and spin waves, diffraction
  magnetism.py    arrangements of moments, exchange, ordering temperature, spin waves; magnetic_order.py shows them
  stability.py    formation energies, the convex hull, reactions
  synthesis.py    the same with heat and gases (data/thermo.json, from data/make_thermo.py), reactions between powders, first small crystals, plates to grow on
  heat.py         the size of a crystal at every temperature, its heat capacity, free energy and stiffness; engines/gpaw_heat.py computes what it needs
  conduct.py      how well vibrations carry heat, in large crystals and small grains, and how long they live; engines/gpaw_conduct.py computes the
                  forces, engines/heat_flow.py the collisions (needs phono3py)
  phase_space.py  corrects the electron-phonon coupling for the width of the Fermi surface
  summaries.py    remembers the one number of every finished run, so that lists open at once
  report.py       printable report, methods text, references
  eliashberg.py   superconductivity from an Eliashberg function; superconductivity.py shows it
  propose.py      structures for a formula    pseudofiles.py the PseudoDojo set
  dm.py           event rates
  planewave/      the built-in engine: ground state, forces, and bands at any momentum or strain from a reduced basis
  excitons.py     electron-hole pairs from a run or from masses        transport.py    carriers, conductivity, masses
  plasmons.py     collective swings of the electrons, from any loss function
  facets.py       energies of faces, the shape of the crystal           stm.py         pictures of a tunnelling microscope
  adsorption.py   places on a surface, guests, how firmly they hold     symmetries.py   the one door to spglib
  edges.py        states of edges and surfaces from a Wannier model    ribbons.py     strips cut out of a layer
  dots.py         quantum dots: shape, surface, film                    dot_levels.py  what their levels and bands say
  dot_response.py what dark matter does to a dot, for the Rate Lab
  curvature.py    Berry curvature, spin and Hall conductivity of a Wannier model; berry.py: the page made of them
  barrier.py      hops of atoms and their rates                        dynamics.py     swing, diffusion and vibrations of moving atoms
  cluster.py      runs on a cluster over ssh
  squeeze.py      what its bands of the squeezed crystal say in numbers
  engines/        one file per program: job -> input files, and output -> results.json; learned.py: forces learned from DFT during a run;
                  learned_search.py: relaxations and barriers with them
  static/         the page
  app.py          what is different inside the app
app/              the app: one file with all programs for each kind of computer; build.py makes it
data/             material and functional tables, with the scripts that made them
examples/         finished runs that open without any DFT program
tests/            python -m pytest tests (test_real_runs.py runs GPAW; home.cjs, open.cjs and pages.cjs drive a browser);
                  python tests/speed.py compares speed and energies with stored ones
docs/results_format.md   what is in results.json
```

Functionals, interactions, Hamiltonians and calculations can be added on the page "Add your own", without a change here. For everybody, a functional is one
entry in `data/make_methods.py` and an interaction one entry in `dm.MODELS`.

To add a program, write `engines/<name>.py` with `build(job)` returning the files and commands, describe it in
`methods.ENGINES`, and make it write `results.json` in the format of `docs/results_format.md`. Everything after that
(charts, trust checks, export) works by itself.

## How far to trust it

What was checked, and against what:

- 42 of the 44 ready-made functionals were run on silicon in the programs that offer them, except in VASP and where Quantum ESPRESSO would need libxc
  (`data/functional_tests.json`); combinations that fail are marked and explained on the Methods page. The two with a
  Hubbard U were run on copper chloride, because silicon has no such electrons.
- Every part that can be chosen from libxc was run once on silicon with GPAW (`data/libxc_tests.json`). That shows it runs
  and converges. It does not show that it is accurate, or that every combination makes sense.
- The built-in engine against pw.x 7.6 with the same files and settings: total energies of Si, GaAs, NaCl, MgO, Al, Cu and GaN agree within
  0.001 meV per cell, filled bands within 0.005 meV, forces within 3e-5 eV/Å. Its bands between the exactly solved momenta were checked against
  direct solutions: 0.1 to 0.6 meV (1.2 meV for the 2p levels of Na).
- The same with spin-orbit coupling and fully relativistic files: Si, GaAs, InP, PbTe, Bi₂Te₃ and Sn agree within 0.002 meV per atom, bands within
  0.07 meV. Functionals, silicon: PBE and WC through libxc within 0.02 meV per atom, PW91 and BLYP 0.0001, TPSS 0.02, M06-L 0.12, vdW-DF2,
  vdW-DF-cx and optB88-vdW 0.15, rev-vdW-DF2 0.5; the D3 terms agree to six digits. BEEF-vdW differs by 3 meV per atom, and we do not know why.
- Optical properties of the built-in engine (`planewave/dielectric.py`): the static constant in the random-phase approximation agrees with ph.x 7.6
  within 0.02 % (Si), 0.15 % (AlP), 0.07 % (h-BN), 0.3 % (SiC) and 1.1 % (AlAs) with the same files, cutoffs and momenta. For AlAs the energies and
  all 837 squared matrix elements of the light operator at a momentum without symmetry agree with those of bands.x to 3e-7 atomic units, and in AlP a sum over
  all plane-wave states gives the same constant as the reduced basis, so the rest arises in ph.x's iterative solution; we do not know why. ph.x's
  constants without local fields are not converged in version 7.6 with `lnoloc` and were not used. Aluminium: plasma energy 12.5 eV and loss peak 15.3 eV (GPAW: 12.5 and 15.1).
- Its loss function at finite momentum (`planewave/momenta.py`) against GPAW on the same momenta: the integral of the loss function over the energy,
  divided by the energy, agrees in silicon within 0.1 % up to 4 per Å in the RPA and within 3 % in the ALDA, in zinc sulphide, whose 3d shell takes part,
  within 1.6 %, and in aluminium within 1 % up to 3.5 per Å, with the plasmon at 0.3 per Å at 15.9 eV (GPAW 15.8). Beyond 4 per Å the smooth waves of the
  pseudopotentials make it too large: in silicon by 3 % at 4 to 5 per Å, 11 % at 5 to 6 and 30 % at 6 to 7.
- Atoms that move (`planewave/history.py`): the next cycle starts from a prediction out of the last eight arrangements. Along the same path at 600 K,
  against forces converged to 1e-10 eV per atom, 8 atoms of silicon take 1.30 s per step instead of 3.22 s (error of the forces 0.038 instead of
  0.041 meV/Å), and 8 atoms of MgO 1.52 s instead of 4.43 s (0.20 instead of 0.74 meV/Å), on one core.
- Barriers, motion, thermal expansion and heat conduction with the built-in engine (`planewave/atoms.py`, a calculator of ASE; `engines/builtin_moves.py`) follow the
  recipes of the GPAW runs. Aluminium, built-in engine / GPAW: hop into a vacancy 0.573 / 0.583 eV, lattice constant at 300 K 4.054 / 4.050 Å, expansion
  21.8 / 21.5 ppm/K, bulk modulus 74.7 / 75.2 GPa, heat capacity 24.10 / 24.09 J/(K mol), longitudinal sound along an edge 5383 / 5732 m/s.
- Large cells and molecules (`planewave/team.py`, `planewave/projectors.py`): a cell with one or two momenta divides the work on each of them among the
  processors, and projectors that find no room in memory are made when they are needed. Ground state and forces at zero momentum against pw.x with
  the same files and cutoffs, in seconds: 64 atoms of silicon 37 / 41 on one core and 16 / 13 on four, 54 atoms of MgO 71 / 71 and 30 / 26, benzene
  18 / 19 and 11 / 8, 128 atoms of silicon 100 / 102 on four. The total energies agree to 0.001 to 0.010 meV per atom.
- Small crystals (`planewave/helpers.py`): the momenta are divided among processes of their own, since threads of one Python program would wait for each
  other. Ground state and forces against pw.x (one pool per process) with the same files, cutoffs, momenta and accuracy, in seconds on four cores, the start of the programs included:
  silicon 1.8 / 3.9, GaAs 7.2 / 9.6, Al 2.3 / 2.8, MgO 1.8 / 4.3, GaN 11.1 / 12.7, 16 atoms of AlAs 71 / 139. The total energies agree to 0.001 meV per
  atom. Four cores do the work of one 2.5 to 3.4 times faster (energies of MgO against the volume 17.5 -> 7.0 s, relaxation of GaN 35 -> 11 s).
- rVV10 has its own implementation (`planewave/distant.py`), with the kernel in closed form instead of a table. It differs from pw.x by 0.25 meV per atom
  in silicon and 0.17 in GaAs, bands by 0.2 meV. In silicon 0.17 meV of that come from the 20 values of q between which pw.x interpolates and 0.09 from its
  table, which ends at 100 bohr: with the same choices the two agree within 0.02 meV. The partners PBE+rVV10L, SCAN+rVV10 and r2SCAN+rVV10 use the constants
  of their papers; pw.x cannot run them as distributed here, so they are checked part by part.
- Its Hubbard U (on orthogonal atomic orbitals, `planewave/hubbard.py`) against pw.x with U = 4 eV on the 3d shell: GaAs, Cu and rutile TiO₂ agree
  within 0.0002 meV per atom, bands within 0.06 meV, stress within 0.0006 GPa; TiO₂ with a displaced atom has the same forces to 3e-5 eV/Å, with spin-orbit
  coupling to 1e-6. ZnO with U = 8 eV: energy within 0.0002 meV per atom, stress
  within 0.001 GPa. The orbitals of free atoms do not become smooth functions of the momentum in the reduced basis, so their plane waves with small G are
  summed exactly at every momentum: bands within 0.3 meV of direct solutions.
- 35 parts of libxc, SCAN among them, change so quickly from point to point that the grid of the density is too coarse for them: 1.8 meV per atom in h-BN
  with SCAN, and the error jumps when the layers move (PBE 0.001, r2SCAN 0.04). All 191 meta-GGA parts and 56 meta-GGA hybrids of libxc 7 were tried; those
  that are off by more than 0.15 meV are summed on a grid with twice the points along each direction, which leaves 0.03 meV for SCAN. That moved the layer distance of h-BN with SCAN+rVV10 from
  6.59 to 6.53 Å and that of graphite only from 6.640 to 6.635 (published: 6.48 and 6.54).
- Its stress against differences of its own energies, all six components in a crystal without symmetry, for PBE, TPSS, vdW-DF2, D3, a metal and
  spin-orbit coupling: within 0.0005 GPa. Against pw.x: AlP within 0.0004 GPa, BeO 0.0015 (at 45 Hartree). Relaxed cells: silicon 5.4688 Å in both,
  rutile TiO₂ 4.638 and 2.963 Å against 4.637 and 2.963. Silicon, bulk modulus 97.04 GPa against 97.06, shear 63.5 against 63.7, highest vibration
  63.899 meV in both; MgO 70.304 against 70.298 meV. The small differences for MgO come from pw.x's higher cutoff for the density: with the same one,
  the forces agree in all six printed digits.
- Its functionals against GPAW, change of the gap from PBE for Si, C, GaAs, MgO and LiF on 2 × 2 × 2 momenta: gradient functionals within 0.09 eV,
  van der Waals functionals within 0.1 (GaAs 0.17), meta-GGAs within 0.25. The last number is the price of pseudopotentials made with PBE: it changes
  with the treatment of their inner electrons. Lattice constants of Si, C and MgO with r2SCAN and of Si and C with TPSS agree within 0.2 %. TB09 is
  left out of the engine, because its potential needs the density close to the nuclei: gaps came out 0.3 eV (GaAs) to 1.9 eV (LiF) too large.
- Its hybrids against pw.x with the same files and plain sums over the momenta: PBE0 0.0004 meV per atom and bands within 0.07 meV for silicon, Hartree-Fock
  0.0007 and 0.06, B3LYP (`b3lyp-v1r` there) 0.0006 and 0.10; MgO with Hartree-Fock 4.9 meV per atom, because the products of states are cut at twice the
  cutoff. HSE06 of GaAs: gap 1.7555 eV in both on 2 × 2 × 2 momenta, bands within 0.23 meV. The energies of HSE06 differ, because the programs define it
  differently and pw.x leaves the short-range part out wherever the density has no slope: one point at the gallium atom is worth 0.34 eV. With spin-orbit
  coupling the exchange of AlP is right to 0.005 meV. Against GPAW, HSE06 on 4 × 4 × 4 momenta: gaps 1.325 / 1.312 eV (Si), 5.70 / 5.75 (C), 6.49 / 6.55 (MgO)
  and 1.17 / 1.35 (GaAs).
- What makes its hybrids fast: pairs of momenta that symmetry maps onto each other are done once (92 of 512 for silicon on 4 × 4 × 4 momenta), and for
  bands at any momentum the products of states are interpolated from their values at 500 to 1,300 points (Lu and Ying 2015). Every run measures what
  that costs: the exchange of the filled states is known exactly on the grid, and the interpolation misses it by 0.1 to 0.4 meV. Bands with a density
  of states on one core: silicon with PBE0 (4 × 4 × 4) 71 s, MgO with HSE06 (3 × 3 × 3) 50 s, graphite with PBE0 (4 × 4 × 2) 203 s; gallium arsenide
  with HSE06 (4 × 4 × 4) on three cores 269 s.
- pw.x 7.6 returns wrong energies with TPSS when it uses the symmetry of the crystal: 100 meV per atom too high for silicon, 112 for SiC and 177
  for MgO, on 3 × 3 × 3 momenta. Studio switches the symmetry off for every functional of the kinetic energy (`docs/audit.md`).
- Its speed on one core (Xeon, 2.1 GHz), processor time of the ground state against pw.x: Si 5.9 / 5.6 s, MgO 2.2 / 1.9, NaCl 3.2 / 2.7,
  Al 4.7 / 3.4, Cu 8.9 / 7.9, GaAs 17.5 / 8.7, GaN 28.7 / 26.3. With bands on a path and on a mesh of 1,000 to 2,300 momenta: Si 14 s, GaAs 39 s,
  MgO 13 s, Al 12 s, where pw.x would need 510, 640, 255 and 215 s (its ground state plus the time of 100 momenta, scaled).
- Learned forces in searches: the barrier of an aluminium vacancy (GPAW, 31 atoms) came out at 0.678 eV from 16 calculations of the forces, and at
  0.680 eV from 48 with DFT at every step. With fast models in the place of DFT, relaxations of crystals ended at the same energies with a half to a quarter of the
  calculations. The ends and the pass always rest on forces of DFT.
- Silicon in three programs: gaps 0.688 (GPAW), 0.682 (Quantum ESPRESSO), 0.683 eV (ABINIT) with the same functional.
- Outputs of Quantum ESPRESSO opened from elsewhere: the 30 pw.x outputs of this project and all runs made by Studio give the energies,
  forces and band energies that ASE and Studio's own collector find.
- Topological class with PBE: Si, GaAs and CdTe ordinary; α-Sn, HgTe (strained) and Bi₂Se₃ strong; Sb 1;(111); a stanene layer
  topological by both routes. All as in the literature. Rhombohedral Sb₂Se₃ comes out topological; published calculations disagree
  about it, because it sits at the transition.
- Structures from a formula: with each of 304 known compounds hidden in turn (those whose structure type another compound on the shelf
  has too), the true type came first for 84 % and among the first three for 96 % (`data/check_propose.py`).
- Relaxed cells at quick accuracy (GPAW, 450 eV, PBE+D3): cubic BN 3.608 Å (measured 3.615), hexagonal BN 2.507 and 6.658 Å (2.504 and 6.661).
  At this cutoff the program's own stress is wrong by 30 to 50 GPa; Studio measures the missing part once, as a full tensor, and adds it.
- Suggested cutoffs for Quantum ESPRESSO and ABINIT follow the hardest element (`data/cutoffs.json`). Predicted and computed error of copper:
  0.1 and 0.09 eV at 76 Ry, 0.01 and 0.006 eV at 84 Ry.
- Formation energies at quick accuracy, with PBE, against measured ones: MgO, CaO, LiF, NaCl, ZnS, SiC, GaAs and InSb all come out too weakly
  bound, by 0.07 to 0.28 eV per atom (oxides by 0.4, and by 0.03 to 0.12 with the usual correction for O₂). That is the known error of the functional:
  for SiC a cutoff of 500 or 700 instead of 350 eV changes the result by 0.01 eV.
- Superconductivity (coarse settings): aluminium λ = 0.39 ± 0.03 and 1.2 ± 0.5 K (measured 1.2 K). MgB₂ λ = 0.62 ± 0.09 and 19 ± 8 K (measured 39 K): Studio averages over
  the Fermi surface, and MgB₂ is the textbook case where that fails, because two of its sheets couple far more strongly than the others. Lead: λ = 1.68 ± 0.24
  and 7.1 ± 1 K with spin–orbit coupling, 0.97 ± 0.11 and 4.3 ± 0.8 K without (measured 1.55 and 7.2 K). Well below the lowest computed vibration the
  spectrum is capped with the ω² law of sound waves; without that the interpolation adds 0.2 to λ of lead.
- Magnetic order (coarse settings, GPAW): the known order came out lowest for all six compounds tried, Fe, MnO, MnF₂, KMnF₃, MnTe and EuO. The range given
  for the ordering temperature contains the measured one for MnO (82–190 K, measured 118 K) and MnTe (210–570 K, 307 K). It is too high for Fe (1140–1610 K,
  measured 1043 K), KMnF₃ (100–150 K, 88 K), MnF₂ (75–100 K, 67 K) and EuO (130–160 K, measured 69 K, with a gap that is far too small). MnF₂ spin waves: gap 1.3 meV and top 8.2 meV (measured 1.1 and 6.3 to 7).
- Fermi surfaces: free electrons to 1 %; strontium in GPAW and Quantum ESPRESSO to 5 %; plasma frequencies Al 12.2, Cu 9.1 and MgB₂ 7.2 eV
  (published calculations 11.8 to 12.5, 8.8 and about 7 eV).
- The Eliashberg solver reproduces the exact strong-coupling limit to 0.5 % and the Allen–Dynes formula to 6 %.
- Event rates agree with `src/dmtargets/rates.py` to better than 0.5 %; X-ray patterns with pymatgen to 6·10⁻⁴; sum
  rules, detailed balance and the Lyddane–Sachs–Teller relation are part of the tests.

What was not:

- The online databases could not be reached from the machine where this was written. The search was tested against a
  stand-in server that speaks the same protocol. If a database has moved or answers differently, its result shows the
  error and the others are not affected.
- VASP was never run here: no license. Its inputs are therefore untested. The reader for `vasprun.xml` was tested on files
  written by VASP 4.6 to 6.6 (energies, forces, structures and band energies identical to what ASE reads); the parts for
  densities of states and dielectric functions only on files made for the test.
- Time estimates come from runs on one four-core machine and are within a factor of 2.5 for most of them. Tell Studio
  the real speed of yours by running `python ../speed/calibrate.py --write` after some runs.
- The unfinished edges of the physics are listed in `../physics/README.md` and `../speed/README.md`.
