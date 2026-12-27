# How the code is organised

For people who want to change Studio or find a formula in it. What can be added without touching the code (functionals, interactions, Hamiltonians,
calculations) is described on the page "Add your own".

## The way of a run

1. The page asks for suggestions: `suggest.advise(crystal, question, accuracy)` returns the settings, each with a reason.
2. The settings a person chose are checked: `checks.validate(crystal, settings, question)` returns errors, which stop the run, and warnings.
3. `workflow.build` asks the module of the chosen program in `engines/` for the files and the commands of the run. Nothing is started yet, and the
   page can show every file.
4. `runner` writes them into the folder of the run, puts the run into the queue and starts it in a process of its own. The run survives a restart of Studio.
5. `track` reads the output while it grows: how far it is, how long it will take, and what went wrong.
6. The program module's `collect` turns the output into `results.json`. Its entries are the same for every program ([results_format.md](results_format.md)).
7. `result_sections`, `result_trust` and `result_tables` turn that file into the page of the run. They do not know which program made it.

## Rules

- A run is a folder of readable files. Nothing is stored only in a database, and every input file runs without Studio.
- A formula stands in one place, in a module that knows nothing about pages, and has a test against an independent value.
- A page says where each number comes from and how far to trust it.
- The browser gets JSON and draws; it does not compute physics.

## Modules

### Crystals and materials

| Module | What it does |
|---|---|
| `structures.py` | reads and writes structures; cells, symmetry, surfaces, interfaces, defects |
| `symmetries.py` | the only door to spglib |
| `kinds.py` | what kind of crystal it is: molecule, layered, porous, magnetic elements |
| `library.py`, `providers.py` | built-in materials; online databases (OPTIMADE) |
| `propose.py` | structures for a formula |
| `ribbons.py`, `dots.py`, `facets.py`, `adsorption.py` | strips, quantum dots, faces, places on a surface |

### Choosing settings

| Module | What it does |
|---|---|
| `methods.py` | functionals, programs and questions, with the text about them |
| `support.py` | which functional answers which question with which program |
| `accuracy.py` | cutoffs, smearing and stopping limits for three levels of accuracy |
| `grids.py` | grids of k-points that keep the symmetry |
| `suggest.py` | suggested settings, each with its reason |
| `checks.py` | errors and warnings about chosen settings |
| `advisor.py` | the names of these four in one place, for modules that need several |
| `pseudofiles.py` | the PseudoDojo files |

### Runs

| Module | What it does |
|---|---|
| `workflow.py` | a request becomes a checked run with its files |
| `builders.py` | crystals for special questions: surfaces, junctions, defects, the crystal at the end of a finished run |
| `recipes.py` | several runs at once: a series of questions for one crystal, one question for many crystals |
| `estimates.py`, `estimates_builtin.py` | time and memory of a run before it starts; the second for the built-in engine |
| `runner.py`, `cluster.py` | queue, start, stop, restart; the same on a cluster over ssh |
| `track.py` | progress, remaining time, explained errors |
| `run_list.py`, `headlines.py` | the list of all runs; the number and the small picture that it shows of each |
| `summaries.py` | keeps these numbers, so that a list opens at once |
| `importer.py` | results computed elsewhere, as runs |
| `readers.py`, `read_qe.py`, `read_vasp.py` | read the outputs of other programs |
| `records.py` | the record that every reader fills in |
| `archive.py`, `files.py`, `config.py`, `units.py` | all work in one file; JSON files; where things are; constants of nature |
| `engines/` | one module per program. GPAW: `gpaw.py` lists which function answers which question, `gpaw_script.py` puts the script together, `gpaw_pieces.py` holds the text that many scripts share, `gpaw_goals.py` the simple questions; the others have a module each (`gpaw_heat.py`, `gpaw_gw.py`, …). Quantum ESPRESSO: `qe.py` lists which function writes and which reads the answer to a question, `qe_input.py` writes the input files, `qe_output.py` reads what the programs wrote, `qe_goals.py` holds the simple questions, writer and reader side by side |
| `engines/upf.py` | pseudopotential files, for Quantum ESPRESSO, ABINIT and the built-in engine |
| `engines/import_lines.py` | the import lines of a script, from the names that it uses; a script with an unknown name is refused |
| `planewave/` | the built-in engine. It imports nothing from the rest of Studio, because a run gets a copy of it |

### Results

| Module | What it does |
|---|---|
| `run_pages.py` | all that the page of a run or of a group of runs asks for |
| `result_sections.py` | the numbers, sentences and tables of the page of a run |
| `result_trust.py` | the checks of a run |
| `result_tables.py` | the files for other programs |
| `items.py` | the pieces that such a page is made of |
| `analysis.py` | general formulas: gaps, masses, optical functions, elastic constants, vibrations, equation of state |
| `response.py`, `excitons.py`, `plasmons.py`, `manybody.py` | light, excitons, plasmons; GW and topology |
| `charges.py`, `fermi_surface.py`, `valleys.py`, `stiffness.py`, `squeeze.py` | bonds and charges; Fermi surfaces; bands in three dimensions; sound; bands of a strained crystal |
| `heat.py`, `conduct.py`, `barrier.py`, `dynamics.py`, `neutrons.py`, `states.py` | expansion and heat capacity; heat conduction; hops; motion; scattering of neutrons; densities of states |
| `magnetism.py`, `magnetic_order.py` | arrangements of moments; the page made of them |
| `eliashberg.py`, `superconductivity.py`, `phase_space.py` | superconductivity from an Eliashberg function; the page; the width of the Fermi surface |
| `transport.py` | carriers, conductivity, masses |
| `edges.py`, `curvature.py`, `berry.py`, `models.py` | edge states, Berry curvature and Hall effects of a Wannier model |
| `stability.py`, `synthesis.py` | formation energies; reactions, gases, first small crystals |
| `stm.py`, `dot_levels.py`, `dot_response.py` | pictures of a tunnelling microscope; levels of dots, and what dark matter does to them |
| `pictures.py`, `report.py`, `datasheet.py` | small pictures for lists; printable report and references; all results about one material |

### Dark matter

| Module | What it does |
|---|---|
| `dm.py` | event rates |
| `migdal.py` | the Migdal effect |
| `interactions.py` | interactions that a person wrote |
| `rate_book.py` | kept results of the Rate Lab |

### What people add

| Module | What it does |
|---|---|
| `own.py` | the page "Add your own" |
| `own_functionals.py`, `own_calculations.py`, `own_hamiltonians.py` | one module for each kind |
| `own_tools.py`, `hamiltonian.py` | what such files import |
| `formula.py` | reads typed formulas |
| `calculations/`, `hamiltonians/` | the ready ones |

### The page

| Module | What it does |
|---|---|
| `server.py` | the web server: it answers only this computer and only its own page |
| `server_answers.py` | which function answers which request, in two tables |
| `server_tools.py` | what the page shows for a crystal, and the small calculations that take no run, one function each |
| `server_downloads.py`, `server_uploads.py` | files that leave through the browser, and files that come in through it |
| `app.py` | what is different inside the app |
| `tools.py` | the toolbox |
| `static/` | the page itself: one style sheet and JavaScript modules, without a build step |

### The JavaScript of the page
The JavaScript in `static/js/` is made of modules that the browser loads as they are. Each file begins with what it takes from which other file, no two
need each other in a circle (`tests/test_modules.py`), and a name without `export` belongs to its file alone.

| Layer | Modules |
|---|---|
| Tools | `dom.js` (`h` makes an element), `text.js` (numbers and names in writing), `state.js` (what the page knows), `api.js` (questions to the server), `dialogs.js`, `fields.js`, `pieces.js` (tables, folds, rows of numbers), `route.js` (pages and addresses) |
| Pictures | `colors.js`, `charts.js` (curves and points), `maps.js` (colour maps), `ticks.js`, `figure.js` (drawings as files), `picture.js` (small pictures), `bands.js` |
| Pictures in 3D | `vectors.js`, `elements.js` (colours and radii), `contents.js` (which balls, sticks and arrows a crystal is drawn with), `isosurface.js`, `viewer.js` (draws them and follows the mouse), `stage.js`, `bodies.js`, `fermi.js` |
| Parts of pages | `picker.js` (choosing a material), `draft.js`, `options.js`, `settings.js`, `functionals.js`, `sections.js`, `drawings.js` (one function for each kind of result), `nextsteps.js` (what follows from a run), and one module for each larger result, such as `heat.js` |
| Pages | `home.js`, `calc.js`, `runs.js`, `runlist.js`, `materials.js`, …; each calls `page(name, function)` |
| Builders | `interfaces.js` (the page) with `junction.js`, `surface.js`, `adsorb.js`, `ribbons.js`, `dotbuilder.js`; `defects.js`; `semiconductors.js` (carriers and band bending) |
| Rate Lab | `rates.js` (the page and its choices), `ratesources.js` (which data can answer), `rateresults.js` (what is shown), `keptrates.js` (earlier results) |
| Own entries | `own.js`, `ownfunctional.js`, `hamiltonians.js` (the workbench), `calculations.js`, `entries.js` (what they share) |
| Start | `start.js` brings in the pages, `menu.js` draws the menu, `frame.js` the column beside a page |

To add a page: a new module that calls `page('name', box => …)`, a line in `start.js`, an entry in `pages.js`.

A larger part of a page is a class: its constructor takes the data and makes the element `el`, `draw…` methods fill parts of it, and everything that
can change is a field with a comment. `charts.js`, `stm.js` and `rates.js` are examples.

`npm run check` in `exploration/` looks for mistakes and for the common style (`npm install` once before; the page itself needs neither). It also
holds the limits: no function above 200 lines, 6 arguments, 5 levels of nesting or 30 branches. For Python `ruff check .` holds them (`exploration/pyproject.toml`): 80 statements, 25 branches,
5 levels of nesting, and at most 8 arguments without a name; options after those have to be named by the caller.

## Tests

`python -m pytest tests` runs everything that needs no DFT program. `test_real_runs.py` runs the programs; `*.cjs` drive a browser.
`tests/outputs.py save FILE` records what Studio says and writes for a few thousand questions, and `compare FILE` shows what a change of the code has changed in it.
