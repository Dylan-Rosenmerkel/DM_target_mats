# Audit

A reading of every file of DFT Studio, line by line, looking only for errors: wrong physics, lost data, crashes, races. Every error found gets a
correction and a test that fails without it. This list says what has been read, how it was checked, and what was wrong. What is not in the list has not
been read again yet.

| File | What was checked | What was wrong |
|---|---|---|
| `files.py` | writing in one step, unreadable files | a failed write left its temporary file; text files were read in the encoding of the system |
| `config.py` | settings, search for programs | a slip in a `config.json` edited by hand made every page fail; two changes at once could lose one |
| `summaries.py`, `symmetries.py`, `models.py` | threads, stale answers | nothing |
| `states.py` | interpolation weights, bins, normalisation of the density of states | nothing |
| `runner.py` | starting, stopping, restarting, clearing up | two starts at the same moment ran a calculation twice in one folder; one unreadable run held up all behind it; messages and results of an earlier attempt were taken for those of the new one; a run that disappeared was shown as over since the beginning of its last step; a stop in the first instant was ignored; a run that could not be written left half a folder |
| `cluster.py` | sending, asking, fetching | a relaxation that used up its steps ended the whole script (Quantum ESPRESSO returns 3 although it worked), and an error that returns 0 did not; a run that ended while Studio was closed was given the time at which Studio was opened again |
| `track.py` | progress, remaining time, explanations of errors | nothing |
| `app.py` | the app stops by itself | an error while a run was being deleted kept it from ever stopping |
| `archive.py` | backup and return | a functional and a model with the same name: only one came back |
| `server.py` | every request, tokens, paths | an error was hidden behind a warning on the page of a new calculation; large files were held in memory before they were sent; a star and a note set together could lose one |
| `analysis.py` | every formula redone by hand: masses, optical functions and sum rules, elastic averages, sound, Debye temperature, displacement of atoms, offsets, work functions, defect levels, equation of state | "Run finished" hung on an unrelated check, so an imported file of unknown ending got it; the energy column of a table did not say where its zero is |
| `structures.py` | cells, slabs, matching, supercells, space groups | a space group given by its symbol took the other origin: silicon got 16 atoms 1.9 Å apart instead of 8; a magnetic crystal with a left-handed cell gave slabs of a third of the thickness; supercells of skewed cells were too small in 46 of 381 crystals |
| `response.py`, `migdal.py`, `interactions.py`, `transport.py`, `manybody.py` | formulas derived again and compared | nothing |
| `dm.py` | kinematics, units, integrals, limits | the headline of the Rate Lab ignored the threshold typed by the person; in crystals with an indirect gap the lightest mass and the number of pairs came from the direct gap; absorption ignored the threshold. The table that says how far the quick estimate can be trusted was made again |
| `advisor.py` | cutoffs, grids, checks | nothing |
| `workflow.py` | builders, recipes, estimates, lists | a recipe or a list of materials with a step that cannot be written had already started the steps before it; now all are written before the first one starts |
| `rate_book.py` | keeping, returning from a backup | nothing |
| `engines/gpaw.py`, `gpaw_fixed.py` | every script it writes, with real runs where in doubt: spin-orbit coupling with shifted symmetries, slabs with a dipole layer | gaps with spin-orbit coupling crashed for TB09 and GLLB-SC, and would have left out the jump of the potential of GLLB-SC; the reference crystal of iron, cobalt and nickel in a defect calculation had no moments (iron: 0.5 eV per atom too high); levels of a defect were averaged over k-points without their weights; a relaxation of the cell of a magnet kept the symmetry of the atoms alone, which forbids the stretch that striped moments cause; elastic constants did not say when the atoms had not come to rest |
| `engines/qe.py` | every input it writes and everything it reads back: units, order of stress and strain, turned cells | elastic constants and slabs did not say when the atoms had not come to rest; the energy of a relaxation with a hybrid functional was that of an early round, not of the last |
| Layers and ribbons in all engines | cell relaxation, elastic constants and size scans of a single layer, never tried before | nothing held the empty space above a layer: its height changed as if it were part of the crystal (`cell_dofree`, `optcell`, `LATTICE_CONSTRAINTS`, a constraint in GPAW hold it now); elastic constants and the bulk modulus of a layer were divided by the empty space too, now they are given for each length of the edge (N/m) |
