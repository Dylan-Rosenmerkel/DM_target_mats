# Audit

A reading of every file of DFT Studio, line by line, looking only for errors: wrong physics, lost data, crashes, races. Every error found gets a
correction and a test that fails without it. This list says what has been read, how it was checked, and what was wrong. What is not in the list has not
been read again yet.

| File | What was checked | What was wrong |
|---|---|---|
| `files.py` | writing in one step, unreadable files | a failed write left its temporary file; text files were read in the encoding of the system |
| `config.py` | settings, search for programs | a slip in a `config.json` edited by hand made every page fail; two changes at once could lose one |
| `summaries.py`, `symmetries.py`, `models.py`, `rate_book.py` | threads, stale answers | nothing |
| `states.py` | interpolation weights, bins, normalisation of the density of states | nothing |
| `runner.py` | starting, stopping, restarting, clearing up | two starts at the same moment ran a calculation twice in one folder; one unreadable run held up all behind it; messages and results of an earlier attempt were taken for those of the new one; a run that disappeared was shown as over since the beginning of its last step; a stop in the first instant was ignored; a run that could not be written left half a folder |
| `cluster.py` | sending, asking, fetching | a relaxation that used up its steps ended the whole script (Quantum ESPRESSO returns 3 although it worked), and an error that returns 0 did not; a run that ended while Studio was closed was given the time at which Studio was opened again |
| `track.py` | progress, remaining time, explanations of errors | nothing |
| `app.py` | the app stops by itself | an error while a run was being deleted kept it from ever stopping |
| `archive.py` | backup and return | a functional and a model with the same name: only one came back |
| `server.py` | every request, tokens, paths | an error was hidden behind a warning on the page of a new calculation; large files were held in memory before they were sent; a star and a note set together could lose one |
