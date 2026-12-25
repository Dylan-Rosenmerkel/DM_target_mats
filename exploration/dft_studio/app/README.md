# DFT Studio as an app

One file for each kind of computer, with everything inside: Studio, its own Python, GPAW, Quantum ESPRESSO, Wannier90, phonopy, phono3py and the
pseudopotentials. Nothing has to be installed before, nothing is downloaded later, and nothing else on the computer is changed.

| Computer | File | Size |
|---|---|---|
| Mac with Apple's own chip (M1 and later) | `DFT-Studio-Mac-Apple-chip.zip` | 148 MB |
| Mac with an Intel chip | `DFT-Studio-Mac-Intel.zip` | 160 MB |
| Windows 10 or 11, 64 bit | `DFT-Studio-Windows.exe` | 185 MB |
| Linux, x86-64 | `DFT-Studio-Linux.sh` | 165 MB |

Installed, it takes about 600 MB on Linux, 700 to 850 MB on a Mac and 900 MB on Windows.

## Install it

**Mac** (macOS 13 or later). Open the zip file, move *DFT Studio* to Applications, open it. The app is not signed by a registered developer, so
macOS stops it the first time: go to System Settings, Privacy & Security, and choose *Open Anyway*. This is needed once.

**Windows**. Open the file; it installs without asking for an administrator and puts *DFT Studio* into the start menu. Windows may warn about an
unknown publisher: *More info*, *Run anyway*. The DFT programs exist for Linux only, so they run in a small Linux system inside Windows (WSL 2, a
part of Windows). If that is not switched on yet, the app offers to do it: Windows then fetches it from Microsoft, asks for the rights of an
administrator, and has to be restarted once. The system is called DFTStudio. Other Linux systems on the computer are not touched.

**Linux**. Run `sh DFT-Studio-Linux.sh`. It puts *DFT Studio* into the menu of the desktop and opens it in the browser.

The first start unpacks the programs, which takes less than a minute. Closing the window does not stop calculations. Studio itself ends when
nothing is running and no page has been open for a while.

A new version replaces the old one when it is installed. Your work stays: every run, the results of the Rate Lab, materials and entries of your own.
*Back up everything* in the settings puts all of it into one file, which *Bring back a backup* reads on any computer.

## Where things are

| | Your work | Programs |
|---|---|---|
| Mac | `~/DFT-Studio` | `~/Library/DFTStudio` |
| Linux | `~/DFT-Studio` | `~/.local/share/dft-studio` |
| Windows | `\\wsl.localhost\DFTStudio\home\studio\DFT-Studio` | `%LOCALAPPDATA%\Programs\DFT Studio` and `%LOCALAPPDATA%\DFTStudio` |

To remove it: on a Mac delete the app and the folder of the programs; on Linux run `sh DFT-Studio-Linux.sh --remove`; on Windows remove it under
*Installed apps*. Windows asks whether your calculations should be deleted too; they are kept unless you say yes.

If something does not work, `start.log` and `server.log` in the folder of the programs say why.

## More programs

- **ABINIT** answers 3 of the 33 questions and would make the download a quarter larger (206 MB on Linux), so it is not inside. If the computer has it, name its
  place in the settings; or make an edition that brings it along (`--abinit`, below). conda-forge has none for Apple's own chips.
- **Python packages** for calculations of your own, for example matplotlib: `PROGRAMS/bin/python -m pip install matplotlib`, where `PROGRAMS` is the
  folder `programs-...` in the folder of the programs. After an update that brings new programs this has to be repeated.

## Make it

```bash
python app/build.py mac --chip arm             # Apple's own chips
python app/build.py mac --chip intel
python app/build.py windows                    # needs mingw-w64 (start program) and nsis (installer)
python app/build.py linux [--abinit]
```

Works on any computer, for all kinds of computers; the results are in `dist/app/`. It takes about four minutes each, most of it for packing.

- `locks/` names every package of conda-forge with its version and checksum, and only those get in: the same build a year later gives the same
  programs. `python app/lock.py` chooses newer ones.
- `lean.py` takes what Studio uses out of these packages, a third of them, and stops if a program would miss a library.
- `start.sh` starts the app on a Mac and on Linux, and inside Windows: it unpacks the programs the first time, then calls `window.py`.
- `repack.py` packs GPAW's tables of the atoms again, which lie unpacked in the archive because they get smaller that way.
- `window.py` makes sure that Studio runs, and shows the page in a window of its own (Mac) or in the browser.
- `linux.sh` is the beginning of the file for Linux: it unpacks what stands behind it.
- `windows/setup.nsi` describes the installer, `windows/launcher.c` is the program in the start menu, and `windows/start.ps1` sets up the Linux
  system and opens the page as a window of Edge.

## What has been tried, and what not

- **Linux**: the file itself, in an empty home folder, without network and without other programs on the path; the page was there after 9 s. With
  the programs of the app, the test lists of Studio and all 28 real DFT runs of `tests/test_real_runs.py` pass. Three tests are left out there,
  because they compare with packages that the app does not bring (matplotlib, pymatgen). The tests in a browser ran with a normal installation.
- **Windows**: the installer in Wine; `start.ps1` in PowerShell on Linux, with a stand-in for `wsl.exe` that enters the system the installer
  brings. GPAW, Quantum ESPRESSO, Wannier90 and phonopy finished one calculation each in it. **Not tried on a real Windows computer.**
- **Mac**: only the files were checked. All 290 programs and libraries of either edition find the libraries they name. For Apple's own chips every
  one is signed, and the signatures fit; in the Intel edition 132 carry none, which those Macs accept. **Never started on a Mac.**
