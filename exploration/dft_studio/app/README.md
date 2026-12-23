# DFT Studio as an app

A download that brings everything along: Studio, its own Python, GPAW, Quantum ESPRESSO, Wannier90, ABINIT and the pseudopotentials.
Nothing has to be installed before, and nothing else on the computer is changed.

| Edition | Size | Afterwards |
|---|---|---|
| small | Mac 40 MB, Windows 60 MB, Linux 30 MB | downloads the programs at the first start (about 450 to 650 MB); the window opens after a minute and can be used meanwhile |
| full | 500 to 700 MB | needs no network at all |

Installed, it takes about 2.5 GB. ABINIT is missing on Macs with Apple's own chips, because conda-forge has none for them.

## Use it

**Mac** (macOS 13 or later). Unzip, move *DFT Studio* to Applications, open it. The app is not signed by a registered developer, so macOS stops it
the first time: go to System Settings, Privacy & Security, and choose *Open Anyway*. This is needed once.

**Windows** (10 or 11, 64 bit). Unzip to a folder on this computer and open *DFT Studio*. Windows may warn about an unknown publisher: *More info*,
*Run anyway*. The DFT programs exist for Linux only, so they run in a small Linux system inside Windows (WSL 2, a part of Windows). If that is not
switched on yet, the app offers to do it; that takes the rights of an administrator and one restart. The system is called DFTStudio.
Other Linux systems on the computer are not touched.

**Linux** (x86-64). Unzip and run `sh dft-studio/start.sh`. The page opens in the browser.

Closing the window does not stop calculations. Studio itself ends when nothing is running and no page has been open for a while.

## Where things are

| | Your work | Programs |
|---|---|---|
| Mac | `~/DFT-Studio` | `~/Library/DFTStudio` |
| Linux | `~/DFT-Studio` | `~/.local/share/dft-studio` |
| Windows | `\\wsl.localhost\DFTStudio\home\studio\DFT-Studio` | `%LOCALAPPDATA%\DFTStudio` |

To remove the app, delete it and the folder of the programs. On Windows run `wsl --unregister DFTStudio`: **this deletes your work too**, so
make a backup first (Settings, *Back up everything*).

A new version replaces the old one by opening it. Your work stays: every run, the results of the Rate Lab, materials and entries of your own.
*Back up everything* in the settings puts all of it into one file, which *Bring back a backup* reads on any computer. The programs are only fetched again if they have changed.

If something does not work, `start.log`, `setup.log` and `server.log` in the folder of the programs say why.

## Make it

```bash
python app/build.py mac                        # small, for both kinds of Mac
python app/build.py mac --full --chip arm      # full, for Apple's own chips (intel: older Macs)
python app/build.py windows [--full]           # needs the compiler mingw-w64 for the 60 kB start program
python app/build.py linux [--full]
```

Works on any computer; the results are in `dist/app/`. Every package is named with its version and checksum in `locks/`, and only those get in:
the same build a year later gives the same programs. `python app/lock.py` chooses newer ones.

- `start.sh` starts the app on a Mac and on Linux, and inside Windows: it installs Python and what the page needs, then calls `window.py`.
- `window.py` makes sure that Studio runs, and shows the page in a window of its own (Mac) or in the browser.
- `programs.py` installs the DFT programs in the background and tells the page how far it is. It can be interrupted at any point.
- `windows/start.ps1` sets up the Linux system and opens the page as a window of Edge.

## What has been tried

On Linux: both editions in an empty home folder, the full one with the network switched off; interrupted and repeated installations; an update;
runs with GPAW, Quantum ESPRESSO and ABINIT. The window (pywebview) on Linux with a virtual screen. The Windows start script with PowerShell 7 and a
stand-in for `wsl.exe` that runs the real Linux system of the app. **Not yet tried on a real Mac or a real Windows computer.**
`tests/test_app.py` repeats the parts that need no network.
