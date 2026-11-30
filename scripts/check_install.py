"""What is installed on this machine, and what each part of the repository can run (INSTALL.md).

    python scripts/check_install.py          (after `source scripts/env.sh`; works without it too)

Read-only and quick: imports packages, looks for binaries, asks the ROOT python to import ROOT. Exit code 0 when the core
(PCC / background models and the dmtargets library) is usable.
"""
import importlib, os, shutil, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'src'))
from dmtargets import paths as P   # noqa: E402

G, Y, N = '\033[32mok\033[0m', '\033[33m--\033[0m', '\033[31mMISSING\033[0m'
if not sys.stdout.isatty():
    G, Y, N = 'ok', '--', 'MISSING'


def pkg(name, mod=None):
    try:
        m = importlib.import_module(mod or name)
        return True, getattr(m, '__version__', '')
    except Exception as e:                       # noqa: BLE001  (any import failure means "not usable")
        return False, type(e).__name__


def exe(path):
    return bool(path) and os.path.isfile(path) and os.access(path, os.X_OK)


def line(ok, label, detail=''):
    print(f'  [{G if ok else N}] {label:38s} {detail}')
    return ok


print(f'repository  {P.REPO}\npython      {sys.executable} ({sys.version.split()[0]})\n')
print('Locations (scripts/env.sh, override in local_env.sh):')
for k, v in P.summary().items():
    print(f'  {k:16s} {v}{"" if os.path.exists(v) else "   (not present)"}')

ready = {}
print('\nCore Python (pip install -e .):')
core = all([line(*pkg(n)[:1], n, pkg(n)[1]) for n in ('numpy', 'scipy', 'matplotlib', 'h5py', 'yaml', 'PIL', 'pytest')])
core &= line(pkg('dmtargets.pcc_background')[0], 'dmtargets (repo library)', P.REPO + '/src')
ready['core: dmtargets, PCC/210Pb/210Bi MC, figures, tests'] = core

print('\nDFT Python (pip install -e .[dft]):')
dftpy = all([line(pkg(n)[0], n, pkg(n)[1]) for n in ('ase', 'gpaw', 'spglib', 'seekpath', 'phonopy', 'pyscf')])
line(pkg('dftd4')[0], 'dftd4 (r2SCAN-D4 relaxes; optional)', pkg('dftd4')[1])
line(pkg('gpaw_data')[0], 'gpaw-data (stock setups; optional)', '')
setups = os.path.isfile(os.path.join(P.GPAW_SETUP_PATH, 'Sn.PBE'))
line(setups, 'GPAW setups (setup_env.sh setups)', P.GPAW_SETUP_PATH)

print('\nPrograms:')
mpi = shutil.which('mpirun') or shutil.which('mpiexec')
line(bool(mpi), 'MPI launcher', mpi or '')
qe = line(exe(os.path.join(P.QE_BIN, 'pw.x')), 'Quantum ESPRESSO pw.x', P.QE_BIN)
line(exe(os.path.join(P.QE_XC_BIN, 'pw.x')), 'QE + libxc pw.x (meta-GGAs)', P.QE_XC_BIN)
line(exe(P.WANNIER90_X), 'Wannier90', P.WANNIER90_X)
yb = line(exe(os.path.join(P.YAMBO_BIN, 'yambo')) and exe(os.path.join(P.YAMBO_BIN, 'p2y')), 'Yambo + p2y', P.YAMBO_BIN)
gsl = os.path.isdir(os.path.join(P.GPAW_SL_SITE, 'gpaw'))
line(gsl, 'GPAW with ScaLAPACK', P.GPAW_SL_SITE)
ccd = line(exe(os.path.join(P.CCD, 'build', 'ccdarksens_scan_generic')), 'CCDarkSens scanner (C++)', P.CCD + '/build')
rootok = False
if exe(P.ROOTPY):
    rootok = subprocess.run([P.ROOTPY, '-c', 'import ROOT'], capture_output=True).returncode == 0
line(rootok, 'ROOT python (import ROOT)', P.ROOTPY)
ccd_py = os.path.isdir(os.path.join(P.CCD, 'python', 'ccdarkphys', 'elf'))
line(ccd_py, 'CCDarkSens ELF backend + patches', '')
line(shutil.which('latexmk') is not None, 'latexmk (latex/ write-ups; optional)', '')

ready['CCDarkSens limit scans (PCC, dmchain limits, millicharge)'] = core and ccd and rootok and ccd_py
ready['DFT: GPAW chains (dmchain, dft/)'] = core and dftpy and setups and bool(mpi)
ready['DFT: Quantum ESPRESSO workflows'] = qe and bool(mpi)
ready['GW: GPAW full frequency (ScaLAPACK)'] = dftpy and gsl
ready['GW: QE + Yambo'] = qe and yb

print('\nWhat can run:')
for k, v in ready.items():
    print(f'  [{G if v else Y}] {k}')
missing = [k for k, v in ready.items() if not v]
if missing:
    print('\nTo add a part: bash scripts/install.sh <python|ccdarksens|dft|gw|latex>   (INSTALL.md)')
print('\nEnd-to-end check: bash scripts/smoke_test.sh core pcc ccdarksens dft gw')
sys.exit(0 if core else 1)
