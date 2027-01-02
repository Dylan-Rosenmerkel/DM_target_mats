#!/usr/bin/env bash
# Fetch third-party tables used by research/ldm_models into data/ext/ (git-ignored: the source repositories carry no
# redistribution licence). DarkELF (Knapen, Kozaczuk & Lin, arXiv:2104.12786), github.com/tongylin/DarkELF, pinned commit:
#   Si_pDoS.dat         Si phonon density of states (E [eV], g [1/eV]) used by Berghaus et al. 2210.06490
#   Si_Zion.dat         Si ionic form factor Z_ion(k) (k [eV]) from International Tables for Crystallography
#   Si_atomic_Zion.dat  Si core-electron charge in a sphere vs k (DarkELF's atomic variant)
#   Si_gpaw_withLFE.dat GPAW RPA+LFE dielectric function (omega [eV], k [eV], eps1, eps2), the ELF used by 2210.06490
#   Si_mermin.dat       Mermin-model ELF fitted to optical data (Sun et al., Chin. J. Chem. Phys. 29 (2016) 663)
# QCDark2 (Dreyer, Essig, Fernandez-Serra, Hott, Singal, arXiv:2603.12326), github.com/meganhott/QCDark2 (CC0-1.0), pinned:
#   Si_comp.h5          all-electron (Gaussian basis, PySCF) RPA dielectric function, LFE up to q_LFE, large q without LFE
# Yubero, Tougaard, Elizalde & Sanz, Surf. Interface Anal. 20 (1993) 719, via Zenodo 10.5281/zenodo.6022426 (CC-BY-4.0):
#   ELF_Si.txt          REELS-fitted oscillator parametrisation of the Si ELF (plasmon 16.8 eV)
set -euo pipefail
REV=2f01cd5501d8f9c0dfdc3a011973dab9da718498
DEST="$(cd "$(dirname "$0")/.." && pwd)/data/ext"
mkdir -p "$DEST"
for f in Si_pDoS.dat Si_Zion.dat Si_atomic_Zion.dat Si_gpaw_withLFE.dat Si_mermin.dat; do
  curl -fsSL -o "$DEST/$f" "https://raw.githubusercontent.com/tongylin/DarkELF/$REV/data/Si/$f"
done
QREV=6d22f936bf49a15db73a24d1274dcc63c37780dd
curl -fsSL -o "$DEST/Si_comp.h5" "https://raw.githubusercontent.com/meganhott/QCDark2/$QREV/dielectric_functions/composite/Si_comp.h5"
for m in Ge GaAs; do   # used by src/analysis/large_q_onset_calibration.py
  curl -fsSL -o "$DEST/${m}_comp.h5" "https://raw.githubusercontent.com/meganhott/QCDark2/$QREV/dielectric_functions/composite/${m}_comp.h5"
done
curl -fsSL -o "$DEST/ELF_Si_yubero1993.txt" "https://zenodo.org/records/6022426/files/ELF_Si.txt?download=1"
echo "fetched into $DEST"
