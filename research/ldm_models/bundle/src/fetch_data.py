"""Download the two DarkELF tables the Higgs-portal (Migdal) notebook needs, from the pinned DarkELF commit (Knapen, Kozaczuk & Lin,
arXiv:2104.12786, github.com/tongylin/DarkELF). They are not redistributed with this folder.
    Si_pDoS.dat  Si phonon density of states (used by Berghaus et al. 2210.06490)
    Si_Zion.dat  Si ionic form factor Z_ion(k)
Run once:  python fetch_data.py"""
import os
import urllib.request

REV = '2f01cd5501d8f9c0dfdc3a011973dab9da718498'
DEST = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data', 'ext')
os.makedirs(DEST, exist_ok=True)
for f in ('Si_pDoS.dat', 'Si_Zion.dat'):
    out = os.path.join(DEST, f)
    if os.path.exists(out):
        print('present:', f)
        continue
    urllib.request.urlretrieve(f'https://raw.githubusercontent.com/tongylin/DarkELF/{REV}/data/Si/{f}', out)
    print('fetched:', f)
