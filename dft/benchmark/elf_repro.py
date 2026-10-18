"""Reproduce DarkELF's GPAW loss-function tables (Si, Ge) with our own GPAW run, then compare tables and DM rates.

DarkELF recipe (arXiv:2101.08275, see docs/theory/rate_validation_darkelf.md): TB09 ground state, scissor to the T=0 gap,
PW 500 eV, Gamma-centred 8^3 (Si) / 12^3 (Ge), 70 bands, RPA with local fields; their tables average eps over |q+G| shells.
Here: same recipe (lattice: ours, from gap_benchmark; their tables suggest ~0.3% larger), responses at all irreducible q of the
gs grid, saved per q; the comparison is done by src/analysis/elf_repro_compare.py.
Usage: mpiexec -n N gpaw python elf_repro.py MATERIAL      Env: K, ECUT_RESP (100 eV), EGAP (scissor target; default DarkELF yaml), SMOKE=1
Output (cwd): elfrep_<MATERIAL>_k<K>.npz
"""
import os, sys, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '..', '..', 'src'))
from gap_benchmark import MATERIALS
from gpaw import GPAW
from gpaw.mpi import world
from dftkit.gpaw_elf import ground_state, elf_at_q

name = sys.argv[1]
SMOKE = os.environ.get('SMOKE') == '1'
K = int(os.environ.get('K', 3 if SMOKE else {'Si': 8, 'Ge': 12}.get(name, 8)))
ECUT_RESP = float(os.environ.get('ECUT_RESP', 30 if SMOKE else 100))
EGAP = float(os.environ.get('EGAP', {'Si': 1.11, 'Ge': 0.67}.get(name, 1.0)))     # DarkELF yaml E_gap values
NB = int(os.environ.get('NB', 30 if SMOKE else 70))
ETA = float(os.environ.get('ETA', 0.1)); TAG = os.environ.get('TAG', '')       # broadening (eV) and output tag for sensitivity runs
at = MATERIALS[name][0]()
gpw = f'elfrep_gs_{name}_k{K}.gpw'
# TB09 gpw files cannot be re-read (no kinetic-energy density stored, even for the response code): keep the live calculator
calc = ground_state(at, gpw, xc='tb09', kpts=(K, K, K), ecut=300 if SMOKE else 500, nbands=NB)
nv = int(round(calc.get_number_of_electrons())) // 2
e = np.array([calc.get_eigenvalues(kpt=i) for i in range(len(calc.get_ibz_k_points()))])
gap = float(e[:, nv].min() - e[:, nv - 1].max())
eshift = EGAP - gap
if world.rank == 0:
    print(f'{name}: TB09 grid gap {gap:.3f} eV -> scissor {eshift:+.3f} eV to {EGAP} eV', flush=True)
qibz = calc.get_ibz_k_points()                                     # q on the gs grid (commensurate), irreducible set
blocks = elf_at_q(calc, qibz, ecut=ECUT_RESP, eshift=eshift, eta=ETA, nbands=NB, txt=f'elfrep_{name}_k{K}{TAG}.txt',
                  integrationmode=os.environ.get('INTMODE', 'point integration'))
if world.rank == 0:
    arrs = dict(gap_tb09=gap, eshift=eshift, egap=EGAP, K=K, ecut=ECUT_RESP, omega=blocks[0]['omega'], nq=len(blocks),
                q_c=np.array([b['q_c'] for b in blocks]), weights=calc.get_k_point_weights())
    for n, b in enumerate(blocks):                                 # ragged per q (number of G differs): one key per q
        for key in ('qG', 'elf', 'elf0', 'eps_lf', 'eps_nolf'):
            arrs[f'{key}_{n}'] = b[key]
    arrs['eta'] = ETA
    np.savez_compressed(f'elfrep_{name}_k{K}{TAG}{"_smoke" if SMOKE else ""}.npz', **arrs)
    print('done', len(blocks), 'q-points', flush=True)
