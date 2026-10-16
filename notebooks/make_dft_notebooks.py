"""Generate the SrSn2As2 DFT notebooks (06-09). Run: python notebooks/make_dft_notebooks.py [06 07 ...]"""
import nbformat as nbf, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
SETUP = """import os, sys, json, glob
import numpy as np, matplotlib.pyplot as plt
ROOT = os.path.abspath(os.path.join(os.getcwd(), '..')) if os.path.basename(os.getcwd()) == 'notebooks' else os.getcwd()
sys.path.insert(0, os.path.join(ROOT, 'src')); sys.path.insert(0, os.path.join(ROOT, 'dft', 'SrSn2As2'))
from dmtargets import qe_tools as Q, constants as C
import qeio
DFT = os.path.join(ROOT, 'dft', 'SrSn2As2')
RUNS = os.path.join(DFT, 'runs')
# Set RUN_QE=True (and QE_BIN env var) to recompute instead of reading stored outputs.
RUN_QE = False
plt.rcParams.update({'figure.dpi': 110, 'axes.grid': True, 'grid.color': '#e4e3df'})"""

def nb(cells):
    n = nbf.v4.new_notebook()
    n.cells = [nbf.v4.new_markdown_cell(c[1]) if c[0] == 'md' else nbf.v4.new_code_cell(c[1]) for c in cells]
    n.metadata['kernelspec'] = {'name': 'python3', 'display_name': 'Python 3', 'language': 'python'}
    return n

books = {}
books['06_SrSn2As2_structure_and_convergence'] = [
('md', """# 06 — SrSn₂As₂: crystal structure, convergence tests, relaxation

**Basic picture.** SrSn₂As₂ is a layered Zintl compound. Each layer is a buckled honeycomb "bilayer" of Sn and As atoms (like puckered graphene with two elements), and the layers are separated by sheets of Sr²⁺ ions. Spin–orbit coupling in the heavy Sn and As atoms is expected to open a small gap where two bands would otherwise cross. Before we can compute that gap, the electron velocity and the dielectric constant, we need (i) the right atomic positions and (ii) numerical settings that are converged.

**What we did.**
1. **Lattice:** the experimental hexagonal cell a = 4.204 Å, c = 26.728 Å (COD 1008468, Eisenmann & Klein 1991), space group R-3m. We use the 5-atom rhombohedral primitive cell.
2. **Plane-wave cutoff:** total energy and forces at 50/70/90/110 Ry (PBE, no SOC, k = 6³).
3. **Relaxation:** internal coordinates z(Sn), z(As) relaxed at the fixed experimental lattice (PBE, 80 Ry, k = 8³).

**Advanced notes.**
* We fix the lattice to experiment because PBE overestimates lattice constants by ~1–2%. In a material close to a band inversion, a 1% volume error can shift the gap by tens of meV.
* We relax without SOC: the forces from SOC are small for p-bonded Sn/As. This is a standard and cheap approximation, and it can be checked later.
* Fully relativistic PseudoDojo ONCV pseudopotentials are used for both SOC and non-SOC runs (QE averages the j-components when SOC is off)."""),
('code', SETUP),
('code', """at = qeio.structure()
print('primitive cell vectors (A):'); print(np.round(at.cell[:], 4))
print('volume per f.u. = %.2f A^3' % at.get_volume())
for s, p in zip(at.get_chemical_symbols(), at.get_scaled_positions()):
    print(f'{s:2s}', np.round(p, 4))"""),
('md', """## Cutoff convergence"""),
('code', """rows = []
for e in [50, 70, 90, 110]:
    f = os.path.join(DFT, 'convergence', f'conv_k6_e{e}.out'); txt = open(f).read()
    E = float([l for l in txt.splitlines() if l.startswith('!')][-1].split()[-2])
    F = [float(l.split()[-1]) for l in txt.splitlines() if 'force =' in l and 'atom' in l]
    P = float(txt.split('P=')[-1].split()[0])
    rows.append((e, E, F[1], F[3], P))
E110 = rows[-1][1]
print('ecut  dE/atom[mRy]  Fz(Sn)    Fz(As)   P[kbar]')
for e, E, fs, fa, P in rows:
    print(f'{e:4d}  {(E-E110)/5*1e3:9.3f}  {fs:9.5f} {fa:9.5f} {P:8.1f}')"""),
('md', """**Result.** At 70 Ry, energies are converged to 3 mRy/atom and forces to better than 1×10⁻⁴ Ry/bohr relative to 110 Ry. We use **80 Ry**. The large Pulay stress at 50 Ry shows that 50 Ry is far too low.

## Relaxation of internal coordinates"""),
('code', """rj = json.load(open(os.path.join(DFT, 'relax', 'relaxed.json'))); print(rj)
txt = open(os.path.join(DFT, 'relax', 'relax.out')).read()
F = [float(l.split('=')[1].split()[0]) for l in txt.splitlines() if 'Total force' in l]
plt.semilogy(F, 'o-'); plt.xlabel('BFGS step'); plt.ylabel('|F| total [Ry/bohr]'); plt.title('relaxation history')"""),
('code', """from ase.neighborlist import neighbor_list
at = qeio.structure(rj['zSn'], rj['zAs']); i, j, d = neighbor_list('ijd', at, 3.6); s = at.get_chemical_symbols()
for a, b in [('Sr', 'As'), ('Sn', 'As'), ('Sn', 'Sn')]:
    print(a, '-', b, sorted(set(round(x, 3) for ii, jj, x in zip(i, j, d) if s[ii] == a and s[jj] == b))[:2], 'A')"""),
('md', """**Result.** z(Sn) = 0.2086 and z(As) = 0.4065. This gives Sr–As = 3.12 Å (3.16 Å quoted in the May slides from the Materials Project), Sn–As = 2.79 Å and Sn–Sn = 3.30 Å (the interlayer Sn–Sn contact of the bilayer). We stopped the relaxation at |F| = 1.4×10⁻³ Ry/bohr: the positions had been stable to ~10⁻⁴ for several steps, and the energy changes were below 10 μRy."""),
]
sel = sys.argv[1:] or [k[:2] for k in books]
for name, cells in books.items():
    if name[:2] in sel:
        nbf.write(nb(cells), os.path.join(HERE, name + '.ipynb')); print('wrote', name)
