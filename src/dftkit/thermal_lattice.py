"""Zero-point and thermal lattice expansion by the quasi-harmonic approximation with a machine-learned potential (plan item R2).

DFT relaxations give the static (0 K, no zero-point motion) lattice; X-ray data are at room temperature. The difference, zero-point
lattice expansion (ZPAE) plus thermal expansion, is 0.1-0.6% and as large as the functional errors we want to resolve. Here only the
*relative* shifts Delta a/a, Delta c/c are taken from the ML potential and added to the DFT values (the potential's own lattice
error cancels to first order):
  1. grid of cells around the potential's static minimum: volume scaling (cubic) or an (a, c) grid (hexagonal/rhombohedral);
     internal coordinates relaxed at each point with the symmetry kept;
  2. phonons at each point (phonopy, finite displacements, supercell `sc`), Helmholtz free energy F(T) = E_static + F_vib(T)
     (F_vib includes the zero-point energy);
  3. polynomial fit of F over the grid at T = 0 K and each requested T; minimum -> a(T), c(T);
  4. output: static minimum, ZPAE (T = 0) and total expansion at each T, relative to the static minimum.
Runs in the ML environment (micromamba env 'mlip': torch, mace-torch, phonopy).
Usage: python thermal_lattice.py MATERIAL [--model mace-matpes-r2scan-0] [--T 0 300]   -> data/benchmarks/thermal_lattice_<MATERIAL>.json
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import warnings

import numpy as np

warnings.filterwarnings('ignore')
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))


def structure(mat):
    from ase.build import bulk
    if mat == 'Si':
        return bulk('Si', 'diamond', a=5.431), 'cubic', (4, 4, 4)
    if mat == 'GaAs':
        return bulk('GaAs', 'zincblende', a=5.653), 'cubic', (4, 4, 4)
    if mat == 'Ge':
        return bulk('Ge', 'diamond', a=5.658), 'cubic', (4, 4, 4)
    if mat == 'SrCd2Sb2':                                             # quoted lattice + r2SCAN z (dft/SrCd2Sb2/relaxed_z_r2scan.json);
        from ase.spacegroup import crystal                            # built here because dft/SrCd2Sb2/structure.py imports GPAW
        z = json.load(open(os.path.join(ROOT, 'dft', 'SrCd2Sb2', 'relaxed_z_r2scan.json')))
        at = crystal(['Sr', 'Cd', 'Sb'], basis=[(0, 0, 0), (1 / 3, 2 / 3, z['z_Cd']), (1 / 3, 2 / 3, z['z_Sb'])], spacegroup=164,
                     cellpar=[z['a'], z['a'], z['c'], 90, 90, 120], primitive_cell=True)
        return at, 'hex', (3, 3, 2)
    if mat == 'SrSn2As2':
        from ase.spacegroup import crystal
        z = json.load(open(os.path.join(ROOT, 'dft', 'SrSn2As2', 'expt_z.json')))
        at = crystal(['Sr', 'Sn', 'As'], basis=[(0, 0, 0), (0, 0, z['zSn']), (0, 0, z['zAs'])], spacegroup=166,
                     cellpar=[4.2040, 4.2040, 26.7279, 90, 90, 120], primitive_cell=False)
        return at, 'hex', (3, 3, 1)                                   # conventional hexagonal cell (15 atoms)
    raise KeyError(mat)


def calculator(model):
    from mace.calculators import mace_mp
    return mace_mp(model=model, device='cpu', default_dtype='float64')


def relax_internal(at, calc, fmax=1e-3):
    from ase.constraints import FixSymmetry
    from ase.optimize import BFGS
    a = at.copy(); a.calc = calc
    a.set_constraint(FixSymmetry(a))
    BFGS(a, logfile=None).run(fmax=fmax, steps=300)
    a.set_constraint()
    return a


def static_minimum(at, calc, fmax=1e-4):
    from ase.constraints import FixSymmetry
    from ase.filters import FrechetCellFilter
    from ase.optimize import BFGS
    a = at.copy(); a.calc = calc
    a.set_constraint(FixSymmetry(a))
    BFGS(FrechetCellFilter(a), logfile=None).run(fmax=fmax, steps=500)
    a.set_constraint()
    return a


def free_energy(at, calc, sc, T, mesh):
    """E_static and F_vib(T) (eV per cell) from phonopy finite displacements."""
    from phonopy import Phonopy
    from phonopy.structure.atoms import PhonopyAtoms
    pa = PhonopyAtoms(symbols=at.get_chemical_symbols(), cell=at.cell[:], scaled_positions=at.get_scaled_positions())
    ph = Phonopy(pa, supercell_matrix=np.diag(sc), primitive_matrix='auto')
    ph.generate_displacements(distance=0.01, is_plusminus=True)
    from ase import Atoms
    forces = []
    for s in ph.supercells_with_displacements:
        a = Atoms(s.symbols, cell=s.cell, scaled_positions=s.scaled_positions, pbc=True); a.calc = calc
        forces.append(a.get_forces())
    ph.forces = np.array(forces)
    ph.produce_force_constants()
    ph.run_mesh(mesh)
    ph.run_thermal_properties(temperatures=T)
    tp = ph.get_thermal_properties_dict()
    fv = np.array(tp['free_energy']) / 96.485332                   # kJ/mol (per primitive cell) -> eV per primitive cell
    nprim = len(ph.primitive)
    fv = fv * len(at) / nprim                                        # per cell of `at`
    a0 = at.copy(); a0.calc = calc
    freqs = ph.get_mesh_dict()['frequencies']
    return a0.get_potential_energy(), fv, float(freqs.min())


def run(mat, model='mace-matpes-r2scan-0', T=(0.0, 300.0), npts=7, span=0.02):
    calc = calculator(model)
    at0, kind, sc = structure(mat)
    st = static_minimum(at0, calc)
    cp0 = st.cell.cellpar()
    T = np.array(sorted(set([0.0] + list(T))))
    pts = []
    if kind == 'cubic':
        mesh = (16, 16, 16)
        for s in np.linspace(1 - span, 1 + span, npts):
            a = st.copy(); a.set_cell(st.cell * s, scale_atoms=True)
            E, fv, fmin = free_energy(a, calc, sc, T, mesh)
            pts.append(dict(sa=float(s), sc=float(s), E=E, Fvib=fv.tolist(), min_freq_THz=fmin))
    else:
        mesh = (12, 12, 8)
        g = np.linspace(1 - span, 1 + span, 5)
        for sa in g:
            for scz in g:
                a = st.copy()
                cell = st.cell.copy(); cell[0] *= sa; cell[1] *= sa; cell[2] *= scz
                a.set_cell(cell, scale_atoms=True)
                a = relax_internal(a, calc)
                E, fv, fmin = free_energy(a, calc, sc, T, mesh)
                pts.append(dict(sa=float(sa), sc=float(scz), E=E, Fvib=fv.tolist(), min_freq_THz=fmin))
                print(mat, f'grid a x{sa:.3f} c x{scz:.3f} done', flush=True)
    out = dict(material=mat, model=model, kind=kind, supercell=list(sc), static_cellpar=[float(x) for x in cp0], grid=pts, T=T.tolist(),
               results={})
    sa = np.array([p['sa'] for p in pts]); scz = np.array([p['sc'] for p in pts])
    for i, t in enumerate(T):
        F = np.array([p['E'] + p['Fvib'][i] for p in pts])
        if kind == 'cubic':
            c = np.polyfit(sa, F, 4)
            xs = np.linspace(sa.min(), sa.max(), 4001); x = float(xs[np.argmin(np.polyval(c, xs))])
            out['results'][f'{t:g}K'] = dict(da_over_a_pct=100 * (x - 1))
        else:
            X = np.column_stack([np.ones_like(sa), sa - 1, scz - 1, (sa - 1) ** 2, (sa - 1) * (scz - 1), (scz - 1) ** 2,
                                 (sa - 1) ** 3, (scz - 1) ** 3])
            coef = np.linalg.lstsq(X, F, rcond=None)[0]
            gx = np.linspace(sa.min(), sa.max(), 401); gy = np.linspace(scz.min(), scz.max(), 401)
            A, C = np.meshgrid(gx - 1, gy - 1, indexing='ij')
            Fg = (coef[0] + coef[1] * A + coef[2] * C + coef[3] * A ** 2 + coef[4] * A * C + coef[5] * C ** 2 + coef[6] * A ** 3 + coef[7] * C ** 3)
            k = np.unravel_index(np.argmin(Fg), Fg.shape)
            out['results'][f'{t:g}K'] = dict(da_over_a_pct=100 * float(gx[k[0]] - 1), dc_over_c_pct=100 * float(gy[k[1]] - 1))
    os.makedirs(os.path.join(ROOT, 'data', 'benchmarks'), exist_ok=True)
    json.dump(out, open(os.path.join(ROOT, 'data', 'benchmarks', f'thermal_lattice_{mat}.json'), 'w'), indent=1)
    print(mat, json.dumps(out['results']), flush=True)
    return out


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('material')
    ap.add_argument('--model', default='mace-matpes-r2scan-0')
    ap.add_argument('--T', type=float, nargs='+', default=[0.0, 300.0])
    a = ap.parse_args()
    run(a.material, a.model, a.T)
