"""Sn vacancy in SrSn2As2 (GPAW PBE, no SOC): formation energy at the Sn-rich and Sn-poor limits -> frozen-in hole density.

Structure: experimental lattice and z (expt_z.json). Supercell: 2x2x2 rhombohedral (40 atoms; V_Sn images ~18 A apart).
References (experimental structures): beta-Sn (I4_1/amd, a=5.8197, c=3.1749 A; Sn-rich), SnAs (rocksalt, a=5.7248 A) +
grey As (A7, a=3.7598, c=10.5475 A, z=0.22712) (Sn-poor/As-rich: mu_Sn = E(SnAs) - mu_As(grey As)).
Usage: mpiexec -n 4 gpaw python vacancy_run.py [refs] [host] [vsn]
Output: vacancy_SrSn2As2.json
"""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '..', '..', 'src'))
import qeio
from ase.build import bulk
from ase.spacegroup import crystal
from gpaw.mpi import world
from dftkit.defects import energy, vacancy_supercell, formation_energy, hole_density

z = json.load(open(os.path.join(HERE, 'expt_z.json')))
prim = qeio.structure(z['zSn'], z['zAs'])
OUT = 'vacancy_SrSn2As2.json'
res = json.load(open(OUT)) if os.path.exists(OUT) else {}
stages = sys.argv[1:] or ['refs', 'host', 'vsn']


def save():
    if world.rank == 0:
        json.dump(res, open(OUT, 'w'), indent=1)


if 'refs' in stages:
    bsn = crystal('Sn', [(0, 0, 0)], spacegroup=141, setting=1, cellpar=[5.8197, 5.8197, 3.1749, 90, 90, 90])
    snas = bulk('SnAs', 'rocksalt', a=5.7248)
    asg = crystal('As', [(0, 0, 0.22712)], spacegroup=166, cellpar=[3.7598, 3.7598, 10.5475, 90, 90, 120], primitive_cell=True)
    for name, at, k in [('beta_Sn', bsn, (10, 10, 18)), ('SnAs', snas, (10, 10, 10)), ('As_grey', asg, (10, 10, 10)),
                        ('SrSn2As2_prim', prim, (8, 8, 8))]:
        if name not in res:
            e, _ = energy(at, f'ref_{name}.txt', k)
            res[name] = dict(E=e, natoms=len(at), formula=at.get_chemical_formula()); save()
if 'host' in stages and 'host' not in res:
    sc, d = vacancy_supercell(prim, np.diag([2, 2, 2]), 'Sn')
    e, _ = energy(sc, 'host_222.txt', (3, 3, 3))
    res['host'] = dict(E=e, natoms=len(sc)); save()
if 'vsn' in stages and 'V_Sn' not in res:
    sc, d = vacancy_supercell(prim, np.diag([2, 2, 2]), 'Sn')
    e, a = energy(d, 'vsn_222.txt', (3, 3, 3), relax=True)
    res['V_Sn'] = dict(E=e, natoms=len(d)); save()
if all(k in res for k in ('beta_Sn', 'SnAs', 'As_grey', 'host', 'V_Sn')):
    mu_rich = res['beta_Sn']['E'] / res['beta_Sn']['natoms']
    mu_poor = res['SnAs']['E'] - res['As_grey']['E'] / res['As_grey']['natoms']     # SnAs cell = 1 formula unit (2 atoms)
    V = prim.get_volume()
    for lab, mu in (('Sn_rich', mu_rich), ('Sn_poor', mu_poor)):
        ef = formation_energy(res['V_Sn']['E'], res['host']['E'], mu)
        res[f'Ef_{lab}'] = ef
        res[f'p_{lab}'] = {str(T): float(hole_density(ef, T, 2, V)) for T in (773, 973, 1173)}
    save()
    if world.rank == 0:
        print(json.dumps({k: v for k, v in res.items() if k.startswith(('Ef', 'p_'))}, indent=1))
