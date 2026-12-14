"""Tunnel barriers from first principles: complex band structure (CBS) of thin insulating layers with QE pwcond.x.

Why. A carrier with energy E inside a barrier's band gap has no propagating state there; its wavefunction decays as
exp(-kappa z), and a layer of thickness d passes T ~ exp(-2 kappa d) (direct tunnelling). The effective-mass WKB model in
ifx/lowT.py assumes kappa = sqrt(2 m phi)/hbar with a guessed mass m and one band. The CBS gives kappa(E) across the whole gap
directly from the crystal's bands: the imaginary-k branch that connects the valence and the conduction band (Franz-type; it
flattens near midgap, so the one-band model overestimates kappa deep in the gap).

What it does, per barrier (crystalline stand-ins for the amorphous bond layers; transport along z):
  1. pw.x SCF, PBE, scalar-relativistic NC pseudopotentials (IFX_PSEUDO), 80 Ry, tiny Gaussian smearing so E_F sits in the gap;
     VBM, CBM and E_F from the xml eigenvalues.
  2. pwcond.x, ikind=0 (complex bands of the 'left lead' only) at k_par = Gamma-bar and the zone-boundary point(s): the
     smallest |Im k_z| at each E (the slowest-decaying evanescent state) is kappa(E).
  3. A two-band (Franz) fit kappa^2 = (2 m_F / hbar^2) (E - Ev)(Ec - E) / Eg over the middle of the PBE gap gives the tunnelling
     mass m_F. PBE gaps are too small, so the hole barrier is evaluated with the experimental gap and the experimental
     valence-band offset to Si (hole at Si's VBM sits vbo_si above the barrier's VBM):
        kappa_h = sqrt(2 m_F vbo (Eg_exp - vbo) / Eg_exp) / hbar,
     alongside the raw PBE value at E = Ev + vbo * Eg_PBE / Eg_exp (the gap stretched uniformly).
  4. T(d) = exp(-2 kappa_h d) for d = 0.3, 0.5, 1.0, 1.5 nm, next to the one-band WKB value used in scripts/hole_route.py.

Barriers: SiO2 (alpha-quartz, along c), Al2O3 (corundum, along c), HfO2 (cubic fluorite stand-in for the monoclinic/amorphous
film, [001]), SrTiO3 ([001]; the oxide that grows epitaxially on Si(001)), MgO ([001]), h-BN (along c: the vdW barrier).

Usage: python qe_cbs.py --mat SiO2 [--np 4] [--work DIR]; results merge into results/tunnel_cbs.json.
"""
from __future__ import annotations

import argparse
import glob
import json
import math
import os
import re
import subprocess

import numpy as np
from ase.build import bulk
from ase.spacegroup import crystal

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.join(os.path.dirname(HERE), 'results', 'tunnel_cbs.json')
HA = 27.211386245988
HBAR, ME, Q = 1.054571817e-34, 9.1093837015e-31, 1.602176634e-19

# experimental gap (eV) and valence-band offset to Si (eV; the hole barrier), as in scripts/hole_route.py (Afanas'ev &
# Stesmans; Robertson). SrTiO3/Si(001): VBO ~2.1-2.4 eV, conduction bands nearly level (XPS). MgO, h-BN: no Si offset used.
EXP = {'SiO2': (8.9, 4.4), 'Al2O3': (8.8, 2.9), 'HfO2': (5.8, 2.6), 'SrTiO3': (3.25, 2.3), 'MgO': (7.8, None),
       'hBN': (6.0, None)}
WKB_MASS = {'SiO2': 0.33, 'Al2O3': 0.36, 'HfO2': 0.3}     # one-band hole masses of hole_route.py


def structure(mat):
    if mat == 'SiO2':      # alpha-quartz, P3_121 setting (Si-O 1.604/1.613 A, Si 4-fold: checked)
        at = crystal(['Si', 'O'], basis=[(0.4697, 0, 1 / 3), (0.4135, 0.2669, 0.2142)], spacegroup=152,
                     cellpar=[4.913, 4.913, 5.405, 90, 90, 120])
    elif mat == 'Al2O3':   # corundum R-3c, hexagonal setting (30 atoms)
        at = crystal(['Al', 'O'], basis=[(0, 0, 0.3522), (0.3064, 0, 0.25)], spacegroup=167,
                     cellpar=[4.759, 4.759, 12.991, 90, 90, 120])
    elif mat == 'HfO2':
        at = bulk('HfO2', 'fluorite', a=5.08, cubic=True)
    elif mat == 'SrTiO3':
        at = crystal(['Sr', 'Ti', 'O'], basis=[(0, 0, 0), (0.5, 0.5, 0.5), (0.5, 0.5, 0)], spacegroup=221,
                     cellpar=[3.905] * 3 + [90] * 3)
    elif mat == 'MgO':
        at = bulk('MgO', 'rocksalt', a=4.212, cubic=True)
    elif mat == 'hBN':
        at = crystal(['B', 'N'], basis=[(1 / 3, 2 / 3, 0.25), (1 / 3, 2 / 3, 0.75)], spacegroup=194,
                     cellpar=[2.504, 2.504, 6.661, 90, 90, 120])
    else:
        raise KeyError(mat)
    at.positions[:, 2] -= at.positions[:, 2].min()        # pwcond needs an atom on the z = 0 plane
    at.wrap()
    return at


def nn_check(at):
    """Shortest cation-anion distance per pair of species (sanity check of the Wyckoff positions)."""
    from ase.neighborlist import neighbor_list
    i, j, d = neighbor_list('ijd', at, 3.0)
    sym = at.get_chemical_symbols()
    out = {}
    for a, b, x in zip(i, j, d):
        if sym[a] != sym[b]:
            k = '-'.join(sorted((sym[a], sym[b])))
            out[k] = min(out.get(k, 9), x)
    return {k: round(v, 3) for k, v in out.items()}


def env():
    qe = os.environ.get('QE_BIN', os.path.expanduser('~/opt/qe/bin'))
    mpi = os.environ.get('DMT_MPIRUN', 'mpirun --allow-run-as-root')
    pseudo = os.environ.get('IFX_PSEUDO', os.path.expanduser('~/work/interfaces/pseudo'))
    return qe, mpi, pseudo


def run(tag, text, np_, wd, prog):
    qe, mpi, _ = env()
    if os.path.exists(os.path.join(wd, f'{tag}.done')):
        return open(os.path.join(wd, f'{tag}.out')).read()
    open(os.path.join(wd, f'{tag}.in'), 'w').write(text)
    launch = f'{mpi} -np {np_} ' if np_ > 1 else ''
    rc = subprocess.run(f'cd {wd} && {launch}{qe}/{prog} -in {tag}.in > {tag}.out 2>&1', shell=True).returncode
    txt = open(os.path.join(wd, f'{tag}.out')).read()
    if rc or (prog == 'pw.x' and 'convergence NOT achieved' in txt):
        raise RuntimeError(f'{wd}/{tag}: {prog} failed (rc {rc})')
    open(os.path.join(wd, f'{tag}.done'), 'w').close()
    return txt


def pw_text(at, tag, ecut, kd):
    _, _, pseudo = env()
    species = sorted(set(at.get_chemical_symbols()))
    from ase.data import atomic_masses, atomic_numbers
    rec = np.linalg.norm(at.cell.reciprocal(), axis=1)
    k = [max(1, int(math.ceil(kd * r))) for r in rec]
    cell = ''.join(f'  {v[0]:.8f} {v[1]:.8f} {v[2]:.8f}\n' for v in at.cell)
    pos = ''.join(f'  {s} {p[0]:.8f} {p[1]:.8f} {p[2]:.8f}\n' for s, p in zip(at.get_chemical_symbols(), at.positions))
    sp = ''.join(f'  {s} {atomic_masses[atomic_numbers[s]]:.3f} {s}.upf\n' for s in species)
    return (f"&control\n  calculation='scf', prefix='{tag}', outdir='./tmp', pseudo_dir='{pseudo}', disk_io='low'\n/\n"
            f"&system\n  ibrav=0, nat={len(at)}, ntyp={len(species)}, ecutwfc={ecut},\n"
            f"  occupations='smearing', smearing='gaussian', degauss=0.002\n/\n"
            f"&electrons\n  conv_thr=1d-9, mixing_beta=0.4\n/\n"
            f"ATOMIC_SPECIES\n{sp}CELL_PARAMETERS angstrom\n{cell}ATOMIC_POSITIONS angstrom\n{pos}"
            f"K_POINTS automatic\n  {k[0]} {k[1]} {k[2]} 0 0 0\n"), k


def edges(wd, tag, ef):
    x = open(glob.glob(os.path.join(wd, 'tmp', f'{tag}.save', 'data-file-schema.xml'))[0]).read()
    ev = np.concatenate([np.array(b.split(), float) for b in re.findall(r'<eigenvalues[^>]*>(.*?)</eigenvalues>', x, re.S)]) * HA
    return float(ev[ev <= ef].max()), float(ev[ev > ef].min())


def kpar_points(at):
    """Gamma-bar plus the 2D zone-boundary points, in pwcond's units of 2 pi / alat (alat = |a1|)."""
    alat = np.linalg.norm(at.cell[0])
    b = at.cell.reciprocal()[:2, :2] * alat            # 2D reciprocal vectors (no 2 pi), units 2 pi / alat
    hexa = abs(np.dot(at.cell[0], at.cell[1]) / np.linalg.norm(at.cell[0]) / np.linalg.norm(at.cell[1]) + 0.5) < 1e-3
    pts = {'G': np.zeros(2), 'M': 0.5 * b[0]}
    if hexa:
        pts['K'] = (b[0] + b[1]) / 3.0
    else:
        pts['M'] = 0.5 * (b[0] + b[1]); pts['X'] = 0.5 * b[0]
    return pts


def parse_cbs(path):
    """pwcond band_file.im ('# Im(k), E-Ef' rows; units 2 pi / alat): smallest nonzero |Im k| at each energy."""
    d = np.loadtxt(path, comments='#', ndmin=2)
    res = {}
    for imk, e in d:
        if abs(imk) > 1e-8:
            res[round(e, 4)] = min(res.get(round(e, 4), np.inf), abs(imk))
    return sorted(res.items())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--mat', required=True, choices=list(EXP))
    ap.add_argument('--np', type=int, default=4)
    ap.add_argument('--ecut', type=float, default=80.0)
    ap.add_argument('--kd', type=float, default=20.0, help='k-grid density: points per 1/A of |b| (b without 2 pi)')
    ap.add_argument('--de', type=float, default=0.1, help='energy step (eV)')
    ap.add_argument('--results', default=RESULTS)
    ap.add_argument('--work', default=os.path.join(os.environ.get('DMT_WORK', os.path.expanduser('~/work')), 'interfaces', 'cbs'))
    a = ap.parse_args()
    at = structure(a.mat)
    wd = os.path.join(a.work, a.mat); os.makedirs(wd, exist_ok=True)
    tag = a.mat.lower()
    text, kgrid = pw_text(at, tag, a.ecut, a.kd)
    out = run('scf', text, a.np, wd, 'pw.x')
    ef = float(re.findall(r'the Fermi energy is\s+([-\d.]+)', out)[-1])
    vbm, cbm = edges(wd, tag, ef)
    egp = cbm - vbm
    alat = np.linalg.norm(at.cell[0])
    emax, emin = cbm - ef + 0.5, vbm - ef - 0.5
    nE = int(round((emax - emin) / a.de)) + 1
    kap = {}
    for name, (kx, ky) in kpar_points(at).items():
        inp = (f"&inputcond\n  outdir='./tmp', prefixl='{tag}', band_file='bands_{name}', ikind=0, iofspin=1, nz1=11,\n"
               f"  energy0={emax:.4f}, denergy={-a.de}, ewind=1.0, epsproj=1.d-3\n/\n1\n  {kx:.6f} {ky:.6f} 1.0\n{nE}\n")
        run(f'cbs_{name}', inp, a.np, wd, 'pwcond.x')
        kap[name] = [(e + ef - vbm, im * 2 * math.pi / alat) for e, im in parse_cbs(os.path.join(wd, f'bands_{name}.im'))]    # (E - VBM eV, kappa 1/A)
    # kappa(E): slowest decay over the k_par points, inside the PBE gap
    Es = sorted({round(e, 4) for v in kap.values() for e, _ in v})
    kmin = []
    for E in Es:
        vals = [k for v in kap.values() for e, k in v if abs(e - E) < 1e-3 and np.isfinite(k) and k > 0]
        if 0.05 < E < egp - 0.05 and vals:
            kmin.append((E, min(vals)))
    kmin = np.array(kmin)
    # Franz fit over the middle 60 % of the gap: kappa^2 = (2 m / hbar^2) E (Eg - E) / Eg   (kappa in 1/m)
    c = 2 * ME * Q / HBAR ** 2
    sel = (kmin[:, 0] > 0.2 * egp) & (kmin[:, 0] < 0.8 * egp)
    x = kmin[sel, 0] * (egp - kmin[sel, 0]) / egp
    y = (kmin[sel, 1] * 1e10) ** 2
    mF = float(np.dot(x, y) / np.dot(x, x) / c)
    res = dict(mat=a.mat, n_atoms=len(at), nn=nn_check(at), kgrid=kgrid, ecut_Ry=a.ecut, Eg_PBE=egp, VBM_minus_EF=vbm - ef,
               kpar=list(kap), kappa_E=[[float(e), float(k)] for e, k in kmin], m_Franz=mF)
    Eg_exp, vbo = EXP[a.mat]
    res['Eg_exp'] = Eg_exp
    if vbo is not None:
        kh = math.sqrt(c * mF * vbo * (Eg_exp - vbo) / Eg_exp)                            # 1/m
        Es_ = vbo * egp / Eg_exp
        kraw = float(np.interp(Es_, kmin[:, 0], kmin[:, 1])) * 1e10
        res.update(vbo_si=vbo, kappa_h_per_nm=kh * 1e-9, kappa_h_raw_PBE_per_nm=kraw * 1e-9,
                   T_hole={f'{d}nm': math.exp(-2 * kh * d * 1e-9) for d in (0.3, 0.5, 1.0, 1.5)})
        if a.mat in WKB_MASS:
            kw = math.sqrt(c * WKB_MASS[a.mat] * vbo)
            res.update(kappa_wkb_per_nm=kw * 1e-9, T_hole_wkb={f'{d}nm': math.exp(-2 * kw * d * 1e-9) for d in (0.3, 0.5, 1.0, 1.5)})
    allr = json.load(open(a.results)) if os.path.exists(a.results) else {}
    allr[a.mat] = res
    json.dump(allr, open(a.results, 'w'), indent=1)
    print(json.dumps({k: v for k, v in res.items() if k != 'kappa_E'}, indent=1))


if __name__ == '__main__':
    main()
