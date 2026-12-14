"""Phosphorus-vacancy defects in Si from DFT (Quantum ESPRESSO): the inputs to the electrically active P fraction of heavily
P-doped Si (research code; nothing here touches CCDarkSens).

NOT USED (2026-12-14): written for a 3e20 cm^-3 plateau thought to lie inside the Si. The user corrected that the SIMS plateau is
the poly; the Si holds only the diffusion tail, and P activation then moves the Fe-55 collection depths by < 0.01 um
(../activation_sensitivity.py), so queue 76 was cancelled before it ran. Known limitation if revived: `fermi_eV` is the Fermi level
pw.x prints, which with smearing in an insulator lies somewhere in the gap, not at the VBM; take the VBM from the band
eigenvalues of the Gamma-centred bulk run.

Why: the free-electron density n in the plateau sets the Auger hole lifetime C n^2, which sets the depth of the partial-charge-
collection layer. SIMS counts all P atoms; only substitutional P (P_s) gives an electron. Excess P goes into electrically inactive
complexes. The classic candidates are P_nV (n P atoms around one vacancy; P4V has four P lone pairs and no free electron) and
donor pairs; SiP precipitates take over above the chemical solubility. This script computes the total energies those
equilibria need; p_activation.py turns them into n(T).

Cells: conventional diamond supercells (N=2: 64 sites, N=3: 216) at the PBE lattice constant 5.469 A (PseudoDojo NC SR PBE
Si/P, 40 Ry: bulk-Si E(a) and P-P energy differences converged to < 0.1 meV at 40 Ry, tests in ~/work/pcc_fp/conv, 2026-12-14).
Defect site 0 sits at the origin; its four nearest neighbours carry the P atoms of P_nV. Atoms within 2.6 A of the
defect centre get a seeded 0.03 A random kick so that Jahn-Teller and pairing distortions can develop (the Td start is a
saddle for V0, V-, V2- and the partly filled P_nV states).
Electron counting: N_e = 4 n_Si + 5 n_P - q. Odd counts run spin-polarised with tot_magnetization = 1 (doublet); even counts
spin-restricted. Gaussian smearing 0.002 Ry only lets degenerate defect levels fill symmetrically before the distortion; the
energy used is the zero-smearing one (energy - (-TS)/2 is not needed at this width; the -TS term is printed and checked < 1 meV).

Each run: relax (BFGS, forces < 1e-3 Ry/bohr), then pp.x V_bare+V_H planar averages along x, y, z for the FNV charge
correction (written to <tag>.vavg.json), then the wavefunctions are deleted (disk). Result: <work>/<tag>.json.

Usage:
    python p_defects.py --list
    python p_defects.py --run bulk_64 Ps_64_q+1 ... --np 4 --work ~/work/pcc_fp
"""
from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import subprocess
import sys

import numpy as np

RY = 13.605693122994
BOHR = 0.529177210903
A0 = 5.469            # PBE lattice constant of Si (A), PseudoDojo NC SR PBE at 40 Ry
ECUT = 40.0
NN = A0 * np.sqrt(3) / 4


def env():
    qe = os.environ.get('QE_BIN', os.path.expanduser('~/opt/qe/bin'))
    mpi = os.environ.get('DMT_MPIRUN', 'mpirun --allow-run-as-root')
    pseudo = os.environ.get('PCCFP_PSEUDO', os.environ.get('IFX_PSEUDO', os.path.expanduser('~/work/interfaces/pseudo')))
    return qe, mpi, pseudo


def supercell(N):
    """Fractional coordinates of the N x N x N conventional diamond supercell; atom 0 at the origin."""
    fcc = np.array([[0, 0, 0], [0, .5, .5], [.5, 0, .5], [.5, .5, 0]])
    basis = np.vstack([fcc, fcc + 0.25])
    pos = [(basis + [i, j, k]) / N for i in range(N) for j in range(N) for k in range(N)]
    return np.vstack(pos)


def mic(d):
    return d - np.round(d)


def neighbours(frac, N, i0=0):
    """Indices of the four nearest neighbours of atom i0, sorted by index (deterministic)."""
    d = np.linalg.norm(mic(frac - frac[i0]) * N * A0, axis=1)
    idx = [i for i in np.argsort(d) if abs(d[i] - NN) < 0.05]
    assert len(idx) == 4, idx
    return sorted(idx)


def second_neighbour_sharing(frac, N, i0, j_nn):
    """An atom that is a second neighbour of i0 and a first neighbour of j_nn (P-Si-P donor pair with the shared Si = j_nn)."""
    d0 = np.linalg.norm(mic(frac - frac[i0]) * N * A0, axis=1)
    d1 = np.linalg.norm(mic(frac - frac[j_nn]) * N * A0, axis=1)
    cand = [i for i in range(len(frac)) if abs(d0[i] - A0 / np.sqrt(2)) < 0.05 and abs(d1[i] - NN) < 0.05]
    return sorted(cand)[0]


# Defect catalogue: name -> (P sites relative to the defect centre, vacancy at centre?, charge states)
#   centre = atom 0; 'nn' = its four nearest neighbours in index order.
#   Charge states: the ones that can matter for E_F between midgap and the conduction band at 600-1100 C, plus one
#   neighbour each side so the transition levels are bracketed.
CATALOGUE = {
    'bulk': dict(P=[], vac=False, q=[0]),
    'Ps':   dict(P=['c'], vac=False, q=[1]),                  # q=0 would put the donor electron in a 64-site conduction band
    'V':    dict(P=[], vac=True, q=[1, 0, -1, -2]),
    'PV':   dict(P=['nn0'], vac=True, q=[1, 0, -1]),          # E centre, acceptor at Ec-0.44 eV (expt)
    'P2V':  dict(P=['nn0', 'nn1'], vac=True, q=[1, 0, -1]),
    'P3V':  dict(P=['nn0', 'nn1', 'nn2'], vac=True, q=[1, 0, -1]),
    'P4V':  dict(P=['nn0', 'nn1', 'nn2', 'nn3'], vac=True, q=[1, 0, -1]),
    'P2nn': dict(P=['c', 'nn0'], vac=False, q=[2, 0]),        # nearest-neighbour substitutional pair
    'P2snn': dict(P=['c', 'snn'], vac=False, q=[2]),          # second-neighbour substitutional pair (shared Si = nn0)
    'DP2':  dict(P=['c', 'snn'], vac=False, q=[0, -1, -2]),   # same pair, shared Si pushed off both P (Chadi et al.,
                                                               # PRL 79, 4834 (1997) donor-pair broken-bond start)
}


def build(name, N, seed=0):
    frac = supercell(N)
    spec = CATALOGUE[name]
    sym = ['Si'] * len(frac)
    nn = neighbours(frac, N, 0)
    for s in spec['P']:
        if s == 'c':
            sym[0] = 'P'
        elif s.startswith('nn'):
            sym[nn[int(s[2:])]] = 'P'
        elif s == 'snn':
            sym[second_neighbour_sharing(frac, N, 0, nn[0])] = 'P'
    keep = [i for i in range(len(frac)) if not (spec['vac'] and i == 0)]
    frac, sym = frac[keep], [sym[i] for i in keep]
    if name != 'bulk':
        rng = np.random.default_rng(1000 + seed + sum(ord(c) for c in name))
        centre = np.zeros(3)
        d = np.linalg.norm(mic(frac - centre) * N * A0, axis=1)
        if name in ('P2snn', 'DP2'):   # kick around the shared Si too (no vacancy here, so indices are unchanged)
            d = np.minimum(d, np.linalg.norm(mic(frac - frac[nn[0]]) * N * A0, axis=1))
        near = d < 2.6
        frac = frac.copy()
        frac[near] += rng.normal(0, 0.03, (near.sum(), 3)) / (N * A0)
        if name == 'DP2':             # move the shared Si 1.0 A away from both P (breaks both Si-P bonds)
            j = nn[0]
            p1 = 0
            p2 = second_neighbour_sharing(supercell(N), N, 0, nn[0])
            r = lambda i: mic(frac[i] - frac[j]) * N * A0          # vectors from the shared Si (A)
            u = -(r(p1) / np.linalg.norm(r(p1)) + r(p2) / np.linalg.norm(r(p2)))
            frac[j] += 1.0 * u / np.linalg.norm(u) / (N * A0)
    return frac, sym


def n_electrons(sym, q):
    return sum(4 if s == 'Si' else 5 for s in sym) - q


def pw_input(tag, frac, sym, N, q, kmesh, calc='relax', extra_sys=''):
    _, _, pseudo = env()
    ne = n_electrons(sym, q)
    spin = '' if ne % 2 == 0 else ', nspin=2, tot_magnetization=1, starting_magnetization(1)=0.1'
    els = sorted(set(sym), key=lambda s: s != 'Si')
    lines = [f"&control\n  calculation='{calc}', prefix='{tag}', outdir='./tmp_{tag}', pseudo_dir='{pseudo}',\n"
             "  forc_conv_thr=1d-3, etot_conv_thr=1d-5, nstep=80, tprnfor=.true., disk_io='low'\n/\n",
             f"&system\n  ibrav=1, celldm(1)={N * A0 / BOHR:.8f}, nat={len(sym)}, ntyp={len(els)}, ecutwfc={ECUT},\n"
             f"  occupations='smearing', smearing='gaussian', degauss=0.002, tot_charge={q}{spin}{extra_sys}\n/\n",
             "&electrons\n  conv_thr=1d-9, mixing_beta=0.3, mixing_mode='local-TF'\n/\n"]
    if calc == 'relax':
        lines.append("&ions\n  ion_dynamics='bfgs'\n/\n")
    lines.append('ATOMIC_SPECIES\n' + ''.join(f"{e} {28.0855 if e == 'Si' else 30.973762} {e}.upf\n" for e in els))
    lines.append('ATOMIC_POSITIONS crystal\n' + ''.join(f'{s} {x:.10f} {y:.10f} {z:.10f}\n' for s, (x, y, z) in zip(sym, frac)))
    k, sh = kmesh
    lines.append(f'K_POINTS automatic\n{k} {k} {k} {sh} {sh} {sh}\n')
    return ''.join(lines)


def run(cmd):
    return subprocess.run(cmd, shell=True).returncode


def final_energy(out):
    """Total energy (eV) of the last SCF, and the smearing -TS term (eV)."""
    e = re.findall(r'^!\s+total energy\s+=\s+(-?[\d.]+)', out, re.M)
    ts = re.findall(r'smearing contrib\. \(-TS\)\s+=\s+(-?[\d.]+)', out)
    return float(e[-1]) * RY, (float(ts[-1]) * RY if ts else 0.0)


def final_positions(out, nat):
    blk = out.rsplit('ATOMIC_POSITIONS (crystal)', 1)[1].splitlines()[1:nat + 1]
    sym = [l.split()[0] for l in blk]
    frac = np.array([[float(v) for v in l.split()[1:4]] for l in blk])
    return frac, sym


def potential_grid(tag, wd, np_):
    """V_bare + V_H (pp.x plot_num 11) on the FFT grid, stored as <tag>.pot.npz (float32, eV) so that any charge-correction
    scheme (FNV planar averages, Kumagai-Oba site potentials) can be redone later. Returns the three planar averages (eV)."""
    qe, mpi, _ = env()
    pp = (f"&inputpp\n  prefix='{tag}', outdir='./tmp_{tag}', filplot='{tag}.pot', plot_num=11\n/\n"
          f"&plot\n  iflag=3, output_format=6, fileout='{tag}.cube', nfile=1, filepp(1)='{tag}.pot', weight(1)=1.0\n/\n")
    open(os.path.join(wd, f'{tag}.pp.in'), 'w').write(pp)
    run(f'cd {wd} && {mpi} -np {np_} {qe}/pp.x -in {tag}.pp.in > {tag}.pp.out 2>&1')
    from ase.io.cube import read_cube_data
    data, atoms = read_cube_data(os.path.join(wd, f'{tag}.cube'))
    data = data * RY
    np.savez_compressed(os.path.join(wd, f'{tag}.pot.npz'), V=data.astype(np.float32), cell=atoms.cell.array)
    for f in (f'{tag}.cube', f'{tag}.pot'):
        os.remove(os.path.join(wd, f))
    return [data.mean(axis=(1, 2)).tolist(), data.mean(axis=(0, 2)).tolist(), data.mean(axis=(0, 1)).tolist()]


def vbm_from_bulk(out):
    """The Fermi level (eV) printed by pw.x. With smearing in an insulator this lies in the gap, NOT at the VBM (see the module
    docstring); kept under the stored key `fermi_eV` only."""
    m = re.findall(r'the Fermi energy is\s+(-?[\d.]+)', out)
    return float(m[-1]) if m else None


KREF = (2, 1)     # k mesh of the relaxations: 2x2x2 Monkhorst-Pack, shifted


def tag_for(name, N, q, kmesh=KREF, on_relaxed=False):
    t = f'{name}_{8 * N ** 3}_q{q:+d}'
    if tuple(kmesh) != KREF or on_relaxed:
        t += f"_k{kmesh[0]}{'s' if kmesh[1] else 'g'}" + ('_sp' if on_relaxed else '')
    return t


def do_one(name, N, q, kmesh, np_, nk, work, seed=0, on_relaxed=False):
    """Relax one defect (or SCF the bulk). on_relaxed: single point with this k mesh on the KREF-relaxed geometry."""
    wd = os.path.join(work, f'N{N}')
    os.makedirs(wd, exist_ok=True)
    tag = tag_for(name, N, q, kmesh, on_relaxed)
    res_file = os.path.join(wd, f'{tag}.json')
    if os.path.exists(res_file):
        return json.load(open(res_file))
    qe, mpi, _ = env()
    frac, sym = build(name, N, seed)
    calc = 'scf' if name == 'bulk' else 'relax'
    if on_relaxed and name != 'bulk':
        ref = os.path.join(wd, f'{tag_for(name, N, q)}.json')
        if not os.path.exists(ref):
            raise SystemExit(f'{tag}: needs the relaxed {os.path.basename(ref)} first')
        r0 = json.load(open(ref))
        frac, sym, calc = np.array(r0['frac_final']), r0['symbols'], 'scf'
    open(os.path.join(wd, f'{tag}.in'), 'w').write(pw_input(tag, frac, sym, N, q, kmesh, calc))
    prev = os.path.join(wd, f'{tag}.out')
    if os.path.exists(prev):            # a killed relax restarts from its last positions
        txt = open(prev).read()
        if 'ATOMIC_POSITIONS (crystal)' in txt:
            frac, sym = final_positions(txt, len(sym))
            k = 0
            while os.path.exists(prev + f'.prev{k}'):
                k += 1
            shutil.move(prev, prev + f'.prev{k}')
            open(os.path.join(wd, f'{tag}.in'), 'w').write(pw_input(tag, frac, sym, N, q, kmesh, calc))
    nk = 1 if name == 'bulk' else nk     # the symmetric bulk cell can have fewer k points than pools
    rc = run(f'cd {wd} && nice -n 5 {mpi} -np {np_} {qe}/pw.x -nk {nk} -in {tag}.in > {tag}.out 2>&1')
    out = open(prev).read()
    ok = ('JOB DONE' in out) and (calc == 'scf' or 'bfgs converged' in out or 'End final coordinates' in out)
    if not ok:
        raise SystemExit(f'{tag}: pw.x did not finish (rc={rc}); see {prev}')
    E, ts = final_energy(out)
    res = dict(tag=tag, name=name, N=N, q=q, kmesh=list(kmesh), calc=calc, E_eV=E, minusTS_eV=ts, n_e=n_electrons(sym, q),
               symbols=sym, n_P=sym.count('P'), n_Si=sym.count('Si'), fermi_eV=vbm_from_bulk(out),
               total_mag=(re.findall(r'total magnetization\s+=\s+(-?[\d.]+)', out) or [None])[-1])
    if name != 'bulk':
        res['frac_final'] = final_positions(out, len(sym))[0].tolist()
    res['vavg'] = potential_grid(tag, wd, np_)
    shutil.rmtree(os.path.join(wd, f'tmp_{tag}'), ignore_errors=True)
    json.dump(res, open(res_file, 'w'))
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--list', action='store_true')
    ap.add_argument('--run', nargs='*', default=[], help='name:N:q items, e.g. bulk:2:0 Ps:2:1 V:2:-2')
    ap.add_argument('--k', type=int, default=2)
    ap.add_argument('--kshift', type=int, default=1)
    ap.add_argument('--np', type=int, default=4)
    ap.add_argument('--nk', type=int, default=4)
    ap.add_argument('--seed', type=int, default=0)
    ap.add_argument('--on-relaxed', action='store_true', help='single points on the 2x2x2-relaxed geometries (k convergence)')
    ap.add_argument('--work', default=os.path.expanduser('~/work/pcc_fp'))
    a = ap.parse_args()
    if a.list:
        for k, v in CATALOGUE.items():
            print(k, v)
        return
    bad = []
    for item in a.run:
        name, N, q = item.split(':')
        try:
            r = do_one(name, int(N), int(q), (a.k, a.kshift), a.np, a.nk, os.path.expanduser(a.work), a.seed, a.on_relaxed)
        except SystemExit as e:           # one failed relax must not stop the others
            print(f'FAILED {item}: {e}', flush=True)
            bad.append(item)
            continue
        print(f"{r['tag']}: E = {r['E_eV']:.5f} eV, -TS = {r['minusTS_eV'] * 1e3:.2f} meV, n_e = {r['n_e']}, mag = {r['total_mag']}",
              flush=True)
    if bad:
        print('failed:', ' '.join(bad), flush=True)


if __name__ == '__main__':
    sys.exit(main())
