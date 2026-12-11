"""G0W0@PBE quasiparticle shifts of the bulk band edges, to correct the PBE band edges from qe_slab_ip.py (2026-12-11).

Why: qe_slab_ip.py aligns each material to vacuum with PBE, Ev_vac = [Ev - Vbar]_bulk + (Vmacro_mid - V_vac)_slab.
The slab term is a ground-state (charge-density) quantity, which PBE gets about right. The bulk term is a band energy,
which PBE does not: for Si it puts the VBM roughly 0.4-0.5 eV too high, for heavy-element chalcogenides less. The fix
(the standard one: Van de Walle & Martin; Shaltaf, Rignanese, Gonze & Pasquarello PRL 2008; Chen & Pasquarello) is to
add the quasiparticle correction of each edge from a bulk GW calculation:
    Ev_vac(GW) = Ev_vac(PBE) + dEv,   dEv = E_QP - E_KS of the VBM state  (absolute, same average potential)
    Ec_vac(GW) = Ec_vac(PBE) + dEc.
GW here: one-shot G0W0 on PBE, Godby-Needs plasmon pole, Bruneval-Gonze terminator for the band sum, random-integration
(RIM) treatment of the q->0 Coulomb singularity; scalar-relativistic (SOC is already in Ev_vac via dSOC from qe_slab_ip).
Absolute shifts converge more slowly than gaps (bands, cutoff), so the run also reports the QP gap as a check against the
literature (Si G0W0@PBE: about 1.1-1.2 eV).

Caveat built in: PBE closes or inverts the gaps of Ge, InAs and SnTe. G0W0 on a metallic or inverted PBE start is not
meaningful (wrong occupations, no screening gap), so for those the script refuses unless --force is given; they need a
hybrid (HSE) start or a self-consistent scheme instead.

Usage: python yambo_edge_shift.py --mat Si [--k 6] [--nbnd 150] [--np 2]. Steps skip when their output exists (resumable).
Output: <work>/<mat>/gw_edges.json, merged into ../results/dft_gw_edges.json.
"""
from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import qe_slab_ip as Q                                          # noqa: E402

RESULTS = os.path.join(os.path.dirname(HERE), 'results', 'dft_gw_edges.json')
DEFAULTS = {  # k grid (Gamma-centred, includes Gamma and L), bands for the GW sums
    'Si': (6, 150), 'Ge': (6, 200), 'InAs': (6, 200), 'SnTe': (6, 200),
    'Bi2Se3': (4, 300), 'Bi2Te3': (4, 300), 'Sb2Te3': (4, 300), 'SrSn2As2': (4, 300)}
SMALL_GAP = {'Ge', 'InAs'}                                      # PBE gap closed (SnTe: PBE gap 0.42 eV SR, fine)
SYM = ', force_symmorphic=.true.'                               # p2y rejects non-symmorphic operations (diamond)
ECUT_GW = 60.0                                                  # Ry: QP shifts are differences; 60 Ry is ample for them


def log(*a):
    print(time.strftime('%F %T'), *a, flush=True)


def sh(cmd, out):
    log('run:', cmd)
    with open(out, 'a') as f:
        subprocess.run(cmd, shell=True, check=True, stdout=f, stderr=subprocess.STDOUT)


def setv(s, key, val):
    new, n = re.subn(rf'^(\s*{key}\s*=).*$', rf'\g<1> {val}', s, flags=re.M)
    assert n, key
    return new


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--mat', required=True)
    ap.add_argument('--k', type=int)
    ap.add_argument('--nbnd', type=int)
    ap.add_argument('--xcut', type=float, default=8.0, help='screening cutoff NGsBlkXp (Ry)')
    ap.add_argument('--np', type=int, default=2)
    ap.add_argument('--force', action='store_true')
    ap.add_argument('--results', default=RESULTS, help='json to merge into (convergence runs use their own)')
    ap.add_argument('--work', default=os.path.join(os.environ.get('DMT_WORK', os.path.expanduser('~/work')), 'interfaces', 'gw'))
    a = ap.parse_args()
    mat = a.mat
    if mat in SMALL_GAP and not a.force:
        sys.exit(f'{mat}: PBE gap closed/inverted; G0W0@PBE is not meaningful here (use --force to run anyway)')
    Q.ensure_mat(mat)
    k, nbnd = DEFAULTS.get(mat, (4, 300))
    k = a.k or k; nbnd = a.nbnd or nbnd
    qe, mpi, _ = Q.env()
    yb = os.environ.get('YAMBO_BIN', os.path.expanduser('~/opt/yambo_src/yambo-5.2.4-sio/bin'))
    wd = os.path.join(a.work, mat, f'k{k}_nb{nbnd}'); os.makedirs(wd, exist_ok=True)
    os.chdir(wd)
    Q.ECUT = ECUT_GW
    B = Q.bulk_cell(mat)
    ne = int(round(sum(Q.zval(e) for e in B.get_chemical_symbols())))
    nocc = ne // 2
    run_mpi = f'{mpi} -np {a.np}'

    # 1. QE scf (charge density) and nscf (nbnd bands, wave functions written for p2y), scalar-relativistic, prefix 'gw'
    if not os.path.exists('scf.done'):
        open('scf.in', 'w').write(Q.pw_text('gw', B, (k, k, k), extra_sys=SYM))
        sh(f'{run_mpi} {qe}/pw.x -nk {a.np} -in scf.in > scf.out 2>&1', 'log.txt'); open('scf.done', 'w').close()
    if not os.path.exists('nscf.done'):
        t = Q.pw_text('gw', B, (k, k, k), calc='nscf', extra_sys=f', nbnd={nbnd}' + SYM)
        t = t.replace("disk_io='nowf'", "disk_io='low'").replace('mixing_ndim=12', 'mixing_ndim=12, diago_full_acc=.true.')
        open('nscf.in', 'w').write(t)
        sh(f'{run_mpi} {qe}/pw.x -nk {a.np} -in nscf.in > nscf.out 2>&1', 'log.txt'); open('nscf.done', 'w').close()

    # 2. Yambo database; T = 0 (the default 300 K smears small gaps)
    if not os.path.exists('SAVE/ns.db1'):
        sh(f'cd tmp_gw/gw.save && {yb}/p2y > ../../p2y.out 2>&1 && rm -rf ../../SAVE && mv SAVE ../../', 'log.txt')
        sh('rm -f tmp_gw/gw.save/wfc*.dat', 'log.txt')          # SAVE holds its own copy; the disk is small
    if not os.path.exists('r_setup'):
        sh(f'{yb}/yambo -i -V gen -Q -F setup.in', 'log.txt')
        s = open('setup.in').read() + 'ElecTemp= 0.0 eV\nBoseTemp= 0.0 eV\n'
        open('setup.in', 'w').write(s)
        sh(f'{yb}/yambo -F setup.in', 'log.txt')
    nk = int(re.search(r'IBZ K-points\s*:\s*(\d+)', open('r_setup').read()).group(1))

    # 3. G0W0: plasmon pole, Newton solver, RIM, BG terminator; QP for the last VB and first CB at every k
    job = f'gw_x{a.xcut:g}'
    gin = f'{job}.in'
    if not os.path.exists(gin):
        sh(f'{yb}/yambo -F {gin} -p p -g n -r -V qp -V par -Q', 'log.txt')
        s = open(gin).read()
        s = setv(s, 'RandQpts', '1000000'); s = setv(s, 'RandGvec', '1   RL')
        s = setv(s, 'NGsBlkXp', f'{a.xcut}  Ry'); s = setv(s, 'PPAPntXp', '27.21138 eV')
        s = setv(s, 'GTermKind', '"BG"'); s = setv(s, 'DysSolver', '"n"')
        s += 'ElecTemp= 0.0 eV\nBoseTemp= 0.0 eV\n'
        if a.np > 1:
            s = setv(s, 'X_and_IO_ROLEs', '"q g k c v"'); s = setv(s, 'X_and_IO_CPU', f'"1 1 1 {a.np} 1"')
            s = setv(s, 'DIP_ROLEs', '"k c v"'); s = setv(s, 'DIP_CPU', f'"1 {a.np} 1"')
            s = setv(s, 'SE_ROLEs', '"q qp b"'); s = setv(s, 'SE_CPU', f'"1 1 {a.np}"')
        s = re.sub(r'(%\s*BndsRnXp\s*\n)\s*\d+\s*\|\s*\d+\s*\|', rf'\g<1>  1 | {nbnd} |', s)
        s = re.sub(r'(%\s*GbndRnge\s*\n)\s*\d+\s*\|\s*\d+\s*\|', rf'\g<1>  1 | {nbnd} |', s)
        s = re.sub(r'(%\s*LongDrXp\s*\n).*\n', r'\g<1> 1.000000 | 1.000000 | 1.000000 |\n', s)
        s = re.sub(r'(%\s*QPkrange.*\n).*\n', rf'\g<1>  1| {nk}| {nocc}| {nocc + 1}|\n', s)
        open(gin, 'w').write(s)
    if not os.path.exists(f'o-{job}.qp'):
        sh(f'{run_mpi} {yb}/yambo -F {gin} -J {job} > {job}.out 2>&1', 'log.txt')

    # 4. edges: the VBM is the k with the highest KS energy of band nocc, the CBM the lowest of band nocc+1
    rows = np.array([[float(x) for x in l.split()[:5]] for l in open(f'o-{job}.qp')
                     if l.strip() and not l.lstrip().startswith('#')])
    kv, bv, e0, de = rows[:, 0].astype(int), rows[:, 1].astype(int), rows[:, 2], rows[:, 3]
    V = bv == nocc; C = bv == nocc + 1
    iv = np.where(V)[0][np.argmax(e0[V])]; ic = np.where(C)[0][np.argmin(e0[C])]
    res = dict(mat=mat, method='G0W0@PBE (scalar-rel.), Godby-Needs PPA, BG terminator, RIM; QE 7.3.1 + Yambo 5.2.4',
               k=k, nbnd=nbnd, xcut_Ry=a.xcut, ecut_Ry=ECUT_GW, nocc=nocc, nk_ibz=nk,
               k_vbm=int(kv[iv]), k_cbm=int(kv[ic]), dEv=float(de[iv]), dEc=float(de[ic]),
               gap_pbe=float(e0[ic] - e0[iv]), gap_qp=float(e0[ic] + de[ic] - e0[iv] - de[iv]),
               dEv_minmax=[float(de[V].min()), float(de[V].max())])
    json.dump(res, open('gw_edges.json', 'w'), indent=1)
    allr = json.load(open(a.results)) if os.path.exists(a.results) else {}
    allr[mat] = res
    json.dump(allr, open(a.results, 'w'), indent=1)
    log(json.dumps(res))
    # keep the QP table and inputs, drop the big wave-function files
    sh('rm -rf tmp_gw/gw.save/wfc*.dat SAVE', 'log.txt')   # SAVE (Yambo wave functions, ~0.3 GB) is regenerable


if __name__ == '__main__':
    main()
