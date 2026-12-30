"""Wavefunction check for phonon_auger.py: Coulomb matrix elements from Wannier-interpolated Bloch functions against the same
elements from Quantum ESPRESSO wavefunctions computed directly at the same k (no interpolation), for Auger triples drawn as in
the Monte Carlo. Reports, per valley class, the ratio of the bracket [|md-mx|^2 + |md|^2 + |mx|^2] (Wannier / QE) and the
overlaps |<psi_QE|psi_W>| of the four states.

Run: python auger/check_wfc_route.py --n 30 --np 8 [--cls xy]
"""
from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import phonon_auger as pa  # noqa: E402
from direct_eeh import ROT, KB, fermi, electron_pool, hole_pool, solve_ef, draw, Grid, matrix_elements  # noqa: E402
from si_bands import read_wfc  # noqa: E402

BOHR = 0.529177210903


def nscf(kpts, wdir, wd, np_, nbnd=10):
    os.makedirs(os.path.join(wd, 'si.save'), exist_ok=True)
    for f in ('charge-density.dat', 'data-file-schema.xml', 'Si_ONCV_PBE-1.0.upf'):
        shutil.copy(os.path.join(wdir, 'si.save', f), os.path.join(wd, 'si.save', f))
    inp = open(os.path.join(wdir, 'scf.in')).read().replace("'scf'", "'nscf'")
    inp = inp.replace('ecutwfc=40', f'ecutwfc=40, nbnd={nbnd}, nosym=.true., noinv=.true.')
    inp = inp.replace('conv_thr=1d-12', 'conv_thr=1d-12, diago_full_acc=.true.')
    tpa = 2 * np.pi / (10.2631 * BOHR)
    inp = inp.split('K_POINTS')[0] + f'K_POINTS tpiba\n{len(kpts)}\n' + ''.join('%.12f %.12f %.12f 1\n' % tuple(k / tpa) for k in kpts)
    open(os.path.join(wd, 'nscf.in'), 'w').write(inp)
    cmd = f"cd {wd} && OMP_NUM_THREADS=1 {os.environ.get('DMT_MPIRUN', 'mpirun')} -np {np_} {os.environ['QE_BIN']}/pw.x -nk {np_} -in nscf.in > nscf.out 2>&1"
    subprocess.run(cmd, shell=True, check=True)
    return os.path.join(wd, 'si.save')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--wdir', default=os.path.expandvars('$DMT_WORK/pcc_fp/epw_si12'))
    ap.add_argument('--n', type=int, default=30)
    ap.add_argument('--np', type=int, default=8)
    ap.add_argument('--T', type=float, default=300.0)
    ap.add_argument('--dens', type=float, default=1e18)
    ap.add_argument('--eg', type=float, default=1.1245)
    ap.add_argument('--seed', type=int, default=3)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    AM = pa.AugerModel(a.wdir, a.eg)
    kT = KB * a.T
    ke, Ee, vole = electron_pool(AM, 100000, 0.30, 0.16, rng)
    kh, Eh, _ = hole_pool(AM, 100000, 0.30, rng)
    ef, _ = solve_ef(Ee, vole, a.dens, a.T)
    fe, fh = fermi((Ee - ef) / kT), np.exp(np.minimum(Eh, 0) / kT)
    grid = Grid(32)
    for cls in ('xx', 'xy'):
        i1, b1 = draw(fe, a.n, rng); i2, b2 = draw(fe, a.n, rng); i3, b3 = draw(fh, a.n, rng)
        k1, k2, k3 = ke[i1], ke[i2] @ ROT[cls].T, kh[i3]
        k4 = k1 + k2 - k3
        kl = np.vstack([np.vstack([k1[t], k2[t], k3[t], k4[t]]) for t in range(a.n)])
        save = nscf(kl, a.wdir, os.path.expandvars(f'$DMT_WORK/pcc_fp/wfcheck_{cls}'), a.np)
        ratios, ovl = [], []
        for t in range(a.n):
            wf = [read_wfc(os.path.join(save, f'wfc{4 * t + i + 1}.dat')) for i in range(4)]
            bvec = wf[0]['b'] / BOHR
            n1, n2, n3 = pa.NV + b1[t], pa.NV + b2[t], 1 + b3[t]
            S = [AM.state(k) for k in (k1[t], k2[t], k3[t], k4[t])]
            for j in range(pa.NC):
                n4 = pa.NV + j
                qe = matrix_elements(wf, n1, n2, n3, [n4], k1[t], k2[t], k3[t], grid, bvec, 0.0, 11.7)[0]
                u1, u2, u3, u4 = S[0]['u'][n1], S[1]['u'][n2], S[2]['u'][n3], S[3]['u'][n4]
                md = pa.coul(AM.W(k1[t] - k3[t], 0, 11.7), AM.rho(u3, u1), AM.flip(AM.rho(u4, u2)))
                mx = pa.coul(AM.W(k2[t] - k3[t], 0, 11.7), AM.rho(u3, u2), AM.flip(AM.rho(u4, u1)))
                wn = abs(md - mx) ** 2 + abs(md) ** 2 + abs(mx) ** 2
                ratios.append((wn, qe))
            for i, (s, n) in enumerate(zip(S, (n1, n2, n3, pa.NV))):
                uq = grid.u(wf[i], n)                               # QE u on the 32^3 grid, same normalisation
                ovl.append(abs(np.vdot(uq.ravel(), s['u'][n].ravel())) / uq.size)
        r = np.array(ratios)
        good = r[:, 1] > 1e-3 * r[:, 1].max()
        print(f'{cls}: sum(Wannier)/sum(QE) = {r[:, 0].sum() / r[:, 1].sum():.4f}; median ratio {np.median(r[good, 0] / r[good, 1]):.4f}; '
              f'overlaps min {min(ovl):.4f} median {np.median(ovl):.5f}', flush=True)


if __name__ == '__main__':
    main()
