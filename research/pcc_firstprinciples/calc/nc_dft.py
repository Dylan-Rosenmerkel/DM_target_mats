"""Conduction-band effective density of states N_c(T) of Si directly from DFT (no Wannier interpolation, no effective mass).

    N_c(T) = 2 (spin) x 6 (valleys) x int_valley d^3k/(2 pi)^3 exp[-(E_c(k) - E_cbm)/kT]

over the two lowest conduction bands (they meet at X), one valley = the +x half-box kx in [0.5, 1] 2pi/a (the X plane separates
the +x and -x pockets), |ky|, |kz| <= 0.2 2pi/a. Energies from a pw.x nscf (PBE, SG15, 40 Ry: the EPW setup's scf charge) on a
uniform grid in the irreducible part (ky, kz >= 0, kz >= ky), cubic-spline interpolated onto a fine mesh for the integral.
The masses m_l, m_t come from the same energies (parabolic fit within 5 meV of the minimum). The 8^3 / 16^3 Wannier models give
m_l = 0.36 / 1.20 because the valley falls between their grid points; DFT itself is the reference here.

Run (queue): python calc/nc_dft.py --scf $DMT_WORK/pcc_fp/epw_si12 --np 4  -> results/nc_dft.json
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import xml.etree.ElementTree as ET

import numpy as np
from scipy.interpolate import RegularGridInterpolator

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, '..', 'results')
HA_EV = 27.211386245988
KB = 8.617333262e-5
ALAT_BOHR = 10.2631
A_CM = ALAT_BOHR * 0.529177210903e-8
HB2M = 7.619964 / 2          # hbar^2/(2 m0) in eV A^2
TPA = 2 * np.pi / (ALAT_BOHR * 0.529177210903)   # 2pi/a in 1/A
DK = 0.0125
KX = np.round(np.arange(0.50, 1.0 + 1e-9, DK), 6)
KT = np.round(np.arange(0.0, 0.20 + 1e-9, DK), 6)


def kpoints():
    return [(x, y, z) for x in KX for i, y in enumerate(KT) for z in KT[i:]]


def run_nscf(scf, wd, np_, pseudo):
    os.makedirs(os.path.join(wd, 'si.save'), exist_ok=True)
    for f in ('charge-density.dat', 'data-file-schema.xml'):
        shutil.copy(os.path.join(scf, 'si.save', f), os.path.join(wd, 'si.save', f))
    ks = kpoints()
    inp = f"""&control calculation='nscf', prefix='si', pseudo_dir='{pseudo}', outdir='./' /
&system ibrav=2, celldm(1)={ALAT_BOHR}, nat=2, ntyp=1, ecutwfc=40, nbnd=8, nosym=.true. /
&electrons conv_thr=1d-10, diago_full_acc=.true. /
ATOMIC_SPECIES
  Si 28.0855 Si_ONCV_PBE-1.0.upf
ATOMIC_POSITIONS alat
  Si 0.00 0.00 0.00
  Si 0.25 0.25 0.25
K_POINTS tpiba
{len(ks)}
""" + '\n'.join(f'{x:.6f} {y:.6f} {z:.6f} 1.0' for x, y, z in ks) + '\n'
    open(os.path.join(wd, 'nscf.in'), 'w').write(inp)
    cmd = f"{os.environ['DMT_MPIRUN']} -n {np_} {os.environ['QE_BIN']}/pw.x -nk {np_} -in nscf.in > nscf.out"
    subprocess.run(cmd, shell=True, cwd=wd, check=True)


def read_eigs(wd):
    root = ET.parse(os.path.join(wd, 'si.save', 'data-file-schema.xml')).getroot()
    ks, es = [], []
    for kse in root.iter('ks_energies'):
        ks.append([float(x) for x in kse.find('k_point').text.split()])
        es.append([float(x) * HA_EV for x in kse.find('eigenvalues').text.split()])
    return np.array(ks), np.array(es)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--scf', required=True)
    ap.add_argument('--work', default=None)
    ap.add_argument('--np', type=int, default=4)
    ap.add_argument('--fine', type=int, default=4, help='refinement of the spline mesh')
    a = ap.parse_args()
    wd = a.work or os.path.join(os.path.dirname(a.scf.rstrip('/')), 'nc_dft')
    pseudo = os.path.join(os.environ['DMT_REPO'], 'dft', 'Si_epw', 'pseudo')
    if not os.path.exists(os.path.join(wd, 'nscf.done')):
        run_nscf(a.scf, wd, a.np, pseudo)
        open(os.path.join(wd, 'nscf.done'), 'w').close()
    ks, es = read_eigs(wd)
    nv = 4
    # rebuild the full (kx, ky, kz >= 0) grid from the kz >= ky wedge
    idx = {tuple(np.round(k, 5)): i for i, k in enumerate(ks)}
    out = {}
    E = np.empty((2, len(KX), len(KT), len(KT)))
    for ix, x in enumerate(KX):
        for iy, y in enumerate(KT):
            for iz, z in enumerate(KT):
                key = (round(x, 5), round(min(y, z), 5), round(max(y, z), 5))
                E[:, ix, iy, iz] = es[idx[key], nv:nv + 2]
    ecbm_grid = E[0].min()
    # minimum along Delta and masses (parabolic fits near the minimum)
    line = E[0, :, 0, 0]
    i0 = int(np.argmin(line))
    sl = slice(max(i0 - 3, 0), min(i0 + 4, len(KX)))
    p = np.polyfit(KX[sl] * TPA, line[sl], 2)
    k0 = -p[1] / (2 * p[0]); ecbm = np.polyval(p, k0)
    ml = HB2M / p[0]
    # transverse: E(k0, kt, 0) on the grid point nearest the minimum
    pt = np.polyfit((KT[:4] * TPA) ** 2, E[0, i0, :4, 0], 1)
    mt = HB2M / pt[0]
    # spline onto a fine mesh, Boltzmann integral (full ky, kz range by symmetry x4)
    f = a.fine
    fx = np.linspace(KX[0], KX[-1], (len(KX) - 1) * f + 1)
    ft = np.linspace(KT[0], KT[-1], (len(KT) - 1) * f + 1)
    X, Y, Z = np.meshgrid(fx, ft, ft, indexing='ij')
    pts = np.stack([X, Y, Z], -1).reshape(-1, 3)
    Ef = [RegularGridInterpolator((KX, KT, KT), E[b], method='cubic')(pts).reshape(X.shape) for b in range(2)]
    wx = np.full(len(fx), fx[1] - fx[0]); wx[[0, -1]] *= 0.5
    wt = np.full(len(ft), ft[1] - ft[0]); wt[[0, -1]] *= 0.5
    w3 = wx[:, None, None] * wt[None, :, None] * wt[None, None, :]
    res = dict(note=__doc__.strip().split('\n')[0], ecbm_eV=ecbm, k_cbm_over_X=k0 / TPA, ml=ml, mt=mt,
               mdos_parabolic=(ml * mt * mt) ** (1 / 3), E_X_minus_CBM_meV=1e3 * (line[-1] - ecbm), T={})
    for T in (100.0, 135.0, 185.0, 250.0, 300.0):
        kT = KB * T
        s = sum(np.sum(w3 * np.exp(-(Eb - ecbm) / kT)) for Eb in Ef) * 4          # ky, kz signs
        nc = 2 * 6 * s / A_CM ** 3                                                  # d^3k = (2pi/a)^3 dkappa^3 / (2pi)^3
        md = (nc / 2.5094e19 / (T / 300) ** 1.5) ** (2 / 3)                          # Nc = 2 (m kT/2 pi hbar^2)^1.5: 2.5094e19 at m0, 300 K
        edge = max(np.exp(-(Ef[0][0] - ecbm) / kT).max(), np.exp(-(Ef[0][:, -1] - ecbm) / kT).max(),
                   np.exp(-(Ef[0][:, :, -1] - ecbm) / kT).max())
        res['T'][f'{T:.0f}'] = dict(Nc=nc, mdos_6valley=md, mdos_per_valley=md / 6 ** (2 / 3), box_edge_weight=float(edge),
                                    Nc_cce=2.8e19 * (T / 300) ** 1.5, Nc_green=2.86e19 * (T / 300) ** 1.5)
    res['benchmarks'] = dict(ml=0.9163, mt=0.1905, Nc300_green=2.86e19, Nc300_cce=2.8e19)
    os.makedirs(RES, exist_ok=True)
    json.dump(res, open(os.path.join(RES, 'nc_dft.json'), 'w'), indent=1)
    print(json.dumps(res, indent=1))


if __name__ == '__main__':
    main()
