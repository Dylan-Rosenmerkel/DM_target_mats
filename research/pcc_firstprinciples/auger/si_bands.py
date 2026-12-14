"""Si band energies at arbitrary k from a Wannier90 tight-binding Hamiltonian (hr.dat + wsvec.dat, minimal-distance
replica correction exactly as Wannier90 applies it with use_ws_distance = T), and a reader for Quantum ESPRESSO wfcN.dat files.

Conventions: Cartesian k in 1/A; fcc lattice of QE ibrav=2: a1 = a/2(-1,0,1), a2 = a/2(0,1,1), a3 = a/2(-1,1,0).
H_mn(k) = sum_R sum_T exp(i k.(R+T)) H_mn(R) / (ndeg(R) N_T(R,m,n)),  T over the wsvec shifts of (R, m, n).
"""
from __future__ import annotations

import numpy as np
from scipy.io import FortranFile

A_EXP = 5.431          # A; the lattice of the Wannier/EPW Si data ($DMT_WORK/epw/Si*, celldm 10.2631 bohr)
BOHR = 0.529177210903


def fcc_lattice(a=A_EXP):
    return 0.5 * a * np.array([[-1., 0, 1], [0, 1, 1], [-1, 1, 0]])


class WannierBands:
    def __init__(self, hr_file, wsvec_file, a=A_EXP, drop=0.0):
        self.lat = fcc_lattice(a)
        lines = open(hr_file).read().splitlines()
        nw, nr = int(lines[1]), int(lines[2])
        deg, i = [], 3
        while len(deg) < nr:
            deg += [int(x) for x in lines[i].split()]
            i += 1
        H = {}
        for ir in range(nr):
            for l in lines[i + ir * nw * nw: i + (ir + 1) * nw * nw]:
                p = l.split()
                R = (int(p[0]), int(p[1]), int(p[2]))
                H.setdefault(R, np.zeros((nw, nw), complex))[int(p[3]) - 1, int(p[4]) - 1] = float(p[5]) + 1j * float(p[6])
        Rlist = list(H.keys())
        assert len(Rlist) == nr
        ndeg = dict(zip(Rlist, deg))   # hr.dat lists R in the same order as the degeneracies
        # wsvec: "R1 R2 R3 m n" / N / N lines of T (lattice units)
        ws = {}
        wl = open(wsvec_file).read().splitlines()[1:]
        j = 0
        while j < len(wl):
            p = wl[j].split()
            if not p:
                j += 1
                continue
            key = (int(p[0]), int(p[1]), int(p[2]), int(p[3]) - 1, int(p[4]) - 1)
            n = int(wl[j + 1])
            ws[key] = [tuple(int(x) for x in wl[j + 2 + t].split()) for t in range(n)]
            j += 2 + n
        acc = {}
        for R, M in H.items():
            for m in range(nw):
                for n in range(nw):
                    if abs(M[m, n]) <= drop:
                        continue
                    Ts = ws.get((R[0], R[1], R[2], m, n), [(0, 0, 0)])
                    for T in Ts:
                        D = (R[0] + T[0], R[1] + T[1], R[2] + T[2])
                        acc.setdefault(D, np.zeros((nw, nw), complex))[m, n] += M[m, n] / (ndeg[R] * len(Ts))
        self.D = np.array(list(acc.keys()), float)          # lattice units
        self.HD = np.array(list(acc.values()))              # (ND, nw, nw)
        self.Dcart = self.D @ self.lat                      # A
        self.nw = nw
        self.HDflat = self.HD.reshape(len(self.D), -1)

    def hk(self, k):
        ph = np.exp(1j * (np.atleast_2d(k) @ self.Dcart.T))          # (N, ND)
        return (ph @ self.HDflat).reshape(-1, self.nw, self.nw)

    def eig(self, k, batch=4000, vectors=False):
        k = np.atleast_2d(k)
        out = np.empty((len(k), self.nw))
        for s in range(0, len(k), batch):
            Hk = self.hk(k[s:s + batch])
            Hk = 0.5 * (Hk + np.conj(np.transpose(Hk, (0, 2, 1))))
            out[s:s + batch] = np.linalg.eigvalsh(Hk)
        return out


def read_wfc(path):
    """QE (>= 6.4, non-HDF5) wfcN.dat: returns dict(xk (Cartesian, 1/bohr), b (rows b_i, 1/bohr), mill (ng,3) Miller indices
    on b, evc (nbnd, npol*ng), normalised so that sum_G |c_G|^2 = 1)."""
    f = FortranFile(path, 'r')
    rec = f.read_record(np.dtype('i4'), np.dtype(('f8', 3)), np.dtype('i4'), np.dtype('i4'), np.dtype('f8'))
    ik, xk, ispin, gamma_only, scalef = rec[0][0], np.ravel(rec[1]), rec[2][0], rec[3][0], rec[4][0]
    ngw, igwx, npol, nbnd = f.read_ints(np.int32)
    b = f.read_reals(np.float64).reshape(3, 3)
    mill = f.read_ints(np.int32).reshape(igwx, 3)
    evc = np.array([f.read_reals(np.complex128) for _ in range(nbnd)])
    f.close()
    return dict(ik=int(ik), xk=np.array(xk), ispin=int(ispin), gamma_only=bool(gamma_only), scalef=float(scalef),
                npol=int(npol), nbnd=int(nbnd), b=b, mill=mill, evc=evc)
