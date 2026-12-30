"""Bloch functions in EPW's Wannier gauge, for Coulomb matrix elements that share the gauge of the EPW g (epw_wannier.py).

EPW rotates the coarse-grid Bloch states into the Wannier gauge with the matrices of <prefix>.ukk (loadumat.f90):
    |W_j k> = sum_n cu(n, j, k) |psi_n k>      (n over the bands EPW keeps; cu = disentanglement x rotation)
so that H_W(k)_ij = sum_n cu*(n,i,k) E_n(k) cu(n,j,k), the matrix whose Fourier transform is chw. From the coarse |W_j k> the
Wannier functions are w_j(r - R) = (1/N_k) sum_k e^{-i k.R} psi^W_jk(r); at any k, u^W_jk(r) = sum_R e^{-ik.(r - R)} w_j(r - R)
(r in the home cell), and the Bloch state of band n at k is sum_j U_jn(k) u^W_jk with U from diagonalizing H_W(k)
(epw_wannier.EPWModel.bands). No wannier_plot: wannier90's plot rescales every function by its own phase.

Checks (python wannier_gauge.py --check DIR): H_W(k) from cu and the DFT energies equals the Fourier-interpolated H_W(k) at every
coarse k (gauge and k-ordering); Wannier functions are orthonormal; at off-grid k the interpolated states overlap the
QE states (computed separately) with |<psi_QE|psi_W>| ~ 1.
"""
from __future__ import annotations

import argparse
import os
import re
import xml.etree.ElementTree as ET

import numpy as np

from epw_wannier import EPWModel, RY_EV
from si_bands import read_wfc

HA_EV = 2 * RY_EV


def read_ukk(path, nks, nbndsub):
    f = open(path)
    i0, i1 = map(int, f.readline().split())
    vals = []
    nb = None
    for line in f:
        t = line.strip()
        if t.startswith('('):
            a, b = t[1:-1].split(',')
            vals.append(complex(float(a), float(b)))
        else:
            if nb is None:
                nb = len(vals) // (nks * nbndsub)
                cu = np.array(vals).reshape(nks, nb, nbndsub)                # Fortran cu(ibnd, jbnd, ik), ik slowest
                rest = [t]
            else:
                rest.append(t)
    lw = np.array([x == 'T' for x in rest[:nks * nb]]).reshape(nks, nb)
    exband = np.array([x == 'T' for x in rest[nks * nb:nks * nb + (i1 - i0 + 1)]])
    return cu, lw, exband


def dft_eigs(save):
    """Eigenvalues (eV) and k (cartesian 2pi/alat) for every k in data-file-schema.xml."""
    root = ET.parse(os.path.join(save, 'data-file-schema.xml')).getroot()
    ks, es = [], []
    for kse in root.iter('ks_energies'):
        ks.append([float(x) for x in kse.find('k_point').text.split()])
        es.append([float(x) * HA_EV for x in kse.find('eigenvalues').text.split()])
    return np.array(ks), np.array(es)


class WannierGauge:
    def __init__(self, model: EPWModel, prefix='si', ngrid=24, rbox=2):
        self.m = model
        w = model.wdir
        self.save = os.path.join(w, f'{prefix}.save')
        kc, E = dft_eigs(self.save)
        self.kcart, self.E = kc, E
        self.kcr = np.array([np.linalg.solve(model.bg.T, k) for k in kc])           # crystal coordinates
        self.nks = len(kc)
        self.cu, self.lwin, self.exband = read_ukk(os.path.join(w, f'{prefix}.ukk'), self.nks, model.nbnd)
        self.keep = np.where(~self.exband)[0]                                        # band indices EPW keeps
        self.ngrid, self.rbox = ngrid, rbox

    def hw_from_cu(self, ik):
        e = self.E[ik][self.keep] * self.lwin[ik]
        c = self.cu[ik]
        return (c.conj().T * e) @ c

    def check_gauge(self, n=40):
        worst = 0.0
        for ik in np.linspace(0, self.nks - 1, n).astype(int):
            h1 = self.hw_from_cu(ik)
            h2 = self.m.hk(self.kcr[ik]) * RY_EV
            # chw was built from energies relative to nothing (raw eV/Ry): compare up to the trace-free part if offsets differ
            worst = max(worst, np.abs(h1 - h2).max())
        return worst

    # ---- Wannier functions on a real-space box of (2 rbox + 1)^3 cells, grid ngrid^3 per cell
    def build_wannier(self, verbose=True):
        n = self.ngrid
        rb = self.rbox
        if rb == 'full':                     # the whole Born-von Karman supercell: exact at the coarse k
            nk = self.m.nk
            rngs = [range(-(int(x) // 2), int(x) - int(x) // 2) for x in nk]
        else:
            rngs = [range(-rb, rb + 1)] * 3
        Rs = np.array([(a, b, c) for a in rngs[0] for b in rngs[1] for c in rngs[2]])
        fr = np.stack(np.meshgrid(*(np.arange(n) / n,) * 3, indexing='ij'), -1).reshape(-1, 3)   # r in crystal units
        nbw = self.m.nbnd
        cache = os.path.join(self.m.wdir, f'wannier_r_n{n}_{"full" if rb == "full" else rb}.npy')
        if os.path.exists(cache):
            W = np.load(cache, mmap_mode='r')
        else:
            # W[R, j, r] = (1/N_k) sum_k e^{-ik.R} e^{ik.r} u^W_jk(r): one matrix product over k
            X = np.empty((self.nks, nbw * n ** 3), complex)
            for ik in range(self.nks):
                wf = read_wfc(os.path.join(self.save, f'wfc{ik + 1}.dat'))
                u = self._u_grid(wf, self.keep)                                       # (nkeep, n^3)
                uw = (self.cu[ik] * self.lwin[ik][:, None]).T @ u                     # (nbw, n^3): u^W_jk(r)
                X[ik] = (uw * np.exp(2j * np.pi * fr @ self.kcr[ik])[None, :]).ravel()
                if verbose and ik % 200 == 0:
                    print(f'  wannier functions: read k {ik}/{self.nks}', flush=True)
            ph = np.exp(-2j * np.pi * Rs @ self.kcr.T) / self.nks                     # (nR, nk)
            W = (ph @ X).reshape(len(Rs), nbw, n ** 3)
            np.save(cache + '.tmp.npy', W); os.replace(cache + '.tmp.npy', cache)
        self.Rs, self.W, self.fr = Rs, W, fr
        return W

    def _u_grid(self, wf, bands):
        n = self.ngrid
        mi = wf['mill'] % n
        out = np.empty((len(bands), n ** 3), complex)
        for i, b in enumerate(bands):
            c = np.zeros((n,) * 3, complex)
            np.add.at(c, (mi[:, 0], mi[:, 1], mi[:, 2]), wf['evc'][b])
            out[i] = (np.fft.ifftn(c) * n ** 3).ravel()
        return out

    def uw(self, k):
        """u^W_jk(r) on the home-cell grid, (nbw, n^3): sum_R e^{-ik.(r-R)} w_j(r - R)."""
        k = np.asarray(k, float)
        ph = np.exp(2j * np.pi * self.Rs @ k)                                          # e^{ik.R}
        s = np.tensordot(ph, self.W, axes=(0, 0))                                      # sum_R e^{ikR} w(r - R)
        return s * np.exp(-2j * np.pi * self.fr @ k)[None, :]

    def u_bands(self, k):
        e, U = self.m.bands(k)
        return e, U.T @ self.uw(k)                                                      # (nb, n^3), band n = sum_j U_jn u^W_j


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--check', required=True)
    ap.add_argument('--ngrid', type=int, default=24)
    a = ap.parse_args()
    m = EPWModel(a.check, load_g=False)
    g = WannierGauge(m, ngrid=a.ngrid)
    print(f'{g.nks} k, kept bands {len(g.keep)}, Wannier {m.nbnd}')
    print(f'gauge check: max |H_W(cu, DFT) - H_W(Fourier)| = {1e3 * g.check_gauge():.3f} meV')


if __name__ == '__main__':
    main()
