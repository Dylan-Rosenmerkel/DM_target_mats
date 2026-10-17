"""Wannierization driver (QE -> Wannier90) and a pure-Python Wannier tight-binding interpolator.

Why: band paths with SOC cost ~2 min per k-point on 4 cores. A Wannier Hamiltonian H(R) from ONE coarse
nscf run gives eigenvalues, velocities and optical matrix elements at ANY k for ~microseconds each, so we can
(i) find gaps over the whole Brillouin zone (rings, off-path valleys), (ii) fit v_F tensors, (iii) build ELFs.

Workflow (QE 7.3 + Wannier90 3.x):
  1. pw.x scf  (SOC)                         -> charge density
  2. pw.x nscf on a uniform Gamma-centred grid, full BZ (nosym, noinv) with `nbnd` bands
  3. wannier90.x -pp seed                    -> seed.nnkp
  4. pw2wannier90.x                          -> seed.amn, seed.mmn, seed.eig
  5. wannier90.x seed                        -> seed_hr.dat (+ seed_band.dat for checking)
  6. WannierTB('seed_hr.dat')                -> interpolation here

Part A (input writers) is backend glue; Part B (WannierTB) is backend-independent and unit-tested.
"""
from __future__ import annotations
import re
import numpy as np

# ----------------------------------------------------------------------------------------------------------
# Part A: input generation
# ----------------------------------------------------------------------------------------------------------


def uniform_kgrid(n1, n2, n3):
    """Full uniform Gamma-centred grid in crystal coordinates (Wannier90 'mp_grid' order)."""
    return np.array([[i / n1, j / n2, k / n3] for i in range(n1) for j in range(n2) for k in range(n3)])


def win_file(atoms, projections, mp_grid, num_wann, num_bands, dis_win=None, dis_froz=None,
             spinors=True, kpath=None, num_iter=200, dis_num_iter=500, extra=""):
    """Write a Wannier90 .win file.

    projections : list of strings in Wannier90 syntax, e.g. ['Sn:s;p', 'As:p'].
    dis_win / dis_froz : (Emin, Emax) energy windows in eV (absolute, i.e. QE eigenvalue scale).
    kpath : list of (label_a, ka, label_b, kb) segments for the check band structure.
    With SOC (spinors=True) each projection counts twice in num_wann.
    """
    cell = atoms.get_cell()
    L = [f"num_wann = {num_wann}", f"num_bands = {num_bands}", f"num_iter = {num_iter}",
         "spinors = .true." if spinors else "", "write_hr = .true.", "bands_plot = .true." if kpath else ""]
    if dis_win:
        L += [f"dis_win_min = {dis_win[0]:.4f}", f"dis_win_max = {dis_win[1]:.4f}", f"dis_num_iter = {dis_num_iter}"]
    if dis_froz:
        L += [f"dis_froz_min = {dis_froz[0]:.4f}", f"dis_froz_max = {dis_froz[1]:.4f}"]
    L += ["", "begin unit_cell_cart", "ang"] + ["  %.10f %.10f %.10f" % tuple(v) for v in cell] + ["end unit_cell_cart"]
    L += ["", "begin atoms_frac"] + [f"  {s} %.10f %.10f %.10f" % tuple(p)
                                     for s, p in zip(atoms.get_chemical_symbols(), atoms.get_scaled_positions())]
    L += ["end atoms_frac", "", "begin projections"] + [f"  {p}" for p in projections] + ["end projections"]
    if kpath:
        L += ["", "begin kpoint_path"] + [f"  {a} %.6f %.6f %.6f  {b} %.6f %.6f %.6f" % (*ka, *kb)
                                          for a, ka, b, kb in kpath] + ["end kpoint_path"]
    L += ["", f"mp_grid = {mp_grid[0]} {mp_grid[1]} {mp_grid[2]}", "", "begin kpoints"]
    L += ["  %.10f %.10f %.10f" % tuple(k) for k in uniform_kgrid(*mp_grid)] + ["end kpoints"]
    return "\n".join(x for x in L if x is not None) + "\n" + extra


def pw2wannier90_input(prefix, seed, outdir="./tmp"):
    return (f"&inputpp\n  outdir='{outdir}', prefix='{prefix}', seedname='{seed}',\n"
            "  write_amn=.true., write_mmn=.true., write_unk=.false.\n/\n")


def count_wann(atoms, proj_orbitals, spinors=True):
    """Number of Wannier functions for projections like {'Sn': ['s','p'], 'As': ['p']}."""
    norb = {'s': 1, 'p': 3, 'd': 5, 'f': 7, 'sp3': 4, 'sp2': 3}
    syms = atoms.get_chemical_symbols()
    n = sum(syms.count(el) * sum(norb[o] for o in orbs) for el, orbs in proj_orbitals.items())
    return n * (2 if spinors else 1)


def srsn2as2_setup(atoms, efermi, mp_grid=(6, 6, 6)):
    """Wannierization for SrSn2As2: Sn s,p + As s,p spinor projections = the whole Sn-As valence manifold
    (26 spinor bands above the semicore) plus 6 conduction bands. Sr is ionic (Sr2+) and left out.
    num_wann = (2*(1+3) + 2*(1+3))*2 = 32. Lesson from the first try: a window that cuts through the
    bonding manifold (E_F-6 eV, 28 WFs without As s) does not converge; freeze the full valence instead.
    The frozen window here is only a default; wannier_run.choose_windows sets it from the actual eigenvalues."""
    proj = {'Sn': ['s', 'p'], 'As': ['s', 'p']}
    nw = count_wann(atoms, proj, spinors=True)
    return dict(projections=['Sn:s;p', 'As:s;p'], num_wann=nw,
                dis_froz=(efermi - 12.0, efermi + 1.0),    # all valence above the semicore + 1 eV of conduction
                dis_win=(efermi - 12.0, efermi + 8.0), mp_grid=mp_grid)


# ----------------------------------------------------------------------------------------------------------
# Part B: Wannier tight-binding interpolation
# ----------------------------------------------------------------------------------------------------------


class WannierTB:
    """H(k) = sum_R e^{2 pi i k.R} H(R) / ndeg(R) from a Wannier90 seed_hr.dat.

    k in crystal (reduced) coordinates of the reciprocal lattice. Energies in eV.
    cell (3x3, Angstrom, rows = lattice vectors) is needed only for Cartesian velocities.
    """

    def __init__(self, R, H, ndeg=None, cell=None):
        self.R = np.asarray(R, dtype=float)               # (nR, 3) integer lattice vectors
        self.H = np.asarray(H, dtype=complex)             # (nR, nw, nw)
        self.ndeg = np.ones(len(R)) if ndeg is None else np.asarray(ndeg, float)
        self.nw = self.H.shape[1]
        self.cell = None if cell is None else np.asarray(cell, float)

    @classmethod
    def from_hr_dat(cls, path, cell=None):
        with open(path) as f:
            f.readline()
            nw = int(f.readline()); nR = int(f.readline())
            deg = []
            while len(deg) < nR:
                deg += [int(x) for x in f.readline().split()]
            data = np.loadtxt(f)
        R = data[:, :3].astype(int).reshape(nR, nw * nw, 3)[:, 0, :]
        m, n = data[:, 3].astype(int) - 1, data[:, 4].astype(int) - 1
        H = np.zeros((nR, nw, nw), complex)
        H[np.repeat(np.arange(nR), nw * nw), m, n] = data[:, 5] + 1j * data[:, 6]
        return cls(R, H, deg, cell)

    def hk(self, k):
        """H(k) for k of shape (..., 3) -> (..., nw, nw)."""
        k = np.atleast_2d(k)
        ph = np.exp(2j * np.pi * k @ self.R.T) / self.ndeg       # (nk, nR)
        return np.einsum('kr,rmn->kmn', ph, self.H)

    def eig(self, k):
        return np.linalg.eigvalsh(self.hk(k))

    def eigh(self, k):
        return np.linalg.eigh(self.hk(k))

    def velocity(self, k, band, dk=1e-4):
        """Band velocity v = (1/hbar) dE/dk in eV*Angstrom (Cartesian), by central differences in Cartesian k."""
        if self.cell is None:
            raise ValueError('cell needed for Cartesian velocities')
        B = 2 * np.pi * np.linalg.inv(self.cell).T           # rows = reciprocal vectors (1/A)
        k = np.asarray(k, float); kc = k @ B; v = np.zeros(3)
        for i in range(3):
            d = np.zeros(3); d[i] = dk
            kp = (kc + d) @ np.linalg.inv(B); km = (kc - d) @ np.linalg.inv(B)
            v[i] = (self.eig(kp)[0, band] - self.eig(km)[0, band]) / (2 * dk)
        return v

    def find_gap(self, nocc, ngrid=24, refine=True):
        """Whole-BZ search for VBM (band nocc-1), CBM (band nocc) and minimum direct gap.

        Coarse uniform grid, then Nelder-Mead refinement from the best seeds. Returns dict with
        indirect, direct (eV) and crystal k-points of VBM, CBM and the direct-gap minimum.
        """
        from scipy.optimize import minimize
        g = (np.arange(ngrid) / ngrid)
        K = np.array(np.meshgrid(g, g, g, indexing='ij')).reshape(3, -1).T
        E = np.concatenate([self.eig(K[i:i + 4096]) for i in range(0, len(K), 4096)])
        vb, cb = E[:, nocc - 1], E[:, nocc]
        kv, kc, kd = K[np.argmax(vb)], K[np.argmin(cb)], K[np.argmin(cb - vb)]
        if refine:
            fv = lambda k: -self.eig(k)[0, nocc - 1]
            fc = lambda k: self.eig(k)[0, nocc]
            fd = lambda k: self.eig(k)[0, nocc] - self.eig(k)[0, nocc - 1]
            opt = dict(xatol=1e-6, fatol=1e-7, maxiter=4000)
            kv = minimize(fv, kv, method='Nelder-Mead', options=opt).x
            kc = minimize(fc, kc, method='Nelder-Mead', options=opt).x
            kd = minimize(fd, kd, method='Nelder-Mead', options=opt).x
        ev, ec = self.eig(kv)[0, nocc - 1], self.eig(kc)[0, nocc]
        ed = self.eig(kd)[0]
        return dict(vbm=float(ev), cbm=float(ec), indirect=float(ec - ev), direct=float(ed[nocc] - ed[nocc - 1]),
                    k_vbm=np.mod(kv, 1).tolist(), k_cbm=np.mod(kc, 1).tolist(), k_direct=np.mod(kd, 1).tolist())

    def bands_on_path(self, kpts):
        return self.eig(np.asarray(kpts))


# ----------------------------------------------------------------------------------------------------------
# Tiny analytic models for tests (no Wannier90 needed)
# ----------------------------------------------------------------------------------------------------------


def toy_two_band_chain(t=1.0, delta=0.3):
    """1D chain along a1 with two orbitals (onsite +-delta, hopping t, -t): gap 2*delta at k=0.5... analytic.
    E_pm(k) = +- sqrt(delta^2 + (2 t cos(pi k))^2)?  Here: H(k) = [[delta, 2t cos(2 pi k)], [., -delta]]."""
    R = np.array([[0, 0, 0], [1, 0, 0], [-1, 0, 0]])
    H = np.zeros((3, 2, 2), complex)
    H[0] = np.diag([delta, -delta])
    H[1, 0, 1] = H[1, 1, 0] = t
    H[2, 0, 1] = H[2, 1, 0] = t
    return WannierTB(R, H, cell=np.eye(3) * 3.0)
