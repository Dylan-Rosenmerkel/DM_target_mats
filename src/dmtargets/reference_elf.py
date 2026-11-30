"""Reference loss functions from DarkELF (Knapen, Kozaczuk, Lin, arXiv:2104.12786) in our ELF convention.

DarkELF table format (``data/<T>/<T>_gpaw_withLFE.dat``, ``_gpaw_noLFE.dat``, ``_mermin.dat``), read by
``darkelf/epsilon.py:load_epsilon_grid``:
  * line 1: citation string (not data);
  * then whitespace-separated rows ``omega  k  eps1  eps2``:
      omega : energy deposit in eV,
      k     : momentum transfer |q| in eV (natural units; 1 A^-1 = 1973.27 eV), *total* momentum q + G,
      eps1, eps2 : Re and Im of the direction-averaged dielectric function eps(omega, k).
  * The rows form a full tensor-product grid (n_omega x n_k), k fastest.  GPAW tables: k irregular (every distinct
    |q+G| of the Monkhorst-Pack grid, 2094 values for Si, 5013 for Ge, 0 ... 22545 eV), omega on GPAW's non-linear
    grid (0 ... 89 eV Si, 81 eV Ge).  Mermin tables: regular 249 x 100 grid, omega 0.1 ... 99.3 eV, k 37 ... 37290 eV.
  * "withLFE": eps(omega,k) = < 1 / (eps^-1)_GG(q, omega) >_{|q+G|=k};  "noLFE": < eps_GG(q, omega) > (2101.08275 Eq. 24).

DarkELF evaluates the ELF as Im(-1/eps) = eps2 / (eps1^2 + eps2^2) from *linearly interpolated eps1 and eps2*
(scipy RegularGridInterpolator on (omega, k)), with eps1 -> 1, eps2 -> 0 outside the grid (so ELF = 0 for
k > k_max or omega > omega_max) and k < k_min clamped to k_min.  ``ReferenceELF`` reproduces exactly that, so a rate
computed with ``rates.scatter_rate_per_sigma(ref, ...)`` uses the same W(q, omega) as DarkELF.

Our convention (rates.py): ``elf_fn(Q, W)`` with Q = |q| and W = omega both in eV, returning W(q, omega) = Im(-1/eps).
"""
from .paths import expand as dmt_expand  # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
import os
import numpy as np
from scipy.interpolate import RegularGridInterpolator

DARKELF_DATA = os.environ.get("DARKELF_DATA", dmt_expand("~/work/ref/DarkELF/data"))
HBARC_EV_A = 1973.269804      # eV * Angstrom (1 A^-1 = 1973.27 eV)

DEFAULT_FILES = {"Si": "Si_gpaw_withLFE.dat", "Ge": "Ge_gpaw_withLFE.dat", "GaAs": "GaAs_mermin.dat"}


def _read_yaml_scalars(path):
    """Scalar 'key : value' entries of a DarkELF target yaml (rhoT, E_gap, e0, ...). Minimal parser, no PyYAML needed."""
    out = {}
    if not os.path.exists(path):
        return out
    for line in open(path):
        line = line.split("#", 1)[0]
        if ":" not in line or line.strip().startswith(("-", "{")):
            continue
        k, v = line.split(":", 1)
        try:
            out[k.strip()] = float(v.strip())
        except ValueError:
            pass
    return out


class ReferenceELF:
    """Tabulated eps(omega, k) with DarkELF-identical interpolation. Call as elf(Q, W) (eV, eV) -> Im(-1/eps)."""

    def __init__(self, omega, k, eps1, eps2, citation="", meta=None):
        self.omega, self.k = np.asarray(omega, float), np.asarray(k, float)     # eV, eV
        self.eps1, self.eps2 = np.asarray(eps1, float), np.asarray(eps2, float)  # shape (n_omega, n_k)
        self.citation, self.meta = citation, dict(meta or {})
        self.kmin, self.kmax, self.ommax = self.k.min(), self.k.max(), self.omega.max()
        self._e1 = RegularGridInterpolator((self.omega, self.k), self.eps1, bounds_error=False, fill_value=1.0)
        self._e2 = RegularGridInterpolator((self.omega, self.k), self.eps2, bounds_error=False, fill_value=0.0)

    @classmethod
    def from_darkelf(cls, target, filename=None, datadir=None):
        datadir = datadir or DARKELF_DATA
        filename = filename or DEFAULT_FILES.get(target, f"{target}_mermin.dat")
        path = os.path.join(datadir, target, filename)
        with open(path) as f:
            citation = f.readline().strip()
        d = np.loadtxt(path, skiprows=1)
        # DarkELF: data.fillna(method='bfill') on the long table (row order) before pivoting
        for c in range(d.shape[1]):
            col = d[:, c]
            bad = np.isnan(col)
            if bad.any():
                idx = np.where(~bad, np.arange(len(col)), len(col) - 1)
                idx = np.minimum.accumulate(idx[::-1])[::-1]
                col[bad] = col[idx[bad]]
        om, kk = np.unique(d[:, 0]), np.unique(d[:, 1])
        e1 = np.full((len(om), len(kk)), np.nan); e2 = np.full_like(e1, np.nan)
        i, j = np.searchsorted(om, d[:, 0]), np.searchsorted(kk, d[:, 1])
        e1[i, j], e2[i, j] = d[:, 2], d[:, 3]
        if np.isnan(e1).any() or np.isnan(e2).any():
            raise ValueError(f"{path}: not a full (omega, k) grid")
        meta = _read_yaml_scalars(os.path.join(datadir, target, f"{target}.yaml"))
        meta.update(target=target, file=filename)
        return cls(om, kk, e1, e2, citation, meta)

    def eps(self, Q, W):
        """(eps1, eps2) at broadcast (Q, W), eV."""
        Q, W = np.broadcast_arrays(np.asarray(Q, float), np.asarray(W, float))
        pts = np.column_stack([W.ravel(), np.maximum(Q, self.kmin).ravel()])
        return self._e1(pts).reshape(Q.shape), self._e2(pts).reshape(Q.shape)

    def elf(self, Q, W):
        e1, e2 = self.eps(Q, W)
        return e2 / (e1**2 + e2**2)

    __call__ = elf

    def elf_invA(self, q_invA, W):
        """Same, with q in 1/Angstrom."""
        return self.elf(np.asarray(q_invA) * HBARC_EV_A, W)
