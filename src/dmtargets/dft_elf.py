"""Composite energy-loss function: k.p (inverted bands) below w_c, first-principles RPA above, for DM rates.

Pieces (all direction-averaged, natural units on output):
  * low energy  (w < w_c):            kp_response ELF table (inverted-band Dirac part screened by kappa_bg);
  * high energy (w >= w_c), small q:  DFT optical-limit eps(w) (x, x, z), ELF = Im[-1/eps] averaged over directions;
  * high energy, finite q:            DFT W(q+G, w) = -Im eps^-1_GG(q, w) from gpaw_elf_q.py, binned in |q+G| over all directions.
The DFT optical spectrum already contains everything above w_c (kappa_bg was defined from the same spectrum), so there is no
double counting: the k.p table is used only for w < w_c and the DFT tables only for w >= w_c.

Usage:
    tab = DFTELF.from_files(npz_files, optical_csv={'x': ..., 'z': ...})
    elf_fn = composite_elf_fn(kp_qmags, kp_w, kp_table, tab, w_c=0.3)   # -> elf_fn(Q, W) with Q, W in eV
"""
import numpy as np
from .kp_response import HBARC


class DFTELF:
    """Direction-averaged DFT loss function on a (|q|, w) grid. q in 1/A, w in eV."""

    def __init__(self, qbins, w, table, counts):
        self.qbins, self.w, self.table, self.counts = qbins, w, table, counts
        self.qc = np.sqrt(qbins[1:] * qbins[:-1])

    @classmethod
    def from_files(cls, npz_files, qbins=None, key='elf', optical=None, q_opt=0.05):
        """Bin W(q+G, w) from gpaw_elf_q.py outputs in log|q|. optical: (w, elf_avg) used for the bin(s) below the
        smallest finite |q+G| (q -> 0 limit), placed at |q| = q_opt."""
        data = [np.load(f) for f in npz_files]
        w = data[0]['omega']
        qbins = np.geomspace(0.02, 6.0, 31) if qbins is None else qbins
        acc = np.zeros((len(qbins) - 1, len(w))); cnt = np.zeros(len(qbins) - 1)
        for d in data:
            assert np.allclose(d['omega'], w), 'all q-points must share one frequency grid'
            qm = np.linalg.norm(d['qG_cart'], axis=1)
            idx = np.digitize(qm, qbins) - 1
            for g, b in enumerate(idx):
                if 0 <= b < len(cnt):
                    acc[b] += d[key][:, g]; cnt[b] += 1
        tab = np.where(cnt[:, None] > 0, acc / np.maximum(cnt, 1)[:, None], np.nan)
        out = cls(qbins, w, tab, cnt)
        if optical is not None:
            wo, eo = optical
            j = np.where(out.qc <= q_opt)[0]
            out.table[j] = np.interp(w, wo, eo)[None, :]
            out.counts[j] = np.maximum(out.counts[j], 1)
        # fill empty bins by interpolation in log q (per frequency)
        ok = np.isfinite(out.table[:, 0])
        for k in range(len(w)):
            out.table[~ok, k] = np.interp(np.log(out.qc[~ok]), np.log(out.qc[ok]), out.table[ok, k])
        return out


def optical_elf(csv_x, csv_z):
    """Direction-averaged optical ELF (1/3)(2 W_x + W_z) from gpaw_eps.py csv files (omega, NLF re, im, LF re, im)."""
    out = []
    for f in (csv_x, csv_z):
        a = np.loadtxt(f, delimiter=',')
        eps = a[:, 3] + 1j * a[:, 4]
        out.append((a[:, 0], (-1 / eps).imag))
    w = out[0][0]
    return w, (2 * out[0][1] + np.interp(w, out[1][0], out[1][1])) / 3


def composite_elf_fn(kp_qmags, kp_w, kp_table, dft, w_c=0.3):
    """elf_fn(Q, W) in natural units (eV): k.p table for W < w_c, DFT table (log-q, linear-w interpolation) for W >= w_c.
    Outside the DFT q range the ELF is set to zero (reported, not extrapolated)."""
    from scipy.interpolate import RegularGridInterpolator
    f_kp = RegularGridInterpolator((np.log(np.asarray(kp_qmags) * HBARC), np.asarray(kp_w)), kp_table,
                                   bounds_error=False, fill_value=0.0)
    f_dft = RegularGridInterpolator((np.log(dft.qc * HBARC), dft.w), dft.table, bounds_error=False, fill_value=0.0)

    def elf_fn(Q, W):
        Q, W = np.broadcast_arrays(Q, W)
        pts = np.stack([np.log(Q.ravel()), W.ravel()], -1)
        lo = f_kp(pts); hi = f_dft(pts)
        return np.where(W.ravel() < w_c, lo, hi).reshape(Q.shape)
    return elf_fn
