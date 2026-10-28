"""SOC correction factor for a scalar-relativistic response (generalises src/analysis/soc_jdos.py; dmchain stage 'soc').

GPAW's RPA response has no spin-orbit coupling; the chain scissors scalar bands to the target gap, which keeps SOC's effect on the gap
but not on the band shapes (split-off bands, lifted degeneracies) that set the density of near-threshold transitions. Estimate, with
constant matrix elements (q -> 0 joint density of states), TB09 bands with and without GPAW's non-self-consistent SOC, each scissored to
the same gap:
    f(w) = J_soc(w) / J_scalar(w),   J = sum_k w_k sum_{v,c} deg * delta(w - (e_c - e_v))
deg = 2 for scalar bands (spin channels), 1/2 for SOC spinor pairs (only the spin-allowed half carries weight). f is Gaussian-smoothed
and joined to 1 between 4 and 6 eV above the gap (f-sum; beyond the reliable range). SrCd2Sb2: f ~ 0.5-0.6 up to 2 eV above the gap.
TB09 has no radial xc potential in GPAW, so the SOC operator uses the electrostatic part only (ignore_xc_potential; SrCd2Sb2 TB09+SOC
gap 410 meV vs 413 meV with the full operator).
"""
from __future__ import annotations

import numpy as np


def jdos(e_kn, wk, nv, deg, w, width=0.05):
    J = np.zeros_like(w)
    for e, wt in zip(e_kn, wk):
        de = (e[nv:][None, :] - e[:nv][:, None]).ravel()
        de = de[de < w[-1] + 5 * width]
        J += wt * np.exp(-0.5 * ((w[:, None] - de[None, :]) / width) ** 2).sum(axis=1)
    return deg * J / (np.sqrt(2 * np.pi) * width)


def soc_factor(atoms, gap_eV, kpts, nbands_extra=40, xc='TB09', txt=None, smooth=0.25, wmax=8.0):
    """Run the ground state (all MPI ranks) and return dict(omega_eV, factor, ratios, gaps) on rank 0 (None elsewhere)."""
    from gpaw import GPAW, PW, FermiDirac
    from gpaw.mixer import Mixer
    from gpaw.mpi import world
    from gpaw.spinorbit import soc_eigenstates
    a = atoms.copy()                                             # one SCF with converged empty bands (TB09 cannot fixed_density)
    a.calc = GPAW(mode=PW(500), xc=xc, kpts={'size': tuple(kpts), 'gamma': True}, occupations=FermiDirac(0.01), nbands='250%',
                  convergence={'bands': -10}, mixer=Mixer(0.05, 5, 50), maxiter=400, txt=txt)
    a.get_potential_energy()
    calc = a.calc
    nel = int(round(calc.get_number_of_electrons())); nv = nel // 2
    nb = min(nv + nbands_extra, calc.get_number_of_bands() - 10)
    wk = calc.get_k_point_weights()
    sc = np.array([calc.get_eigenvalues(kpt=k) for k in range(len(wk))])[:, :nb]
    es = soc_eigenstates(calc, n2=nb, ignore_xc_potential=(xc.upper() == 'TB09')).eigenvalues()[:, :2 * nb]
    if world.rank != 0:
        return None
    w = np.linspace(0, wmax, 1601)
    J, gaps = {}, {}
    for name, e, wts, n_occ, deg in (('scalar', sc, wk, nv, 2.0), ('soc', es, np.full(len(es), 1.0 / len(es)) if len(es) != len(wk) else wk, nel, 0.5)):
        g = e[:, n_occ:].min() - e[:, :n_occ].max()
        e = e.copy(); e[:, n_occ:] += gap_eV - g
        J[name] = jdos(e, wts, n_occ, deg, w); gaps[name] = float(g)
    k = np.exp(-0.5 * ((w[:, None] - w[None, :]) / smooth) ** 2)
    f = (k @ J['soc']) / np.maximum(k @ J['scalar'], 1e-30)
    x = np.clip((w - gap_eV - 4.0) / 2.0, 0, 1); f = (1 - x) * f + x
    f = np.where(w < gap_eV, f[np.searchsorted(w, gap_eV)], f)
    Ns, No = np.cumsum(J['scalar']), np.cumsum(J['soc'])
    ratios = {f'{dw:g}eV': float(No[i] / Ns[i]) if Ns[i] > 0 else None for dw in (0.1, 0.5, 1, 2, 4) for i in [np.searchsorted(w, gap_eV + dw)]}
    return dict(omega_eV=w.tolist(), factor=f.tolist(), cumulative_ratio_above_gap=ratios, gaps_dft_eV=gaps, kpts=list(kpts), nbands=nb, xc=xc)
