"""Momentum-conserving impact-ionization phase space from DFT bands (near-threshold yield, plan step 2 in
docs/theory/yield_model_next.md).

The cascade (dmtargets.ionization) counts the final states of an ionizing collision with densities of states only (random-k
approximation, as in Kane's and Ramanathan & Kurinsky's models): any three final particles whose kinetic energies add up are allowed.
In a real crystal the momenta must add up too (modulo a reciprocal-lattice vector). Near threshold that removes most final states:
the minimum energy at which a carrier can ionize is set by energy AND momentum conservation on the real bands, above E_g.

For an electron of momentum k1 and kinetic energy E1 (above the CBM) creating an electron-hole pair,
    e(k1) -> e(k2) + e(k3) + h(kh),    k1 = k2 + k3 + kh (mod G),    E1 - E_g = E2 + E3 + Eh
with hole momentum kh = -kv and hole energy Eh = E_VBM - E_v(kv) >= 0. With constant matrix elements the rate is proportional to
    Phi_e(k1, E1 - E_g) = sum_{k2, k3} C(k2, E2) C(k3, E3) H(k1 - k2 - k3, E1 - E_g - E2 - E3)
a convolution over momentum (periodic grid) and energy of C(k, e) = sum_n delta(e - E_cn(k)) and H(k, e) = sum_n delta(e - E_hn(k)).
Holes ionize with Phi_h = H * C * H. Both are computed with one FFT over (k1, k2, k3, energy).

The random-k version replaces the momentum sum by its BZ average: Phi_rk(e) = mean_K Phi(K, e). The ratio
    r(E) = <Phi(k1, E - E_g)>_{initial states at energy E} / Phi_rk(E - E_g)
is the suppression factor applied to the cascade's ionization rate (CascadeELF(ii_factor=...)): -> 0 below the momentum-conserving
threshold, ~1 well above it. Matrix elements and the Coulomb q-dependence are not included (constant |M|^2), as in random-k.
"""
from __future__ import annotations

import numpy as np


def occupancy(E_k, edges):
    """(N1, N2, N3, nE) histogram: number of band states of each k-point in each energy bin. E_k: (N1, N2, N3, nb) kinetic energies (eV,
    >= 0 for the band set: electrons above the CBM or holes below the VBM)."""
    N = E_k.shape[:3]
    out = np.zeros(N + (len(edges) - 1,))
    idx = np.digitize(E_k, edges) - 1
    ok = (idx >= 0) & (idx < len(edges) - 1)
    i1, i2, i3, _ = np.nonzero(ok)
    np.add.at(out, (i1, i2, i3, idx[ok]), 1.0)
    return out


def phase_space(Ec, Eh, de=0.02, emax=6.0):
    """Momentum-conserving three-particle final-state density for electron- and hole-initiated ionization.
    Ec: (N, N, N, nc) electron kinetic energies (eV above the CBM) on a full Gamma-centred grid in grid order (index i <-> k = i/N);
    Eh: (N, N, N, nv) hole kinetic energies (eV below the VBM) at the VALENCE momentum kv on the same grid.
    Returns dict(e=energy-bin centres, Phi_e, Phi_h: (N, N, N, nE) per initial momentum, Phi_rk_e, Phi_rk_h: (nE,) BZ averages)."""
    edges = np.arange(0.0, emax + de, de)
    C = occupancy(Ec, edges)
    Hv = occupancy(Eh, edges)
    H = np.roll(np.flip(Hv, axis=(0, 1, 2)), 1, axis=(0, 1, 2))   # hole momentum kh = -kv: H(i) = Hv(-i mod N)
    nE = C.shape[3]
    s = C.shape[:3] + (3 * nE,)                                      # zero-pad energy to 3x (three-fold convolution): no wrap-around
    fC, fH = np.fft.rfftn(C, s), np.fft.rfftn(H, s)
    Phi_e = np.fft.irfftn(fC * fC * fH, s)[..., :nE]
    Phi_h = np.fft.irfftn(fH * fH * fC, s)[..., :nE]
    Phi_e, Phi_h = np.clip(Phi_e, 0, None), np.clip(Phi_h, 0, None)
    return dict(e=0.5 * (edges[1:] + edges[:-1]), de=de, Phi_e=Phi_e, Phi_h=Phi_h,
                Phi_rk_e=Phi_e.mean(axis=(0, 1, 2)), Phi_rk_h=Phi_h.mean(axis=(0, 1, 2)), C=C, H=H)


def suppression(ps, Eg, Emax=None, smooth=0.1):
    """r(E) for electrons (kind 0) and holes (kind 1): the momentum-conserving rate of a carrier at kinetic energy E (initial states
    at E averaged over the BZ) over the random-k rate. Returns dict(E=grid, r_e, r_h, W_e, W_h, Wrk_e, Wrk_h).
    smooth: Gaussian smoothing (eV) of the initial-state energy shell (the grid is finite)."""
    e, de = ps['e'], ps['de']
    Emax = Emax or (e[-1] + Eg)
    E = np.arange(Eg, Emax, de)
    out = dict(E=E)
    for kind, Phi, Prk, init in ((0, ps['Phi_e'], ps['Phi_rk_e'], ps['C']), (1, ps['Phi_h'], ps['Phi_rk_h'], ps['H'])):
        W = np.zeros_like(E); Wrk = np.zeros_like(E)
        for i, Ei in enumerate(E):
            # initial states with kinetic energy near Ei (Gaussian shell on the energy bins of `init`)
            w_init = np.exp(-0.5 * ((e - Ei) / smooth) ** 2)
            occ = (init * w_init).sum(axis=3)                         # weight of each k1 in the shell
            if occ.sum() <= 0:
                continue
            j = int(round((Ei - Eg) / de))                            # final kinetic energy E1 - Eg
            if j < 0 or j >= Phi.shape[3]:
                continue
            W[i] = (occ * Phi[..., j]).sum() / occ.sum()
            Wrk[i] = Prk[j]
        r = np.where(Wrk > 0, W / np.maximum(Wrk, 1e-300), 0.0)
        key = 'e' if kind == 0 else 'h'
        out[f'r_{key}'], out[f'W_{key}'], out[f'Wrk_{key}'] = r, W, Wrk
    return out


def threshold(E, r, frac=0.05):
    """Energy at which r first exceeds frac of its value at the top of the grid (momentum-conserving threshold estimate)."""
    top = np.nanmax(r[-max(3, len(r) // 10):]) if len(r) else 0
    i = np.nonzero(r > frac * max(top, 1e-300))[0]
    return float(E[i[0]]) if len(i) else float('nan')


def rate_factor(s, top_frac=0.2):
    """Factor applied to the cascade's (absolute, high-energy-calibrated) ionization rate: f(E) = min(r(E) / r_inf, 1), r_inf the mean
    of r over the top `top_frac` of the energy grid. Only suppresses (below and near the momentum-conserving threshold), so the
    high-energy calibration of the cascade (pair energies of five materials) is untouched. Returns {0: (E, f_e), 1: (E, f_h)}."""
    E = s['E']
    n = max(3, int(top_frac * len(E)))
    out = {}
    for kind, key in ((0, 'r_e'), (1, 'r_h')):
        r = s[key]
        rinf = float(np.mean(r[-n:])) if np.mean(r[-n:]) > 0 else 1.0
        out[kind] = (E, np.clip(r / rinf, 0.0, 1.0))
    return out


def full_grid_bands(atoms, N, xc='PBE', ecut=400.0, n_cond=16, kscf=8, txt=None, setups=None):
    """Band energies of `atoms` on the full Gamma-centred N^3 grid in grid order (k = i/N in the reciprocal basis), unfolded from the
    irreducible wedge. Returns (E (N, N, N, nval + n_cond) in eV, nval). Spin-paired, scalar-relativistic (GPAW, PW mode)."""
    from gpaw import GPAW, PW, FermiDirac
    from gpaw.mpi import world
    kw = dict(setups=setups) if setups else {}
    at = atoms.copy()
    at.calc = GPAW(mode=PW(ecut), xc=xc, kpts={'size': (kscf,) * 3, 'gamma': True}, occupations=FermiDirac(0.01), txt=txt, **kw)
    at.get_potential_energy()
    nval = int(round(at.calc.get_number_of_electrons())) // 2
    nb = nval + n_cond
    c = at.calc.fixed_density(kpts={'size': (N, N, N), 'gamma': True}, nbands=nb + 4, convergence={'bands': nb}, txt=txt)
    e_ibz = np.array([c.get_eigenvalues(kpt=k)[:nb] for k in range(len(c.get_ibz_k_points()))])
    bz, b2i = c.get_bz_k_points(), c.get_bz_to_ibz_map()
    idx = np.mod(np.round(bz * N).astype(int), N)
    E = np.zeros((N, N, N, nb))
    E[idx[:, 0], idx[:, 1], idx[:, 2]] = e_ibz[b2i]
    seen = np.zeros((N, N, N), bool); seen[idx[:, 0], idx[:, 1], idx[:, 2]] = True
    if not seen.all():
        raise RuntimeError('full_grid_bands: the BZ grid is not fully covered')
    return E, nval


def factors_from_bands(E, nval, Eg, de=None, emax=None, smooth=None):
    """Rate factors for the cascade from full-grid bands: kinetic energies from the PBE band edges, gap set to Eg (scissor).
    de / emax / smooth default to the gap scale (narrow-gap materials need finer energy bins near threshold; the factor is only
    needed up to a few Eg, above which it is 1). Returns (factor dict for CascadeELF(ii_factor=...), summary dict)."""
    vbm, cbm = E[..., :nval].max(), E[..., nval:].min()
    Ec, Eh = E[..., nval:] - cbm, vbm - E[..., :nval]
    de = de or float(np.clip(Eg / 40.0, 0.005, 0.025))
    emax = emax or float(min(5.0, max(4.0 * Eg, 1.0)))
    smooth = smooth or 2.5 * de
    ps = phase_space(Ec, Eh, de=de, emax=emax)
    s = suppression(ps, Eg=Eg, Emax=Eg + emax, smooth=smooth)
    f = rate_factor(s)
    summ = dict(N=int(E.shape[0]), Eg_eV=float(Eg), dft_gap_eV=float(cbm - vbm), de_eV=de, emax_eV=emax, E_eV=s['E'].tolist(),
                r_e=s['r_e'].tolist(), r_h=s['r_h'].tolist(), f_e=f[0][1].tolist(), f_h=f[1][1].tolist(),
                threshold_e_eV={str(q): threshold(s['E'], f[0][1], q) for q in (0.02, 0.1, 0.5)},
                threshold_h_eV={str(q): threshold(s['E'], f[1][1], q) for q in (0.02, 0.1, 0.5)})
    return f, summ


def load_factor(summary):
    """Factor dict for CascadeELF from a saved summary (factors_from_bands / ii_<material>.json)."""
    E = np.array(summary['E_eV'])
    return {0: (E, np.array(summary['f_e'])), 1: (E, np.array(summary['f_h']))}
