"""First-principles electron-phonon scattering rates for the near-threshold yield (item g of docs/theory/yield_model_next.md).

The cascade's only fitted constant is the optical-phonon deformation potential D (one number for all materials and energies). This
module replaces it with golden-rule rates from DFT electron-phonon matrix elements:

    Gamma_nk = (2 pi / hbar) (1/N_q) sum_{q, l, m} |g^{mnl}_{kq}|^2 [ (n_ql + 1) delta(e_nk - e_m,k+q - w_ql)       (emission)
                                                                 +  n_ql      delta(e_nk - e_m,k+q + w_ql) ]     (absorption)

with g from GPAW's finite-displacement supercell workflow (gpaw.elph: DisplacementRunner -> ase Phonons -> Supercell ->
ElectronPhononMatrix.bloch_matrix; LCAO wave functions, full BZ without symmetry), w_ql from the same displacements, n_ql the Bose
occupation at T. Energies are measured as carrier kinetic energies from the band edges (electrons above the CBM, holes below the VBM).

Outputs used by the cascade:
  * energy_tables(): per carrier kind, the BZ-averaged emission / absorption rate and mean phonon energy versus kinetic energy ->
    CascadeELF(phonon_rates=...) instead of the D formula (energy-only cascade);
  * the per-state rates (k, band) themselves -> dmtargets.fullband_mc (carriers that keep their momentum).
deformation_potential_tables() gives the same tables from the analytic D model (the current default), for tests and comparisons.

Cost: the supercell displacements are 6 N_atoms DFT runs of a (3x3x3)-ish supercell (resumable: ASE cache per displacement); the
Bloch matrix scales as N_k N_q N_modes N_bands^2. Start with Si (2 atoms) on 8^3 k and q.
"""
from __future__ import annotations

import os

import numpy as np

HBAR_EVS = 6.582119569e-16
KB_EV = 8.617333262e-5


# ------------------------------------------------------------------ GPAW workflow
def gpaw_elph(atoms, workdir, supercell=(3, 3, 3), basis='dzp', kpts=8, xc='PBE', nbands=None, delta=0.01, txt=None):
    """Run (or resume) the GPAW electron-phonon workflow in workdir. Returns dict(eps_kn (eV, full BZ), k_kc, g (q, k, l, m, n) |g| in
    eV, omega_ql (eV), q_qc, nval). Files: elph cache (displacements), supercell cache, gsqklnn.npy, elph_result.npz."""
    from gpaw import GPAW, FermiDirac
    from gpaw.elph import DisplacementRunner, Supercell, ElectronPhononMatrix
    from ase.phonons import Phonons
    os.makedirs(workdir, exist_ok=True)
    cwd = os.getcwd(); os.chdir(workdir)
    try:
        res = 'elph_result.npz'
        if os.path.exists(res):
            return dict(np.load(res))
        kw = dict(mode='lcao', basis=basis, xc=xc, occupations=FermiDirac(0.01), symmetry='off',     # full BZ (gpaw.elph requirement)
                  txt=txt or 'elph_gs.txt')
        # an interrupted displacement leaves an EMPTY cache file that ASE treats as done: delete those so they are recomputed
        if os.path.isdir('elph'):
            for f in os.listdir('elph'):
                if f.startswith('cache.') and os.path.getsize(os.path.join('elph', f)) == 0:
                    os.remove(os.path.join('elph', f))
        # 1. displacements in the supercell (forces -> phonons; potential derivatives -> g)
        sc_calc = GPAW(kpts={'size': (2, 2, 2), 'gamma': True}, **kw)
        DisplacementRunner(atoms, sc_calc, supercell=supercell, name='elph', calculate_forces=True, delta=delta).run()
        ph = Phonons(atoms, name='elph', supercell=supercell, center_refcell=True)
        ph.read()
        # 2. supercell matrix of the potential derivative in the LCAO basis
        Supercell(atoms, supercell=supercell).calculate_supercell_matrix(sc_calc, fd_name='elph')
        # 3. primitive cell, full BZ, LCAO
        prim = atoms.copy()
        prim.calc = GPAW(kpts={'size': (kpts,) * 3, 'gamma': True}, nbands=nbands, **kw)
        prim.get_potential_energy()
        epm = ElectronPhononMatrix(atoms, 'supercell', ph)
        q_qc = prim.calc.wfs.kd.get_bz_q_points(first=True)
        g = epm.bloch_matrix(prim.calc, k_qc=q_qc, savetofile=True, prefactor=True)[0]      # (q, k, l, m, n)
        eps = np.array([prim.calc.get_eigenvalues(kpt=k) for k in range(len(prim.calc.get_bz_k_points()))])
        w = np.asarray(ph.band_structure(q_qc))                                            # (q, modes) eV
        nval = int(round(prim.calc.get_number_of_electrons())) // 2
        out = dict(eps_kn=eps, k_kc=prim.calc.get_bz_k_points(), g=np.abs(g), omega_ql=w, q_qc=q_qc, nval=nval)
        np.savez(res, **out)
        return out
    finally:
        os.chdir(cwd)


def k_plus_q_index(k_kc, q_c, N):
    """Index of k + q on a Gamma-centred N^3 grid (full BZ, any ordering of k_kc)."""
    key = {tuple(np.mod(np.round(k * N), N).astype(int)): i for i, k in enumerate(k_kc)}
    return np.array([key[tuple(np.mod(np.round((k + q_c) * N), N).astype(int))] for k in k_kc])


def golden_rule_rates(eps_kn, k_kc, g_qklmn, omega_ql, q_qc, T_K=0.0, sigma=0.02, N=None):
    """Per-state emission and absorption rates (1/s) and mean emitted phonon energy (eV). Gaussian delta of width sigma (eV).
    Returns dict(em (k, n), ab (k, n), hw_em (k, n))."""
    nk, nb = eps_kn.shape
    N = N or int(round(nk ** (1 / 3)))
    em = np.zeros((nk, nb)); ab = np.zeros((nk, nb)); hw = np.zeros((nk, nb))
    pref = 2 * np.pi / HBAR_EVS / len(q_qc)
    for iq, q in enumerate(q_qc):
        kq = k_plus_q_index(k_kc, q, N)
        for l, w in enumerate(omega_ql[iq]):
            if w <= 1e-4:
                continue
            nB = 1.0 / np.expm1(w / (KB_EV * T_K)) if T_K > 0 else 0.0
            g2 = np.abs(g_qklmn[iq, :, l]) ** 2                                           # (k, m, n)
            de = eps_kn[:, None, :] - eps_kn[kq][:, :, None]                               # e_nk - e_m,k+q  (k, m, n)
            dem = np.exp(-0.5 * ((de - w) / sigma) ** 2) / (np.sqrt(2 * np.pi) * sigma)
            dab = np.exp(-0.5 * ((de + w) / sigma) ** 2) / (np.sqrt(2 * np.pi) * sigma)
            r_em = pref * (nB + 1) * (g2 * dem).sum(axis=1)
            em += r_em; hw += r_em * w
            ab += pref * nB * (g2 * dab).sum(axis=1)
    return dict(em=em, ab=ab, hw_em=np.where(em > 0, hw / np.maximum(em, 1e-300), 0.0))


def energy_tables(eps_kn, nval, rates, de=0.02, emax=6.0):
    """BZ-averaged rates versus carrier kinetic energy, per kind: {0 (electrons) / 1 (holes): (E, Gamma_em, Gamma_ab, hw_mean)}."""
    vbm, cbm = eps_kn[:, :nval].max(), eps_kn[:, nval:].min()
    edges = np.arange(0.0, emax + de, de); E = 0.5 * (edges[1:] + edges[:-1])
    out = {}
    for kind, sl, kin in ((0, slice(nval, None), eps_kn[:, nval:] - cbm), (1, slice(0, nval), vbm - eps_kn[:, :nval])):
        idx = np.digitize(kin.ravel(), edges) - 1
        ok = (idx >= 0) & (idx < len(E))
        cnt = np.bincount(idx[ok], minlength=len(E)).astype(float)
        tab = []
        for key in ('em', 'ab', 'hw_em'):
            v = rates[key][:, sl].ravel()
            s = np.bincount(idx[ok], weights=v[ok] * (rates['em'][:, sl].ravel()[ok] if key == 'hw_em' else 1.0), minlength=len(E))
            tab.append(s)
        em = np.where(cnt > 0, tab[0] / np.maximum(cnt, 1), np.nan)
        ab = np.where(cnt > 0, tab[1] / np.maximum(cnt, 1), np.nan)
        hwm = np.where(tab[0] > 0, tab[2] / np.maximum(tab[0], 1e-300), np.nan)
        good = np.isfinite(em)
        out[kind] = (E[good], em[good], ab[good], hwm[good])
    return out


def deformation_potential_tables(E, g_dos_e, g_dos_h, D_eV_cm, hw_ph, volume_A3, rho_g_cm3, T_K=0.0):
    """The current analytic model in the same table format: Gamma_em = pi D^2 g_s(E - hw) (n + 1) / (rho w), Gamma_ab with g_s(E + hw)
    and n (per-spin DOS per cell -> per volume). For tests and for comparing the first-principles rates with the fitted D."""
    Dsi = D_eV_cm * 1.602176634e-19 / 1e-2
    rho = rho_g_cm3 * 1e3; w = hw_ph * 1.602176634e-19 / 1.054571817e-34
    nB = 1.0 / np.expm1(hw_ph / (KB_EV * T_K)) if T_K > 0 else 0.0
    out = {}
    for kind, g in ((0, g_dos_e), (1, g_dos_h)):
        gs = lambda x: np.interp(x, E, g, left=0.0, right=0.0) / (volume_A3 * 1e-30) / 1.602176634e-19
        em = np.pi * Dsi ** 2 * gs(E - hw_ph) * (nB + 1) / (rho * w)
        ab = np.pi * Dsi ** 2 * gs(E + hw_ph) * nB / (rho * w)
        out[kind] = (np.asarray(E), em, ab, np.full_like(np.asarray(E, float), hw_ph))
    return out


# ------------------------------------------------------------------ EPW (DFPT) route
def read_elself(path):
    """EPW linewidth.elself.<T>K -> dict(ik, ibnd, E (eV, EPW's scale), mode (0-based; all 0 when mode-summed), imsig (meV)).
    Mode-resolved files (iverbosity = 3) have 5 columns (ik ibnd E imode ImSigma); mode-summed ones 4."""
    a = np.loadtxt(path, comments='#', ndmin=2)
    if a.shape[1] >= 5:
        return dict(ik=a[:, 0].astype(int), ibnd=a[:, 1].astype(int), E=a[:, 2], mode=a[:, 3].astype(int) - 1, imsig=a[:, 4])
    return dict(ik=a[:, 0].astype(int), ibnd=a[:, 1].astype(int), E=a[:, 2], mode=np.zeros(len(a), int), imsig=a[:, 3])


def epw_energy_tables(path_cold, path_T, hw_mode, T_K, vbm, cbm, de=0.05, emax=8.0):
    """Cascade tables {0 electrons / 1 holes: (E, Gamma_em, Gamma_ab, hw_mean)} at T_K from two EPW mode-resolved self-energy runs on
    the SAME k points: one at T ~ 1 K (n ~ 0: Im Sigma is the emission kernel A_nu alone) and one at T_K. Per state and branch nu,
    Gamma = 2 Im Sigma / hbar = (n_nu + 1) A_nu + n_nu B_nu with n_nu the Bose factor of the branch-mean energy hw_mode[nu], so
        Gamma_em = (n + 1) Gamma_cold,      Gamma_ab = Gamma_T - (n + 1) Gamma_cold   (clipped at 0),
    the same convention as deformation_potential_tables. With the Fermi level in the gap the EPW occupation factors (n + 1 - f), (n + f)
    reduce to these for electrons (f = 0) and for holes (f = 1, emission = the hole losing energy). vbm, cbm on the file's energy scale.
    The branch-mean n is an approximation (the q dependence of w within a branch is dropped inside the Bose factor only)."""
    c, h = read_elself(path_cold), read_elself(path_T)
    if len(c['E']) != len(h['E']) or not np.allclose(c['E'], h['E'], atol=1e-6):
        raise ValueError('the two self-energy files must hold the same states (same k points, bands and modes)')
    hw = np.asarray(hw_mode, float)[c['mode']]
    nB = 1.0 / np.expm1(np.maximum(hw, 1e-6) / (KB_EV * T_K)) if T_K > 0 else np.zeros_like(hw)
    g_cold = 2e-3 * c['imsig'] / HBAR_EVS; g_T = 2e-3 * h['imsig'] / HBAR_EVS
    em_m = (nB + 1.0) * g_cold
    ab_m = np.clip(g_T - em_m, 0.0, None)
    key = c['ik'] * 100000 + c['ibnd']                                  # sum the branches of each state
    uk, inv = np.unique(key, return_inverse=True)
    em = np.bincount(inv, em_m); ab = np.bincount(inv, ab_m); hwe = np.bincount(inv, em_m * hw)
    Es = np.bincount(inv, c['E']) / np.bincount(inv)
    edges = np.arange(0.0, emax + de, de); Eg = 0.5 * (edges[1:] + edges[:-1])
    out = {}
    for kind, sel, kin in ((0, Es > 0.5 * (vbm + cbm), Es - cbm), (1, Es < 0.5 * (vbm + cbm), vbm - Es)):
        idx = np.digitize(kin[sel], edges) - 1
        ok = (idx >= 0) & (idx < len(Eg))
        cnt = np.bincount(idx[ok], minlength=len(Eg)).astype(float)
        s_em = np.bincount(idx[ok], em[sel][ok], minlength=len(Eg))
        s_ab = np.bincount(idx[ok], ab[sel][ok], minlength=len(Eg))
        s_hw = np.bincount(idx[ok], hwe[sel][ok], minlength=len(Eg))
        good = cnt > 0
        out[kind] = (Eg[good], s_em[good] / cnt[good], s_ab[good] / cnt[good],
                     np.where(s_em[good] > 0, s_hw[good] / np.maximum(s_em[good], 1e-300), np.mean(hw_mode)))
    return out
