"""Large-momentum tail of the loss function from atomic orbitals in the impulse approximation (plan item G4).

Why: DFT response tables stop at |q| ~ 5 A^-1 (response cutoff ~100 eV). Heavy-mediator DM rates above ~30 MeV take a large part of
their rate from |q| = 5-50 A^-1 at omega < 50 eV (QCDark2 Si: 45% at 100 MeV). That region is the low-energy wing of the Compton
profile: electrons with large momentum, i.e. the core-region part of valence orbitals and the semicore shells (Ge/Ga 3d, Cd/Sb 4d, Sr 4p).

Model (atomic units inside; standard impulse approximation, e.g. Eisenberger & Platzman, PRA 2, 415 (1970)):
  S(q, w)  = sum_cell-atoms sum_orbitals occ_i * J_i(p_z) / q * Theta(w - E_b,i),   p_z = (w - E_b,i)/q - q/2
  J_i(p_z) = 2 pi int_{|p_z|}^inf p rho_i(p) dp     (Compton profile; rho_i the spherically averaged momentum density, norm 1)
  Im eps   = (4 pi / q^2) (pi / V_cell) S(q, w)     (f-sum: int w Im eps dw = pi/2 w_p^2)
  W = Im(-1/eps) ~ Im eps at these q (|eps - 1| << 1).
Orbitals: all-electron atomic ROHF with scalar-relativistic X2C (PySCF, ANO-RCC basis), cached per element. Binding energies are
aligned to the solid: E_b,i = E_gap + (eps_top,atom - eps_i), so the outermost atomic level starts at the gap and deeper shells keep
their atomic spacing; shells with E_b beyond the table's omega range never contribute. Koopmans HF overbinds semicore d shells by
~10-12 eV (Ge 3d 41 vs 29 eV measured, Ga 3d 31 vs 19 eV), which moves their edge out of the 0-50 eV window; pass measured or solid-state
DFT values per shell (binding_eV={'Ge 3d': 29.2}, eV below the VBM) - see SEMICORE_EB.
The tail is joined to the DFT table above its last q; validate_against() compares with an all-q reference (QCDark2 tables).
"""
from __future__ import annotations

from .paths import expand as dmt_expand  # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
import os

import numpy as np

HA_EV = 27.211386245988
BOHR_A = 0.529177210903
CACHE = os.environ.get('DMTARGETS_ATOM_CACHE', dmt_expand('~/.cache/dmtargets_atoms'))
# ground-state spin multiplicity - 1 (2S) of the free atoms used here
SPIN = {'H': 1, 'C': 2, 'N': 3, 'O': 2, 'Si': 2, 'Ge': 2, 'Sn': 2, 'Ga': 1, 'In': 1, 'Al': 1, 'As': 3, 'Sb': 3, 'P': 3, 'Bi': 3,
        'Se': 2, 'Te': 2, 'S': 2, 'Sr': 0, 'Ba': 0, 'Ca': 0, 'Mg': 0, 'Zn': 0, 'Cd': 0, 'Eu': 7, 'K': 1, 'Na': 1, 'Cs': 1}


# Semicore levels below the valence-band maximum (eV), measured (XPS/UPS) in the named compounds; used when a material has no own value.
SEMICORE_EB = {'Ge 3d': 29.2,      # Ge: Kraut et al., PRB 28, 1965 (1983)
               'Ga 3d': 18.8,      # GaAs: Kraut et al. (1983)
               'As 3d': 40.7,      # GaAs: Kraut et al. (1983)
               'Cd 4d': 10.0,      # CdTe/CdSb class: Cd 4d ~10 eV below the VBM (Ley et al., PRB 9, 600 (1974): CdTe 10.1)
               'In 4d': 17.2, 'Zn 3d': 9.0, 'Sn 4d': 24.0,
               'Sb 4d': 31.9,      # InSb: Ley et al. (1974) 31.9
               'Sr 4p': 18.5,      # Sr compounds: Sr 4p ~18-20 eV below the VBM (SrTiO3/SrO XPS); +-1.5 eV
               # Si core levels (added 2026-11-27; before, Si fell back to aligned HF: L2,3 edge at 114 eV, K at 1875 eV). Chosen so that
               # E_gap + E_b reproduces the energy-transfer thresholds measured in Si by Compton scattering (Norcini et al., PRD 106,
               # 092001 (2022)): L2,3 99.2 eV, K 1839 eV; L1 from the 2s binding energy (~149.7 eV threshold).
               'Si 2p': 98.1, 'Si 2s': 148.6, 'Si 1s': 1837.9}


def _directions(n=146):
    """Quasi-uniform unit vectors (Fibonacci sphere) for spherical averages; exact enough for l <= 3 orbitals."""
    i = np.arange(n) + 0.5
    th = np.arccos(1 - 2 * i / n); ph = np.pi * (1 + 5 ** 0.5) * i
    return np.stack([np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)], axis=1)


def atomic_orbitals(symbol, basis='ano-rcc', p_max=60.0, n_p=1200):
    """Occupied orbitals of the free atom: dict(eps_Ha[i], occ[i], p[bohr^-1], rho[i, p]) with rho the spherically averaged momentum
    density, int 4 pi p^2 rho dp = 1. Cached in CACHE/<symbol>_<basis>.npz."""
    os.makedirs(CACHE, exist_ok=True)
    f = os.path.join(CACHE, f'{symbol}_{basis}.npz')
    if os.path.exists(f):
        return dict(np.load(f))
    from pyscf import gto, scf
    from pyscf.gto.ft_ao import ft_ao
    mol = gto.M(atom=f'{symbol} 0 0 0', basis=basis, spin=SPIN.get(symbol, 0), verbose=0)
    mf = scf.ROHF(mol).sfx2c1e()
    mf.max_cycle = 200
    mf.run()
    if not mf.converged:
        mf = scf.newton(mf).run()
    occ_idx = np.where(mf.mo_occ > 0)[0]
    p = np.concatenate([[0.0], np.geomspace(1e-3, p_max, n_p - 1)])
    dirs = _directions()
    rho = np.zeros((len(occ_idx), len(p)))
    C = mf.mo_coeff[:, occ_idx]
    for k in range(0, len(p), 50):
        G = (p[k:k + 50, None, None] * dirs[None]).reshape(-1, 3)
        phi = (ft_ao(mol, G) @ C).reshape(len(p[k:k + 50]), len(dirs), -1)
        rho[:, k:k + 50] = (np.abs(phi) ** 2).mean(axis=1).T / (2 * np.pi) ** 3
    norm = np.trapezoid(4 * np.pi * p ** 2 * rho, p, axis=1)
    lab = mol.ao_labels(fmt=False)                              # (atom, symbol, 'nl', m)
    lval = np.array(['spdfghik'.index(''.join(ch for ch in x[2] if ch.isalpha())[0]) for x in lab])
    S = mol.intor('int1e_ovlp')
    l_orb = np.array([int(np.argmax([np.sum((C[:, i] * (S @ C[:, i]))[lval == l]) for l in range(8)])) for i in range(C.shape[1])])
    n_orb = np.zeros(len(l_orb), int)
    for l in set(l_orb.tolist()):                               # principal quantum number by energy order within each l
        idx = np.where(l_orb == l)[0]; idx = idx[np.argsort(mf.mo_energy[occ_idx][idx])]
        e = mf.mo_energy[occ_idx][idx]; shell = np.concatenate([[0], np.cumsum(np.diff(e) > 0.02)])
        n_orb[idx] = shell + l + 1
    out = dict(eps_Ha=mf.mo_energy[occ_idx], occ=mf.mo_occ[occ_idx].astype(float), p=p, rho=rho / norm[:, None], norm_raw=norm,
               e_tot=np.array(mf.e_tot), l=l_orb, n=n_orb)
    np.savez(f, **out)
    return out


def compton_profiles(orb):
    """J_i(p_z) on the orbital p grid (J(p) for p >= 0; J is even in p_z): J = 2 pi int_p^inf p' rho(p') dp'."""
    p, rho = orb['p'], orb['rho']
    g = 2 * np.pi * p * rho
    cum = np.concatenate([np.zeros((len(rho), 1)), np.cumsum(0.5 * (g[:, 1:] + g[:, :-1]) * np.diff(p), axis=1)], axis=1)
    return cum[:, -1:] - cum


def orbital_label(orb, i):
    return f"{orb['n'][i]}{'spdfghik'[orb['l'][i]]}"


def binding_energies(symbol, E_gap_eV, binding_eV=None, basis='ano-rcc'):
    """E_b (eV, above the VBM-aligned zero: the outermost level sits at E_gap) per occupied orbital; binding_eV overrides per
    'El nl' (eV below the VBM, E_gap added), falling back to SEMICORE_EB when binding_eV == 'measured'."""
    orb = atomic_orbitals(symbol, basis)
    top = orb['eps_Ha'].max()
    table = SEMICORE_EB if binding_eV == 'measured' else (binding_eV or {})
    eb = []
    for i in range(len(orb['occ'])):
        key = f'{symbol} {orbital_label(orb, i)}'
        eb.append(E_gap_eV + table[key] if key in table else E_gap_eV + (top - orb['eps_Ha'][i]) * HA_EV)
    return np.array(eb)


def onset_factor(x_eV, onset):
    """Final-state onset g(x) = x^n / (x^n + Delta^n), x = omega - E_b (eV), onset = (Delta_eV, n); 1 for onset None.
    Why: the IA counts free-electron final states from E_b up, so each shell switches on as a step. In the solid the joint density
    of final states vanishes at the gap (~x^2 for 3D band edges), so at large q and omega - E_gap < few eV the IA step overestimates
    the loss function by 10-600x against QCDark2 (Si/Ge/GaAs; src/analysis/large_q_onset_calibration.py)."""
    if onset is None:
        return np.where(x_eV > 0, 1.0, 0.0)
    d, n = onset
    xp = np.clip(x_eV, 0, None) ** n
    return xp / (xp + d ** n)


ONSET_CALIBRATED = None   # set from src/analysis/large_q_onset_calibration.py once adopted; production default stays None (step)


def ia_loss(q_invA, omega_eV, symbols, cell_volume_A3, E_gap_eV, basis='ano-rcc', binding_eV='measured', onset=None):
    """Impulse-approximation loss function W(q, w) ~ Im eps on (q_invA, omega_eV) for a cell with atoms `symbols`.
    binding_eV: 'measured' (SEMICORE_EB where listed, aligned HF otherwise), a dict of overrides, or None (aligned HF only).
    onset: None (step at each E_b, standard IA) or (Delta_eV, n) for the final-state onset g(omega - E_b), see onset_factor."""
    q = np.asarray(q_invA, float) * BOHR_A                      # bohr^-1
    w = np.asarray(omega_eV, float) / HA_EV                     # Ha
    V = cell_volume_A3 / BOHR_A ** 3
    S = np.zeros((len(q), len(w)))
    for sym in sorted(set(symbols)):
        n_at = symbols.count(sym)
        orb = atomic_orbitals(sym, basis)
        J = compton_profiles(orb)
        Ebs = binding_energies(sym, E_gap_eV, binding_eV, basis) / HA_EV
        for i in range(len(orb['occ'])):
            Eb = Ebs[i]
            if Eb > w.max():
                continue
            pz = np.abs((w[None, :] - Eb) / q[:, None] - q[:, None] / 2)
            Ji = np.interp(pz, orb['p'], J[i], right=0.0)
            S += n_at * orb['occ'][i] * onset_factor((w[None, :] - Eb) * HA_EV, onset) * Ji / q[:, None]
    return (4 * np.pi / q[:, None] ** 2) * (np.pi / V) * S


def extend_large_q(mrp, q_max_invA=50.0, n_extra=200, symbols=None, match='none', n_match=3, basis='ano-rcc', binding_eV='measured',
                   onset=None):
    """MaterialResponse with the IA tail appended above the table's last non-zero q (up to q_max_invA, log spaced).
    match='none': raw IA tail; 'scale': IA multiplied, per omega, by the DFT/IA ratio averaged over the last n_match q points (clipped
    to [0.2, 5]); the DFT table itself is never changed. symbols: atoms of the cell (default: mrp.structure['symbols'])."""
    import copy
    symbols = list(symbols or mrp.structure.get('symbols'))
    out = copy.deepcopy(mrp)
    nz = np.where(np.abs(mrp.elf).max(axis=1) > 0)[0]
    last = nz[-1]
    q0 = mrp.q_invA[:last + 1]; W0 = mrp.elf[:last + 1]
    qx = np.geomspace(q0[-1] * 1.02, q_max_invA, n_extra)
    Wx = ia_loss(qx, mrp.omega_eV, symbols, mrp.cell_volume_A3, mrp.E_gap_eV, basis, binding_eV, onset)
    if match == 'scale':
        Wj = ia_loss(q0[-n_match:], mrp.omega_eV, symbols, mrp.cell_volume_A3, mrp.E_gap_eV, basis, binding_eV, onset)
        num, den = W0[-n_match:].sum(axis=0), Wj.sum(axis=0)
        s = np.where(den > 0, num / np.where(den > 0, den, 1), 1.0)
        Wx = Wx * np.clip(s, 0.2, 5.0)[None, :]
    out.q_invA = np.concatenate([q0, qx]); out.elf = np.concatenate([W0, Wx])
    out.eps_re = out.eps_im = None
    out.counts = None
    out.notes = (mrp.notes + ' | ' if mrp.notes else '') + f'large-q IA tail ({basis}, match={match}) above {q0[-1]:.2f} 1/A to {q_max_invA} 1/A'
    out.provenance = dict(mrp.provenance or {}, large_q=dict(model='impulse approximation, atomic ROHF-X2C orbitals', basis=basis, binding_eV=binding_eV,
                                                             match=match, q_join_invA=float(q0[-1]), q_max_invA=float(q_max_invA),
                                                             onset=None if onset is None else list(onset)))
    return out
