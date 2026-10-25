"""Zero-point renormalisation (ZPR) of band gaps with the special displacement method (SDM; Zacharias & Giustino,
PRB 94, 075125 (2016); PRR 2, 013357 (2020)), using phonopy for the force constants. Code-agnostic: any calculator.

Physics: at T = 0 the nuclei are spread by zero-point motion. Averaging the gap over that spread (Williams-Lax) equals, to the
accuracy of the SDM, the gap of ONE supercell whose atoms are displaced by
    Delta tau_ka = sqrt(M_p / M_k) * sum_nu  S_nu * sigma_nu * Re[ e_ka,nu exp(i q.R) ] / sqrt(N_p M_p),
    sigma_nu = sqrt(hbar / (2 M_p omega_nu)) * sqrt(2 n_nu(T) + 1)      (n = 0 at T = 0)
with signs S_nu = +-1 chosen so that S_nu S_nu' alternates for modes ordered by frequency (cancels the leading
cross terms). Here we use the commensurate q-points of the supercell (Gamma-point phonons of the supercell), which is the
standard ZG construction. Acoustic modes at Gamma (omega ~ 0) are skipped.
    ZPR = E_g(ZG supercell) - E_g(pristine supercell, same settings).

    from dftkit.zpr import force_constants, zg_displacements
"""
import numpy as np
from phonopy import Phonopy
from phonopy.structure.atoms import PhonopyAtoms

HBAR_EV_S = 6.582119569e-16
AMU_KG = 1.66053906660e-27
EV_J = 1.602176634e-19
THZ = 1e12


def to_phonopy(atoms):
    return PhonopyAtoms(symbols=atoms.get_chemical_symbols(), cell=atoms.get_cell()[:], scaled_positions=atoms.get_scaled_positions())


def force_constants(prim, supercell_matrix, forces_fn, distance=0.02, plusminus='auto'):
    """forces_fn(ase_atoms) -> forces (N,3) eV/A. Returns a Phonopy object with force constants set."""
    from ase import Atoms
    ph = Phonopy(to_phonopy(prim), supercell_matrix=supercell_matrix, primitive_matrix='P')
    ph.generate_displacements(distance=distance, is_plusminus=plusminus)   # True: +/-u pairs cancel even-order force errors
    forces = []
    for sc in ph.supercells_with_displacements:
        a = Atoms(sc.symbols, cell=sc.cell, scaled_positions=sc.scaled_positions, pbc=True)
        forces.append(forces_fn(a))
    ph.forces = np.array(forces)
    ph.produce_force_constants()
    return ph


def zg_displacements(ph, T=0.0, seed_sign=1):
    """Special-displacement configuration of the phonopy supercell (Gamma-point phonons of the supercell).
    Returns (ase Atoms of the displaced supercell, displacements in A, frequencies in THz used)."""
    from ase import Atoms
    sc = ph.supercell
    ph_sc = Phonopy(sc, supercell_matrix=np.eye(3, dtype=int), primitive_matrix='P')
    fc = ph.force_constants
    if fc.shape[0] != fc.shape[1]:                     # compact (n_prim, n_sc, 3, 3), e.g. reloaded from phonopy yaml: expand to full
        from phonopy.harmonic.force_constants import compact_fc_to_full_fc
        fc = compact_fc_to_full_fc(ph.primitive, fc)
    ph_sc.force_constants = fc
    ph_sc.run_qpoints([[0, 0, 0]], with_eigenvectors=True)
    d = ph_sc.get_qpoints_dict()
    freqs = d['frequencies'][0]                        # THz
    evecs = d['eigenvectors'][0]                       # (3N, 3N) columns = modes, mass-weighted, normalised
    masses = np.array(sc.masses) * AMU_KG
    n = len(masses)
    disp = np.zeros((n, 3))
    sign = seed_sign
    for nu in np.argsort(freqs):
        f = freqs[nu]
        if f < 0.2:                                    # acoustic / soft modes: skip
            continue
        omega = 2 * np.pi * f * THZ                    # rad/s
        nbose = 0.0 if T <= 0 else 1.0 / np.expm1(HBAR_EV_S * omega / (8.617333e-5 * T))
        e = evecs[:, nu].reshape(n, 3)
        # sigma_ka = sqrt(hbar (2n+1) / (2 M_k omega)) * e_ka  (m), for a real mode at Gamma of the supercell
        amp = np.sqrt(HBAR_EV_S * EV_J * (2 * nbose + 1) / (2 * omega)) / np.sqrt(masses)[:, None]
        disp += sign * np.real(e) * amp * 1e10         # real Gamma modes of the supercell: no sqrt(2) (that is for +-q pairs);
        # then sum_nu sigma_nu^2 e^2 equals the zero-point mean-square displacement once the S_nu S_nu' cross terms cancel
        sign = -sign
    a = Atoms(sc.symbols, cell=sc.cell, scaled_positions=sc.scaled_positions, pbc=True)
    a.positions += disp
    return a, disp, freqs
