"""Native-vacancy workflow (GPAW, PBE without SOC) and the carrier density it implies.

Why: grown ASn2Pn2 crystals are p-type metals (~1e21 holes/cm^3, Sn vacancies); the intrinsic DM response survives only for
p <~ 1e17 cm^-3. The questions are: how cheap is V_Sn, and can growth conditions push the hole density down?

Method (neutral vacancy; justified because the PBE host is (semi)metallic, so charge states are ill-defined):
    E_f(V_X) = E(supercell with V_X) - E(perfect supercell) + mu_X,      mu_X = mu_X(ref) + Delta mu_X
with Delta mu_X between the X-poor and X-rich limits set by competing phases. Equilibrium vacancy fraction at the growth
temperature T_g (configurational entropy only; vibrational entropy neglected):  c_V = exp(-E_f / k T_g) per X site.
Holes per vacancy n_h from formal charges (Sn^2+ in [Sn2As2]^2-: removing Sn2+ leaves 2 holes); p = n_h c_V N_X / V.

    from dftkit.defects import supercell_energies, formation_energy, hole_density
"""
import numpy as np
from ase.build import make_supercell
from ase.optimize import BFGS
from gpaw import GPAW, PW, FermiDirac

KB = 8.617333e-5      # eV/K


def gpaw_calc(txt, kpts, ecut=500, xc='PBE'):
    return GPAW(mode=PW(ecut), xc=xc, kpts={'size': kpts, 'gamma': True}, occupations=FermiDirac(0.05),
                convergence={'density': 1e-5}, txt=txt)


def energy(atoms, txt, kpts, relax=False, fmax=0.03, ecut=500):
    a = atoms.copy(); a.calc = gpaw_calc(txt, kpts, ecut)
    if relax:
        traj = txt.replace('.txt', '.traj')
        BFGS(a, logfile=txt.replace('.txt', '.relax.log'), trajectory=traj).run(fmax=fmax, steps=60)
        from ase.io import read
        last = read(traj, -1)          # a.get_potential_energy() returned the stale initial energy here (V_Sn run, 2026-10-18)
        return last.get_potential_energy(), last
    return a.get_potential_energy(), a


def vacancy_supercell(prim, P, symbol, index=None):
    sc = make_supercell(prim, P)
    idx = [i for i, s in enumerate(sc.get_chemical_symbols()) if s == symbol]
    i = idx[0] if index is None else index
    d = sc.copy(); del d[i]
    return sc, d


def formation_energy(E_def, E_host, mu):
    """Neutral vacancy formation energy for chemical potential mu (eV/atom) of the removed species."""
    return E_def - E_host + mu


def hole_density(E_f, T_g, n_sites_per_cell, cell_volume_A3, holes_per_vacancy=2):
    """Holes/cm^3 frozen in from equilibrium at the growth temperature T_g (K)."""
    c = np.exp(-np.asarray(E_f) / (KB * T_g))
    return holes_per_vacancy * c * n_sites_per_cell / (cell_volume_A3 * 1e-24)


def required_formation_energy(p_target, T_g, n_sites_per_cell, cell_volume_A3, holes_per_vacancy=2):
    """E_f needed for the frozen-in hole density to stay below p_target (holes/cm^3)."""
    c = p_target * cell_volume_A3 * 1e-24 / (holes_per_vacancy * n_sites_per_cell)
    return -KB * T_g * np.log(c)
