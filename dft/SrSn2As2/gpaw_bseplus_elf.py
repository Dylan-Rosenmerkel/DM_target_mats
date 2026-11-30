"""Loss function with spin-orbit-correct near-gap transitions: GPAW BSE+ with the window in RPA mode (no W kernel).

chi_irr = chi_BSE(active e-h window, non-self-consistent SOC) - chi0(same window, no SOC) + chi0(all bands, no SOC),
chi = [1 - chi_irr v]^-1 chi_irr  ->  W(q+G, w) = -Im eps^-1_GG = -Im[v_G chi_GG].
Why: the scalar-relativistic r2SCAN response of SrSn2As2 is semimetallic near Gamma (bands cross without SOC), which puts
spurious weight at 0.3-1 eV and small q (5-10x above the k.p ELF at w_c). Replacing the window transitions by SOC ones fixes
exactly that region; transitions outside the window are far from the gap, where SOC matters little.

Usage: [STRUCT=expt] [K=6] [NV=4] [NC=4] [ECUT=30] python gpaw_bseplus_elf.py  i j l [i j l ...]   (q_c = (i,j,l)/K, finite q only: the optical case stores a modified response)
Output: bsep_r2scan{SFX}_k{K}_{ijl}.npz with qG_mag (1/A), omega (eV), elf [w, G] for BSE+ (and elf_rpa: same settings, no SOC).
"""
import os, sys, numpy as np
from ase.units import Bohr
from gpaw.mpi import world
from gpaw.response.bse import BSEPlus
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'src'))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'src'))
import dftkit.gpaw_gap  # noqa: F401  (patches GPAW SOC to use PBE xc in dV/dr for meta-GGA ground states)
from gpaw.response.bse import BSE


class BSEPlusRPA(BSEPlus):
    """BSE+ with the window treated in RPA (spinor pair densities + local fields, NO screened direct kernel W).
    The stock BSEPlus hard-codes mode='BSE': its W over all q-points was estimated at 1 day 10 h on 4 cores for SrSn2As2 (6^3),
    while excitonic binding here is only ~2-3 meV (T2), so W is not worth it for the loss function."""

    def create_bse_calculator(self):
        return BSE(self.bse_gpw, ecut=self.ecut, valence_bands=self.bse_valence_bands,
                   conduction_bands=self.bse_conduction_bands, nbands=self.bse_nbands, eshift=self.eshift, mode='RPA',
                   truncation=self.truncation, q_c=self.q_c, direction=self.bse_direction, add_soc=self.bse_add_soc,
                   txt='bse_calculation.txt', comm=self.comm)

K = int(os.environ.get('K', 6)); STRUCT = os.environ.get('STRUCT', 'expt'); SFX = '' if STRUCT == 'relaxed' else '_' + STRUCT
NV, NC = int(os.environ.get('NV', 4)), int(os.environ.get('NC', 4))       # spinor bands below / above the gap in the window
ECUT = float(os.environ.get('ECUT', 30.0)); NOCC = 48                      # spinor bands occupied (48 valence electrons)
gpw = f'gs_r2scan{SFX}_k{K}.gpw'
w_w = np.linspace(0.0, 3.0, 301)
ijk = [tuple(int(x) for x in sys.argv[1 + 3 * n: 4 + 3 * n]) for n in range((len(sys.argv) - 1) // 3)]
for t in ijk:
    q_c = np.array(t, float) / K; optical = not any(t)
    tag = f'bsep_r2scan{SFX}_k{K}_{t[0]}{t[1]}{t[2]}'
    bp = BSEPlusRPA(bse_gpw=gpw, bse_valence_bands=range(NOCC - NV, NOCC), bse_conduction_bands=range(NOCC, NOCC + NC),
                 bse_nbands=60, rpa_gpw=gpw, rpa_nbands=120, w_w=w_w, bse_add_soc=True, eta=0.05, q_c=q_c,
                 direction=0, ecut=ECUT)
    bp.calculate_chi_wGG(optical=optical, bsep_name=tag + '_chi', save_chi_RPA=tag + '_chirpa.npy')
    if world.rank == 0:
        v_G = np.asarray(bp.v_G)
        out = {}
        for key, f in (('elf', tag + '_chi.npy'), ('elf_rpa', tag + '_chirpa.npy')):
            chi = np.load(f)
            out[key] = -(np.einsum('wGG->wG', chi) * v_G[None, :]).imag
        qmag = np.sqrt(4 * np.pi / v_G) / Bohr          # v_G = 4 pi / |q+G|^2 (bohr) -> |q+G| in 1/A (finite q only)
        np.savez_compressed(tag + '.npz', omega=w_w, q_c=q_c, v_G=v_G, qG_mag=qmag, **out)
        print(tag, 'done; G =', len(v_G), flush=True)
