"""Full energy-loss function W(q+G, w) = -Im[eps^-1_GG(q, w)] from GPAW RPA (local fields included), for DM rates.

Why: the k.p model covers only w < w_c = 0.3 eV and |q| < ~0.3 1/A. A DM particle of mass m can deposit up to
m v_max^2 / 2 (~3 eV at 1 MeV) with momentum up to 2 m v_max (~2.6 1/A at 1 MeV). The diagonal of the inverse dielectric
matrix gives the loss function at q+G for every reciprocal vector G inside the response cutoff, so a handful of q-points
in the first zone samples |q+G| from ~0.2 to ~5 1/A in many directions (the approach DarkELF uses with GPAW).

Usage: [STRUCT=expt] [K=6] python gpaw_elf_q.py  i j l [i j l ...]     (q_c = (i, j, l)/K, commensurate with the gs k-grid)
Needs gs_r2scan{SFX}_k{K}.gpw (from gpaw_eps.py K gs). Output per q: elfq_r2scan{SFX}_k{K}_{i}{j}{l}.npz with
  qG_cart [N_G,3] (1/A), omega [N_w] (eV), elf [N_w, N_G] (LF), elf0 [N_w, N_G] (independent-particle RPA, no LF).
"""
import os, sys, numpy as np
from gpaw.mpi import world
from gpaw.response.df import DielectricFunction

HA, BOHR = 27.211386, 0.529177
K = int(os.environ.get('K', 6))
STRUCT = os.environ.get('STRUCT', 'expt'); SFX = '' if STRUCT == 'relaxed' else '_' + STRUCT
ECUT = float(os.environ.get('ECUT', 100.0))           # response plane-wave cutoff (eV): |q+G| < sqrt(2 ECUT) -> ~5.1 1/A
gpw = f'gs_r2scan{SFX}_k{K}.gpw'
ijk = [tuple(int(x) for x in sys.argv[1 + 3 * n: 4 + 3 * n]) for n in range((len(sys.argv) - 1) // 3)]

df = DielectricFunction(calc=gpw, frequencies={'type': 'nonlinear', 'domega0': 0.02, 'omega2': 4.0, 'omegamax': 15.0},
                        ecut=ECUT, eta=0.1, nbands=120, intraband=False, txt=f'elfq{SFX}_k{K}.txt')
for t in ijk:
    q_c = np.array(t, float) / K
    inv = df.get_inverse_dielectric_function(q_c=q_c)
    d = np.einsum('wGG->wG', inv.vchi_symm_wGG)        # diag of v^1/2 chi v^1/2 = eps^-1_GG - 1 (symmetrisation keeps the diagonal)
    d0 = np.einsum('wGG->wG', inv.vchi0_symm_wGG)       # diag of v^1/2 chi0 v^1/2 (no local fields)
    d = inv.wblocks.all_gather(d); d0 = inv.wblocks.all_gather(d0)
    qG = inv.qpd.get_reciprocal_vectors(add_q=True) / BOHR      # Cartesian, 1/A
    if world.rank == 0:
        np.savez_compressed(f'elfq_r2scan{SFX}_k{K}_{t[0]}{t[1]}{t[2]}.npz', qG_cart=qG, omega=inv.wd.omega_w * HA,
                            elf=-(1 + d).imag, elf0=(-1 / (1 - d0)).imag, q_c=q_c)
        print(f'q_c={q_c}: {qG.shape[0]} G vectors, |q+G| {np.linalg.norm(qG, axis=1).min():.3f}-'
              f'{np.linalg.norm(qG, axis=1).max():.3f} 1/A', flush=True)
