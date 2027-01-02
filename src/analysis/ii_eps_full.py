"""Full RPA inverse dielectric matrix eps^-1_{GG'}(q, w) of Si on the IBZ of an 8^3 q mesh (feasibility step toward the full G0W0
Im Sigma of the impact-ionization rate; lifts approximation (a) of docs/theory/ii_band_rate_derivation.md: diagonal, shell-averaged
loss function). For each q: Im[-eps^-1_GG] vs |q+G| and direction, and the off-diagonal (local-field) weight
  X(q, w) = sum_{G != G'} |Im W_GG'| / sum_G |Im W_GG|,   W_GG' = sqrt(v_G) (eps_sym^-1 - 1)_GG' sqrt(v_G')
in the near-threshold window. Two broadenings (eta, 2 eta) for the Richardson eta -> 0 estimate. GPAW PBE (shared setups), PW(400),
8^3 k grid, linear frequencies 0-12 eV.
Output: $DMT_WORK/ii_eps_full/eps_full_8.npz and data/benchmarks/ii_eps_full.json (summary)
Run: $DMT_MPIRUN -n 8 gpaw python src/analysis/ii_eps_full.py
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), HERE]
from dmtargets.paths import expand as dmt_expand          # noqa: E402


def main(N=8, ecut=50.0, nbands=60, eta=0.1):
    from ase.build import bulk
    from gpaw import GPAW, PW, FermiDirac
    from gpaw.mpi import world
    from gpaw.response.df import DielectricFunction
    wd = dmt_expand('~/work/ii_eps_full'); os.makedirs(wd, exist_ok=True); os.chdir(wd)
    gpw = f'si_gs_{N}.gpw'
    if not os.path.exists(gpw):
        at = bulk('Si', 'diamond', a=5.431)
        calc = GPAW(mode=PW(400), xc='PBE', kpts={'size': (N, N, N), 'gamma': True}, occupations=FermiDirac(0.001), txt='gs.txt')
        at.calc = calc; at.get_potential_energy(); calc.diagonalize_full_hamiltonian(nbands=nbands + 20); calc.write(gpw, mode='all')
    from gpaw import GPAW as G2
    ibz = G2(gpw, txt=None).get_ibz_k_points()
    w = np.arange(0.0, 12.0 + 1e-9, 0.05)
    res = {}
    for e in (eta, 2 * eta):
        df = DielectricFunction(calc=gpw, frequencies=w, eta=e, ecut=ecut, nbands=nbands, hilbert=False, txt=f'df_eta{e}.txt')
        for iq, q_c in enumerate(ibz):
            if np.allclose(q_c, 0):
                continue                                                    # q = 0 head needs k.p treatment; skipped here
            eqs = df.get_chi0_dyson_eqs(q_c=q_c)
            _, vchi = eqs.calculate_vchi_symm()
            vchi = eqs.wblocks.gather(vchi)                                 # frequencies are block-distributed over ranks
            Gq = eqs.chi0.qpd.get_reciprocal_vectors(add_q=True)            # 1/bohr (GPAW atomic units)
            if world.rank == 0:
                res[(e, iq)] = (q_c, Gq, vchi)
    if world.rank != 0:
        return
    np.savez_compressed(f'eps_full_{N}.npz', w=w, ibz=ibz,
                        **{f'vchi_eta{e:.2f}_q{iq}': v[2] for (e, iq), v in res.items()},
                        **{f'G_q{iq}': v[1] for (e, iq), v in res.items() if e == eta})
    summ = dict(note=__doc__.split('\n')[0], N=N, ecut=ecut, eta=eta, q=[], X=[])
    win = (w >= 1.1) & (w <= 5.0)
    for (e, iq), (q_c, Gq, vchi) in res.items():
        if e != eta:
            continue
        Qn = np.linalg.norm(Gq, axis=1)                                   # 1/bohr (fix 2026-12-17; a uniform scale cancelled in X)
        sv = np.sqrt(4 * np.pi / np.maximum(Qn, 1e-9) ** 2)
        ImW = (vchi - np.conj(vchi.transpose(0, 2, 1))) / 2j               # anti-Hermitian part
        ImW = ImW * sv[None, :, None] * sv[None, None, :]
        d = np.abs(np.einsum('wgg->wg', ImW)).sum(1); tot = np.abs(ImW).sum((1, 2))
        X = np.where(d > 0, (tot - d) / np.maximum(d, 1e-300), 0.0)
        summ['q'].append(np.asarray(q_c).tolist())
        summ['X'].append(dict(w=w[win].tolist(), X=X[win].tolist(), diag=d[win].tolist()))
        print(f'q {np.round(q_c, 3)}: off-diagonal/diagonal |Im W| at w = 1.5/2.5/3.5/4.5 eV: '
              + ' '.join(f'{X[np.argmin(abs(w - x))]:.2f}' for x in (1.5, 2.5, 3.5, 4.5)), flush=True)
    json.dump(summ, open(os.path.join(ROOT, 'data', 'benchmarks', 'ii_eps_full.json'), 'w'))


if __name__ == '__main__':
    main()
