"""Pair spectrum of Si resolved in momentum transfer, energy and electron/hole sharing, for the FIRST pair of a dark-matter deposit:

    S(Q, w, f) = sum_{k, v, c, G} |<c, k+q| e^{i(q+G).r} |v, k>|^2  delta(w - e_c(k+q) + e_v(k))  delta(f - E_e / (w - E_g)),
    Q = |q + G|,  E_e = e_c - CBM,  E_h = VBM - e_v,

on a full Gamma-centred N^3 grid (no symmetry), umklapp G up to |Q| <= QMAX. DM with momentum transfer Q and energy w creates the
pair (v, k) -> (c, k+q) with probability ~ |rho|^2 (the matrix element of the DM-electron operator e^{iQ.r}); S(Q, w, f)/S(Q, w)
is the e/h split of the first pair at given (Q, w). The (Q, w) distribution itself comes from the DM rate kernel with the
screened loss function (dmtargets.dm_first_pair). Bands: PBE at a* (si_gap_abinitio.json), scissor to E_g^ab(T) (energies
measured from the converged PBE gap at a*, so the grid-off CBM is handled). Pair densities from normalised pseudo plane-wave
coefficients (PAW augmentation not included: enters the split only through the Q dependence of |rho|^2; tested separately).
Valence k: all N^3 or a random subset of nkv (uniform weights: the valence band is full).
Output: data/si_ionization/dm_pair_split_N{N}.npz (Q_edges 1/A, w_edges eV, f_edges, S[Q, w, f], meta).
Usage: python dm_pair_split.py N=12 nkv=0 jobs=16 [QMAX=8 nb=40 T=135]
"""
import json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), HERE]
from dmtargets.paths import expand as dmt_expand          # noqa: E402

BOHR = 0.529177210903
GAP = json.load(open(os.path.join(ROOT, 'data', 'si_ionization', 'si_gap_abinitio.json')))
G = {}                                                    # shared with forked workers


def setup(N, nb, QMAX, T):
    from ase.build import bulk
    from gpaw import GPAW, PW, FermiDirac
    a = GAP['lattice']['mid']
    at = bulk('Si', 'diamond', a=a)
    at.calc = GPAW(mode=PW(400), xc='PBE', kpts={'size': (8, 8, 8), 'gamma': True}, occupations=FermiDirac(0.01), txt=None)
    at.get_potential_energy()
    c = at.calc.fixed_density(kpts={'size': (N, N, N), 'gamma': True}, symmetry='off', nbands=nb + 6, convergence={'bands': nb},
                              txt=None)
    recip = 2 * np.pi * at.cell.reciprocal()                # 1/A rows
    kf = c.get_bz_k_points(); nk = len(kf)
    E = np.array([c.get_eigenvalues(kpt=i)[:nb] for i in range(nk)])
    C, M = [], []
    for i in range(nk):
        ps = np.asarray(c.wfs.kpt_u[i].psit_nG)[:nb]
        C.append((ps / np.linalg.norm(ps, axis=1)[:, None]).astype(np.complex64))
        M.append(np.round((c.wfs.pd.get_reciprocal_vectors(q=i, add_q=False) / BOHR) @ np.linalg.inv(recip)).astype(int))   # 1/bohr -> 1/A -> Miller
    off = max(np.abs(mm).max() for mm in M) + int(np.ceil(QMAX / np.linalg.norm(recip, axis=1).min())) + 2
    L = 2 * off + 1
    lut = np.full((nk, L, L, L), -1, np.int32)
    for i, mm in enumerate(M):
        lut[i, mm[:, 0] + off, mm[:, 1] + off, mm[:, 2] + off] = np.arange(len(mm))
    r = int(np.ceil(QMAX / np.linalg.norm(recip, axis=1).min())) + 1
    g = np.array(np.meshgrid(*[np.arange(-r, r + 1)] * 3, indexing='ij')).reshape(3, -1).T
    nv = 4; vbm = E[:, :nv].max()
    Eg = float(np.interp(T, GAP['T'], GAP['Eg']))
    cbm_true = vbm + float(GAP['gap_pbe_at_astar'])          # converged PBE CBM (Delta minimum, off the grid)
    import abinitio_switch as AB
    if AB.QPBANDS:                                          # G0W0 band energies (dmtargets.qp_bands), same edge references
        from dmtargets.qp_bands import levels
        E = levels(E, nv, vbm, cbm_true)
    G.update(kf=kf, E=E, C=C, M=M, lut=lut, off=off, g=g, recip=recip, nv=nv, nb=nb, vbm=vbm, cbm=cbm_true, Eg=Eg,
             scissor=Eg - float(GAP['gap_pbe_at_astar']), QMAX=QMAX, a=a, gap_grid=float(E[:, nv:].min() - vbm))


def one_valence_k(i):
    g = G; nv, nb = g['nv'], g['nb']; off = g['off']
    Qe, we, fe = g['Q_edges'], g['w_edges'], g['f_edges']
    H = np.zeros((len(Qe) - 1, len(we) - 1, len(fe) - 1))
    Cv = g['C'][i][:nv].astype(np.complex128); mi = g['M'][i]
    Eh = g['vbm'] - g['E'][i, :nv]                                       # hole kinetic energies (4)
    for j in range(len(g['kf'])):
        dk = g['kf'][j] - g['kf'][i]                                    # fractional; Q = (dk + G) . recip
        Qv = (dk[None, :] + g['g']) @ g['recip']; Qn = np.linalg.norm(Qv, axis=1)
        sel = Qn <= g['QMAX']
        if not sel.any():
            continue
        Gs = g['g'][sel]; Qs = Qn[sel]
        mm = mi[None, :, :] + Gs[:, None, :]                             # (nG, npw_i, 3): m' = m + G
        ok = np.all(np.abs(mm) < off, axis=2)
        idx = np.where(ok, g['lut'][j, np.clip(mm[..., 0] + off, 0, 2 * off), np.clip(mm[..., 1] + off, 0, 2 * off),
                                    np.clip(mm[..., 2] + off, 0, 2 * off)], -1)
        Cc = g['C'][j][nv:nb]                                            # (nc, npw_j)
        Cg = np.where(idx[None] >= 0, Cc[:, np.maximum(idx, 0)], 0.0)     # (nc, nG, npw_i)
        rho = np.einsum('cgm,vm->gcv', np.conj(Cg), Cv)                  # (nG, nc, nv)
        r2 = np.abs(rho) ** 2
        Ee = g['E'][j, nv:nb] - g['cbm']                                 # electron kinetic (PBE CBM reference), nc
        w = (g['E'][j, nv:nb][:, None] + g['scissor']) - g['E'][i, :nv][None, :]     # (nc, nv) pair energy (eV)
        ex = np.maximum(w - g['Eg'], 1e-6)
        f = np.clip(np.maximum(Ee, 0.0)[:, None] / ex, 0, 1 - 1e-9)
        Qb = np.broadcast_to(Qs[:, None, None], r2.shape); wb = np.broadcast_to(w[None], r2.shape)
        fb = np.broadcast_to(f[None], r2.shape)
        h, _ = np.histogramdd(np.column_stack([Qb.ravel(), wb.ravel(), fb.ravel()]), bins=[Qe, we, fe], weights=r2.ravel())
        H += h
    return H


def main():
    D = dict(N=12, nkv=0, jobs=16, QMAX=8.0, nb=40, T=135.0, dQ=0.2, dw=0.1, wmax=25.0, seed=1)
    for tok in sys.argv[1:]:
        k, v = tok.split('=', 1); D[k] = type(D[k])(v)
    t0 = time.time()
    setup(D['N'], D['nb'], D['QMAX'], D['T'])
    G.update(Q_edges=np.arange(0.0, D['QMAX'] + 1e-9, D['dQ']), w_edges=np.arange(0.0, D['wmax'] + 1e-9, D['dw']),
             f_edges=np.linspace(0, 1, 21))
    nk = len(G['kf'])
    ks = np.arange(nk) if D['nkv'] <= 0 else np.random.default_rng(D['seed']).choice(nk, D['nkv'], replace=False)
    print(f"setup {time.time() - t0:.0f} s: nk {nk}, valence k used {len(ks)}, G vectors {len(G['g'])}, scissor {G['scissor']:.3f}, "
          f"grid gap (PBE) {G['gap_grid']:.3f} vs converged {GAP['gap_pbe_at_astar']:.3f}", flush=True)
    from multiprocessing import get_context
    S = 0.0
    with get_context('fork').Pool(D['jobs']) as pool:
        for n, H in enumerate(pool.imap_unordered(one_valence_k, ks.tolist())):
            S = S + H
            if (n + 1) % max(1, len(ks) // 10) == 0:
                print(f'  {n + 1}/{len(ks)} valence k ({time.time() - t0:.0f} s)', flush=True)
    S = S / len(ks)
    sfx = '' if D['seed'] == 1 else f"_s{D['seed']}"                 # other valence-k subsample: sampling-noise test
    import abinitio_switch as AB
    sfx += AB.DM_SPLIT_SUFFIX                                         # '_qp' on quasiparticle bands
    out = os.path.join(ROOT, 'data', 'si_ionization', f'dm_pair_split_N{D["N"]}{sfx}.npz')
    np.savez_compressed(out, Q_edges=G['Q_edges'], w_edges=G['w_edges'], f_edges=G['f_edges'], S=S,
                        meta=json.dumps({**D, 'a_A': G['a'], 'Eg': G['Eg'], 'scissor': G['scissor'], 'note': __doc__.split('\n')[0]}))
    Sw = S.sum(2); Qc = 0.5 * (G['Q_edges'][1:] + G['Q_edges'][:-1]); wc = 0.5 * (G['w_edges'][1:] + G['w_edges'][:-1])
    fc = 0.5 * (G['f_edges'][1:] + G['f_edges'][:-1])
    for Q in (0.5, 1.0, 2.0, 3.0, 5.0):
        iq = np.searchsorted(G['Q_edges'], Q) - 1
        row = []
        for w in (3.0, 5.0, 8.0, 12.0, 20.0):
            iw = np.searchsorted(G['w_edges'], w) - 1; s = S[iq, iw]
            row.append(f'{w:g}:<f>={(s * fc).sum() / s.sum():.2f}' if s.sum() > 0 else f'{w:g}:-')
        print(f'Q {Q:.1f}/A  ' + ' '.join(row))
    print('wrote', out, f'({time.time() - t0:.0f} s)')


if __name__ == '__main__':
    main()
