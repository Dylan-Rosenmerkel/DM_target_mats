"""Full-band walk, input 1: per-state EXACT impact-ionization rates and final-state samplers on the irreducible states of the N^3 grid.

Same physics and code path as ii_band_exact.py (GPAW PBE PW400, normalised pseudo plane-wave pair densities, umklapp |G| <= gmax,
loss function of the chain's package, scissor to E_g^ab):

    Gamma_s = 2 sum_{s'=(n',k-q), G} 4 pi / |q+G|^2 |<s'| e^{-i(q+G).r} |s>|^2 W(|q+G|, e_s - e_s')          (s = (n, k))

Every term is one final configuration: the primary ends in s' and creates a pair of energy w = e_s - e_s' and momentum Q = |q+G|.
Here each term is kept: per initial state we store the total rate and K draws (j = grid index of k', n', Q, w) with probability
proportional to the term, so the walk samples the EXACT final-state distribution (the pair's e/h split then comes from the pair
spectrum S(Q, w, f) of dm_pair_split.py, the same table as the DM first pair).

Symmetry: rates are invariant under the 48 operations of O_h acting on k (diamond: the point group includes inversion). Only one k
per star is computed; fb_symmetry() gives, for every grid k, its irreducible representative and the operation, plus perm[op, j] =
index of R k_j, so a stored final k'_j of the representative maps to R k'_j for the equivalent state. Bands in a degenerate group
(|de| < 2 meV) at the same k are not individually invariant (they mix under R): the walk uses the group mean rate and pooled draws.

Output: $DMT_WORK/fullband/fb_ii_N{N}{TAG}.npz
Usage: DMT_ABINITIO=1 python src/analysis/fb_ii_states.py [N=20 emax=7.0 K=2000 jobs=16 gmax=3.5 T=135]
"""
import json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), HERE]
from dmtargets.paths import expand as dmt_expand          # noqa: E402
import ii_band_exact as X                                 # noqa: E402  (setup() and the shared state G; not modified)

AU_T = X.AU_T


def fb_symmetry(kf, a_A=5.431):
    """Point-group orbits of the Gamma-centred grid. kf: (nk, 3) fractional reciprocal coordinates (GPAW order).
    Returns irr (nk,) representative index, op (nk,) operation index with k = R_op k_irr, perm (nop, nk), rotations (nop, 3, 3)."""
    import spglib
    from ase.build import bulk
    at = bulk('Si', 'diamond', a=a_A)
    sym = spglib.get_symmetry((at.cell[:], at.get_scaled_positions(), at.numbers))
    R_real = np.unique(sym['rotations'], axis=0)                     # direct-lattice rotations (integer)
    Rk = np.array([np.linalg.inv(r).T for r in R_real])              # action on fractional reciprocal coordinates
    Rk = np.round(Rk).astype(int)
    N = int(round(len(kf) ** (1 / 3)))
    idx = np.round(kf * N).astype(int) % N
    key = idx[:, 0] * N * N + idx[:, 1] * N + idx[:, 2]
    lut = np.full(N ** 3, -1, int); lut[key] = np.arange(len(kf))
    perm = np.empty((len(Rk), len(kf)), int)
    for o, r in enumerate(Rk):
        ri = (idx @ r.T) % N
        perm[o] = lut[ri[:, 0] * N * N + ri[:, 1] * N + ri[:, 2]]
    assert (perm >= 0).all(), 'grid not closed under the point group'
    irr = np.full(len(kf), -1, int); op = np.full(len(kf), -1, int)
    for i in range(len(kf)):
        if irr[i] >= 0:
            continue
        for o in range(len(Rk)):
            j = perm[o, i]
            if irr[j] < 0:
                irr[j] = i; op[j] = o
    return irr, op, perm, Rk


def rate_draws(args):
    """Exact rate of state (kind, i0, b0) and K draws from its final-state distribution (code path of ii_band_exact.rate)."""
    kind, i0, b0, K, seed = args
    g = X.G; nv = g['nv']; bands = list(range(nv, 18)) if kind == 0 else list(range(0, nv))
    Ek = (g['E'][:, bands] - g['cbm']) if kind == 0 else (g['vbm'] - g['E'][:, bands])
    n0 = bands[b0]; e0 = Ek[i0, b0]; c0 = g['C'][i0][n0].astype(np.complex128); m0 = g['M'][i0]; off = g['off']
    wmin = g['loss'].w[np.argmax(g['loss'].W.max(0) > 0)]
    terms_w, terms_j, terms_b, terms_Q, terms_x = [], [], [], [], []
    for j in range(len(g['kf'])):
        w = e0 - Ek[j]
        if not (w >= wmin).any():
            continue
        qf = g['kf'][i0] - g['kf'][j]
        imgs = qf[None, :] + g['G0s']; Qn = np.linalg.norm(imgs @ g['recip'], axis=1)
        rho2 = np.zeros((len(imgs), len(bands)))
        Cj = g['C'][j][bands]
        for t, sh in enumerate(g['G0s']):
            mm = m0 - sh
            ok = np.all(np.abs(mm) < off, axis=1)
            col = g['lut'][j, mm[ok, 0] + off, mm[ok, 1] + off, mm[ok, 2] + off]
            good = col >= 0
            rho2[t] = np.abs(np.conj(Cj[:, col[good]]) @ c0[ok][good]) ** 2
        kern = np.where(Qn > 1e-9, 4 * np.pi / np.maximum(Qn, 1e-12) ** 2 * g['dV'], 16 * np.pi ** 2 * g['qc']) / (2 * np.pi) ** 3
        qq = np.where(Qn > 1e-9, Qn, 0.5 * g['qc'])
        Wq = g['loss'](np.repeat(qq[:, None], len(bands), 1), np.repeat(w[None, :], len(imgs), 0))
        contrib = kern[:, None] * rho2 * Wq                                   # (nG, nb)
        nz = np.nonzero(contrib > 0)
        if len(nz[0]):
            terms_x.append(contrib[nz]); terms_j.append(np.full(len(nz[0]), j)); terms_b.append(nz[1])
            terms_Q.append(qq[nz[0]]); terms_w.append(w[nz[1]])
    if not terms_x:
        return kind, i0, b0, float(e0), 0.0, None
    x = np.concatenate(terms_x); tot = 2 * x.sum() / AU_T
    rng = np.random.default_rng(seed)
    pick = rng.choice(len(x), K, p=x / x.sum())
    jj = np.concatenate(terms_j)[pick]; bb = np.concatenate(terms_b)[pick]
    QQ = np.concatenate(terms_Q)[pick] / X.BOHR                               # 1/bohr -> 1/A (pair-spectrum table units)
    ww = np.concatenate(terms_w)[pick]
    return kind, i0, b0, float(e0), float(tot), (jj.astype(np.int32), bb.astype(np.int8), QQ.astype(np.float32), ww.astype(np.float32))


def main():
    D = dict(N=20, emax=7.0, K=2000, jobs=16, gmax=3.5, T=135.0, out='$DMT_WORK/fullband')
    for tok in sys.argv[1:]:
        k, v = tok.split('=', 1); D[k] = type(D[k])(v)
    import abinitio_switch as AB
    import yield_si_temperature as Y
    t0 = time.time()
    X.setup(D['N'], D['gmax'], AB.eg(D['T'], Y.eg_varshni))
    g = X.G; nv = g['nv']
    irr, op, perm, Rk = fb_symmetry(g['kf'])
    reps = np.unique(irr)
    print(f'N={D["N"]}: {len(g["kf"])} k, {len(reps)} irreducible, {len(Rk)} operations ({time.time() - t0:.0f} s)', flush=True)
    # symmetry check on the band energies (GPAW computed every k independently)
    dev = np.abs(g['E'][:, :18] - g['E'][irr, :18]).max()
    print(f'max |E(k) - E(k_irr)| over the grid: {dev * 1e3:.3f} meV', flush=True)
    assert dev < 5e-3, 'band energies not symmetric: wrong orbit construction'
    tasks = []
    for kind in (0, 1):
        bands = list(range(nv, 18)) if kind == 0 else list(range(0, nv))
        Ek = (g['E'][:, bands] - g['cbm']) if kind == 0 else (g['vbm'] - g['E'][:, bands])
        for i0 in reps:
            for b0 in range(len(bands)):
                if 0.0 <= Ek[i0, b0] <= D['emax']:
                    tasks.append((kind, int(i0), int(b0), D['K'], int(1000003 * kind + 1009 * i0 + b0)))
    print(f'{len(tasks)} irreducible states to {D["emax"]} eV', flush=True)
    from multiprocessing import get_context
    res = []
    with get_context('fork').Pool(D['jobs']) as pool:
        for n_, r in enumerate(pool.imap_unordered(rate_draws, tasks, chunksize=1)):
            res.append(r)
            if n_ % 50 == 0:
                print(f'{n_}/{len(tasks)} ({time.time() - t0:.0f} s)', flush=True)
    res.sort(key=lambda r: (r[0], r[1], r[2]))
    K = D['K']; ns = len(res)
    out = dict(kind=np.array([r[0] for r in res], np.int8), k=np.array([r[1] for r in res], np.int32),
               band=np.array([r[2] for r in res], np.int8), E=np.array([r[3] for r in res]), rate=np.array([r[4] for r in res]),
               draw_j=np.zeros((ns, K), np.int32), draw_b=np.zeros((ns, K), np.int8), draw_Q=np.zeros((ns, K), np.float32),
               draw_w=np.zeros((ns, K), np.float32))
    for s, r in enumerate(res):
        if r[5] is not None:
            out['draw_j'][s], out['draw_b'][s], out['draw_Q'][s], out['draw_w'][s] = r[5]
    E_e = g['E'][:, nv:18] - g['cbm']; E_h = g['vbm'] - g['E'][:, :nv]
    # optical (vertical) transition strengths for the k-resolved photon first pair: |p_vc(k)|^2 / 3 (polarisation average),
    # p_vc = sum_G conj(C_c(G)) C_v(G) (k + G) in 1/bohr from the normalised pseudo plane-wave coefficients (PAW augmentation not
    # included: it rescales the strengths, it does not move the allowed transitions)
    P2 = np.zeros((len(g['kf']), nv, 18 - nv), np.float32)
    for i in range(len(g['kf'])):
        kG = (g['kf'][i][None, :] + g['M'][i]) @ g['recip']                     # (npw, 3) 1/bohr
        Cv = g['C'][i][:nv].astype(np.complex128); Cc = g['C'][i][nv:18].astype(np.complex128)
        p = np.einsum('cg,vg,gx->vcx', np.conj(Cc), Cv, kG)
        P2[i] = (np.abs(p) ** 2).sum(2) / 3
    print(f'optical strengths: mean |p|^2/3 = {P2.mean():.3e} bohr^-2 ({time.time() - t0:.0f} s)', flush=True)
    od = dmt_expand(D['out']); os.makedirs(od, exist_ok=True)
    path = os.path.join(od, f'fb_ii_N{D["N"]}{AB.TAG}.npz')
    np.savez_compressed(path, kf=g['kf'], E_e=E_e, E_h=E_h, irr=irr, op=op, perm=perm, Rk=Rk, P2=P2,
                        meta=json.dumps({**D, 'tag': AB.TAG, 'pkg': AB.PKG, 'scissor': g['scissor'], 'vbm': float(g['vbm']),
                                         'cbm': float(g['cbm']), 'note': __doc__.split('\n')[0]}), **out)
    # cross-check against the shipped shell means (same code path; only the state sample differs)
    mult = np.bincount(irr, minlength=len(irr))                       # star size of each representative
    for kind in (0, 1):
        sel = out['kind'] == kind; wt = mult[out['k'][sel]]; Es = out['E'][sel]; rs = out['rate'][sel]
        shells = np.arange(1.375, D['emax'] + 0.01, 0.25); txt = []
        for e in shells:
            m = np.abs(Es - e) < 0.125
            if m.any():
                txt.append(f'{e:.2f}:{np.average(rs[m], weights=wt[m]):.2e}')
        print(f'kind {kind} star-weighted shell means: ' + ' '.join(txt), flush=True)
    print(f'wrote {path} ({time.time() - t0:.0f} s)', flush=True)


if __name__ == '__main__':
    main()
