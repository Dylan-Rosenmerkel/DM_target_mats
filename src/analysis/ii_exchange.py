"""Exchange in the impact-ionization matrix element of Si (registry item 11, docs/theory/dm_bulk_physics_2026-12-17.md sec. 5).

The rates in the cascade (band tables, exact-overlap ii_band_exact.py, loss function) are DIRECT-ONLY: Gamma ~ sum 2 |M_D|^2, the
GW / loss-function form. For two identical fermions (initial i1, i2 -> final f1, f2), summing over the valence-electron spin and
over unrestricted final pairs gives (e.g. Kane, Phys. Rev. 159, 624 (1967); Sano & Yoshii, PRB 45, 4171 (1992)):

    sum_spins |M|^2  ->  |M_D|^2 + (1/2)|M_D - M_E|^2   ==  2 |M_D|^2 - Re(M_D M_E*)   (|M_E|^2 relabels into |M_D|^2)

    M_D = sum_Q W(Q, w_D) <f1|e^{-iQr}|i1> <f2|e^{+iQr}|i2>,   M_E = same with f1 <-> f2 (w_E = e_i1 - e_f2)

so the rate is the direct rate times  f_x(E) = 1 - <Re(M_D M_E*)> / <2 |M_D|^2>, the averages over energy-conserving four-state
configurations. Holes: in electron language i1 = valence electron that fills the hot hole f1 (it gives up e_i1 - e_f1).

Method: PBE (GPAW PW 400 eV) at the ab initio lattice a*, Gamma-centred N^3 mesh without symmetry, conduction bands scissored to
E_g^ab(T); exact plane-wave pair densities from FFT products of the periodic parts (umklapp included, |Q| <= qcut);
W = 4 pi / (Q^2 eps(|Q|, w)) with the complex diagonal eps of the ab initio loss package (exact Kramers-Kronig on 1/eps; the same
screening as the direct rate). Energy conservation: Gaussian of width gamma. Monte Carlo over (f1 or i1, i2, f2) uniform on the
mesh; f_x is a ratio of two sums over the SAME samples (measure and normalisations cancel). Error: bootstrap over samples and
states; convergence: N, gamma, qcut.
Usage: DMT_ABINITIO=1 python ii_exchange.py [N=10 per_shell=12 keep=1500 gamma=0.1 qcut=3.5 jobs=8 T=135]
Output: data/si_ionization/ii_exchange_N{N}{suffix}.json
"""
import json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), HERE]
from dmtargets.paths import expand as dmt_expand          # noqa: E402

BOHR = 0.529177210903
G = {}


def setup(N, T, nb=20):
    from ase.build import bulk
    from gpaw import GPAW, PW, FermiDirac
    import abinitio_switch as AB
    gap = AB.gap_json(); a_star = float(gap['lattice']['mid'])
    at = bulk('Si', 'diamond', a=a_star)
    at.calc = GPAW(mode=PW(400), xc='PBE', kpts={'size': (8, 8, 8), 'gamma': True}, occupations=FermiDirac(0.01), txt=None)
    at.get_potential_energy()
    c = at.calc.fixed_density(kpts={'size': (N, N, N), 'gamma': True}, symmetry='off', nbands=nb + 4, convergence={'bands': nb}, txt=None)
    recip_bohr = 2 * np.pi * at.cell.reciprocal() * BOHR          # rows: b_i in 1/bohr
    recip_A = recip_bohr / BOHR                                    # 1/A
    kf = np.mod(c.get_bz_k_points() + 1e-9, 1.0) - 1e-9            # reduced, in [0, 1)
    nk = len(kf)
    E = np.array([c.get_eigenvalues(kpt=i)[:nb] for i in range(nk)])
    Cs, Ms = [], []
    for i in range(nk):
        ps = np.asarray(c.wfs.kpt_u[i].psit_nG)[:nb]
        Cs.append(ps / np.linalg.norm(ps, axis=1)[:, None])
        _mi = c.wfs.pd.get_reciprocal_vectors(q=i, add_q=False) @ np.linalg.inv(recip_bohr)     # GPAW G: 1/bohr
        assert np.abs(_mi - np.round(_mi)).max() < 1e-4, 'non-integer Miller indices (units)'
        Ms.append(np.round(_mi).astype(int))
    mmax = max(np.abs(m).max() for m in Ms)
    nv = 4; vbm = E[:, :nv].max(); cbm = E[:, nv:].min()
    Eg = AB.eg(T)
    E[:, nv:] += Eg - (cbm - vbm)                                  # scissor to E_g^ab(T)
    E -= vbm
    return dict(kf=kf, E=E, C=Cs, M=Ms, mmax=int(mmax), recip_A=recip_A, nv=nv, nb=nb, Eg=Eg, a_star=a_star, N=N)


def fft_size(n):
    s = n
    while True:
        r = s
        for p in (2, 3, 5):
            while r % p == 0:
                r //= p
        if r == 1:
            return s
        s += 1


def build_u(d, qcut):
    """Periodic parts u_nk(r) on an L^3 grid; L large enough that FFT products are alias-free for |G'| <= gq."""
    gq = int(np.ceil(qcut * 2 * np.pi / (d['a_star']) / np.linalg.norm(d['recip_A'], axis=1).min())) + 1
    L = fft_size(2 * d['mmax'] + gq + 5)          # + umklapp shift Gu (|Gu| <= 2) + margin
    nk, nb = len(d['kf']), d['nb']
    U = np.zeros((nk, nb, L, L, L), np.complex64)
    for i in range(nk):
        m = np.mod(d['M'][i], L)
        for n in range(nb):
            box = np.zeros((L, L, L), np.complex128)
            box[m[:, 0], m[:, 1], m[:, 2]] = d['C'][i][n]
            U[i, n] = (np.fft.ifftn(box) * L ** 3).astype(np.complex64)
    g = np.array(np.meshgrid(*[np.arange(-gq, gq + 1)] * 3, indexing='ij')).reshape(3, -1).T
    return U, L, g


def eps_table(qmax_A=14.0):
    import abinitio_switch as AB
    from dmtargets.material_response import MaterialResponse
    import doping_yield as DY
    m = MaterialResponse.load(dmt_expand(AB.PKG))
    qg = np.geomspace(0.03, qmax_A, 70); wg = np.arange(0.0, 16.01, 0.1)
    return qg, wg, DY.eps_val_complex(m, qg, wg)


def W(Q, w):
    """Screened Coulomb 4 pi / (Q^2 eps(Q, w)) (arbitrary common units; Q in 1/A); 0 at Q = 0 (measure-zero intraband term)."""
    qg, wg, ep = G['eps']
    iq = np.clip(np.searchsorted(qg, Q) - 1, 0, len(qg) - 2); tq = np.clip((Q - qg[iq]) / (qg[iq + 1] - qg[iq]), 0, 1)
    w = 0.0 if G.get('static') else abs(w)        # |w|: energy transferred through either channel; static=1: W(q, 0) nuisance
    iw = int(np.clip(np.searchsorted(wg, w) - 1, 0, len(wg) - 2)); tw = float(np.clip((w - wg[iw]) / (wg[iw + 1] - wg[iw]), 0, 1))
    e = ((1 - tq) * ((1 - tw) * ep[iq, iw] + tw * ep[iq, iw + 1]) + tq * ((1 - tw) * ep[iq + 1, iw] + tw * ep[iq + 1, iw + 1]))
    return np.where(Q > 1e-6, 4 * np.pi / np.maximum(Q, 1e-6) ** 2 / e, 0.0)


def pair(a, b):
    """F[G'] = <u_a| e^{-iG'r} |u_b>_cell on the FFT grid: <psi_a| e^{-iQr} |psi_b> with Q = k_b - k_a + G'."""
    U = G['U']
    return np.fft.fftn(np.conj(U[a[0], a[1]]) * U[b[0], b[1]]) / G['L'] ** 3


def melem(i1, f1, F1, i2, f2, F2, w):
    """sum_G' W(Q, w) <f1|e^{-iQr}|i1> <f2|e^{+iQr}|i2>,  Q = k_i1 - k_f1 + G' (|Q| <= qcut)."""
    kf, L, g = G['kf'], G['L'], G['g']
    dk = kf[i1[0]] - kf[f1[0]]
    Gu = np.round(kf[i1[0]] + kf[i2[0]] - kf[f1[0]] - kf[f2[0]]).astype(int)
    Q = np.linalg.norm((dk[None, :] + g) @ G['recip_A'], axis=1)
    sel = Q <= G['qcut_A']
    gs = g[sel]; m1 = np.mod(gs, L); m2 = np.mod(-gs - Gu[None, :], L)
    return np.sum(W(Q[sel], w) * F1[m1[:, 0], m1[:, 1], m1[:, 2]] * F2[m2[:, 0], m2[:, 1], m2[:, 2]])


def state_fx(args):
    """Direct and exchange sums for one hot carrier state (kind 0 electron at (k, n); kind 1 hole at (k, n))."""
    kind, k0, n0, seed = args
    rng = np.random.default_rng(seed)
    E, kf, nv, nb, N = G['E'], G['kf'], G['nv'], G['nb'], G['N']
    nk = len(kf); gam = G['gamma']; ncand = G['ncand']
    # reduced k -> mesh index
    idx = lambda kred: (np.round(np.mod(kred, 1.0) * N).astype(int) % N) @ np.array([N * N, N, 1])
    kmap = np.empty(nk, int); kmap[idx(kf)] = np.arange(nk)
    if kind == 0:   # i1 = hot electron, f1 = conduction (k1, n1), i2 = valence (k2, v), f2 = conduction (k1+... , c)
        k1 = rng.integers(nk, size=ncand); n1 = rng.integers(nv, nb, size=ncand)
    else:           # i1 = valence electron (k1, n1) filling the hot hole f1 = (k0, n0)
        k1 = rng.integers(nk, size=ncand); n1 = rng.integers(0, nv, size=ncand)
    k2 = rng.integers(nk, size=ncand); v = rng.integers(0, nv, size=ncand); c = rng.integers(nv, nb, size=ncand)
    if kind == 0:
        k2p = kmap[idx(kf[k0] + kf[k2] - kf[k1])]
        dE = (E[k0, n0] + E[k2, v]) - (E[k1, n1] + E[k2p, c])
        ok = (E[k1, n1] < E[k0, n0])
    else:
        k2p = kmap[idx(kf[k1] + kf[k2] - kf[k0])]
        dE = (E[k1, n1] + E[k2, v]) - (E[k0, n0] + E[k2p, c])
        ok = (E[k1, n1] > E[k0, n0])
    keep = np.flatnonzero(ok & (np.abs(dE) < 2.5 * gam))
    if len(keep) == 0:
        return kind, float(E[k0, n0]), 0, None
    frac = len(keep) / ncand
    keep = rng.choice(keep, min(G['keep'], len(keep)), replace=False)
    D, X, Wt, EE = [], [], [], []
    for s in keep:
        if kind == 0:
            i1, f1 = (k0, n0), (int(k1[s]), int(n1[s]))
        else:
            i1, f1 = (int(k1[s]), int(n1[s])), (k0, n0)
        i2, f2 = (int(k2[s]), int(v[s])), (int(k2p[s]), int(c[s]))
        wD = E[i1] - E[f1]; wE = E[i1] - E[f2]
        MD = melem(i1, f1, pair(f1, i1), i2, f2, pair(f2, i2), wD)
        ME = melem(i1, f2, pair(f2, i1), i2, f1, pair(f1, i2), wE)
        D.append(2 * abs(MD) ** 2); X.append((MD * np.conj(ME)).real); Wt.append(np.exp(-0.5 * (dE[s] / gam) ** 2)); EE.append(2 * abs(ME) ** 2)
    D, X, Wt, EE = (np.array(x) for x in (D, X, Wt, EE))
    e0 = float(E[k0, n0]) if kind == 0 else float(-E[k0, n0])
    return kind, e0, len(keep), dict(sD=float(np.sum(Wt * D)), sX=float(np.sum(Wt * X)), sE=float(np.sum(Wt * EE)), frac=frac, D=(Wt * D).tolist(), X=(Wt * X).tolist())


def main():
    D = dict(N=10, per_shell=12, keep=1500, gamma=0.1, qcut=3.5, jobs=8, T=135.0, static=0, ncand=3000000, Emax=6.5)
    for tok in sys.argv[1:]:
        k, v = tok.split('=', 1); D[k] = type(D[k])(v)
    import abinitio_switch as AB
    assert AB.ON, 'set DMT_ABINITIO=1'
    t0 = time.time()
    d = setup(D['N'], D['T'])
    G.update(d)
    U, L, g = build_u(d, D['qcut'])
    G.update(U=U, L=L, g=g, gamma=D['gamma'], static=bool(D['static']), ncand=D['ncand'], keep=D['keep'], qcut_A=D['qcut'] * 2 * np.pi / d['a_star'], eps=eps_table())
    print(f"N={D['N']}: {len(d['kf'])} k, L={L}, |G'| shells {len(g)}, U {U.nbytes / 1e9:.1f} GB ({time.time() - t0:.0f} s)", flush=True)
    rng = np.random.default_rng(5)
    shells = np.arange(1.5, D['Emax'] + 0.01, 0.5)
    tasks = []; nv = d['nv']; E = d['E']
    for kind in (0, 1):
        bands = range(nv, d['nb']) if kind == 0 else range(0, nv)
        Ek = np.stack([E[:, b] - d['Eg'] if kind == 0 else -E[:, b] for b in bands], 1)
        for Es in shells:
            cand = np.argwhere(np.abs(Ek - Es) < 0.125)
            if len(cand):
                for kk, bi in cand[rng.choice(len(cand), min(D['per_shell'], len(cand)), replace=False)]:
                    tasks.append((kind, int(kk), int(list(bands)[bi]), int(rng.integers(1 << 30))))
    print(f'{len(tasks)} states', flush=True)
    from multiprocessing import get_context
    res = []
    with get_context('fork').Pool(D['jobs']) as pool:
        for i, r in enumerate(pool.imap_unordered(state_fx, tasks)):
            res.append(r)
            if i % 20 == 0:
                print(f'{i}/{len(tasks)} ({time.time() - t0:.0f} s)', flush=True)
    out = dict(note=__doc__.split('\n')[0], settings=D, Eg=d['Eg'], a_star=d['a_star'], L=L, shells={})
    brng = np.random.default_rng(9)
    for kind in (0, 1):
        rows = []
        for Es in shells:
            st = [r for r in res if r[0] == kind and r[3] is not None and abs((r[1] - (d['Eg'] if kind == 0 else 0.0)) - Es) < 0.125]
            if not st:
                continue
            sD = np.array([r[3]['sD'] for r in st]); sX = np.array([r[3]['sX'] for r in st])
            # per-state f_x weighted by each state's (direct) rate share is the shell-mean rate ratio: sum sX / sum sD, with the
            # per-state MC measure (candidate fraction) restoring each state's absolute weight
            fr = np.array([r[3]['frac'] for r in st]); n = np.array([r[2] for r in st])
            wD = sD * fr / n; wX = sX * fr / n
            fx = 1 - wX.sum() / wD.sum()
            sym = float(np.sum([r[3]['sE'] * r[3]['frac'] / r[2] for r in st]) / wD.sum())   # must be ~1 (relabelling f1 <-> f2)
            bs = []
            for _ in range(300):
                j = brng.integers(len(st), size=len(st)); bs.append(1 - wX[j].sum() / wD[j].sum())
            rows.append(dict(E=float(Es), fx=float(fx), err=float(np.std(bs)), sym_ME_over_MD=sym, n_states=len(st), fx_state_median=float(np.median(1 - sX / sD))))
            print(f"kind {kind} E {Es:.2f}: f_x {fx:.3f} +- {np.std(bs):.3f} ({len(st)} states; median per state {np.median(1 - sX / sD):.3f}; <|M_E|^2>/<|M_D|^2> {sym:.2f})", flush=True)
        out['shells'][str(kind)] = rows
    suf = ''.join(f'_{k}{D[k]:g}' for k, v0 in (('gamma', 0.1), ('qcut', 3.5), ('keep', 1500), ('static', 0), ('Emax', 6.5)) if D[k] != v0)
    p = os.path.join(ROOT, 'data', 'si_ionization', f"ii_exchange_N{D['N']}{suf}.json")
    json.dump(out, open(p, 'w'), indent=1)
    print('wrote', p, f'({time.time() - t0:.0f} s)')


if __name__ == '__main__':
    main()
